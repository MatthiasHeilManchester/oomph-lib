// LIC// ====================================================================
// LIC// This file forms part of oomph-lib, the object-oriented,
// LIC// multi-physics finite-element library, available
// LIC// at http://www.oomph-lib.org.
// LIC//
// LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
// LIC//
// LIC// This library is free software; you can redistribute it and/or
// LIC// modify it under the terms of the GNU Lesser General Public
// LIC// License as published by the Free Software Foundation; either
// LIC// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// Lesser General Public License for more details.
// LIC//
// LIC// You should have received a copy of the GNU Lesser General Public
// LIC// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
// LIC// 02110-1301  USA.
// LIC//
// LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
// LIC//
// LIC//====================================================================

#include "trilinos_belos_solver.h"

#include <climits>
#include <cmath>
#include <limits>
#include <sstream>

#include "BelosLinearProblem.hpp"
#include "BelosPseudoBlockGmresSolMgr.hpp"
#include "BelosTypes.hpp"
#include "Teuchos_DefaultSerialComm.hpp"
#include "Teuchos_ParameterList.hpp"
#include "Tpetra_Core.hpp"
#include "Tpetra_CrsMatrix.hpp"
#include "Tpetra_Details_DefaultTypes.hpp"
#include "Tpetra_Map.hpp"
#include "Tpetra_MultiVector.hpp"

namespace oomph
{


  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////


  // hierher ultimately move this into a separate file that can be
  // accessed by other files that use trilinos17/tpetra

  /// Namespace for Tpetra initialisation and shutdown
  //  ----------------
  namespace TpetraHelper
  {

    /// Wrapper for Tpetra::finalize() so we can see it in action
    void wrapper_to_finalize()
    {
      oomph_info << "Calling Tpetra::finalize() from "
                 << "TpetraHelper::wrapper_to_finalize()" << std::endl;
      Tpetra::finalize();
    }


    /// If Tpetra hasn't been inialised yet, do it here and
    /// make oomph-lib in charge of finalising it at exit
    void setup_tpetra()
    {
      // If Tpetra hasn't been initialised yet do it here
      if (!Tpetra::isInitialized())
      {
        // hierher serial? This will need to be changed when we
        // go parallel
        Teuchos::RCP<const Teuchos::Comm<int>> serial_comm =
          Teuchos::rcp(new Teuchos::SerialComm<int>());
        int argc = 0;
        char** argv = 0;
        Tpetra::initialize(&argc, &argv, serial_comm);

        // Tpetra can't be initialised/finalized repeatedly
        // so only shut it down at the end!
        // hierher revisit when we have a proper MPI installation,
        // but it should be ok:
        // src/trilinos17/packages/tpetra/core/src/Tpetra_Core.hpp
        // shows that Tpetra sensibly handles the initialisation/
        // finalisation of (in order) Tpetra, Kokkos and MPI.
        std::atexit(wrapper_to_finalize);

        oomph_info << "oomph-lib initialised Tpetra; it will be  "
                   << "finalised when program exits" << std::endl;
      }
    }

  } // namespace TpetraHelper


  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////


  /// Helper namespace for Belos and underlying Tpetra objects
  //------------------------------------------------------------
  namespace BelosHelper
  {

    // Shorthands
    using BelosScalar = Tpetra::Details::DefaultTypes::scalar_type;
    using BelosLocalOrdinal = Tpetra::Details::DefaultTypes::local_ordinal_type;
    using BelosGlobalOrdinal =
      Tpetra::Details::DefaultTypes::global_ordinal_type;
    using BelosNode = Tpetra::Details::DefaultTypes::node_type;
    using BelosMap =
      Tpetra::Map<BelosLocalOrdinal, BelosGlobalOrdinal, BelosNode>;
    using BelosMultiVector = Tpetra::MultiVector<BelosScalar,
                                                 BelosLocalOrdinal,
                                                 BelosGlobalOrdinal,
                                                 BelosNode>;
    using BelosOperator = Tpetra::
      Operator<BelosScalar, BelosLocalOrdinal, BelosGlobalOrdinal, BelosNode>;
    using TpetraMatrix = Tpetra::
      CrsMatrix<BelosScalar, BelosLocalOrdinal, BelosGlobalOrdinal, BelosNode>;
    using BelosLinearProblem =
      Belos::LinearProblem<BelosScalar, BelosMultiVector, BelosOperator>;
    using SolverManager = Belos::
      PseudoBlockGmresSolMgr<BelosScalar, BelosMultiVector, BelosOperator>;


    /// Check oomph-lib distribution to ensure that it's serial (hierher can
    /// relax this later when mpi is back in) and consistently set up.
    void check_serial_distribution(const LinearAlgebraDistribution* dist_pt,
                                   const std::string& object_name)
    {
      // distribution has to have been built
      if (dist_pt == 0 || !dist_pt->built())
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution has not been built.";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }

      // Must have a communictor (at least a fake serial one!)
      if (dist_pt->communicator_pt() == 0)
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " has no associated oomph-lib communicator.";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }


      // Are we doing a serial run?
      if (dist_pt->communicator_pt()->nproc() != 1)
      {
        // hierher currently we can only handle single processor run
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver is serial-only, but the "
                      << object_name << " communicator contains "
                      << dist_pt->communicator_pt()->nproc() << " processes.";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }

      /// Serial solve: has to hold all rows, starting from zero.
      if ((dist_pt->first_row() != 0) ||
          (dist_pt->nrow_local() != dist_pt->nrow()))
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution is not a contiguous serial layout.";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }
    }


    /// Check if matrix and vectors are ok for solve
    void check_matrix_and_vectors(const CRDoubleMatrix* matrix_pt,
                                  const DoubleVector& rhs,
                                  const DoubleVector& result)
    {
      // Matrix has to have been built
      if (!matrix_pt->built())
      {
        throw OomphLibError("The CRDoubleMatrix passed to "
                            "TrilinosBelosSolver has not been built.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }

      // Matrix has to be square
      if (matrix_pt->nrow() != matrix_pt->ncol())
      {
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver requires a square matrix, but "
                      << "the matrix is " << matrix_pt->nrow() << " by "
                      << matrix_pt->ncol() << ".";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }

      //// RHS has to have been built
      if (!rhs.built())
      {
        throw OomphLibError(
          "The RHS passed to TrilinosBelosSolver has not been built.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }


      /// Size of rhs = size of matrix?
      if (matrix_pt->nrow() != rhs.nrow())
      {
        throw OomphLibError("The matrix and RHS dimensions do not agree in "
                            "TrilinosBelosSolver.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }


      // Check distributions -- hierher they currently have to be serial!
      check_serial_distribution(matrix_pt->distribution_pt(), "matrix");
      check_serial_distribution(rhs.distribution_pt(), "RHS");

      // Matrix and vectors have to have the same distributions
      if (*matrix_pt->distribution_pt() != *rhs.distribution_pt())
      {
        throw OomphLibError("The matrix and RHS distributions must agree in "
                            "TrilinosBelosSolver.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }

      // Result vector has to have been built
      if (!result.built())
      {
        throw OomphLibError(
          "The result distribution must be built before entering the "
          "TrilinosBelosSolver conversion boundary.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      // Check the distribution of the result vector
      // hierher it currently has to be serial!
      check_serial_distribution(result.distribution_pt(), "result");

      // Size and distribution of rhs and result have to match
      if (result.nrow() != rhs.nrow() ||
          *result.distribution_pt() != *rhs.distribution_pt())
      {
        throw OomphLibError(
          "The result dimensions and distribution must agree with the RHS "
          "in TrilinosBelosSolver.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }
    }

  } // namespace BelosHelper


  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////


  /// Constructor: Use GMRES by default
  TrilinosBelosSolver::TrilinosBelosSolver()
    : Solver_type(GMRES),
      Iterations(0),
      Achieved_residual(std::numeric_limits<double>::infinity()),
      Converged(false)
  {
  }


  /// Destructor
  TrilinosBelosSolver::~TrilinosBelosSolver() {}


  /// Problem based solve: setup linear system for the problem's Newton
  /// solve and return result.
  void TrilinosBelosSolver::solve(Problem* const& problem_pt,
                                  DoubleVector& result)
  {
#ifdef PARANOID
    if (problem_pt == 0)
    {
      throw OomphLibError(
        "TrilinosBelosSolver::solve() requires a non-null Problem pointer.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }
#endif

    // Get Jacobian and residual vector
    const double start_time = TimingHelpers::timer();
    CRDoubleMatrix matrix;
    DoubleVector rhs;
    problem_pt->get_jacobian(rhs, matrix);
    Jacobian_setup_time = TimingHelpers::timer() - start_time;

    /// Build result if required
    if (!result.built())
    {
      result.build(rhs.distribution_pt(), 0.0);
    }

    if (Doc_time)
    {
      oomph_info << "Time to generate Jacobian [sec]    : "
                 << Jacobian_setup_time << std::endl;
    }

    /// Solve the resulting linear algebra problem
    solve(&matrix, rhs, result);
  }


  /// Linear algebra solve
  void TrilinosBelosSolver::solve(DoubleMatrixBase* const& matrix_pt,
                                  const DoubleVector& rhs,
                                  DoubleVector& result)
  {
    // Initialise
    const double start_time = TimingHelpers::timer();
    Iterations = 0;
    Achieved_residual = std::numeric_limits<double>::infinity();
    Converged = false;

#ifdef PARANOID
    if (matrix_pt == 0)
    {
      throw OomphLibError("TrilinosBelosSolver requires a non-null matrix "
                          "pointer.",
                          OOMPH_CURRENT_FUNCTION,
                          OOMPH_EXCEPTION_LOCATION);
    }
#endif


    CRDoubleMatrix* cr_matrix_pt = dynamic_cast<CRDoubleMatrix*>(matrix_pt);
    if (cr_matrix_pt == 0)
    {
      throw OomphLibError("TrilinosBelosSolver only supports CRDoubleMatrix "
                          "input.",
                          OOMPH_CURRENT_FUNCTION,
                          OOMPH_EXCEPTION_LOCATION);
    }


    // Build result vector from rhs, but first check that the latter is
    // legal itself
    if (!result.built())
    {
#ifdef PARANOID
      if (!rhs.built() || rhs.distribution_pt() == nullptr ||
          !rhs.distribution_pt()->built())
      {
        throw OomphLibError("Cannot construct the result vector from an "
                            "invalid RHS distribution.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }
#endif
      result.build(rhs.distribution_pt(), 0.0);
    }


    // hierher possibly paranoidify; recall that this also checks
    // that the distributions are serial; relax when mpi is back in.
    // #ifdef PARANOID
    BelosHelper::check_matrix_and_vectors(cr_matrix_pt, rhs, result);
    // #endif

    // hierher tmp: long term: check that type is in enumeration
    if (Solver_type != GMRES)
    {
      std::ostringstream error_message;
      error_message << "Unsupported TrilinosBelosSolver solver type "
                    << Solver_type << ". Only GMRES is currently supported.";
      throw OomphLibError(
        error_message.str(), OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }


    // hierher tmp: long term: implement preconditioning
    if (Preconditioner_pt == 0 ||
        dynamic_cast<IdentityPreconditioner*>(Preconditioner_pt) == 0)
    {
      throw OomphLibError(
        "TrilinosBelosSolver currently supports only the identity "
        "preconditioner; a non-identity preconditioner was supplied.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }


    // Don't recommend doing this, though technically it should be
    // feasible (if mathematically questionable)
    if (Use_iterative_solver_as_preconditioner)
    {
      throw OomphLibError(
        "TrilinosBelosSolver shouldn't be used as an oomph-lib "
        "preconditioner.\n"
        "May consider it if we have a use case (though it's mathematically "
        "questionable).",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }


    // Convergence history is hidden too deeply in Belos that we can't
    // easily extract that information.
    if (Doc_convergence_history || Output_file_stream.is_open())
    {
      OomphLibWarning(
        "TrilinosBelosSolver does not currently support convergence-history "
        "documentation.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }

    // Are we being silly?
    if (Max_iter == 0 || Max_iter > static_cast<unsigned>(INT_MAX))
    {
      throw OomphLibError(
        "TrilinosBelosSolver requires max_iter() to be in the range "
        "[1, INT_MAX].",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }

    // Are being silly? Part 2
    if (Tolerance < 0.0)
    {
      throw OomphLibError(
        "TrilinosBelosSolver requires a non-negative tolerance().",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }


    // Do the solve (or try to, at least)
    try
    {
      // Time transfer to Tpetra format
      const double tpetra_transfer_start = TimingHelpers::timer();

      // Make sure tpetra is set up (and do so if not)
      TpetraHelper::setup_tpetra();

      // Get communicator
      // hierher careful: this looks intrinsically serial.
      // handle mpi properly, if required using OOMPH_HAS_MPI
      Teuchos::RCP<const Teuchos::Comm<int>> comm =
        Teuchos::rcp(new Teuchos::SerialComm<int>());

      const Tpetra::global_size_t global_size =
        static_cast<Tpetra::global_size_t>(cr_matrix_pt->nrow());

      const Teuchos::RCP<const BelosHelper::BelosMap> map =
        Teuchos::rcp(new BelosHelper::BelosMap(
          global_size,
          static_cast<BelosHelper::BelosGlobalOrdinal>(0),
          comm,
          Tpetra::GloballyDistributed));

      Teuchos::RCP<BelosHelper::TpetraMatrix> tpetra_matrix_pt =
        Teuchos::rcp(new BelosHelper::TpetraMatrix(
          map, static_cast<size_t>(cr_matrix_pt->nnz())));

      // Copy oomph-lib's CR matrix into Tpetra storage
      const unsigned nrow = static_cast<unsigned>(cr_matrix_pt->nrow());
      const int* row_start = cr_matrix_pt->row_start();
      const int* column_index = cr_matrix_pt->column_index();
      const double* values = cr_matrix_pt->value();
      for (unsigned i = 0; i < nrow; ++i)
      {
        const int row_begin = row_start[i];
        const int row_end = row_start[i + 1];
        const int nentry = row_end - row_begin;

        Teuchos::Array<BelosHelper::BelosGlobalOrdinal> columns(nentry);
        Teuchos::Array<BelosHelper::BelosScalar> entries(nentry);
        for (int j = 0; j < nentry; ++j)
        {
#ifdef PARANOID
          if (column_index[row_begin + j] < 0 ||
              static_cast<unsigned long>(column_index[row_begin + j]) >=
                cr_matrix_pt->ncol())
          {
            std::ostringstream error_message;
            error_message << "CRDoubleMatrix contains an out-of-range column "
                          << "index " << column_index[row_begin + j] << ".";
            throw OomphLibError(error_message.str(),
                                OOMPH_CURRENT_FUNCTION,
                                OOMPH_EXCEPTION_LOCATION);
          }
#endif
          columns[j] = static_cast<BelosHelper::BelosGlobalOrdinal>(
            column_index[row_begin + j]);
          entries[j] =
            static_cast<BelosHelper::BelosScalar>(values[row_begin + j]);
        }

        // Insert values
        tpetra_matrix_pt->insertGlobalValues(
          static_cast<BelosHelper::BelosGlobalOrdinal>(i),
          columns(),
          entries());
      }

      // Tpetra sums duplicate inserted entries during fillComplete(). It also
      // sorts unsorted row entries, so the CR matrix need not be pre-sorted.
      tpetra_matrix_pt->fillComplete(map, map);

      // Setup RHS
      Teuchos::RCP<BelosHelper::BelosMultiVector> tpetra_rhs_pt =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      Teuchos::ArrayRCP<BelosHelper::BelosScalar> rhs_values =
        tpetra_rhs_pt->getDataNonConst(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        rhs_values[i] =
          static_cast<BelosHelper::BelosScalar>(rhs.values_pt()[i]);
      }

      // Time transfer to Tpetra format
      const double tpetra_transfer_time =
        TimingHelpers::timer() - tpetra_transfer_start;
      if (Doc_time)
      {
        oomph_info
          << "Time to transfer oomph-lib CRDoubleMatrix to Tpetra [sec]: "
          << tpetra_transfer_time << std::endl;
      }


      // Do solve with max number of iterations. No restart, though the
      // option to do restarts exists within Belos and could be enabled.
      Teuchos::RCP<BelosHelper::BelosMultiVector> tpetra_solution_pt =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      tpetra_solution_pt->putScalar(static_cast<BelosHelper::BelosScalar>(0.0));

      // Setup Belos linear problem:
      Teuchos::RCP<BelosHelper::BelosLinearProblem> problem_pt =
        Teuchos::rcp(new BelosHelper::BelosLinearProblem(
          tpetra_matrix_pt, tpetra_solution_pt, tpetra_rhs_pt));
      if (!problem_pt->setProblem())
      {
        throw OomphLibError(
          "Belos::BelosLinearProblem could not be initialized in "
          "TrilinosBelosSolver.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      // Create parameters for solve
      Teuchos::RCP<Teuchos::ParameterList> parameters_pt =
        Teuchos::parameterList();
      parameters_pt->set("Convergence Tolerance", Tolerance);
      parameters_pt->set("Maximum Iterations", static_cast<int>(Max_iter));
      parameters_pt->set("Num Blocks", static_cast<int>(Max_iter));
      parameters_pt->set("Maximum Restarts", 0);
      parameters_pt->set("Block Size", 1);
      parameters_pt->set("Verbosity", Belos::Errors);

      // Create solver manager and do the solve
      BelosHelper::SolverManager solver(problem_pt, parameters_pt);
      const Belos::ReturnType return_type = solver.solve();
      const int number_of_iterations = solver.getNumIters();
      Iterations = number_of_iterations < 0 ?
                     0 :
                     static_cast<unsigned>(number_of_iterations);


      // Copy solution back into oomph-lib storage
      Teuchos::ArrayRCP<const BelosHelper::BelosScalar> solution_values =
        tpetra_solution_pt->getData(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        result.values_pt()[i] = static_cast<double>(solution_values[i]);
      }

      // Interesting: Belos has loss of accuracy indicator!
      if (solver.isLOADetected())
      {
        OomphLibWarning("Belos GMRES detected a loss of accuracy in "
                        "TrilinosBelosSolver.",
                        OOMPH_CURRENT_FUNCTION,
                        OOMPH_EXCEPTION_LOCATION);
      }

      // Work out the residual
      Teuchos::RCP<BelosHelper::BelosMultiVector> residual_pt =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      tpetra_matrix_pt->apply(*tpetra_solution_pt, *residual_pt);
      residual_pt->update(static_cast<BelosHelper::BelosScalar>(-1.0),
                          *tpetra_rhs_pt,
                          static_cast<BelosHelper::BelosScalar>(1.0));
      Teuchos::Array<double> residual_norm(1);
      Teuchos::Array<double> rhs_norm(1);
      residual_pt->norm2(residual_norm());
      tpetra_rhs_pt->norm2(rhs_norm());
      Achieved_residual =
        rhs_norm[0] == 0.0 ? residual_norm[0] : residual_norm[0] / rhs_norm[0];

      std::string achieved_residual_qualifier = " relative ";
      if (rhs_norm[0] == 0.0)
      {
        achieved_residual_qualifier = " absolute ";
      }

      // Have we converged?
      Converged = (return_type == Belos::Converged);
      if (!Converged && Throw_error_after_max_iter)
      {
        if (Doc_time)
        {
          oomph_info << "Number of iterations to (non-)convergence: "
                     << Iterations << std::endl;
          oomph_info << "Final" << achieved_residual_qualifier
                     << " residual norm       : " << Achieved_residual
                     << std::endl;
        }

        std::ostringstream error_message;
        error_message << "Belos GMRES did not converge within " << Max_iter
                      << " iterations. The explicitly computed"
                      << achieved_residual_qualifier << "residual is "
                      << Achieved_residual << ".";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }
      else
      {
        std::string convergence_qualifier = "";
        if (!Converged) convergence_qualifier = "(non-)";
        if (Doc_time)
        {
          oomph_info << "Number of iterations to " << convergence_qualifier
                     << "convergence: " << Iterations << std::endl;
          oomph_info << "Final" << achieved_residual_qualifier
                     << "residual norm       : " << Achieved_residual
                     << std::endl;
        }
      }
    }
    // Catch any oomph-lib errors
    catch (const OomphLibError&)
    {
      // Record time before bailing
      Solution_time = TimingHelpers::timer() - start_time;
      if (Doc_time)
      {
        oomph_info
          << "Time for complete Trilinos Belos solve (up to throw) [sec]: "
          << Solution_time << std::endl;
      }

      // Preserve the original oomph-lib diagnostic information (re-throw)
      throw;
    }
    // Now if the error wasn't an OomphLibError that the previous catch
    // would have re-thrown, turn the non-OomphLibError exception
    // into an  OomphLibError and throw that
    catch (const std::exception& exception)
    {
      // Record time before bailing
      Solution_time = TimingHelpers::timer() - start_time;
      if (Doc_time)
      {
        oomph_info
          << "Time for complete Trilinos Belos solve (up to throw) [sec]: "
          << Solution_time << std::endl;
      }

      // Translate external-library exceptions into oomph-lib errors.
      std::ostringstream error_message;
      error_message << "TrilinosBelosSolver failed while constructing or "
                    << "solving the Tpetra/Belos problem: " << exception.what();

      throw OomphLibError(
        error_message.str(), OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }

    // End timing
    Solution_time = TimingHelpers::timer() - start_time;
    if (Doc_time)
    {
      oomph_info << "Time for complete Trilinos Belos solve [sec]: "
                 << Solution_time << std::endl;
    }
  }


  // Resolve function (currently deliberately broken. If needed we could
  // (would have to!) retain the Tpetra matrix between solves.
  // Implement if there's a use case.
  void TrilinosBelosSolver::resolve(const DoubleVector&, DoubleVector&)
  {
    throw OomphLibError(
      "TrilinosBelosSolver::resolve() is not supported because this "
      "implementation does not retain a Tpetra matrix between solves.",
      OOMPH_CURRENT_FUNCTION,
      OOMPH_EXCEPTION_LOCATION);
  }


} // namespace oomph
