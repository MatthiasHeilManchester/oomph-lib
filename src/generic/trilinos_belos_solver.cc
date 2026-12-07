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


  /// Helper namespace for Belos and underlying Tpetra objects
  namespace BelosHelper
  {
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


    // hierher put these into a separate namespace/file

    /// Number of trilinos-related objects that share the oomph-lib initialised
    /// Tpetra environment
    unsigned Noomph_tpetra_users = 0;

    /// Was tpetra initialised by oomph-lib?
    bool Tpetra_was_initialised_by_oomph = false;


    /// Shorthand for error
    void throw_solver_error(const std::string& message)
    {
      throw OomphLibError(
        message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }


    /// Check oomph-lib distribution
    void check_serial_distribution(const LinearAlgebraDistribution* dist_pt,
                                   const std::string& object_name)
    {
      // distribution has to have been built
      if (dist_pt == 0 || !dist_pt->built())
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution has not been built.";
        throw_solver_error(error_message.str());
      }

      // Must have a communictor (at least a fake linear one!)
      if (dist_pt->communicator_pt() == 0)
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " has no associated oomph-lib communicator.";
        throw_solver_error(error_message.str());
      }


      // If we don't have mpi we can only have one processor
      // hierher ultimately do this: #ifndef OOMPH_HAS_MPI
      if (dist_pt->communicator_pt()->nproc() != 1)
      {
        // hierher currently can only handle single processor run
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver is serial-only, but the "
                      << object_name << " communicator contains "
                      << dist_pt->communicator_pt()->nproc() << " processes.";
        throw_solver_error(error_message.str());
      }

      /// Serial solve: has to hold all rows, starting from zero.
      if ((dist_pt->first_row() != 0) ||
          (dist_pt->nrow_local() != dist_pt->nrow()))
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution is not a contiguous serial layout.";
        throw_solver_error(error_message.str());
      }

      // hierher ultimately do this: #endif
    }


    /// Check if matrix and vectors are ok for solve
    void check_matrix_and_vectors(const CRDoubleMatrix* matrix_pt,
                                  const DoubleVector& rhs,
                                  const DoubleVector& result)
    {
      // Matrix has to have been built
      if (!matrix_pt->built())
      {
        throw_solver_error("The CRDoubleMatrix passed to "
                           "TrilinosBelosSolver has not been built.");
      }

      // Matrix has to be square
      if (matrix_pt->nrow() != matrix_pt->ncol())
      {
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver requires a square matrix, but "
                      << "the matrix is " << matrix_pt->nrow() << " by "
                      << matrix_pt->ncol() << ".";
        throw_solver_error(error_message.str());
      }

      //// RHS has to have been built
      if (!rhs.built())
      {
        throw_solver_error(
          "The RHS passed to TrilinosBelosSolver has not been built.");
      }


      /// Size of rhs = size of matrix?
      if (matrix_pt->nrow() != rhs.nrow())
      {
        throw_solver_error("The matrix and RHS dimensions do not agree in "
                           "TrilinosBelosSolver.");
      }


      // Check distributions
      check_serial_distribution(matrix_pt->distribution_pt(), "matrix");
      check_serial_distribution(rhs.distribution_pt(), "RHS");

      // Matrix and vectors have to have the same distributions
      if (*matrix_pt->distribution_pt() != *rhs.distribution_pt())
      {
        throw_solver_error("The matrix and RHS distributions must agree in "
                           "TrilinosBelosSolver.");
      }

      // Result vector has to have been built
      if (!result.built())
      {
        throw_solver_error(
          "The result distribution must be built before entering the "
          "TrilinosBelosSolver conversion boundary.");
      }

      // Check the distribution of the result vector
      check_serial_distribution(result.distribution_pt(), "result");

      // Size and distribution of rhs and result have to match
      if (result.nrow() != rhs.nrow() ||
          *result.distribution_pt() != *rhs.distribution_pt())
      {
        throw_solver_error(
          "The result dimensions and distribution must agree with the RHS "
          "in TrilinosBelosSolver.");
      }
    }

  } // namespace BelosHelper


  /// Constructor: Use GMRES by default
  TrilinosBelosSolver::TrilinosBelosSolver()
    : Solver_type(GMRES),
      Iterations(0),
      Achieved_residual(std::numeric_limits<double>::infinity()),
      Converged(false),
      Shares_oomph_tpetra_use(false)
  {
  }


  /// Destructor: unhook yourself from Tpetra instantiation
  TrilinosBelosSolver::~TrilinosBelosSolver()
  {
    // Do we share oomph-lib's Tpetra instantiation?
    if (Shares_oomph_tpetra_use)
    {
      // I'm out of here...
      if (BelosHelper::Noomph_tpetra_users > 0)
      {
        --BelosHelper::Noomph_tpetra_users;
      }

      // If I was the last one out, finalise Tpetra usage
      if (BelosHelper::Noomph_tpetra_users == 0 && Tpetra::isInitialized() &&
          BelosHelper::Tpetra_was_initialised_by_oomph)
      {
        Tpetra::finalize();
        BelosHelper::Tpetra_was_initialised_by_oomph = false;
      }
    }
  }


  /// If Tpetra hasn't been inialised yet, do it here and
  /// make oomph-lib in charge of it.
  // hierher this should really move into a tpetra helper
  // namespace!
  void TrilinosBelosSolver::setup_tpetra()
  {
    // If Tpetra hasn't been initialised yet do it here
    if (!Tpetra::isInitialized())
    {
      Teuchos::RCP<const Teuchos::Comm<int>> serial_comm =
        Teuchos::rcp(new Teuchos::SerialComm<int>());
      int argc = 0;
      char** argv = 0;
      Tpetra::initialize(&argc, &argv, serial_comm);

      // Now we're in charge!
      BelosHelper::Tpetra_was_initialised_by_oomph = true;
    }

    // This solver is participating in Tpetra use: Register it!
    if (BelosHelper::Tpetra_was_initialised_by_oomph &&
        !Shares_oomph_tpetra_use)
    {
      ++BelosHelper::Noomph_tpetra_users;
      Shares_oomph_tpetra_use = true;
    }
  }


  /// Problem based solve: setup linear system for the problem's Newton
  /// solve and return result.
  void TrilinosBelosSolver::solve(Problem* const& problem_pt,
                                  DoubleVector& result)
  {
#ifdef PARANOID
    if (problem_pt == 0)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver::solve() requires a non-null Problem pointer.");
    }
#endif

    // Get Jacobian and residual vector
    const double start_time = TimingHelpers::timer();
    CRDoubleMatrix matrix;
    DoubleVector rhs;
    problem_pt->get_jacobian(rhs, matrix);
    const double problem_jacobian_setup_time =
      TimingHelpers::timer() - start_time;
    Jacobian_setup_time = problem_jacobian_setup_time;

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

    Jacobian_setup_time = problem_jacobian_setup_time;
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
    Jacobian_setup_time = 0.0;

#ifdef PARANOID
    if (matrix_pt == 0)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver requires a non-null matrix pointer.");
    }
#endif


    CRDoubleMatrix* cr_matrix_pt = dynamic_cast<CRDoubleMatrix*>(matrix_pt);
    if (cr_matrix_pt == 0)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver only supports CRDoubleMatrix input.");
    }

    // build result if required
    if (!result.built())
    {
      result.build(rhs.distribution_pt(), 0.0);
    }

#ifdef PARANOID
    BelosHelper::check_matrix_and_vectors(cr_matrix_pt, rhs, result);
#endif

    // hierher tmp: long term: check that type is in enumeration
    if (Solver_type != GMRES)
    {
      std::ostringstream error_message;
      error_message << "Unsupported TrilinosBelosSolver solver type "
                    << Solver_type << ". Only GMRES is currently supported.";
      BelosHelper::throw_solver_error(error_message.str());
    }


    // hierher tmp: long term: implement preconditioning
    if (Preconditioner_pt == 0 ||
        dynamic_cast<IdentityPreconditioner*>(Preconditioner_pt) == 0)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver currently supports only the identity "
        "preconditioner; a non-identity preconditioner was supplied.");
    }


    // hierher why not?
    if (Use_iterative_solver_as_preconditioner)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver cannot be used as an oomph-lib preconditioner.");
    }


    // hierher: why can't this be done? Should only a warning?
    if (Doc_convergence_history)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver does not currently support convergence-history "
        "documentation.");
    }

    // Are we being silly?
    if (Max_iter == 0 || Max_iter > static_cast<unsigned>(INT_MAX))
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver requires max_iter() to be in the range "
        "[1, INT_MAX].");
    }

    // Are being silly? Part 2
    if (Tolerance < 0.0)
    {
      BelosHelper::throw_solver_error(
        "TrilinosBelosSolver requires a non-negative tolerance().");
    }


    // Do the solve (or try to, at least)
    try
    {
      // Make sure tpetra is set up
      setup_tpetra();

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

      Teuchos::RCP<BelosHelper::TpetraMatrix> tpetra_matrix =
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
            BelosHelper::throw_solver_error(error_message.str());
          }
#endif
          columns[j] = static_cast<BelosHelper::BelosGlobalOrdinal>(
            column_index[row_begin + j]);
          entries[j] =
            static_cast<BelosHelper::BelosScalar>(values[row_begin + j]);
        }

        // Insert values
        tpetra_matrix->insertGlobalValues(
          static_cast<BelosHelper::BelosGlobalOrdinal>(i),
          columns(),
          entries());
      }

      // Tpetra sums duplicate inserted entries during fillComplete(). It also
      // sorts unsorted row entries, so the CR matrix need not be pre-sorted.
      tpetra_matrix->fillComplete(map, map); // hierher _pt

      // Setup RHS
      Teuchos::RCP<BelosHelper::BelosMultiVector> tpetra_rhs =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      Teuchos::ArrayRCP<BelosHelper::BelosScalar> rhs_values =
        tpetra_rhs->getDataNonConst(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        rhs_values[i] =
          static_cast<BelosHelper::BelosScalar>(rhs.values_pt()[i]);
      }

      // hierher investigate this; ultimately get rid of references to
      // to Aztec00. I don't think we ever used restarts anyway so I don't
      // particularly care about this functionality for now and the current
      // setup (as described in comment) is fine: no restart.

      // The legacy AztecOO wrapper uses AZ_kspace = Max_iter together with
      // Iterate(Max_iter,...). The closest Belos equivalent is one Krylov
      // window of Max_iter vectors, no restart, and a total iteration cap of
      // Max_iter. Belos counts Maximum Restarts in addition to the initial
      // window, so it is set explicitly to zero.
      Teuchos::RCP<BelosHelper::BelosMultiVector> tpetra_solution =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      tpetra_solution->putScalar(static_cast<BelosHelper::BelosScalar>(0.0));

      // Setup Belos linear problem:
      Teuchos::RCP<BelosHelper::BelosLinearProblem> problem =
        Teuchos::rcp(new BelosHelper::BelosLinearProblem(
          tpetra_matrix, tpetra_solution, tpetra_rhs));
      if (!problem->setProblem())
      {
        BelosHelper::throw_solver_error(
          "Belos::BelosLinearProblem could not be initialized in "
          "TrilinosBelosSolver.");
      }

      // Create parameters for solve
      Teuchos::RCP<Teuchos::ParameterList> parameters =
        Teuchos::parameterList();
      parameters->set("Convergence Tolerance", Tolerance);
      parameters->set("Maximum Iterations", static_cast<int>(Max_iter));
      parameters->set("Num Blocks", static_cast<int>(Max_iter));
      parameters->set("Maximum Restarts", 0);
      parameters->set("Block Size", 1);
      parameters->set("Verbosity", Belos::Errors);

      // Create solver manager and do the solve!
      BelosHelper::SolverManager solver(problem, parameters);
      const Belos::ReturnType return_type = solver.solve();
      const int number_of_iterations = solver.getNumIters();
      Iterations = number_of_iterations < 0 ?
                     0 :
                     static_cast<unsigned>(number_of_iterations);

      // Interesting: Loss of accuracy indicator! hierher this should probably
      // be a warning rather than a throw
      if (solver.isLOADetected())
      {
        BelosHelper::throw_solver_error(
          "Belos GMRES detected a loss of accuracy in "
          "TrilinosBelosSolver.");
      }


      // Copy solution back into oomph-lib storage
      Teuchos::ArrayRCP<const BelosHelper::BelosScalar> solution_values =
        tpetra_solution->getData(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        result.values_pt()[i] = static_cast<double>(solution_values[i]);
      }

      // Work out the residual (hierher: paranoia only? If so, hide the
      // Achieved_residual too)
      Teuchos::RCP<BelosHelper::BelosMultiVector> residual =
        Teuchos::rcp(new BelosHelper::BelosMultiVector(map, 1));
      tpetra_matrix->apply(*tpetra_solution, *residual);
      residual->update(static_cast<BelosHelper::BelosScalar>(-1.0),
                       *tpetra_rhs,
                       static_cast<BelosHelper::BelosScalar>(1.0));
      Teuchos::Array<double> residual_norm(1);
      Teuchos::Array<double> rhs_norm(1);
      residual->norm2(residual_norm());
      tpetra_rhs->norm2(rhs_norm());
      Achieved_residual =
        rhs_norm[0] == 0.0 ? residual_norm[0] : residual_norm[0] / rhs_norm[0];

      // Have we convered?
      // hierher who sets Throw_error_after_max_iter ?
      Converged = (return_type == Belos::Converged);
      if (!Converged && Throw_error_after_max_iter)
      {
        Solution_time = TimingHelpers::timer() - start_time;
        if (Doc_time)
        {
          oomph_info << "Number of iterations to (non-)convergence: "
                     << Iterations << std::endl;
          oomph_info << "Final relative residual norm       : "
                     << Achieved_residual << std::endl;
          oomph_info << "Time for complete Trilinos Belos solve [sec]: "
                     << Solution_time << std::endl;
        }

        std::ostringstream error_message;
        error_message << "Belos GMRES did not converge within " << Max_iter
                      << " iterations. The explicitly computed "
                      << "relative residual is " << Achieved_residual << ".";
        BelosHelper::throw_solver_error(error_message.str());
      }

      if (Doc_time)
      {
        oomph_info << "Number of iterations to convergence: " << Iterations
                   << std::endl;
        oomph_info << "Final relative residual norm       : "
                   << Achieved_residual << std::endl;
      }
    }
    // Catch any oomph-lib errors (and re-throw? hiehrer don't understand)
    catch (const OomphLibError&)
    {
      throw;
    }
    // Catch other errors and issue explicit error message
    catch (const std::exception& exception)
    {
      std::ostringstream error_message;
      error_message << "TrilinosBelosSolver failed while constructing or "
                    << "solving the Tpetra/Belos problem: " << exception.what();
      BelosHelper::throw_solver_error(error_message.str());
    }

    // End timing
    Solution_time = TimingHelpers::timer() - start_time;
    if (Doc_time)
    {
      oomph_info << "Time for complete Trilinos Belos solve [sec]: "
                 << Solution_time << std::endl;
    }
  }


  // Resolve function (currently deliberately broken;  not sure what
  // we'd want to restart from. hierher did the old version have this option?)
  void TrilinosBelosSolver::resolve(const DoubleVector&, DoubleVector&)
  {
    BelosHelper::throw_solver_error(
      "TrilinosBelosSolver::resolve() is not supported because this "
      "implementation does not retain a Tpetra matrix between solves.");
  }

} // namespace oomph
