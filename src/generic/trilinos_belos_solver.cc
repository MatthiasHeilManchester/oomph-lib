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

#ifdef OOMPH_HAS_MPI
#include "mpi.h"
#endif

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
#include "trilinos_tpetra_helper.h"

namespace oomph
{


  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////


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


    /// Check a local validation result on all MPI processes before any
    /// subsequent collective operation is entered.
    void check_collective_validation(const bool& local_validation_failed,
                                     const std::string& local_error,
                                     const OomphCommunicator* communicator_pt)
    {
      // Translate into ints for mpi
      int local_failure = 0;
      if (local_validation_failed)
      {
        local_failure = 1;
      }
      int any_failure = local_failure;

#ifdef OOMPH_HAS_MPI
      // Collate information from other processors
      if (!communicator_pt->serial_communicator())
      {
        MPI_Allreduce(&local_failure,
                      &any_failure,
                      1,
                      MPI_INT,
                      MPI_MAX,
                      communicator_pt->mpi_comm());
      }
#endif

      // Shout
      if (any_failure != 0)
      {
        error = "Another MPI process rejected the TrilinosBelosSolver "
                "inputs.";
      }
      throw OomphLibError(
        error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }
  }


  /// Check that an unsigned oomph-lib index can be represented by a Tpetra
  /// ordinal.
  template<class Ordinal>
  bool fits_tpetra_ordinal(const unsigned long long& value)
  {
    return value <=
           static_cast<unsigned long long>(std::numeric_limits<Ordinal>::max());
  }


  /// Check if matrix and vectors are ok for solve
  void check_matrix_and_vectors(const CRDoubleMatrix* matrix_pt,
                                const DoubleVector& rhs,
                                const DoubleVector& result)
  {
    // Get distribution from the matrix
    const LinearAlgebraDistribution* matrix_dist_pt =
      matrix_pt->distribution_pt();

    // Get communicator
    const OomphCommunicator* communicator_pt = 0;
    if (matrix_dist_pt != 0)
    {
      communicator_pt = matrix_dist_pt->communicator_pt();
    }

    // The matrix distribution is needed to communicate validation results.
    if (communicator_pt == 0)
    {
      throw OomphLibError(
        "The CRDoubleMatrix passed to TrilinosBelosSolver has no "
        "associated communicator.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }


    // Lambda function to append error messages
    bool local_validation_failed = false;
    std::string validation_error;
    const auto append_error = [&validation_error](const std::string& error)
    {
      if (validation_error.empty())
      {
        validation_error = error;
      }
      else
      {
        validation_error += "\n";
        validation_error += error;
      }
    };

    // Tests:
    //-------

    // Matrix has to have been built
    if (!matrix_pt->built())
    {
      local_validation_failed = true;
      append_error("The CRDoubleMatrix passed to TrilinosBelosSolver has "
                   "not been built.");
    }

    // Matrix has to be square.
    if (matrix_pt->nrow() != matrix_pt->ncol())
    {
      local_validation_failed = true;
      std::ostringstream error_message;
      error_message << "TrilinosBelosSolver requires a square matrix, but "
                    << "the matrix is " << matrix_pt->nrow() << " by "
                    << matrix_pt->ncol() << ".";
      append_error(error_message.str());
    }


    // Get distributions of rhs and result vectors
    const LinearAlgebraDistribution* rhs_dist_pt = rhs.distribution_pt();
    const LinearAlgebraDistribution* result_dist_pt = result.distribution_pt();

    // RHS has to have been built.
    if (!rhs.built())
    {
      local_validation_failed = true;
      append_error("The RHS passed to TrilinosBelosSolver has not been "
                   "built.");
    }

    // Size of rhs = size of matrix?
    if (matrix_pt->nrow() != rhs.nrow())
    {
      local_validation_failed = true;
      append_error("The matrix and RHS dimensions do not agree in "
                   "TrilinosBelosSolver.");
    }

    // Check distributions and communicators:

    // Matrix:
    if (matrix_dist_pt == 0 || !matrix_dist_pt->built())
    {
      local_validation_failed = true;
      append_error("The matrix distribution has not been built.");
    }
    else if (matrix_dist_pt->nrow() == 0)
    {
      local_validation_failed = true;
      append_error("The matrix distribution contains no global rows.");
    }

    // RHS:
    if (rhs_dist_pt == 0 || !rhs_dist_pt->built())
    {
      local_validation_failed = true;
      append_error("The RHS distribution has not been built.");
    }
    else if (rhs_dist_pt->communicator_pt() == 0)
    {
      local_validation_failed = true;
      append_error("The RHS has no associated communicator.");
    }
    else if (matrix_dist_pt != 0 && matrix_dist_pt->communicator_pt() != 0 &&
             *matrix_dist_pt->communicator_pt() !=
               *rhs_dist_pt->communicator_pt())
    {
      local_validation_failed = true;
      append_error("The matrix and RHS communicators must agree in "
                   "TrilinosBelosSolver.");
    }

    // Result:
    //
    // An unbuilt result is valid at this point. It is an output object and
    // will be constructed from the already validated RHS distribution below.
    // Any result that has already been built must, however, have a valid
    // distribution and must agree with the matrix and RHS distributions.
    if (result.built())
    {
      if (result_dist_pt == 0 || !result_dist_pt->built())
      {
        local_validation_failed = true;
        append_error("The result distribution has not been built.");
      }
      else if (result_dist_pt->communicator_pt() == 0)
      {
        local_validation_failed = true;
        append_error("The result has no associated communicator.");
      }
      else if (matrix_dist_pt != 0 && matrix_dist_pt->communicator_pt() != 0 &&
               *matrix_dist_pt->communicator_pt() !=
                 *result_dist_pt->communicator_pt())
      {
        local_validation_failed = true;
        append_error("The matrix and result communicators must agree in "
                     "TrilinosBelosSolver.");
      }
    }


    // Matrix and vectors have to have the same distributions:

    // Matrix & rhs:
    if (matrix_dist_pt != 0 && rhs_dist_pt != 0 && matrix_dist_pt->built() &&
        rhs_dist_pt->built() && *matrix_dist_pt != *rhs_dist_pt)
    {
      local_validation_failed = true;
      append_error("The matrix and RHS distributions must agree in "
                   "TrilinosBelosSolver.");
    }

    // rhs & result:
    if (result.built() && rhs_dist_pt != 0 && result_dist_pt != 0 &&
        rhs_dist_pt->built() && result_dist_pt->built() &&
        *result_dist_pt != *rhs_dist_pt)
    {
      local_validation_failed = true;
      append_error("The result dimensions and distribution must agree with "
                   "the RHS in TrilinosBelosSolver.");
    }

    // Number of rows
    if (result.built() &&
        (result.nrow() != rhs.nrow() ||
         (result_dist_pt != 0 && rhs_dist_pt != 0 && result_dist_pt->built() &&
          rhs_dist_pt->built() &&
          result_dist_pt->nrow_local() != rhs_dist_pt->nrow_local())))
    {
      local_validation_failed = true;
      append_error("The result dimensions and local distribution must "
                   "agree with the RHS in TrilinosBelosSolver.");
    }


    // Validate local CSR structure and matrix columns before Tpetra
    // collectives are entered.
    if (matrix_pt->built() && matrix_dist_pt != 0 && matrix_dist_pt->built())
    {
      const unsigned nrow_local = matrix_dist_pt->nrow_local();
      const unsigned ncol = matrix_pt->ncol();
      const unsigned nnz = matrix_pt->nnz();
      const int* row_start = matrix_pt->row_start();
      const int* column_index = matrix_pt->column_index();
      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        const int row_begin = row_start[local_row];
        const int row_end = row_start[local_row + 1];
        if (row_begin < 0 || row_end < row_begin ||
            static_cast<unsigned long long>(row_end) >
              static_cast<unsigned long long>(nnz))
        {
          error = "Another MPI process rejected the TrilinosBelosSolver "
                  "inputs.";
        }
        throw OomphLibError(
          error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }
    }


    /// Check that an unsigned oomph-lib index can be represented by a Tpetra
    /// ordinal.
    template<class Ordinal>
    bool fits_tpetra_ordinal(const unsigned long long& value)
    {
      return value <= static_cast<unsigned long long>(
                        std::numeric_limits<Ordinal>::max());
    }


    /// Check if matrix and vectors are ok for solve
    void check_matrix_and_vectors(const CRDoubleMatrix* matrix_pt,
                                  const DoubleVector& rhs,
                                  const DoubleVector& result)
    {
      // Get distribution from the matrix
      const LinearAlgebraDistribution* matrix_dist_pt =
        matrix_pt->distribution_pt();

      // Get communicator
      const OomphCommunicator* communicator_pt = 0;
      if (matrix_dist_pt != 0)
      {
        communicator_pt = matrix_dist_pt->communicator_pt();
      }

      // The matrix distribution is needed to communicate validation results.
      if (communicator_pt == 0)
      {
        throw OomphLibError(
          "The CRDoubleMatrix passed to TrilinosBelosSolver has no "
          "associated communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }


      // Lambda function to append error messages
      bool local_validation_failed = false;
      std::string validation_error;
      const auto append_error = [&validation_error](const std::string& error)
      {
        if (validation_error.empty())
        {
          validation_error = error;
        }
        else
        {
          validation_error += "\n";
          validation_error += error;
        }
      };

      // Tests:
      //-------

      // Matrix has to have been built
      if (!matrix_pt->built())
      {
        local_validation_failed = true;
        append_error("The CRDoubleMatrix passed to TrilinosBelosSolver has "
                     "not been built.");
      }

      // Matrix has to be square.
      if (matrix_pt->nrow() != matrix_pt->ncol())
      {
        local_validation_failed = true;
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver requires a square matrix, but "
                      << "the matrix is " << matrix_pt->nrow() << " by "
                      << matrix_pt->ncol() << ".";
        append_error(error_message.str());
      }


      // Get distributions of rhs and result vectors
      const LinearAlgebraDistribution* rhs_dist_pt = rhs.distribution_pt();
      const LinearAlgebraDistribution* result_dist_pt =
        result.distribution_pt();

      // RHS has to have been built.
      if (!rhs.built())
      {
        local_validation_failed = true;
        append_error("The RHS passed to TrilinosBelosSolver has not been "
                     "built.");
      }

      // Size of rhs = size of matrix?
      if (matrix_pt->nrow() != rhs.nrow())
      {
        local_validation_failed = true;
        append_error("The matrix and RHS dimensions do not agree in "
                     "TrilinosBelosSolver.");
      }

      // Check distributions and communicators:

      // Matrix:
      if (matrix_dist_pt == 0 || !matrix_dist_pt->built())
      {
        local_validation_failed = true;
        append_error("The matrix distribution has not been built.");
      }
      else if (matrix_dist_pt->nrow() == 0)
      {
        local_validation_failed = true;
        append_error("The matrix distribution contains no global rows.");
      }

      // RHS:
      if (rhs_dist_pt == 0 || !rhs_dist_pt->built())
      {
        local_validation_failed = true;
        append_error("The RHS distribution has not been built.");
      }
      else if (rhs_dist_pt->communicator_pt() == 0)
      {
        local_validation_failed = true;
        append_error("The RHS has no associated communicator.");
      }
      else if (matrix_dist_pt != 0 && matrix_dist_pt->communicator_pt() != 0 &&
               *matrix_dist_pt->communicator_pt() !=
                 *rhs_dist_pt->communicator_pt())
      {
        local_validation_failed = true;
        append_error("The matrix and RHS communicators must agree in "
                     "TrilinosBelosSolver.");
      }

      // Result:
      if (!result.built())
      {
        local_validation_failed = true;
        append_error("The result vector has not been built.");
      }
      else if (result_dist_pt == 0 || !result_dist_pt->built())
      {
        local_validation_failed = true;
        append_error("The result distribution has not been built.");
      }
      else if (result_dist_pt->communicator_pt() == 0)
      {
        local_validation_failed = true;
        append_error("The result has no associated communicator.");
      }
      else if (matrix_dist_pt != 0 && matrix_dist_pt->communicator_pt() != 0 &&
               *matrix_dist_pt->communicator_pt() !=
                 *result_dist_pt->communicator_pt())
      {
        local_validation_failed = true;
        append_error("The matrix and result communicators must agree in "
                     "TrilinosBelosSolver.");
      }


      // Matrix and vectors have to have the same distributions:

      // Matrix & rhs:
      if (matrix_dist_pt != 0 && rhs_dist_pt != 0 && matrix_dist_pt->built() &&
          rhs_dist_pt->built() && *matrix_dist_pt != *rhs_dist_pt)
      {
        local_validation_failed = true;
        append_error("The matrix and RHS distributions must agree in "
                     "TrilinosBelosSolver.");
      }

      // rhs & result:
      if (rhs_dist_pt != 0 && result_dist_pt != 0 && rhs_dist_pt->built() &&
          result_dist_pt->built() && *result_dist_pt != *rhs_dist_pt)
      {
        local_validation_failed = true;
        append_error("The result dimensions and distribution must agree with "
                     "the RHS in TrilinosBelosSolver.");
      }

      // Number of rows
      if (result.nrow() != rhs.nrow() ||
          (result_dist_pt != 0 && rhs_dist_pt != 0 && result_dist_pt->built() &&
           rhs_dist_pt->built() &&
           result_dist_pt->nrow_local() != rhs_dist_pt->nrow_local()))
      {
        local_validation_failed = true;
        append_error("The result dimensions and local distribution must "
                     "agree with the RHS in TrilinosBelosSolver.");
      }


      // Validate local CSR structure and matrix columns before Tpetra
      // collectives are entered.
      if (matrix_pt->built() && matrix_dist_pt != 0 && matrix_dist_pt->built())
      {
        const unsigned nrow_local = matrix_dist_pt->nrow_local();
        const unsigned ncol = matrix_pt->ncol();
        const unsigned nnz = matrix_pt->nnz();
        const int* row_start = matrix_pt->row_start();
        const int* column_index = matrix_pt->column_index();
        for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
        {
          const int row_begin = row_start[local_row];
          const int row_end = row_start[local_row + 1];
          if (row_begin < 0 || row_end < row_begin ||
              static_cast<unsigned long long>(row_end) >
                static_cast<unsigned long long>(nnz))
          {
            local_validation_failed = true;
            append_error("CRDoubleMatrix contains an invalid local CSR "
                         "row-pointer range.");
            break;
          }

          for (int entry = row_begin; entry < row_end; ++entry)
          {
            const int column = column_index[entry];
            if (column < 0 || static_cast<unsigned long long>(column) >=
                                static_cast<unsigned long long>(ncol))
            {
              local_validation_failed = true;
              std::ostringstream error_message;
              error_message
                << "CRDoubleMatrix contains an out-of-range column index "
                << column << ".";
              append_error(error_message.str());
              break;
            }
          }
        }

        // Check for overflow problems in representation of potentially large
        // numbers
        if (row_start[nrow_local] < 0 ||
            static_cast<unsigned long long>(row_start[nrow_local]) !=
              static_cast<unsigned long long>(nnz))
        {
          local_validation_failed = true;
          append_error("CRDoubleMatrix has an invalid final local CSR "
                       "row-pointer value.");
        }

        if (!fits_tpetra_ordinal<BelosLocalOrdinal>(
              static_cast<unsigned long long>(nrow_local)))
        {
          local_validation_failed = true;
          append_error("The local row count cannot be represented by "
                       "Tpetra's local ordinal type.");
        }

        if (!fits_tpetra_ordinal<BelosGlobalOrdinal>(
              static_cast<unsigned long long>(matrix_pt->nrow())))
        {
          local_validation_failed = true;
          append_error("The global row count cannot be represented by "
                       "Tpetra's global ordinal type.");
        }
      }


      // Check that the local CSR row pointer starts at zero and that there
      // are no overflow problems in the representation of potentially large
      // numbers.
      if (row_start[0] != 0)
      {
        local_validation_failed = true;
        append_error("CRDoubleMatrix has an invalid first local CSR "
                     "row-pointer value.");
      }

      if (row_start[nrow_local] < 0 ||
          static_cast<unsigned long long>(row_start[nrow_local]) !=
            static_cast<unsigned long long>(nnz))
      {
        local_validation_failed = true;
        append_error("The local vector length cannot be represented by "
                     "Tpetra's local ordinal type.");
      }

      // Consolidate test results between all processors
      check_collective_validation(
        local_validation_failed, validation_error, communicator_pt);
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


    // We need a CRDoubleMatrix
    CRDoubleMatrix* cr_matrix_pt = dynamic_cast<CRDoubleMatrix*>(matrix_pt);
    const LinearAlgebraDistribution* rhs_dist_pt = rhs.distribution_pt();
    const OomphCommunicator* matrix_type_validation_communicator_pt = 0;
    if (rhs_dist_pt != 0)
    {
      matrix_type_validation_communicator_pt = rhs_dist_pt->communicator_pt();
    }

    bool matrix_type_validation_failed = false;
    std::string matrix_type_validation_error;
    if (cr_matrix_pt == 0)
    {
      matrix_type_validation_failed = true;
      matrix_type_validation_error =
        "TrilinosBelosSolver only supports CRDoubleMatrix input.";
    }

    // If the RHS already supplies a communicator, make matrix-type failures
    // collective before any process can proceed towards Tpetra. This covers
    // the usual case in which one process is passed an incompatible matrix
    // object while the other processes are passed CRDoubleMatrix objects.
    // If no communicator is available, a collective check is impossible and
    // the local error is reported directly.
    if (matrix_type_validation_communicator_pt != 0)
    {
      BelosHelper::check_collective_validation(
        matrix_type_validation_failed,
        matrix_type_validation_error,
        matrix_type_validation_communicator_pt);
    }
    else if (matrix_type_validation_failed)
    {
      throw OomphLibError(matrix_type_validation_error,
                          OOMPH_CURRENT_FUNCTION,
                          OOMPH_EXCEPTION_LOCATION);
    }


    // Check all matrix, RHS and any already-built result distributions before
    // constructing an initially unbuilt result. In particular, an invalid RHS
    // distribution must be rejected collectively before one process attempts
    // to allocate the result while another process enters a later collective.
    BelosHelper::check_matrix_and_vectors(cr_matrix_pt, rhs, result);

    // hierher tmp: long term: check that type is in enumeration
    bool solver_configuration_failed = false;
    std::string solver_configuration_error;
    if (Solver_type != GMRES)
    {
      std::ostringstream error_message;
      error_message << "Unsupported TrilinosBelosSolver solver type "
                    << Solver_type << ". Only GMRES is currently supported.";
      solver_configuration_failed = true;
      solver_configuration_error = error_message.str();
    }


    // hierher tmp: long term: implement preconditioning
    if (Preconditioner_pt == 0 ||
        dynamic_cast<IdentityPreconditioner*>(Preconditioner_pt) == 0)
    {
      solver_configuration_failed = true;
      solver_configuration_error =
        "TrilinosBelosSolver currently supports only the identity "
        "preconditioner; a non-identity preconditioner was supplied.";
    }


    // Don't recommend doing this, though technically it should be
    // feasible (if mathematically questionable)
    if (Use_iterative_solver_as_preconditioner)
    {
      solver_configuration_failed = true;
      solver_configuration_error =
        "TrilinosBelosSolver shouldn't be used as an oomph-lib "
        "preconditioner.\n"
        "May consider it if we have a use case (though it's mathematically "
        "questionable).";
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
      solver_configuration_failed = true;
      solver_configuration_error =
        "TrilinosBelosSolver requires max_iter() to be in the range "
        "[1, INT_MAX].";
    }

    // Are being silly? Part 2
    if (Tolerance < 0.0)
    {
      solver_configuration_failed = true;
      solver_configuration_error =
        "TrilinosBelosSolver requires a non-negative tolerance().";
    }

    // Solver configuration errors must also be reported collectively. A
    // process with an invalid solver setting must not throw locally while
    // other processes proceed into Tpetra and Belos collectives.
    BelosHelper::check_collective_validation(
      solver_configuration_failed,
      solver_configuration_error,
      cr_matrix_pt->distribution_pt()->communicator_pt());

    // Build result vector from the already validated RHS distribution.
    if (!result.built())
    {
      result.build(rhs.distribution_pt(), 0.0);
    }


    // Do the solve (or try to, at least)
    try
    {
      // Time transfer to Tpetra format
      const double tpetra_transfer_start = TimingHelpers::timer();

      // Setup Tpetra (will not do anything if it's already been initialised
      // elsewhere)
      TpetraHelper::setup_tpetra(
        cr_matrix_pt->distribution_pt()->communicator_pt());

      // Create a map representation for trilinos
      const Teuchos::RCP<const BelosHelper::BelosMap> map =
        TpetraHelper::create_map(cr_matrix_pt->distribution_pt());

      // Copy oomph-lib's CR matrix into Tpetra storage. Tpetra's
      // per-row-allocation constructor takes one size_t bound for every local
      // row.
      const unsigned nrow_local = cr_matrix_pt->distribution_pt()->nrow_local();
      const unsigned first_row = cr_matrix_pt->distribution_pt()->first_row();
      const int* row_start = cr_matrix_pt->row_start();
      const int* column_index = cr_matrix_pt->column_index();
      const double* values = cr_matrix_pt->value();
      Teuchos::Array<size_t> entries_per_row(nrow_local);
      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        entries_per_row[local_row] =
          static_cast<size_t>(row_start[local_row + 1] - row_start[local_row]);
      }

      // Supply the exact local row counts; an empty ArrayView correctly
      // represents a rank that owns no rows.
      Teuchos::RCP<BelosHelper::TpetraMatrix> tpetra_matrix_pt =
        Teuchos::rcp(new BelosHelper::TpetraMatrix(map, entries_per_row()));

      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        const int row_begin = row_start[local_row];
        const int row_end = row_start[local_row + 1];
        const int nentry = row_end - row_begin;

        Teuchos::Array<BelosHelper::BelosGlobalOrdinal> columns(nentry);
        Teuchos::Array<BelosHelper::BelosScalar> entries(nentry);
        for (int j = 0; j < nentry; ++j)
        {
          columns[j] = static_cast<BelosHelper::BelosGlobalOrdinal>(
            column_index[row_begin + j]);
          entries[j] =
            static_cast<BelosHelper::BelosScalar>(values[row_begin + j]);
        }

        // Insert values
        tpetra_matrix_pt->insertGlobalValues(
          static_cast<BelosHelper::BelosGlobalOrdinal>(first_row + local_row),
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
      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        rhs_values[local_row] =
          static_cast<BelosHelper::BelosScalar>(rhs.values_pt()[local_row]);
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


      // We need a CRDoubleMatrix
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


      // hierher possibly paranoidify
      // #ifdef PARANOID
      BelosHelper::check_matrix_and_vectors(cr_matrix_pt, rhs, result);
      // #endif

      // hierher tmp: long term: check that type is in enumeration
      if (Solver_type != GMRES)
      {
        std::ostringstream error_message;
        error_message << "Unsupported TrilinosBelosSolver solver type "
                      << Solver_type << ". Only GMRES is currently supported.";
        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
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

        // Setup Tpetra (will not do anything if it's already been initialised
        // elsewhere)
        TpetraHelper::setup_tpetra(
          cr_matrix_pt->distribution_pt()->communicator_pt());

        // Create a map representation for trilinos
        const Teuchos::RCP<const BelosHelper::BelosMap> map =
          TpetraHelper::create_map(cr_matrix_pt->distribution_pt());

        // Create Tpetra matrix
        Teuchos::RCP<BelosHelper::TpetraMatrix> tpetra_matrix_pt =
          Teuchos::rcp(new BelosHelper::TpetraMatrix(
            map, static_cast<size_t>(cr_matrix_pt->nnz())));

        // Copy oomph-lib's CR matrix into Tpetra storage
        const unsigned nrow_local =
          cr_matrix_pt->distribution_pt()->nrow_local();
        const unsigned first_row = cr_matrix_pt->distribution_pt()->first_row();
        const int* row_start = cr_matrix_pt->row_start();
        const int* column_index = cr_matrix_pt->column_index();
        const double* values = cr_matrix_pt->value();
        for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
        {
          const int row_begin = row_start[local_row];
          const int row_end = row_start[local_row + 1];
          const int nentry = row_end - row_begin;

          Teuchos::Array<BelosHelper::BelosGlobalOrdinal> columns(nentry);
          Teuchos::Array<BelosHelper::BelosScalar> entries(nentry);
          for (int j = 0; j < nentry; ++j)
          {
            columns[j] = static_cast<BelosHelper::BelosGlobalOrdinal>(
              column_index[row_begin + j]);
            entries[j] =
              static_cast<BelosHelper::BelosScalar>(values[row_begin + j]);
          }

          // Insert values
          tpetra_matrix_pt->insertGlobalValues(
            static_cast<BelosHelper::BelosGlobalOrdinal>(first_row + local_row),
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
        for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
        {
          rhs_values[local_row] =
            static_cast<BelosHelper::BelosScalar>(rhs.values_pt()[local_row]);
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
        tpetra_solution_pt->putScalar(
          static_cast<BelosHelper::BelosScalar>(0.0));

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
        if (number_of_iterations < 0)
        {
          Iterations = 0;
        }
        else
        {
          Iterations = static_cast<unsigned>(number_of_iterations);
        }


        // Copy solution back into oomph-lib storage
        Teuchos::ArrayRCP<const BelosHelper::BelosScalar> solution_values =
          tpetra_solution_pt->getData(0);
        for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
        {
          result.values_pt()[local_row] =
            static_cast<double>(solution_values[local_row]);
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

        // Note: arguably we shouldn't do a solve if the rhs is zero
        // but copilot quite rightly pointed out that if we bail out early
        // we should also assign meaningful values to the solver stats.
        // By entering the solver (which will return very quickly anyway)
        // we don't have to think this through, so let's just run with this
        // for now.
        if (rhs_norm[0] == 0.0)
        {
          Achieved_residual = residual_norm[0];
        }
        else
        {
          Achieved_residual = residual_norm[0] / rhs_norm[0];
        }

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
                      << "solving the Tpetra/Belos problem: "
                      << exception.what();

        throw OomphLibError(error_message.str(),
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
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
