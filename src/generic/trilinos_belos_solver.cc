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
  namespace
  {
    using Scalar = Tpetra::Details::DefaultTypes::scalar_type;
    using LocalOrdinal = Tpetra::Details::DefaultTypes::local_ordinal_type;
    using GlobalOrdinal = Tpetra::Details::DefaultTypes::global_ordinal_type;
    using Node = Tpetra::Details::DefaultTypes::node_type;
    using Map = Tpetra::Map<LocalOrdinal, GlobalOrdinal, Node>;
    using MultiVector =
      Tpetra::MultiVector<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
    using Operator = Tpetra::Operator<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
    using TpetraMatrix =
      Tpetra::CrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
    using LinearProblem = Belos::LinearProblem<Scalar, MultiVector, Operator>;
    using SolverManager =
      Belos::PseudoBlockGmresSolMgr<Scalar, MultiVector, Operator>;

    unsigned Tpetra_runtime_users = 0;
    bool Tpetra_runtime_owned_by_oomph = false;

    void throw_solver_error(const std::string& message)
    {
      throw OomphLibError(
        message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }

    void check_serial_distribution(const LinearAlgebraDistribution* dist_pt,
                                   const std::string& object_name)
    {
#ifdef PARANOID
      if (dist_pt == 0 || !dist_pt->built())
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution has not been built.";
        throw_solver_error(error_message.str());
      }

      if (dist_pt->communicator_pt() == 0)
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " has no associated oomph-lib communicator.";
        throw_solver_error(error_message.str());
      }

      if (dist_pt->communicator_pt()->nproc() != 1)
      {
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver is serial-only, but the "
                      << object_name << " communicator contains "
                      << dist_pt->communicator_pt()->nproc() << " processes.";
        throw_solver_error(error_message.str());
      }

      if (dist_pt->first_row() != 0 ||
          dist_pt->nrow_local() != dist_pt->nrow())
      {
        std::ostringstream error_message;
        error_message << "The " << object_name
                      << " distribution is not a contiguous serial layout.";
        throw_solver_error(error_message.str());
      }
#else
      (void)dist_pt;
      (void)object_name;
#endif
    }

    void check_matrix_and_vectors(const CRDoubleMatrix* matrix_pt,
                                  const DoubleVector& rhs,
                                  const DoubleVector& result)
    {
#ifdef PARANOID
      if (!matrix_pt->built())
      {
        throw_solver_error("The CRDoubleMatrix passed to "
                           "TrilinosBelosSolver has not been built.");
      }

      if (matrix_pt->nrow() != matrix_pt->ncol())
      {
        std::ostringstream error_message;
        error_message << "TrilinosBelosSolver requires a square matrix, but "
                      << "the matrix is " << matrix_pt->nrow() << " by "
                      << matrix_pt->ncol() << ".";
        throw_solver_error(error_message.str());
      }

      if (!rhs.built())
      {
        throw_solver_error(
          "The RHS passed to TrilinosBelosSolver has not been built.");
      }

      if (matrix_pt->nrow() != rhs.nrow())
      {
        throw_solver_error(
          "The matrix and RHS dimensions do not agree in "
          "TrilinosBelosSolver.");
      }

      check_serial_distribution(matrix_pt->distribution_pt(), "matrix");
      check_serial_distribution(rhs.distribution_pt(), "RHS");

      if (*matrix_pt->distribution_pt() != *rhs.distribution_pt())
      {
        throw_solver_error(
          "The matrix and RHS distributions must agree in "
          "TrilinosBelosSolver.");
      }

      if (!result.built())
      {
        throw_solver_error(
          "The result distribution must be built before entering the "
          "TrilinosBelosSolver conversion boundary.");
      }

      check_serial_distribution(result.distribution_pt(), "result");

      if (result.nrow() != rhs.nrow() ||
          *result.distribution_pt() != *rhs.distribution_pt())
      {
        throw_solver_error(
          "The result dimensions and distribution must agree with the RHS "
          "in TrilinosBelosSolver.");
      }
#else
      (void)matrix_pt;
      (void)rhs;
      (void)result;
#endif
    }
  } // namespace

  TrilinosBelosSolver::TrilinosBelosSolver()
    : Solver_type(GMRES),
      Iterations(0),
      Achieved_residual(std::numeric_limits<double>::infinity()),
      Converged(false),
      Owns_tpetra_runtime(false)
  {
  }

  TrilinosBelosSolver::~TrilinosBelosSolver()
  {
    if (Owns_tpetra_runtime)
    {
      if (Tpetra_runtime_users > 0)
      {
        --Tpetra_runtime_users;
      }

      if (Tpetra_runtime_users == 0 && Tpetra::isInitialized() &&
          Tpetra_runtime_owned_by_oomph)
      {
        Tpetra::finalize();
        Tpetra_runtime_owned_by_oomph = false;
      }
    }
  }

  void TrilinosBelosSolver::ensure_tpetra_initialized()
  {
    if (!Tpetra::isInitialized())
    {
      Teuchos::RCP<const Teuchos::Comm<int>> serial_comm =
        Teuchos::rcp(new Teuchos::SerialComm<int>());
      int argc = 0;
      char** argv = 0;
      Tpetra::initialize(&argc, &argv, serial_comm);
      Tpetra_runtime_owned_by_oomph = true;
    }

    if (Tpetra_runtime_owned_by_oomph && !Owns_tpetra_runtime)
    {
      ++Tpetra_runtime_users;
      Owns_tpetra_runtime = true;
    }
  }

  void TrilinosBelosSolver::solve(Problem* const& problem_pt,
                                  DoubleVector& result)
  {
#ifdef PARANOID
    if (problem_pt == 0)
    {
      throw_solver_error(
        "TrilinosBelosSolver::solve() requires a non-null Problem pointer.");
    }
#endif

    const double start_time = TimingHelpers::timer();
    CRDoubleMatrix matrix;
    DoubleVector rhs;
    problem_pt->get_jacobian(rhs, matrix);
    const double problem_jacobian_setup_time =
      TimingHelpers::timer() - start_time;
    Jacobian_setup_time = problem_jacobian_setup_time;

    if (!result.built())
    {
      result.build(rhs.distribution_pt(), 0.0);
    }

    if (Doc_time)
    {
      oomph_info << "Time to generate Jacobian [sec]    : "
                 << Jacobian_setup_time << std::endl;
    }

    solve(&matrix, rhs, result);
    Jacobian_setup_time = problem_jacobian_setup_time;
  }

  void TrilinosBelosSolver::solve(DoubleMatrixBase* const& matrix_pt,
                                  const DoubleVector& rhs,
                                  DoubleVector& result)
  {
    const double start_time = TimingHelpers::timer();
    Iterations = 0;
    Achieved_residual = std::numeric_limits<double>::infinity();
    Converged = false;
    Jacobian_setup_time = 0.0;

#ifdef PARANOID
    if (matrix_pt == 0)
    {
      throw_solver_error(
        "TrilinosBelosSolver requires a non-null matrix pointer.");
    }
#endif

    CRDoubleMatrix* matrix = dynamic_cast<CRDoubleMatrix*>(matrix_pt);
    if (matrix == 0)
    {
      throw_solver_error(
        "TrilinosBelosSolver only supports CRDoubleMatrix input.");
    }

    if (!result.built())
    {
      result.build(rhs.distribution_pt(), 0.0);
    }

    check_matrix_and_vectors(matrix, rhs, result);

    if (Solver_type != GMRES)
    {
      std::ostringstream error_message;
      error_message << "Unsupported TrilinosBelosSolver solver type "
                    << Solver_type << ". Only GMRES is currently supported.";
      throw_solver_error(error_message.str());
    }

    if (Preconditioner_pt == 0 ||
        dynamic_cast<IdentityPreconditioner*>(Preconditioner_pt) == 0)
    {
      throw_solver_error(
        "TrilinosBelosSolver currently supports only the identity "
        "preconditioner; a non-identity preconditioner was supplied.");
    }

    if (Use_iterative_solver_as_preconditioner)
    {
      throw_solver_error(
        "TrilinosBelosSolver cannot be used as an oomph-lib preconditioner.");
    }

    if (Doc_convergence_history)
    {
      throw_solver_error(
        "TrilinosBelosSolver does not currently support convergence-history "
        "documentation.");
    }

    if (Max_iter == 0 || Max_iter > static_cast<unsigned>(INT_MAX))
    {
      throw_solver_error(
        "TrilinosBelosSolver requires max_iter() to be in the range "
        "[1, INT_MAX].");
    }

    if (Tolerance < 0.0)
    {
      throw_solver_error(
        "TrilinosBelosSolver requires a non-negative tolerance().");
    }

    try
    {
      ensure_tpetra_initialized();

      Teuchos::RCP<const Teuchos::Comm<int>> comm =
        Teuchos::rcp(new Teuchos::SerialComm<int>());
      const Tpetra::global_size_t global_size =
        static_cast<Tpetra::global_size_t>(matrix->nrow());
      const Teuchos::RCP<const Map> map =
        Teuchos::rcp(new Map(global_size,
                             static_cast<GlobalOrdinal>(0),
                             comm,
                             Tpetra::GloballyDistributed));

      Teuchos::RCP<TpetraMatrix> tpetra_matrix = Teuchos::rcp(
        new TpetraMatrix(map, static_cast<size_t>(matrix->nnz())));

      const unsigned nrow = static_cast<unsigned>(matrix->nrow());
      const int* row_start = matrix->row_start();
      const int* column_index = matrix->column_index();
      const double* values = matrix->value();

      for (unsigned i = 0; i < nrow; ++i)
      {
        const int row_begin = row_start[i];
        const int row_end = row_start[i + 1];
        const int nentry = row_end - row_begin;

        Teuchos::Array<GlobalOrdinal> columns(nentry);
        Teuchos::Array<Scalar> entries(nentry);
        for (int j = 0; j < nentry; ++j)
        {
          if (column_index[row_begin + j] < 0 ||
              static_cast<unsigned long>(column_index[row_begin + j]) >=
                matrix->ncol())
          {
            std::ostringstream error_message;
            error_message << "CRDoubleMatrix contains an out-of-range column "
                          << "index " << column_index[row_begin + j] << ".";
            throw_solver_error(error_message.str());
          }
          columns[j] = static_cast<GlobalOrdinal>(column_index[row_begin + j]);
          entries[j] = static_cast<Scalar>(values[row_begin + j]);
        }

        tpetra_matrix->insertGlobalValues(
          static_cast<GlobalOrdinal>(i), columns(), entries());
      }

      // Tpetra sums duplicate inserted entries during fillComplete(). It also
      // sorts unsorted row entries, so the CR matrix need not be pre-sorted.
      tpetra_matrix->fillComplete(map, map);

      Teuchos::RCP<MultiVector> tpetra_rhs =
        Teuchos::rcp(new MultiVector(map, 1));
      Teuchos::ArrayRCP<Scalar> rhs_values = tpetra_rhs->getDataNonConst(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        rhs_values[i] = static_cast<Scalar>(rhs.values_pt()[i]);
      }

      // The legacy AztecOO wrapper uses AZ_kspace = Max_iter together with
      // Iterate(Max_iter,...). The closest Belos equivalent is one Krylov
      // window of Max_iter vectors, no restart, and a total iteration cap of
      // Max_iter. Belos counts Maximum Restarts in addition to the initial
      // window, so it is set explicitly to zero.
      Teuchos::RCP<MultiVector> tpetra_solution =
        Teuchos::rcp(new MultiVector(map, 1));
      tpetra_solution->putScalar(static_cast<Scalar>(0.0));

      Teuchos::RCP<LinearProblem> problem =
        Teuchos::rcp(new LinearProblem(tpetra_matrix,
                                       tpetra_solution,
                                       tpetra_rhs));
      if (!problem->setProblem())
      {
        throw_solver_error(
          "Belos::LinearProblem could not be initialized in "
          "TrilinosBelosSolver.");
      }

      Teuchos::RCP<Teuchos::ParameterList> parameters =
        Teuchos::parameterList();
      parameters->set("Convergence Tolerance", Tolerance);
      parameters->set("Maximum Iterations", static_cast<int>(Max_iter));
      parameters->set("Num Blocks", static_cast<int>(Max_iter));
      parameters->set("Maximum Restarts", 0);
      parameters->set("Block Size", 1);
      parameters->set("Verbosity", Belos::Errors);

      SolverManager solver(problem, parameters);
      const Belos::ReturnType return_type = solver.solve();
      const int number_of_iterations = solver.getNumIters();
      Iterations = number_of_iterations < 0
                     ? 0
                     : static_cast<unsigned>(number_of_iterations);

      if (solver.isLOADetected())
      {
        throw_solver_error(
          "Belos GMRES detected a loss of accuracy in "
          "TrilinosBelosSolver.");
      }

      Teuchos::ArrayRCP<const Scalar> solution_values =
        tpetra_solution->getData(0);
      for (unsigned i = 0; i < nrow; ++i)
      {
        result.values_pt()[i] = static_cast<double>(solution_values[i]);
      }

      Teuchos::RCP<MultiVector> residual =
        Teuchos::rcp(new MultiVector(map, 1));
      tpetra_matrix->apply(*tpetra_solution, *residual);
      residual->update(static_cast<Scalar>(-1.0),
                       *tpetra_rhs,
                       static_cast<Scalar>(1.0));

      Teuchos::Array<double> residual_norm(1);
      Teuchos::Array<double> rhs_norm(1);
      residual->norm2(residual_norm());
      tpetra_rhs->norm2(rhs_norm());
      Achieved_residual =
        rhs_norm[0] == 0.0 ? residual_norm[0] : residual_norm[0] / rhs_norm[0];

      Converged = (return_type == Belos::Converged);
      if (!Converged && Throw_error_after_max_iter)
      {
        Solution_time = TimingHelpers::timer() - start_time;
        if (Doc_time)
        {
          oomph_info << "Number of iterations to convergence: "
                     << Iterations << std::endl;
          oomph_info << "Final relative residual norm       : "
                     << Achieved_residual << std::endl;
          oomph_info << "Time for complete Trilinos Belos solve [sec]: "
                     << Solution_time << std::endl;
        }

        std::ostringstream error_message;
        error_message << "Belos GMRES did not converge within "
                      << Max_iter << " iterations. The explicitly computed "
                      << "relative residual is " << Achieved_residual << ".";
        throw_solver_error(error_message.str());
      }

      if (Doc_time)
      {
        oomph_info << "Number of iterations to convergence: " << Iterations
                   << std::endl;
        oomph_info << "Final relative residual norm       : "
                   << Achieved_residual << std::endl;
      }
    }
    catch (const OomphLibError&)
    {
      throw;
    }
    catch (const std::exception& exception)
    {
      std::ostringstream error_message;
      error_message << "TrilinosBelosSolver failed while constructing or "
                    << "solving the Tpetra/Belos problem: "
                    << exception.what();
      throw_solver_error(error_message.str());
    }

    Solution_time = TimingHelpers::timer() - start_time;
    if (Doc_time)
    {
      oomph_info << "Time for complete Trilinos Belos solve [sec]: "
                 << Solution_time << std::endl;
    }
  }

  void TrilinosBelosSolver::resolve(const DoubleVector&,
                                    DoubleVector&)
  {
    throw_solver_error(
      "TrilinosBelosSolver::resolve() is not supported because this "
      "implementation does not retain a Tpetra matrix between solves.");
  }
} // namespace oomph
