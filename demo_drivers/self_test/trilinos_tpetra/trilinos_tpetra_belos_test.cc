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
// LIC// Lesser General Public License for more details.
// LIC//
// LIC// You should have received a copy of the GNU Lesser General Public
// LIC// License along with this library; if not, write to the Free Software
// LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
// LIC// 02110-1301  USA.
// LIC//
// LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
// LIC//
// LIC//====================================================================

#ifdef OOMPH_HAS_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#include "generic.h"

using namespace oomph;


//=======================================================================
/// Namespace for helper functions and data used by the distributed Belos
/// tests.
//=======================================================================
namespace BelosTester
{

//=======================================================================
/// Report the result of a test collectively.
///
/// Each process performs the part of the test that belongs to its local
/// portion of the distributed data. It is important that every process
/// subsequently enters this function, including a process on which the
/// local check has failed, because the MPI reduction below is collective.
/// The reduction therefore determines whether any process has reported a
/// failure. A diagnostic is printed only by processes that failed their
/// local check; the return value is nevertheless the same on every process.
///
/// This helper is used to ensure that a locally detected error does not
/// result in different processes continuing with different test cases.
///
/// Returns true for success false for failure.
//=======================================================================
bool collective_test_result(const bool& local_result,
                            const OomphCommunicator* communicator_pt,
                            const std::string& test_name)
{

 // Translate into ints for mpi
 int local_failure = 0;
 if (!local_result)
  {
   local_failure = 1;
  }
 int global_failure = local_failure;
 
#ifdef OOMPH_HAS_MPI
 if (!communicator_pt->serial_communicator())
  {
   MPI_Allreduce(&local_failure,
                 &global_failure,
                 1,
                 MPI_INT,
                 MPI_MAX,
                 communicator_pt->mpi_comm());
  }
#endif
 
 if (global_failure != 0)
  {
   if (!local_result)
    {
     oomph_info << "Failed distributed Belos test: " << test_name
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   return false;
  }
 return true;
}


//=======================================================================
/// Enumerate the row layouts used by the collective input-validation tests.
///
/// All layouts describe contiguous ownership of global matrix rows. The
/// first three layouts deliberately give one process no rows. The
/// Even_blocks layout gives every process two rows, whereas the
/// Uneven_blocks layout gives different non-zero numbers of rows to
/// different processes. Together they test both the usual
/// uneven-distribution case and the zero-row cases that are especially
/// important for distributed Tpetra maps.
//=======================================================================
enum RowLayout
{
 Leading_empty_block,
 Interior_empty_block,
 Trailing_empty_block,
 Even_blocks,
 Uneven_blocks
};


//=======================================================================
/// Enumerate the preconditioner configurations exercised by the advection-
/// diffusion Belos solve test. The default configuration deliberately uses
/// the inherited static identity preconditioner.
//=======================================================================
enum PreconditionerKind
{
 Default_identity_preconditioner,
 Ifpack2_Diagonal_preconditioner,
 Ifpack2_Richardson_preconditioner,
 Ifpack2_Jacobi_preconditioner,
 Ifpack2_Forward_Gauss_Seidel_preconditioner,
 Ifpack2_Symmetric_Gauss_Seidel_preconditioner,
 Ifpack2_RILUK_preconditioner,
 Ifpack2_ILUT_preconditioner
};

//=======================================================================
/// Enumerate the Belos algorithms exercised by the advection-diffusion tests.
//=======================================================================
enum SolverKind
{
 GMRES_solver,
 CG_solver,
 BiCGStab_solver
};


/// Number of interior points in each coordinate direction of the
/// advection-diffusion test problem.
const unsigned Advection_diffusion_nx = 20;

/// Number of interior points in the other coordinate direction of the
/// advection-diffusion test problem.
const unsigned Advection_diffusion_ny = 20;

/// Diffusion coefficient in the advection-diffusion test problem.
const double Advection_diffusion_diffusion_coefficient = 1.0;

/// x component of the constant advection velocity.
const double Advection_diffusion_velocity_x = 35.0;

/// y component of the constant advection velocity.
const double Advection_diffusion_velocity_y = 25.0;

/// Tolerance used by every advection-diffusion Belos solve.
const double Belos_test_tolerance = 1.0e-12;

/// Maximum number of unrestarted GMRES iterations for the
/// advection-diffusion problem.
///
/// The common value is used for the identity baseline and every Ifpack2
/// configuration so that the iteration counts are directly comparable.
const unsigned Advection_diffusion_max_iter = 200;


//=======================================================================
/// Return the short name of one Belos solver configuration.
//=======================================================================
std::string solver_kind_name(const SolverKind& kind)
{
 if (kind == GMRES_solver)
 {
  return "GMRES";
 }
 else if (kind == CG_solver)
 {
  return "CG";
 }
 else
 {
  return "BiCGStab";
 }
}


//=======================================================================
/// Return the preconditioning side used by one Belos solver.
//=======================================================================
std::string solver_preconditioning_side(const SolverKind& kind)
{
 if (kind == CG_solver)
 {
  return "left";
 }
 else
 {
  return "right";
 }
}


//=======================================================================
/// Identify the documented BiCGStab configuration that is non-convergent
/// for the fixed nonsymmetric test problem with the mandated parameters.
///
/// The unchanged Ifpack2 Richardson action uses damping 0.1 and two sweeps.
/// For this advection-diffusion operator it is too weak as a right
/// preconditioner for BiCGStab. Depending on the MPI row distribution, Belos
/// either reaches the iteration limit or detects a BiCGStab breakdown. Both
/// outcomes are expected only for these Richardson parameters, this fixed
/// test problem, and the current solver settings. If the damping, sweep
/// count, matrix, tolerance or iteration limit changes, this assumption must
/// be reviewed.
///
/// This configuration remains in the test so that its behaviour is visible,
/// but its finite, inaccurate non-convergence is an expected limitation
/// rather than a failure of the solver integration. Other Belos failure
/// statuses remain test failures.
//=======================================================================
bool is_expected_bicgstab_nonconvergence(
 const SolverKind& solver_kind,
 const PreconditionerKind& preconditioner_kind)
{
 return solver_kind == BiCGStab_solver &&
        preconditioner_kind == Ifpack2_Richardson_preconditioner;
}


//=======================================================================
/// Return the short name of one preconditioner configuration.
//=======================================================================
std::string preconditioner_kind_name(const PreconditionerKind& kind)
{
 if (kind == Default_identity_preconditioner)
 {
  return "identity";
 }
 else if (kind == Ifpack2_Diagonal_preconditioner)
 {
  return "Ifpack2 diagonal";
 }
 else if (kind == Ifpack2_Richardson_preconditioner)
 {
  return "Ifpack2 Richardson";
 }
 else if (kind == Ifpack2_Jacobi_preconditioner)
 {
  return "Ifpack2 Jacobi";
 }
 else if (kind == Ifpack2_Forward_Gauss_Seidel_preconditioner)
 {
  return "Ifpack2 forward Gauss-Seidel";
 }
 else if (kind == Ifpack2_Symmetric_Gauss_Seidel_preconditioner)
 {
  return "Ifpack2 symmetric Gauss-Seidel";
 }
 else if (kind == Ifpack2_RILUK_preconditioner)
 {
  return "Ifpack2 RILUK";
 }
 else
 {
  return "Ifpack2 ILUT";
 }
}


//=======================================================================
/// Return the parameter description for one preconditioner configuration.
//=======================================================================
std::string preconditioner_parameter_description(
 const PreconditionerKind& kind)
{
 if (kind == Default_identity_preconditioner)
 {
  return "none";
 }
 else if (kind == Ifpack2_Diagonal_preconditioner)
 {
  return "none";
 }
 else if (kind == Ifpack2_Richardson_preconditioner)
 {
  return "damping=0.1, sweeps=2";
 }
 else if (kind == Ifpack2_Jacobi_preconditioner)
 {
  return "damping=1, sweeps=2";
 }
 else if (kind == Ifpack2_Forward_Gauss_Seidel_preconditioner)
 {
  return "damping=1, sweeps=1";
 }
 else if (kind == Ifpack2_Symmetric_Gauss_Seidel_preconditioner)
 {
  return "damping=1, sweeps=1";
 }
 else if (kind == Ifpack2_RILUK_preconditioner)
 {
  return "level-of-fill=1, abs-threshold=0, rel-threshold=1, relax=0";
 }
 else
 {
  return "level-of-fill=1.5, drop-tolerance=0.1, "
         "abs-threshold=0, rel-threshold=1";
 }
}


//=======================================================================
/// Configure one of the Ifpack2 preconditioners used by the Belos tests.
///
/// The selected object remains caller-owned and is passed to Belos through
/// the established oomph-lib Preconditioner pointer. The same numerical
/// settings are used for every advection-diffusion configuration so that the
/// iteration-count comparison changes only the selected algorithm.
//=======================================================================
void configure_ifpack2_preconditioner(
 TrilinosBelosSolver& solver,
 TrilinosIfpack2Preconditioner& ifpack2_preconditioner,
 const PreconditionerKind& kind)
{
 if (kind == Ifpack2_Diagonal_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_diagonal();
 }
 else if (kind == Ifpack2_Richardson_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_richardson();
  ifpack2_preconditioner.relaxation_damping_factor() = 0.1;
  ifpack2_preconditioner.relaxation_sweeps() = 2;
 }
 else if (kind == Ifpack2_Jacobi_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_jacobi();
  ifpack2_preconditioner.relaxation_damping_factor() = 1.0;
  ifpack2_preconditioner.relaxation_sweeps() = 2;
 }
 else if (kind == Ifpack2_Forward_Gauss_Seidel_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_forward_gauss_seidel();
  ifpack2_preconditioner.relaxation_damping_factor() = 1.0;
  ifpack2_preconditioner.relaxation_sweeps() = 1;
 }
 else if (kind == Ifpack2_Symmetric_Gauss_Seidel_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_symmetric_gauss_seidel();
  ifpack2_preconditioner.relaxation_damping_factor() = 1.0;
  ifpack2_preconditioner.relaxation_sweeps() = 1;
 }
 else if (kind == Ifpack2_RILUK_preconditioner)
 {
  ifpack2_preconditioner.set_preconditioner_riluk();
  ifpack2_preconditioner.riluk_level_of_fill() = 1;
  ifpack2_preconditioner.riluk_relaxation_value() = 0.0;
  ifpack2_preconditioner.factorization_absolute_threshold() = 0.0;
  ifpack2_preconditioner.factorization_relative_threshold() = 1.0;
 }
 else
 {
  ifpack2_preconditioner.set_preconditioner_ilut();
  ifpack2_preconditioner.ilut_level_of_fill() = 1.5;
  ifpack2_preconditioner.ilut_drop_tolerance() = 0.1;
  ifpack2_preconditioner.factorization_absolute_threshold() = 0.0;
  ifpack2_preconditioner.factorization_relative_threshold() = 1.0;
 }
 solver.preconditioner_pt() = &ifpack2_preconditioner;
}


//=======================================================================
/// Construct one of the test row distributions for the current communicator.
///
/// The function returns the global index of the first row owned by this
/// process, the number of rows owned locally, and the total number of rows
/// owned by all processes. For a parallel run, the first-row offsets are
/// obtained with MPI_Exscan and the global row count is obtained with
/// MPI_Allreduce. This is the same contiguous ownership convention that is
/// subsequently passed to LinearAlgebraDistribution and, through the
/// solver, to Tpetra.
///
/// The Even_blocks layout assigns two rows to every process. The
/// Uneven_blocks layout assigns one row to process zero, three rows to
/// process one, and two rows to each remaining process. The remaining
/// layouts assign two rows to each process except for one selected process,
/// which owns no rows. Consequently, the test includes leading, interior
/// and trailing zero-row processes when enough MPI processes are available.
//=======================================================================
void build_layout(const RowLayout& layout,
                  const OomphCommunicator* communicator_pt,
                  unsigned& first_row,
                  unsigned& local_row_count,
                  unsigned& global_row_count)
{
 const unsigned my_rank =
  static_cast<unsigned>(communicator_pt->my_rank());
 const unsigned nproc =
  static_cast<unsigned>(communicator_pt->nproc());

 if (nproc == 1)
  {
   first_row = 0;
   local_row_count = 6;
   global_row_count = 6;
   return;
  }

 local_row_count = 2;
 if (layout == Leading_empty_block && my_rank == 0)
  {
   local_row_count = 0;
  }
 else if (layout == Interior_empty_block && my_rank == nproc / 2)
  {
   local_row_count = 0;
  }
 else if (layout == Trailing_empty_block && my_rank == nproc - 1)
  {
   local_row_count = 0;
  }
 else if (layout == Uneven_blocks)
  {
   if (my_rank == 0)
    {
     local_row_count = 1;
    }
   else if (my_rank == 1)
    {
     local_row_count = 3;
    }
  }

#ifdef OOMPH_HAS_MPI
 if (!communicator_pt->serial_communicator())
  {
   MPI_Exscan(&local_row_count,
              &first_row,
              1,
              MPI_UNSIGNED,
              MPI_SUM,
              communicator_pt->mpi_comm());
   if (my_rank == 0)
    {
     first_row = 0;
    }
   MPI_Allreduce(&local_row_count,
                 &global_row_count,
                 1,
                 MPI_UNSIGNED,
                 MPI_SUM,
                 communicator_pt->mpi_comm());
   return;
  }
#endif

 first_row = 0;
 global_row_count = local_row_count;
}


//=======================================================================
/// Build the fixed global distribution for the advection-diffusion problem.
///
/// The 20 by 20 interior grid always gives 400 global unknowns. Rows are
/// assigned as one contiguous block per process, with the first
/// `global_row_count % nproc` processes receiving one extra row. This uses
/// the same LinearAlgebraDistribution representation as the existing tests,
/// while ensuring that the mathematical problem is unchanged when the MPI
/// process count changes.
//=======================================================================
void build_advection_diffusion_distribution(
 const OomphCommunicator* communicator_pt,
 LinearAlgebraDistribution& distribution)
{
 const unsigned global_row_count =
 Advection_diffusion_nx * Advection_diffusion_ny;
 const unsigned nproc =
 static_cast<unsigned>(communicator_pt->nproc());
 const unsigned rank =
 static_cast<unsigned>(communicator_pt->my_rank());
 const unsigned base_local_row_count = global_row_count / nproc;
 const unsigned remainder = global_row_count % nproc;

 unsigned local_row_count = base_local_row_count;
 unsigned first_row = rank * base_local_row_count;
 if (rank < remainder)
 {
  local_row_count += 1;
  first_row += rank;
 }
 else
 {
  first_row += remainder;
 }

 distribution.build(
 communicator_pt, first_row, local_row_count, global_row_count);
}


//=======================================================================
/// Return the prescribed known solution at one interior grid point.
///
/// The known vector is deliberately deterministic and nonzero. It is not
/// obtained from Belos or any other linear solver; the right-hand side is
/// assembled directly by applying the finite-difference stencil to this
/// value at every grid point.
//=======================================================================
double advection_diffusion_solution_value(const unsigned& global_row)
{
 const unsigned i = global_row % Advection_diffusion_nx;
 const unsigned j = global_row / Advection_diffusion_nx;
 const double h =
 1.0 / static_cast<double>(Advection_diffusion_nx + 1);
 const double x = static_cast<double>(i + 1) * h;
 const double y = static_cast<double>(j + 1) * h;
 const double pi = 3.14159265358979323846;

 return 1.0 + 0.25 * std::sin(pi * x) * std::sin(pi * y) + 0.05 * x +
       0.03 * y;
}


//=======================================================================
/// Build the 2-D central-difference advection-diffusion test problem.
///
/// The PDE is
///
///   -nabla^2 u + beta dot grad(u) = f
///
/// on the unit square with homogeneous Dirichlet boundary conditions. The
/// unknowns are the 20 by 20 interior values, ordered row by row. With
/// h=1/(20+1), diffusion coefficient kappa=1, and
///
///   beta = (35,25),
///
/// the magnitude-based cell Peclet number
///
///   Pe_cell = |beta| h / (2 kappa)
///
/// is approximately 1.02. Central differences therefore produce a
/// genuinely nonsymmetric but not strongly convection-dominated matrix. The
/// boundary values are zero, so stencil terms that point to the boundary
/// are omitted rather than inserted into the sparse matrix.
///
/// The right-hand side is formed algebraically as b=A*x_star using the
/// deterministic known solution from advection_diffusion_solution_value().
/// The caller may set both velocity components to zero to obtain the
/// symmetric negative-Laplacian problem used by CG. Thus both the original-
/// system residual and the solution error can be checked independently after
/// every Belos solve.
//=======================================================================
void build_advection_diffusion_problem(
 LinearAlgebraDistribution& distribution,
 CRDoubleMatrix& matrix,
 DoubleVector& rhs,
 DoubleVector& known_solution,
 const double& advection_velocity_x,
 const double& advection_velocity_y)
{
 const unsigned global_row_count =
 Advection_diffusion_nx * Advection_diffusion_ny;
 const unsigned nrow_local = distribution.nrow_local();
 const unsigned first_row = distribution.first_row();
 const double h =
  1.0 / static_cast<double>(Advection_diffusion_nx + 1);
 const double inverse_h = 1.0 / h;
 const double inverse_h_squared = inverse_h * inverse_h;
 const double diffusion_coefficient =
 Advection_diffusion_diffusion_coefficient;
 const double velocity_x = advection_velocity_x;
 const double velocity_y = advection_velocity_y;

 const double diagonal_coefficient =
 4.0 * diffusion_coefficient * inverse_h_squared;
 const double left_coefficient =
 -diffusion_coefficient * inverse_h_squared -
 velocity_x * inverse_h / 2.0;
 const double right_coefficient =
 -diffusion_coefficient * inverse_h_squared +
 velocity_x * inverse_h / 2.0;
 const double down_coefficient =
 -diffusion_coefficient * inverse_h_squared -
 velocity_y * inverse_h / 2.0;
 const double up_coefficient =
 -diffusion_coefficient * inverse_h_squared +
 velocity_y * inverse_h / 2.0;

 Vector<double> values;
 Vector<int> column_index;
 Vector<int> row_start(nrow_local + 1);
 row_start[0] = 0;

 rhs.build(&distribution, 0.0);
 known_solution.build(&distribution, 0.0);

 for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
 {
  const unsigned global_row = first_row + local_row;
  const unsigned i = global_row % Advection_diffusion_nx;
  const unsigned j = global_row / Advection_diffusion_nx;

  if (j > 0)
   {
    column_index.push_back(
     static_cast<int>(global_row - Advection_diffusion_nx));
    values.push_back(down_coefficient);
   }
  if (i > 0)
   {
    column_index.push_back(static_cast<int>(global_row - 1));
    values.push_back(left_coefficient);
   }

  column_index.push_back(static_cast<int>(global_row));
  values.push_back(diagonal_coefficient);

  if (i + 1 < Advection_diffusion_nx)
   {
    column_index.push_back(static_cast<int>(global_row + 1));
    values.push_back(right_coefficient);
   }
  if (j + 1 < Advection_diffusion_ny)
   {
    column_index.push_back(
     static_cast<int>(global_row + Advection_diffusion_nx));
    values.push_back(up_coefficient);
   }
  row_start[local_row + 1] = static_cast<int>(values.size());

  const double solution_value =
   advection_diffusion_solution_value(global_row);
  known_solution.values_pt()[local_row] = solution_value;
  double rhs_value = diagonal_coefficient * solution_value;
  if (j > 0)
   {
    rhs_value += down_coefficient *
                 advection_diffusion_solution_value(
                  global_row - Advection_diffusion_nx);
   }
  if (i > 0)
   {
    rhs_value += left_coefficient *
                 advection_diffusion_solution_value(global_row - 1);
   }
  if (i + 1 < Advection_diffusion_nx)
   {
    rhs_value += right_coefficient *
                 advection_diffusion_solution_value(global_row + 1);
   }
  if (j + 1 < Advection_diffusion_ny)
   {
    rhs_value += up_coefficient *
                 advection_diffusion_solution_value(
                  global_row + Advection_diffusion_nx);
   }
  rhs.values_pt()[local_row] = rhs_value;
 }

 matrix.build(
 &distribution, global_row_count, values, column_index, row_start);
}


//=======================================================================
/// Verify the zero-advection matrix used by the CG tests.
///
/// With zero velocity, the assembled matrix is the standard five-point
/// negative-Laplacian stencil with homogeneous Dirichlet boundary conditions.
/// The local CSR entries are checked against that stencil, which verifies
/// symmetry including the boundary rows. The resulting finite connected
/// Dirichlet Laplacian is positive definite, so this is the mathematically
/// appropriate matrix for CG.
//=======================================================================
bool check_zero_advection_spd_matrix(
 const CRDoubleMatrix& matrix,
 const LinearAlgebraDistribution& distribution)
{
 const double h =
 1.0 / static_cast<double>(Advection_diffusion_nx + 1);
 const double inverse_h_squared = 1.0 / (h * h);
 const double diagonal_coefficient =
 4.0 * Advection_diffusion_diffusion_coefficient * inverse_h_squared;
 const double off_diagonal_coefficient =
 -Advection_diffusion_diffusion_coefficient * inverse_h_squared;
 const int* row_start = matrix.row_start();
 const int* column_index = matrix.column_index();
 const double* values = matrix.value();
 const unsigned nrow_local = distribution.nrow_local();
 const unsigned first_row = distribution.first_row();
 bool passed = true;

 for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
 {
  const unsigned global_row = first_row + local_row;
  const unsigned i = global_row % Advection_diffusion_nx;
  const unsigned j = global_row / Advection_diffusion_nx;
  unsigned expected_entries = 1;
  if (i > 0)
  {
   expected_entries += 1;
  }
  if (i + 1 < Advection_diffusion_nx)
  {
   expected_entries += 1;
  }
  if (j > 0)
  {
   expected_entries += 1;
  }
  if (j + 1 < Advection_diffusion_ny)
  {
   expected_entries += 1;
  }

  const int row_begin = row_start[local_row];
  const int row_end = row_start[local_row + 1];
  if (row_end - row_begin != static_cast<int>(expected_entries))
  {
   passed = false;
  }

  for (int entry = row_begin; entry < row_end; ++entry)
  {
   const int column = column_index[entry];
   double expected_value = 0.0;
   bool recognised_entry = false;
   if (column == static_cast<int>(global_row))
   {
    expected_value = diagonal_coefficient;
    recognised_entry = true;
   }
   else if (i > 0 && column == static_cast<int>(global_row - 1))
   {
    expected_value = off_diagonal_coefficient;
    recognised_entry = true;
   }
   else if (i + 1 < Advection_diffusion_nx &&
            column == static_cast<int>(global_row + 1))
   {
    expected_value = off_diagonal_coefficient;
    recognised_entry = true;
   }
   else if (j > 0 &&
            column == static_cast<int>(global_row - Advection_diffusion_nx))
   {
    expected_value = off_diagonal_coefficient;
    recognised_entry = true;
   }
   else if (j + 1 < Advection_diffusion_ny &&
            column == static_cast<int>(global_row + Advection_diffusion_nx))
   {
    expected_value = off_diagonal_coefficient;
    recognised_entry = true;
   }

   const double entry_error = std::fabs(values[entry] - expected_value);
   const double entry_scale = std::fabs(expected_value);
   if (!recognised_entry || !std::isfinite(values[entry]) ||
       entry_error > 1.0e-14 * entry_scale)
   {
    passed = false;
   }
  }
 }

 return passed;
}


//=======================================================================
/// Build the small matrix used by the PARANOID input-validation tests.
///
/// The matrix is the global tridiagonal matrix with a prescribed diagonal
/// entry and neighbouring off-diagonal entries equal to minus one. The
/// column indices stored in CRDoubleMatrix are global equation numbers.
/// The matrix is not used as a successful GMRES problem: it remains only as
/// compact input for the collective invalid-column and distribution-mismatch
/// rejection tests.
///
/// When invalid_column is true, the first local row is instead given a
/// column index equal to the global row count. This is one past the largest
/// valid global column index and is used to verify that the solver rejects
/// invalid matrix input before entering Tpetra's collective assembly. The
/// caller controls this flag independently on each process, allowing the
/// invalid-column test to inject the error on exactly one rank while all
/// other ranks provide valid matrix data.
//=======================================================================
void build_validation_matrix(const LinearAlgebraDistribution* distribution_pt,
                             const unsigned& global_row_count,
                             const bool& invalid_column,
                             CRDoubleMatrix& matrix,
                             DoubleVector& rhs)
{
 const unsigned nrow_local = distribution_pt->nrow_local();
 const unsigned first_row = distribution_pt->first_row();

 Vector<double> values;
 Vector<int> column_index;
 Vector<int> row_start(nrow_local + 1);
 row_start[0] = 0;

 for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
  {
   const unsigned global_row = first_row + local_row;
   if (invalid_column && local_row == 0)
    {
     column_index.push_back(static_cast<int>(global_row_count));
     values.push_back(1.0);
    }
   else
    {
     if (global_row > 0)
      {
       column_index.push_back(static_cast<int>(global_row - 1));
       values.push_back(-1.0);
      }

     column_index.push_back(static_cast<int>(global_row));
      values.push_back(4.0);

     if (global_row + 1 < global_row_count)
      {
       column_index.push_back(static_cast<int>(global_row + 1));
       values.push_back(-1.0);
      }
    }
   row_start[local_row + 1] = static_cast<int>(values.size());
  }


 // Build the CRDoubleMatrix from the compressed information
 matrix.build(distribution_pt,
              global_row_count,
              values,
              column_index,
              row_start);

 // Build (distributed) rhs and populate it with local values
 rhs.build(distribution_pt, 0.0);
 for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
  {
   const unsigned global_row = first_row + local_row;
   double rhs_value = 4.0 * static_cast<double>(global_row + 1);
   if (global_row > 0)
    {
     rhs_value -= static_cast<double>(global_row);
    }
   if (global_row + 1 < global_row_count)
    {
     rhs_value -= static_cast<double>(global_row + 2);
    }
   rhs.values_pt()[local_row] = rhs_value;
  }
}


//=======================================================================
/// Check the structural properties of a Belos result without distributed
/// numerical operations.
///
/// This phase checks only local object state and distribution metadata. It
/// must be reconciled collectively before any rank enters residual
/// calculation or a distributed norm. In particular, comparing the
/// LinearAlgebraDistribution objects also checks their communicator,
/// global-size and ownership information.
/// Returns true for locally valid result structure; false otherwise.
//=======================================================================
bool check_solver_result_structure(
 const DoubleVector& result,
 const DoubleVector& known_solution,
 const LinearAlgebraDistribution& distribution,
 const std::string& test_name)
{
 bool passed = true;
 if (!distribution.built())
 {
  passed = false;
 }
 else if (!result.built() || result.distribution_pt() == 0 ||
          !known_solution.built() || known_solution.distribution_pt() == 0)
 {
  passed = false;
 }
 else if (!result.distribution_pt()->built() ||
          !known_solution.distribution_pt()->built() ||
          *result.distribution_pt() != distribution ||
          *known_solution.distribution_pt() != distribution ||
          result.nrow() != distribution.nrow() ||
          result.nrow_local() != distribution.nrow_local() ||
          known_solution.nrow() != distribution.nrow() ||
          known_solution.nrow_local() != distribution.nrow_local())
 {
  passed = false;
 }

 if (!passed)
 {
  oomph_info << "Invalid Belos result structure for " << test_name
             << std::endl;
 }
 return passed;
}


//=======================================================================
/// Calculate independent residual and known-solution error metrics.
///
/// The residual is formed with the original oomph-lib CRDoubleMatrix:
///
///   r = b - A x.
///
/// Both vector norms are distributed DoubleVector norms and therefore include
/// all MPI-owned rows. The known solution is supplied by the deterministic
/// test-problem construction and is never obtained from Belos.
//=======================================================================
void calculate_solver_metrics(
 CRDoubleMatrix& matrix,
 const DoubleVector& rhs,
 const DoubleVector& result,
 const DoubleVector& known_solution,
 double& residual_norm,
 double& relative_residual,
 double& solution_error_norm,
 double& relative_solution_error)
{
 DoubleVector residual;
 matrix.residual(result, rhs, residual);
 residual_norm = residual.norm();
 const double rhs_norm = rhs.norm();
 relative_residual = residual_norm;
 if (rhs_norm != 0.0)
  {
   relative_residual = residual_norm / rhs_norm;
  }

 DoubleVector solution_error(known_solution.distribution_pt(), 0.0);
 const unsigned nrow_local = known_solution.nrow_local();
 for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
  {
   solution_error.values_pt()[local_row] =
    result.values_pt()[local_row] - known_solution.values_pt()[local_row];
  }
 solution_error_norm = solution_error.norm();
 const double known_solution_norm = known_solution.norm();
 relative_solution_error = solution_error_norm;
 if (known_solution_norm != 0.0)
  {
   relative_solution_error = solution_error_norm / known_solution_norm;
  }
}


//=======================================================================
/// Check a solve against its known solution and independent metrics.
///
/// Belos' convergence flag and residual are checked, but they are not used
/// as the only evidence of success. The original CRDoubleMatrix is applied
/// independently to recompute ||b-Ax|| and the returned vector is compared
/// with the explicitly constructed known solution. When test_name is
/// non-empty, all reported values are printed for human comparison.
/// A documented expected non-convergence is accepted only when Belos reports
/// either the iteration limit or BiCGStab breakdown. The independent finite
/// residual/error checks must also show that the solve did not meet the normal
/// accuracy requirements. A different Belos status is reported as an
/// unexpected failure. Returns true for passed test; false for failure.
//=======================================================================
bool check_solver_result(
 CRDoubleMatrix& matrix,
 const DoubleVector& rhs,
 const DoubleVector& result,
 const DoubleVector& known_solution,
 const LinearAlgebraDistribution& distribution,
 const TrilinosBelosSolver& solver,
 const SolverKind& solver_kind,
 const bool& expected_nonconvergence,
 const std::string& test_name,
 const std::string& parameter_description,
 const unsigned& maximum_iterations)
{
 bool passed = true;
 double residual_norm = std::numeric_limits<double>::infinity();
 double relative_residual = std::numeric_limits<double>::infinity();
 double solution_error_norm = std::numeric_limits<double>::infinity();
 double relative_solution_error = std::numeric_limits<double>::infinity();

 const bool belos_residual_is_finite =
  std::isfinite(solver.achieved_residual());
 if (expected_nonconvergence)
 {
  if (solver.converged() || !belos_residual_is_finite ||
      solver.achieved_residual() <= Belos_test_tolerance)
  {
   passed = false;
  }
 }
 else if (!solver.converged() || !belos_residual_is_finite ||
          solver.achieved_residual() > Belos_test_tolerance)
  {
   passed = false;
  }

 const bool expected_termination =
  solver.maximum_iterations_reached() || solver.breakdown_detected();
 if (expected_nonconvergence && !expected_termination)
 {
  passed = false;
 }

 // Structural validation has already been reconciled collectively. Every
 // rank therefore enters the local finite-value checks together. The
 // collective reconciliation below must complete before any rank enters
 // calculate_solver_metrics(), because that function performs distributed
 // matrix-vector products and norms.
 const unsigned nrow_local = distribution.nrow_local();
 bool local_finite_values = true;
 for (unsigned local_row = 0; local_row < nrow_local;
      ++local_row)
  {
   const double error =
    std::fabs(result.values_pt()[local_row] -
              known_solution.values_pt()[local_row]);
   if (!std::isfinite(result.values_pt()[local_row]) ||
       !std::isfinite(known_solution.values_pt()[local_row]) ||
       !std::isfinite(error))
   {
    local_finite_values = false;
    oomph_info << "Non-finite Belos solution data for " << test_name
               << " at local row " << local_row
               << " on rank " << distribution.communicator_pt()->my_rank()
               << std::endl;
   }
 }

 const bool finite_values_are_valid = collective_test_result(
   local_finite_values,
   distribution.communicator_pt(),
   test_name + " finite-value validation");
 if (!finite_values_are_valid)
 {
  // Every rank received the same collective result, so no rank enters the
  // distributed numerical phase after a non-finite local solution value.
  return false;
 }

 // Was the solve sufficiently accurate at every locally owned row?
 for (unsigned local_row = 0; local_row < nrow_local;
      ++local_row)
 {
  const double error =
   std::fabs(result.values_pt()[local_row] -
             known_solution.values_pt()[local_row]);
  if (!expected_nonconvergence && error > 1.0e-8)
  {
   passed = false;
  }
 }

 calculate_solver_metrics(matrix,
                          rhs,
                          result,
                          known_solution,
                          residual_norm,
                          relative_residual,
                          solution_error_norm,
                          relative_solution_error);
 if (!std::isfinite(residual_norm) ||
     !std::isfinite(relative_residual) ||
     !std::isfinite(solution_error_norm) ||
     !std::isfinite(relative_solution_error))
 {
  passed = false;
 }
 else if (expected_nonconvergence)
 {
  if (relative_residual <= 1.0e-10 ||
      relative_solution_error <= 1.0e-8)
  {
   passed = false;
  }
 }
 else if (relative_residual > 1.0e-10 ||
          relative_solution_error > 1.0e-8)
 {
  passed = false;
 }

 if (!test_name.empty())
  {
    oomph_info << "Belos " << solver_kind_name(solver_kind) << " " << test_name
              << ": parameters=" << parameter_description
              << ", tolerance=" << Belos_test_tolerance
              << ", max-iterations=" << maximum_iterations
               << ", preconditioning-side="
               << solver_preconditioning_side(solver_kind);
    if (solver_kind == GMRES_solver)
    {
     oomph_info << ", restart=none";
    }
    else
    {
     oomph_info << ", restart=not-applicable";
    }
    oomph_info
              << ", iterations=" << solver.iterations()
              << ", Belos-relative-residual="
              << solver.achieved_residual()
              << ", original-residual-norm=" << residual_norm
              << ", relative-original-residual=" << relative_residual
              << ", relative-solution-error=" << relative_solution_error
              << ", convergence-status=";
    if (expected_nonconvergence && solver.converged())
    {
     oomph_info << "unexpected-convergence";
    }
    else if (expected_nonconvergence && solver.maximum_iterations_reached())
    {
     oomph_info << "expected-nonconvergence-iteration-limit";
    }
    else if (expected_nonconvergence && solver.breakdown_detected())
    {
     oomph_info << "expected-nonconvergence-breakdown";
    }
    else if (expected_nonconvergence)
    {
     oomph_info << "unexpected-nonconvergence";
    }
    else if (solver.converged())
    {
     oomph_info << "converged";
    }
    else
    {
     oomph_info << "unexpected-nonconvergence";
    }
    oomph_info
               << ", converged=" << solver.converged()
               << ", maximum-iterations-reached="
               << solver.maximum_iterations_reached()
               << ", breakdown-detected=" << solver.breakdown_detected()
               << std::endl;
  }

 return passed;
}


//=======================================================================
/// Solve the 20 by 20 advection-diffusion problem with one configuration.
///
/// Every invocation reconstructs the same 400-row matrix, known solution and
/// algebraically generated right-hand side. The only changing input is the
/// selected preconditioner, so the reported iterations and errors can be
/// compared directly. This test deliberately uses the normal oomph-lib
/// identity preconditioner for the baseline rather than a null pointer.
/// Returns true for passed test; false for failure.
//=======================================================================
bool test_advection_diffusion_solver_configuration(
 const SolverKind& solver_kind,
 const PreconditionerKind& preconditioner_kind,
 const OomphCommunicator* communicator_pt)
{
 std::string test_name = "2-D advection-diffusion 20x20 with ";
 test_name += preconditioner_kind_name(preconditioner_kind);
 const std::string parameter_description =
  preconditioner_parameter_description(preconditioner_kind);
 const bool expected_nonconvergence =
  is_expected_bicgstab_nonconvergence(
   solver_kind, preconditioner_kind);
 const double advection_velocity_x =
  Advection_diffusion_velocity_x;
 const double advection_velocity_y =
  Advection_diffusion_velocity_y;

 bool local_success = true;
 try
  {
   LinearAlgebraDistribution distribution;
   build_advection_diffusion_distribution(communicator_pt, distribution);

   CRDoubleMatrix matrix;
   DoubleVector rhs;
   DoubleVector known_solution;
   double problem_velocity_x = advection_velocity_x;
   double problem_velocity_y = advection_velocity_y;
   if (solver_kind == CG_solver)
   {
    // CG is tested only on the symmetric negative-Laplacian problem. The
    // manufactured solution and all distribution code remain unchanged.
    problem_velocity_x = 0.0;
    problem_velocity_y = 0.0;
   }
   build_advection_diffusion_problem(
    distribution,
    matrix,
    rhs,
    known_solution,
    problem_velocity_x,
    problem_velocity_y);

   if (solver_kind == CG_solver)
   {
    const bool local_spd =
     check_zero_advection_spd_matrix(matrix, distribution);
    const bool spd = collective_test_result(
     local_spd, communicator_pt, test_name + " SPD validation");
    if (!spd)
    {
     return false;
    }
   }

   DoubleVector result;
   TrilinosBelosSolver solver;
   if (solver_kind == GMRES_solver)
   {
    solver.solver_type() = TrilinosBelosSolver::GMRES;
   }
   else if (solver_kind == CG_solver)
   {
    solver.solver_type() = TrilinosBelosSolver::CG;
   }
   else
   {
    solver.solver_type() = TrilinosBelosSolver::BiCGStab;
   }
   solver.tolerance() = Belos_test_tolerance;
   solver.max_iter() = Advection_diffusion_max_iter;
   TrilinosIfpack2Preconditioner ifpack2_preconditioner;
   if (preconditioner_kind != Default_identity_preconditioner)
   {
    configure_ifpack2_preconditioner(
     solver, ifpack2_preconditioner, preconditioner_kind);
   }

   solver.solve(&matrix, rhs, result);

   const bool local_structure_valid =
    check_solver_result_structure(
     result, known_solution, distribution, test_name);
   const bool structure_valid = collective_test_result(
    local_structure_valid,
    communicator_pt,
    test_name + " structural validation");
   if (!structure_valid)
   {
    // Every rank received the same collective result, so every rank leaves
    // this configuration without entering the distributed numerical phase.
    return false;
   }

   local_success =
    check_solver_result(matrix,
                        rhs,
                        result,
                        known_solution,
                        distribution,
                        solver,
                        solver_kind,
                        expected_nonconvergence,
                        test_name,
                        parameter_description,
                        Advection_diffusion_max_iter);
 }
 catch (const std::exception& error)
  {
   oomph_info << "Unexpected advection-diffusion Belos exception: "
              << error.what() << std::endl;
#ifdef OOMPH_HAS_MPI
   // A rank-local exception may occur while another rank remains inside a
   // solver or Tpetra collective. Do not attempt a recovery reduction.
   if (communicator_pt->nproc() > 1)
   {
    MPI_Abort(communicator_pt->mpi_comm(), 1);
    return false;
   }
#endif
   local_success = false;
 }

 return collective_test_result(local_success, communicator_pt, test_name);
}

//=======================================================================
/// Run every appropriate preconditioner for one Belos algorithm.
///
/// The identity baseline and all seven Ifpack2 configurations are run for
/// GMRES and BiCGStab. CG deliberately runs only the identity and diagonal
/// configurations because the other preconditioners are not generally
/// compatible with preconditioned CG. All configurations are run even if an
/// earlier configuration fails, preserving the diagnostic value of the
/// iteration-count report. In particular, the unchanged Richardson
/// configuration is retained for BiCGStab even if its behaviour on this
/// nonsymmetric problem is non-convergent. That documented outcome is
/// reported and checked independently rather than hidden.
/// Returns true if every configuration passed or matched its documented
/// expected behaviour; false otherwise.
//=======================================================================
bool test_advection_diffusion_solver_configurations(
 const SolverKind& solver_kind,
 const OomphCommunicator* communicator_pt)
{
 bool passed = true;
 bool current_result =
  test_advection_diffusion_solver_configuration(
   solver_kind,
   Default_identity_preconditioner, communicator_pt);
 if (!current_result)
  {
   passed = false;
  }

 current_result =
  test_advection_diffusion_solver_configuration(
   solver_kind,
   Ifpack2_Diagonal_preconditioner, communicator_pt);
 if (!current_result)
  {
   passed = false;
  }

 if (solver_kind != CG_solver)
 {
  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind, Ifpack2_Richardson_preconditioner, communicator_pt);
  if (!current_result)
   {
    passed = false;
   }

  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind, Ifpack2_Jacobi_preconditioner, communicator_pt);
  if (!current_result)
   {
    passed = false;
   }

  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind,
    Ifpack2_Forward_Gauss_Seidel_preconditioner,
    communicator_pt);
  if (!current_result)
   {
    passed = false;
   }

  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind,
    Ifpack2_Symmetric_Gauss_Seidel_preconditioner,
    communicator_pt);
  if (!current_result)
   {
    passed = false;
   }

  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind, Ifpack2_RILUK_preconditioner, communicator_pt);
  if (!current_result)
   {
    passed = false;
   }

  current_result =
   test_advection_diffusion_solver_configuration(
    solver_kind, Ifpack2_ILUT_preconditioner, communicator_pt);
  if (!current_result)
   {
    passed = false;
   }
 }

 return passed;
}


//=======================================================================
/// Check collective rejection of an invalid global matrix column.
///
/// The matrix is built with one column index equal to the global number of
/// rows. Since valid global column indices range from zero to one less than
/// that number, the inserted index is invalid. For a parallel run, only
/// rank one inserts this invalid index; all other ranks construct valid
/// matrix rows. In a serial run, rank zero performs the injection so that
/// the negative test remains meaningful without MPI.
///
/// The test expects every process to receive an OomphLibError from the
/// solver, including processes whose local matrix data is valid. It then
/// uses an MPI reduction to verify that every process observed the expected
/// rejection, rather than allowing a rank that did not detect the error to
/// proceed into Tpetra assembly.
///
/// Returns true for passed test (i.e. solve throws!); false for failure.
//=======================================================================
bool test_invalid_column(const OomphCommunicator* communicator_pt)
{
 unsigned first_row = 0;
 unsigned local_row_count = 0;
 unsigned global_row_count = 0;
 build_layout(Uneven_blocks,
              communicator_pt,
              first_row,
              local_row_count,
              global_row_count);


 // Create the distribution for the layout just crated
 LinearAlgebraDistribution distribution(
  communicator_pt, first_row, local_row_count, global_row_count);

 // Setup matrix and rhs
 CRDoubleMatrix matrix;
 DoubleVector rhs;
 unsigned invalid_column_rank = 0;
 if (communicator_pt->nproc() > 1)
  {
   invalid_column_rank = 1;
  }
 const bool insert_invalid_column =
  static_cast<unsigned>(communicator_pt->my_rank()) == invalid_column_rank;
 build_validation_matrix(&distribution,
                         global_row_count,
                         insert_invalid_column,
                         matrix,
                         rhs);
 DoubleVector result;
 TrilinosBelosSolver solver;

 // This solve should fail so we expect it to throw
 bool local_success = false;
 try
  {
   solver.solve(&matrix, rhs, result);
  }
 catch (const OomphLibError&)
  {
   local_success = true;
  }
  
 // Reconcile outcome between processors
 return collective_test_result(
  local_success, communicator_pt, "collective invalid-column rejection");
}


//=======================================================================
/// Check collective rejection of mismatched matrix and vector distributions.
///
/// The matrix uses the uneven row layout while the right-hand side uses the
/// even row layout. Both layouts contain the same global number of
/// equations, but they assign different local row ranges to at least one
/// process. The solver must reject this mismatch before constructing
/// incompatible Tpetra maps. As for the invalid-column test, every process
/// must observe the expected OomphLibError and the result is checked
/// collectively.
///
/// Returns true for passed test (i.e. solve throws!); false for failure.
//=======================================================================
bool test_mismatched_distribution(
 const OomphCommunicator* communicator_pt)
{
 unsigned matrix_first_row = 0;
 unsigned matrix_local_row_count = 0;
 unsigned matrix_global_row_count = 0;
 build_layout(Uneven_blocks,
              communicator_pt,
              matrix_first_row,
              matrix_local_row_count,
              matrix_global_row_count);

 // Create the matrix distribution according to the uneven layout
 LinearAlgebraDistribution matrix_distribution(
  communicator_pt,
  matrix_first_row,
  matrix_local_row_count,
  matrix_global_row_count);

 unsigned rhs_first_row = 0;
 unsigned rhs_local_row_count = 0;
 unsigned rhs_global_row_count = 0;
 build_layout(Even_blocks,
              communicator_pt,
              rhs_first_row,
              rhs_local_row_count,
              rhs_global_row_count);

 // Create rhs distribution according to even layout -- the clash should
 // be detected!
 LinearAlgebraDistribution rhs_distribution(communicator_pt,
                                            rhs_first_row,
                                            rhs_local_row_count,
                                            rhs_global_row_count);

 // The validation matrix builder automatically sets up a consistent rhs
 // but we're deliberately ignoring it and using our own whose layout
 // is inconsistent!
 CRDoubleMatrix matrix;
 DoubleVector unused_rhs;
 build_validation_matrix(&matrix_distribution,
                         matrix_global_row_count,
                         false,
                         matrix,
                         unused_rhs);

 // Get ready to solve
 DoubleVector rhs;
 rhs.build(&rhs_distribution, 0.0);
 DoubleVector result;
 TrilinosBelosSolver solver;

 // Note: we expect this solve to fail, so the solver should
 // throw!
 bool local_success = false;
 try
  {
   solver.solve(&matrix, rhs, result);
  }
 catch (const OomphLibError&)
  {
   local_success = true;
  }

 // Reconcile outcome between processors
 return collective_test_result(
  local_success, communicator_pt, "collective distribution rejection");
}


} // namespace BelosTester


//===start_of_main========================================================
/// Test distributed Tpetra/Belos GMRES, CG and BiCGStab on shared
/// advection-diffusion problems.
///
/// The test is run with one, two, three and four MPI processes by the
/// accompanying validation script. GMRES and BiCGStab apply the identity
/// preconditioner and every supported Ifpack2 configuration to the same
/// nonsymmetric fixed 20 by 20 problem with 400 unknowns. CG applies only
/// the identity and diagonal preconditioners to the corresponding
/// zero-advection SPD problem. The matrix and right-hand side represent the
/// same global problem for every process count, while the contiguous row
/// ownership changes with the MPI distribution.
///
/// In PARANOID builds, after the successful solves, the test also checks
/// collective rejection of an invalid global matrix column and of a
/// matrix/right-hand-side distribution mismatch. These negative tests are
/// included because an exception detected on only one process must not allow
/// the remaining processes to enter a later Tpetra collective independently.
/// The defensive input validation they exercise is not part of the
/// non-PARANOID contract, so the negative tests are omitted there.
//===start_of_main========================================================
int main(int argc, char* argv[])
{

 // Setup MPI
 MPI_Helpers::init(argc, argv, true);
 const OomphCommunicator* communicator_pt = MPI_Helpers::communicator_pt();
 LinearAlgebraDistribution::Suppress_warning_about_zero_row_distribution =
  true;


 
#ifdef OOMPH_HAS_MPI
 // Only provide output on root processor
 MPIOutputModifier* output_mod_pt =
  dynamic_cast<MPIOutputModifier*>(oomph_info.output_modifier_pt());
 output_mod_pt->restrict_output_to_single_processor();
#endif


 // Loop over all the test:
 bool test_passed = true;
 try
  {
   test_passed =
    BelosTester::test_advection_diffusion_solver_configurations(
     BelosTester::GMRES_solver, communicator_pt);
   bool current_solver_result =
    BelosTester::test_advection_diffusion_solver_configurations(
     BelosTester::BiCGStab_solver, communicator_pt);
   if (!current_solver_result)
   {
    test_passed = false;
   }
   current_solver_result =
    BelosTester::test_advection_diffusion_solver_configurations(
     BelosTester::CG_solver, communicator_pt);
   if (!current_solver_result)
   {
    test_passed = false;
   }
#ifdef PARANOID
   // These tests exercise defensive validation, which is enabled only in
   // PARANOID builds. The successful advection-diffusion solves remain active
   // in every build configuration.
   if (test_passed)
    {
     test_passed = BelosTester::test_invalid_column(communicator_pt);
    }
   if (test_passed && communicator_pt->nproc() >= 2)
    {
     test_passed =
      BelosTester::test_mismatched_distribution(communicator_pt);
    }
#endif
  }
 catch (const std::exception& error)
  {
   oomph_info << "Distributed Belos test exception: " << error.what()
              << std::endl;
#ifdef OOMPH_HAS_MPI
   // An unexpected exception may leave another rank inside a solver or
   // Tpetra collective. In a genuinely distributed run, terminate the MPI
   // job rather than attempting a recovery reduction.
   if (communicator_pt->nproc() > 1)
    {
     MPI_Abort(communicator_pt->mpi_comm(), 1);
     return 1;
    }
#endif
   test_passed = false;
  }

 // Tell us what you found!
 if (!test_passed)
  {
   oomph_info << "Test for distributed belos Krylov solvers failed"
              << std::endl;
   MPI_Helpers::finalize();
   return 1;
  }
 
 oomph_info << "Test for distributed belos Krylov solvers passed"
            << std::endl;
 MPI_Helpers::finalize();
 
 return 0;
}
