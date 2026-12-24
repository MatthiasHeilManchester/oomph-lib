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
#include <sstream>
#include <string>

#include "generic.h"

using namespace oomph;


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
/// Enumerate the row layouts exercised by the distributed solve test.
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
/// Enumerate the oomph-lib preconditioner configurations exercised by the
/// Belos solve test. The default configuration deliberately uses the
/// inherited static identity preconditioner; an explicitly selected identity
/// preconditioner is not a separate test case.
//=======================================================================
enum PreconditionerKind
{
 Default_identity_preconditioner,
 Diagonal_preconditioner,
 Lumped_preconditioner
};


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
/// Build the distributed matrix and right-hand side used by the test.
///
/// The matrix is the global tridiagonal matrix with a prescribed diagonal
/// entry and neighbouring off-diagonal entries equal to minus one. The
/// column indices stored in CRDoubleMatrix are global equation numbers,
/// rather than indices relative to the local row block. Thus rows at a
/// process boundary contain an off-process column reference, which tests
/// the transfer of remote couplings into Tpetra.
///
/// The right-hand side is formed by applying this matrix to the known
/// global solution x_i = i+1. A successful solve must therefore reproduce
/// that value on every locally owning process. The optional diagonal value is
/// used by the setup-lifecycle test to ensure that an explicitly reset
/// preconditioner is applied to the changed matrix.
///
/// When invalid_column is true, the first local row is instead given a
/// column index equal to the global row count. This is one past the largest
/// valid global column index and is used to verify that the solver rejects
/// invalid matrix input before entering Tpetra's collective assembly. The
/// caller controls this flag independently on each process, allowing the
/// invalid-column test to inject the error on exactly one rank while all
/// other ranks provide valid matrix data.
//=======================================================================
void build_matrix(const LinearAlgebraDistribution* distribution_pt,
                  const unsigned& global_row_count,
                  const bool& invalid_column,
                  CRDoubleMatrix& matrix,
                  DoubleVector& rhs,
                  const double& diagonal_value = 4.0)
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
     values.push_back(diagonal_value);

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
   double rhs_value = diagonal_value * static_cast<double>(global_row + 1);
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
/// Check the solution, its distribution and the original-system residual.
///
/// The known solution x_i=i+1 is independent of the preconditioner. The
/// residual is recomputed through the original CRDoubleMatrix rather than
/// using Belos' convergence status alone.
/// Returns true for passed test; false for failure.
//=======================================================================
bool check_solver_result(CRDoubleMatrix& matrix,
                         const DoubleVector& rhs,
                         const DoubleVector& result,
                         const LinearAlgebraDistribution& distribution,
                         const TrilinosBelosSolver& solver)
{
 bool passed = true;
 if (!solver.converged() ||
     !std::isfinite(solver.achieved_residual()) ||
     solver.achieved_residual() > 1.0e-10)
  {
   passed = false;
  }

 if (!result.built() || result.distribution_pt() == 0)
  {
   passed = false;
  }
 else
  {
   if (*result.distribution_pt() != distribution ||
       result.nrow() != distribution.nrow() ||
       result.nrow_local() != distribution.nrow_local())
    {
     passed = false;
    }

   // Was the solve sufficiently accurate at every locally owned row?
   for (unsigned local_row = 0; local_row < distribution.nrow_local();
        ++local_row)
    {
     const unsigned global_row = distribution.first_row() + local_row;
     const double error =
      std::fabs(result.values_pt()[local_row] -
                static_cast<double>(global_row + 1));
     if (error > 1.0e-9)
      {
       passed = false;
      }
    }
  }

 // Independently compute ||b-Ax||/||b|| for the original system.
 DoubleVector residual;
 matrix.residual(result, rhs, residual);
 const double residual_norm = residual.norm();
 const double rhs_norm = rhs.norm();
 double relative_residual = residual_norm;
 if (rhs_norm != 0.0)
  {
   relative_residual = residual_norm / rhs_norm;
  }
 if (!std::isfinite(relative_residual) || relative_residual > 1.0e-10)
  {
   passed = false;
  }

 return passed;
}


//=======================================================================
/// Solve one valid distributed system and verify the result on each owner.
///
/// The test checks three independent aspects of the successful solve:
///
/// - Belos reports convergence.
/// - The residual reported by the oomph-lib solver is sufficiently small.
/// - An independently recomputed original-system residual is sufficiently
///   small.
/// - Every locally stored solution value agrees with the known global
///   solution x_i = i+1, using the local-to-global row offset to identify
///   the expected value.
///
/// The final check is deliberately performed on every owning process. It
/// therefore verifies not only the global Krylov solve but also the
/// transfer of the locally owned entries from Tpetra back into the
/// oomph-lib DoubleVector.
///
/// Returns true for passed test; false for failure.
//=======================================================================
bool test_solver_for_valid_layout(const RowLayout& layout,
                                  const OomphCommunicator* communicator_pt,
                                  const PreconditionerKind& preconditioner_kind,
                                  const std::string& test_name)
{
 unsigned first_row = 0;
 unsigned local_row_count = 0;
 unsigned global_row_count = 0;
 build_layout(layout,
              communicator_pt,
              first_row,
              local_row_count,
              global_row_count);

 // Create distribution from the layout just produced
 LinearAlgebraDistribution distribution(
  communicator_pt, first_row, local_row_count, global_row_count);

 // Setup matrix and rhs
 CRDoubleMatrix matrix;
 DoubleVector rhs;
 build_matrix(&distribution, global_row_count, false, matrix, rhs);

 // Get ready to solve
 DoubleVector result;
 TrilinosBelosSolver solver;
 solver.tolerance() = 1.0e-12;
 solver.max_iter() = 20;
 MatrixBasedDiagPreconditioner diagonal_preconditioner;
 MatrixBasedLumpedPreconditioner<CRDoubleMatrix> lumped_preconditioner;
 if (preconditioner_kind == Diagonal_preconditioner)
  {
   solver.preconditioner_pt() = &diagonal_preconditioner;
  }
 else if (preconditioner_kind == Lumped_preconditioner)
  {
   solver.preconditioner_pt() = &lumped_preconditioner;
  }

 // This solve is supposed to work, so it shouldn't throw!
 bool local_success = true;
 try
  {
   solver.solve(&matrix, rhs, result);
   local_success =
    check_solver_result(matrix, rhs, result, distribution, solver);
  }
 // If there's something to catch, we've failed miserably even though
 // we shouldn't have.
 catch (const std::exception& error)
  {
   local_success = false;
   oomph_info << "Unexpected distributed Belos exception: " << error.what()
              << std::endl;
  }

 // Reconcile test outcome between processors
 return collective_test_result(local_success, communicator_pt, test_name);
}


//=======================================================================
/// Exercise representative preconditioner setup and adapter lifetimes.
///
/// The first solve uses automatic setup. The unchanged matrix is then solved
/// again, followed by a solve with automatic setup disabled after an explicit
/// setup. Finally, a changed matrix is explicitly supplied to the same
/// preconditioner before the solve. Each call constructs a fresh Belos
/// problem and adapter, while the oomph-lib preconditioner remains
/// caller-owned throughout.
/// Returns true for passed test; false for failure.
//=======================================================================
bool test_preconditioner_setup_lifecycle(
 const OomphCommunicator* communicator_pt)
{
 unsigned first_row = 0;
 unsigned local_row_count = 0;
 unsigned global_row_count = 0;
 build_layout(Uneven_blocks,
              communicator_pt,
              first_row,
              local_row_count,
              global_row_count);

 LinearAlgebraDistribution distribution(
  communicator_pt, first_row, local_row_count, global_row_count);

 CRDoubleMatrix matrix;
 DoubleVector rhs;
 build_matrix(&distribution, global_row_count, false, matrix, rhs);

 MatrixBasedDiagPreconditioner diagonal_preconditioner;
 TrilinosBelosSolver solver;
 solver.tolerance() = 1.0e-12;
 solver.max_iter() = 20;
 solver.preconditioner_pt() = &diagonal_preconditioner;

 bool local_success = true;
 try
  {
   // Automatic setup is enabled by default.
   DoubleVector result;
   solver.solve(&matrix, rhs, result);
   if (!check_solver_result(matrix, rhs, result, distribution, solver))
    {
     local_success = false;
    }

   // A repeated solve with the unchanged matrix must replace the temporary
   // Tpetra problem and adapter without retaining stale state.
   DoubleVector repeated_result;
   solver.solve(&matrix, rhs, repeated_result);
   if (!check_solver_result(
        matrix, rhs, repeated_result, distribution, solver))
    {
     local_success = false;
    }

   // With automatic setup disabled, the caller explicitly prepares the
   // non-owning preconditioner before the solve.
   solver.disable_setup_preconditioner_before_solve();
   solver.preconditioner_pt()->setup(&matrix);
   DoubleVector manually_setup_result;
   solver.solve(&matrix, rhs, manually_setup_result);
   if (!check_solver_result(
        matrix, rhs, manually_setup_result, distribution, solver))
    {
     local_success = false;
    }

   // Rebuild the matrix with a different diagonal and explicitly reset the
   // preconditioner. This verifies that a new adapter uses the new
   // preconditioner state when automatic setup remains disabled.
   CRDoubleMatrix changed_matrix;
   DoubleVector changed_rhs;
   build_matrix(&distribution,
                global_row_count,
                false,
                changed_matrix,
                changed_rhs,
                5.0);
   solver.preconditioner_pt()->setup(&changed_matrix);
   DoubleVector changed_result;
   solver.solve(&changed_matrix, changed_rhs, changed_result);
   if (!check_solver_result(
        changed_matrix, changed_rhs, changed_result, distribution, solver))
    {
     local_success = false;
    }
  }
 catch (const std::exception& error)
  {
   local_success = false;
   oomph_info << "Unexpected setup-lifecycle exception: " << error.what()
              << std::endl;
  }

 return collective_test_result(
  local_success, communicator_pt, "Belos preconditioner setup lifecycle");
}


//=======================================================================
/// Run one row-layout test with all supported Belos preconditioner choices.
///
/// The first case uses the solver's default static identity preconditioner.
/// The other two cases select the matrix-based diagonal and lumped
/// preconditioners through the inherited non-owning pointer interface.
/// Returns true for passed test; false for failure.
//=======================================================================
bool test_solver_configurations_for_layout(
 const RowLayout& layout,
 const OomphCommunicator* communicator_pt,
 const std::string& layout_test_name)
{
 std::string test_name = layout_test_name;
 test_name += " with default identity preconditioner";
 bool passed = test_solver_for_valid_layout(layout,
                                            communicator_pt,
                                            Default_identity_preconditioner,
                                            test_name);

 if (passed)
  {
   test_name = layout_test_name;
   test_name += " with diagonal preconditioner";
   passed = test_solver_for_valid_layout(
    layout, communicator_pt, Diagonal_preconditioner, test_name);
  }

 if (passed)
  {
   test_name = layout_test_name;
   test_name += " with lumped preconditioner";
   passed = test_solver_for_valid_layout(
    layout, communicator_pt, Lumped_preconditioner, test_name);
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
 build_matrix(&distribution,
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

 // Our build_matrix function automatically sets up a consistent rhs
 // but we're deliberately ignoring it and using our own whose layout
 // is inconsistent!
 CRDoubleMatrix matrix;
 DoubleVector unused_rhs;
 build_matrix(&matrix_distribution,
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


//===start_of_main========================================================
/// Test distributed, right-preconditioned Tpetra/Belos GMRES.
///
/// The test is run with one, two, three and four MPI processes by the
/// accompanying validation script. Each row layout is exercised with the
/// default identity, diagonal and lumped preconditioners. With one process
/// the uneven layout checks the serial path. With multiple processes the
/// tests additionally cover even and uneven non-zero row layouts, leading
/// and trailing zero-row ranks, and, with at least three processes, an
/// interior zero-row rank.
///
/// A focused setup-lifecycle test also covers repeated solves, automatic
/// setup, caller-managed setup and explicit setup after a matrix change.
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
   test_passed = test_solver_configurations_for_layout(
    Uneven_blocks, communicator_pt, "uneven distributed solve");

   if (test_passed)
    {
     test_passed = test_solver_configurations_for_layout(
      Even_blocks, communicator_pt, "even distributed solve");
    }
   
   if (test_passed && communicator_pt->nproc() >= 2)
    {
     test_passed = test_solver_configurations_for_layout(
      Leading_empty_block, communicator_pt, "leading zero-row solve");
    }
   if (test_passed && communicator_pt->nproc() >= 2)
    {
     test_passed = test_solver_configurations_for_layout(
      Trailing_empty_block, communicator_pt, "trailing zero-row solve");
    }
   if (test_passed && communicator_pt->nproc() >= 3)
    {
     test_passed = test_solver_configurations_for_layout(
      Interior_empty_block, communicator_pt, "interior zero-row solve");
    }
   if (test_passed)
    {
     test_passed = test_preconditioner_setup_lifecycle(communicator_pt);
    }
#ifdef PARANOID
   // These tests exercise defensive validation, which is enabled only in
   // PARANOID builds. Valid distributed solves above remain active in every
   // build configuration.
   if (test_passed)
    {
     test_passed = test_invalid_column(communicator_pt);
    }
   if (test_passed && communicator_pt->nproc() >= 2)
    {
     test_passed = test_mismatched_distribution(communicator_pt);
    }
#endif
  }
 catch (const std::exception& error)
  {
   oomph_info << "Distributed Belos test exception: " << error.what()
              << std::endl;
   test_passed = false;
  }

 // Tell us what you found!
 if (!test_passed)
  {
   oomph_info << "Test for distributed belos gmres failed" << std::endl;
   MPI_Helpers::finalize();
   return 1;
  }
 
 oomph_info << "Test for distributed belos gmres passed" << std::endl;
 MPI_Helpers::finalize();
 
 return 0;
}
