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
// LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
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
#include <stdexcept>
#include <string>
#include <vector>

#include "generic.h"

using namespace oomph;


//=======================================================================
/// Report whether all processors passed a test.
///
/// Every processor must call this function, including one on which the
/// local check failed. This keeps the test control flow identical on all
/// processors before the next distributed operation.
//=======================================================================
bool collective_test_result(const bool& local_result,
                            const OomphCommunicator* communicator_pt,
                            const std::string& test_name)
{
 // A distributed test is successful only if every process reports success.
 // Reducing the local failure flags makes a failure on one rank visible to
 // all ranks, so that every rank follows the same control flow before the
 // next matrix or vector collective is entered.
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
   // Only the ranks that detected a local problem print the detailed test
   // name. The reduction above still ensures that all ranks return the same
   // Boolean result.
   if (!local_result)
    {
     oomph_info << "Failed Tpetra matrix-vector product test: " << test_name
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   return false;
  }
 return true;
}


//=======================================================================
/// Compare an oomph-lib vector with expected locally owned values.
///
/// Comparing the complete LinearAlgebraDistribution as well as the values
/// checks the global size, local ownership, communicator and distribution
/// mode. The finite-value check is unconditional so that a NaN or infinity
/// cannot be accepted merely because it fails an ordinary floating-point
/// comparison.
/// Return true for pass; false for failure.
//=======================================================================
bool check_vector(const DoubleVector& vector,
                  const LinearAlgebraDistribution& expected_distribution,
                  const std::vector<double>& expected_values,
                  const double& tolerance)
{
 // This helper checks more than the numerical entries. A product is accepted
 // only when the output vector has been built, has the expected global and
 // local ownership pattern, and contains the expected locally owned values.
 // Thus a numerically plausible result on the wrong rank distribution cannot
 // make a test pass.
 bool passed = true;
 if (!vector.built())
  {
   passed = false;
  }
 else if (*vector.distribution_pt() != expected_distribution)
  {
   passed = false;
  }
 else if (vector.nrow_local() != expected_values.size())
  {
   passed = false;
  }
 else
  {
   // Check every locally owned value. The finite-value test is unconditional:
   // NaN and infinity must fail even though ordinary absolute-error
   // comparisons do not reliably reject them.
   for (unsigned local_index = 0; local_index < expected_values.size();
        ++local_index)
    {
     const double actual = vector.values_pt()[local_index];
     const double expected = expected_values[local_index];
     if (!std::isfinite(actual) || !std::isfinite(expected) ||
         std::fabs(actual - expected) > tolerance)
      {
       passed = false;
      }
    }
  }
 if (!passed)
  {
   // Print enough information to distinguish an unbuilt vector, a wrong
   // distribution, a wrong local length, and a wrong numerical result.
   if (!vector.built())
    {
     oomph_info << "Vector comparison failed: vector is not built."
                << std::endl;
    }
   else
    {
     oomph_info << "Vector comparison failed on rank "
                << vector.distribution_pt()->communicator_pt()->my_rank()
                << ". built=" << vector.built()
                << " local size=" << vector.nrow_local()
                << " expected local size=" << expected_values.size()
                << std::endl;
     oomph_info << "Actual distribution: nrow=" << vector.nrow()
                << " first=" << vector.distribution_pt()->first_row()
                << " local=" << vector.nrow_local()
                << " distributed=" << vector.distributed() << std::endl;
     oomph_info << "Expected distribution: nrow="
                << expected_distribution.nrow()
                << " first=" << expected_distribution.first_row()
                << " local=" << expected_distribution.nrow_local()
                << " distributed=" << expected_distribution.distributed()
                << std::endl;
     oomph_info << "Actual values:";
     for (unsigned local_index = 0; local_index < vector.nrow_local();
          ++local_index)
      {
       oomph_info << " " << vector.values_pt()[local_index];
      }
     oomph_info << std::endl << "Expected values:";
     for (unsigned local_index = 0; local_index < expected_values.size();
          ++local_index)
      {
       oomph_info << " " << expected_values[local_index];
      }
     oomph_info << std::endl;
    }
  }
 return passed;
}


//=======================================================================
/// Fill a vector with its globally indexed reference values.
///
/// The value at global index i is i+1. The global indexing is deliberate:
/// it makes the expected result independent of the local ownership pattern
/// and exposes errors in transfer of off-process Tpetra vector entries.
//=======================================================================
void fill_global_values(DoubleVector& vector)
{
 // Use the global index rather than the local index alone. Every process
 // therefore contributes the same globally defined vector x_i=i+1,
 // regardless of which part of the vector it owns.
 const unsigned first_row = vector.distribution_pt()->first_row();
 for (unsigned local_index = 0; local_index < vector.nrow_local();
      ++local_index)
  {
   vector.values_pt()[local_index] =
    static_cast<double>(first_row + local_index + 1);
  }
}


//=======================================================================
/// Return the local values expected from the distributed reference matrix.
///
/// The matrix has two entries in row r:
///
///   (r,(r+1) mod 7) = r+1
///   (r,(r+3) mod 7) = -0.5
///
/// The first term and the second term intentionally use columns that need
/// not be owned by the process storing row r.
//=======================================================================
std::vector<double> expected_distributed_product(
 const LinearAlgebraDistribution& row_distribution,
 const unsigned& ncol,
 const double& value_offset)
{
 // Compute the reference product directly from the mathematical definition
 // of the test matrix. This intentionally does not use Tpetra or the
 // oomph-lib matrix classes, so it remains an independent oracle for the
 // distributed normal product.
 std::vector<double> expected(row_distribution.nrow_local(), 0.0);
 const unsigned first_row = row_distribution.first_row();
 for (unsigned local_row = 0; local_row < row_distribution.nrow_local();
      ++local_row)
  {
   const unsigned global_row = first_row + local_row;
   const unsigned first_column = (global_row + 1) % ncol;
   const unsigned second_column = (global_row + 3) % ncol;
   const double first_value = static_cast<double>(global_row + 1) +
    value_offset;
   const double second_value = -0.5 + value_offset;
   expected[local_row] =
    first_value * static_cast<double>(first_column + 1) +
    second_value * static_cast<double>(second_column + 1);
  }
 return expected;
}


//=======================================================================
/// Return local values expected from the transpose of the reference matrix.
///
/// The input vector has value r+1 at global row r. Each process computes the
/// result for its owned columns, while the expected value is assembled from
/// all global rows. This independently verifies Tpetra's transpose
/// communication rather than checking only the locally stored contributions.
//=======================================================================
std::vector<double> expected_distributed_transpose(
 const LinearAlgebraDistribution& column_distribution,
 const unsigned& nrow,
 const unsigned& ncol,
 const double& value_offset)
{
 // Assemble each expected output column by scanning all global matrix rows.
 // This is deliberately a global calculation: it verifies that a transpose
 // product includes contributions from rows owned by other processes, rather
 // than merely checking the contributions that happen to be local.
 std::vector<double> expected(column_distribution.nrow_local(), 0.0);
 const unsigned first_column = column_distribution.first_row();
 for (unsigned local_column = 0;
      local_column < column_distribution.nrow_local();
      ++local_column)
  {
   const unsigned global_column = first_column + local_column;
   double result = 0.0;
   for (unsigned global_row = 0; global_row < nrow; ++global_row)
    {
     const unsigned first_matrix_column = (global_row + 1) % ncol;
     const unsigned second_matrix_column = (global_row + 3) % ncol;
     if (first_matrix_column == global_column)
      {
       result += (static_cast<double>(global_row + 1) + value_offset) *
        static_cast<double>(global_row + 1);
      }
     if (second_matrix_column == global_column)
      {
       result += (-0.5 + value_offset) *
        static_cast<double>(global_row + 1);
      }
    }
   expected[local_column] = result;
  }
 return expected;
}


//=======================================================================
/// Construct a row distribution with uneven ownership and zero-row ranks.
///
/// For two processes the first process owns no rows. For three processes the
/// middle process owns no rows. For four or more processes, ownership is
/// 1,2,0,3,0,0,... . The total number of rows remains positive and all
/// nonempty ownership intervals are contiguous in global row numbering.
//=======================================================================
void build_distributed_row_distribution(
 const OomphCommunicator* communicator_pt,
 LinearAlgebraDistribution& row_distribution,
 unsigned& global_row_count)
{
 // Choose ownership patterns that exercise the important edge cases:
 // one process may own all rows, some processes may own zero rows, and the
 // nonzero ownership intervals may be uneven. The global rows remain
 // rank-ordered and contiguous after the prefix sum below.
 const unsigned nproc = static_cast<unsigned>(communicator_pt->nproc());
 const unsigned rank = static_cast<unsigned>(communicator_pt->my_rank());
 unsigned local_row_count = 0;

 if (nproc == 1)
  {
   local_row_count = 4;
  }
 else if (nproc == 2)
  {
   if (rank == 1)
    {
     local_row_count = 4;
    }
  }
 else if (nproc == 3)
  {
   if (rank == 0)
    {
     local_row_count = 1;
    }
   else if (rank == 2)
    {
     local_row_count = 3;
    }
  }
 else
  {
   if (rank == 0)
    {
     local_row_count = 1;
    }
   else if (rank == 1)
    {
     local_row_count = 2;
    }
   else if (rank == 3)
    {
     local_row_count = 3;
    }
  }

 unsigned first_row = 0;
#ifdef OOMPH_HAS_MPI
 if (!communicator_pt->serial_communicator())
  {
   // MPI_Exscan supplies the first global row owned by this rank. It is
   // defined for a zero local count as well, which is essential for the
   // zero-row-rank cases. MPI_Allreduce independently computes the common
   // global row count seen by every rank.
   MPI_Exscan(&local_row_count,
              &first_row,
              1,
              MPI_UNSIGNED,
              MPI_SUM,
              communicator_pt->mpi_comm());
   if (rank == 0)
    {
     first_row = 0;
    }
   MPI_Allreduce(&local_row_count,
                 &global_row_count,
                 1,
                 MPI_UNSIGNED,
                 MPI_SUM,
                 communicator_pt->mpi_comm());
  }
 else
#endif
  {
    // In a serial communicator there is no MPI collective to perform. The
    // sole process owns the complete locally replicated distribution.
   first_row = 0;
   global_row_count = local_row_count;
  }

 row_distribution.build(
  communicator_pt, first_row, local_row_count, global_row_count);
}


//=======================================================================
/// Build one of the distributed CRDoubleMatrix representations.
///
/// The empty representation has no stored entries. The explicit-zero
/// representation stores the same two column references in every row but
/// gives them zero values. The nonzero representation supplies the reference
/// matrix used for all independent product checks.
//=======================================================================
enum MatrixKind
{
 No_stored_entries,
 Explicit_zero_entries,
 Nonzero_entries
};


//=======================================================================
/// Build a distributed matrix of the requested representation.
///
/// The row pattern is identical for all three MatrixKind values. The
/// No_stored_entries case contains no CSR entries at all; the
/// Explicit_zero_entries case stores two zero-valued entries in every row;
/// and the Nonzero_entries case stores the nonzero reference coefficients.
/// Keeping the dimensions and row structure the same lets the tests compare
/// mathematically equivalent zero matrices without relying on Tpetra's
/// internal sparse-storage choices.
//=======================================================================
void build_distributed_matrix(const MatrixKind& kind,
                              const LinearAlgebraDistribution& row_distribution,
                              const unsigned& ncol,
                              CRDoubleMatrix& matrix)
{
 Vector<double> values;
 Vector<int> column_index;
 Vector<int> row_start(row_distribution.nrow_local() + 1);
 row_start[0] = 0;

 for (unsigned local_row = 0; local_row < row_distribution.nrow_local();
      ++local_row)
  {
   // The column indices are global. They deliberately refer to columns
   // (r+1) mod ncol and (r+3) mod ncol, which need not be owned by the rank
   // that owns row r. This is what makes the subsequent Tpetra apply test
   // off-process column communication.
   const unsigned global_row =
    row_distribution.first_row() + local_row;
   if (kind != No_stored_entries)
    {
     column_index.push_back(static_cast<int>((global_row + 1) % ncol));
     column_index.push_back(static_cast<int>((global_row + 3) % ncol));

     if (kind == Explicit_zero_entries)
      {
       values.push_back(0.0);
       values.push_back(0.0);
      }
     else
      {
       values.push_back(static_cast<double>(global_row + 1));
       values.push_back(-0.5);
      }
    }
   row_start[local_row + 1] = static_cast<int>(values.size());
  }

 matrix.build(&row_distribution, ncol, values, column_index, row_start);
}


//=======================================================================
/// Exercise CRDoubleMatrix, CCDoubleMatrix and the non-distributed
/// MatrixVectorProduct fallback with a small rectangular serial matrix.
/// Return true for pass; false for failure.
//=======================================================================
bool test_serial_matrix_products(const OomphCommunicator* communicator_pt)
{
 // This function tests the native serial matrix implementations and the
 // MatrixVectorProduct wrapper without requiring MPI initialization. The
 // reference matrix is a 3-by-4 rectangular operator and x=(1,2,3,4), so
 // the independently calculated CR result is (4,18,39).
 const unsigned nrow = 3;
 const unsigned ncol = 4;
 LinearAlgebraDistribution row_distribution(
  communicator_pt, nrow, false);
 LinearAlgebraDistribution column_distribution(
  communicator_pt, ncol, false);

 Vector<double> values;
 values.push_back(2.0);
 values.push_back(1.0);
 values.push_back(3.0);
 values.push_back(4.0);
 values.push_back(5.0);
 values.push_back(6.0);
 Vector<int> column_index;
 column_index.push_back(0);
 column_index.push_back(1);
 column_index.push_back(1);
 column_index.push_back(2);
 column_index.push_back(2);
 column_index.push_back(3);
 Vector<int> row_start(4);
 row_start[0] = 0;
 row_start[1] = 2;
 row_start[2] = 4;
 row_start[3] = 6;

 CRDoubleMatrix matrix(
  &row_distribution, ncol, values, column_index, row_start);
 DoubleVector x(&column_distribution, 0.0);
 fill_global_values(x);
 std::vector<double> expected;
 expected.push_back(4.0);
 expected.push_back(18.0);
 expected.push_back(39.0);

 // An unbuilt output vector must be allocated by CRDoubleMatrix::multiply()
 // and must contain the expected nonzero product.
 DoubleVector y;
 matrix.multiply(x, y);
 bool passed = check_vector(y, row_distribution, expected, 1.0e-12);

 // A prebuilt output vector is initialized to 17 deliberately. The product
 // must overwrite it rather than accumulate onto or retain the old values.
 DoubleVector prebuilt_y(&row_distribution, 17.0);
 matrix.multiply(x, prebuilt_y);
 passed = check_vector(prebuilt_y, row_distribution, expected, 1.0e-12) &&
  passed;

 // MatrixVectorProduct is tested separately from direct CR multiplication.
 // In this serial configuration it uses the native fallback, but the public
 // setup/multiply interface must produce the same mathematical result.
 MatrixVectorProduct matrix_vector_product;
 matrix_vector_product.setup(&matrix, &column_distribution);
 DoubleVector matrix_vector_product_y;
 matrix_vector_product.multiply(x, matrix_vector_product_y);
 passed = check_vector(matrix_vector_product_y,
                       row_distribution,
                       expected,
                       1.0e-12) &&
  passed;

 Vector<double> zero_values;
 Vector<int> zero_columns;
 Vector<int> zero_row_start(4);
 zero_row_start[0] = 0;
 zero_row_start[1] = 0;
 zero_row_start[2] = 0;
 zero_row_start[3] = 0;
 CRDoubleMatrix zero_matrix(
  &row_distribution, ncol, zero_values, zero_columns, zero_row_start);

 // A positive-dimensional matrix with nnz()==0 must act as the zero
 // operator. This checks that the implementation handles empty CSR storage
 // without confusing it with an invalid or zero-dimensional matrix.
 DoubleVector zero_result;
 zero_matrix.multiply(x, zero_result);
 std::vector<double> expected_zero(nrow, 0.0);
 passed = check_vector(
  zero_result, row_distribution, expected_zero, 1.0e-12) &&
  passed;

 Vector<double> explicit_zero_values(6, 0.0);
 CRDoubleMatrix explicit_zero_matrix(&row_distribution,
                                     ncol,
                                     explicit_zero_values,
                                     column_index,
                                     row_start);

 // This matrix stores the same six structural entries as the nonzero matrix,
 // but every coefficient is zero. Its product must be identical to the
 // no-entry matrix, demonstrating that mathematical values take precedence
 // over the internal sparsity representation.
 DoubleVector explicit_zero_result;
 explicit_zero_matrix.multiply(x, explicit_zero_result);
 passed = check_vector(explicit_zero_result,
                       row_distribution,
                       expected_zero,
                       1.0e-12) &&
  passed;

 LinearAlgebraDistribution square_column_distribution(
  communicator_pt, nrow, false);
 DoubleVector square_x(&square_column_distribution, 0.0);
 fill_global_values(square_x);
 std::vector<double> expected_square;
 expected_square.push_back(4.0);
 expected_square.push_back(18.0);
 expected_square.push_back(23.0);

 Vector<double> cc_values;
 cc_values.push_back(2.0);
 cc_values.push_back(5.0);
 cc_values.push_back(1.0);
 cc_values.push_back(3.0);
 cc_values.push_back(4.0);
 cc_values.push_back(6.0);
 Vector<int> cc_row_index;
 cc_row_index.push_back(0);
 cc_row_index.push_back(2);
 cc_row_index.push_back(0);
 cc_row_index.push_back(1);
 cc_row_index.push_back(1);
 cc_row_index.push_back(2);
 Vector<int> cc_column_start;
 cc_column_start.push_back(0);
 cc_column_start.push_back(2);
 cc_column_start.push_back(4);
 cc_column_start.push_back(6);
 CCDoubleMatrix cc_matrix(
  cc_values, cc_row_index, cc_column_start, nrow, nrow);

 // Finally test the compressed-column implementation with a separate
 // 3-by-3 matrix and reference result (4,18,23). This confirms that the
 // serial test is not limited to compressed-row storage.
 DoubleVector cc_result;
 cc_matrix.multiply(square_x, cc_result);
 passed = check_vector(cc_result,
                       row_distribution,
                       expected_square,
                       1.0e-12) &&
  passed;

 return passed;
}


//=======================================================================
/// Exercise direct and cached Tpetra products for a nonzero distributed
/// rectangular matrix, including transpose products and cache replacement.
/// Return true for pass; false for failure.
//=======================================================================
bool test_distributed_nonzero_products(
 const OomphCommunicator* communicator_pt,
 const LinearAlgebraDistribution& row_distribution,
 const LinearAlgebraDistribution& column_distribution,
 const unsigned& nrow,
 const unsigned& ncol)
{
 // Build the nonzero rectangular reference operator. Row r contains
 // A(r,(r+1) mod ncol)=r+1 and A(r,(r+3) mod ncol)=-0.5. The expected
 // products below are evaluated independently from this definition.
 CRDoubleMatrix matrix;
 build_distributed_matrix(
  Nonzero_entries, row_distribution, ncol, matrix);

 DoubleVector x(&column_distribution, 0.0);
 fill_global_values(x);

 std::vector<double> expected =
  expected_distributed_product(row_distribution, ncol, 0.0);
 bool passed = true;

 // Direct multiplication into an unbuilt result checks per-call Tpetra
 // conversion, output construction, and the normal distributed product.
 DoubleVector direct_result;
 matrix.multiply(x, direct_result);
 passed = check_vector(
  direct_result, row_distribution, expected, 1.0e-12) &&
  passed;

 // Repeat direct multiplication with a prebuilt result containing 19. The
 // output must be overwritten and must retain the matrix row distribution.
 DoubleVector prebuilt_direct_result(&row_distribution, 19.0);
 matrix.multiply(x, prebuilt_direct_result);
 passed = check_vector(prebuilt_direct_result,
                       row_distribution,
                       expected,
                       1.0e-12) &&
  passed;

 // setup() must construct the cached Tpetra representation, and the first
 // cached multiply must agree with the independently calculated product.
 MatrixVectorProduct matrix_vector_product;
 matrix_vector_product.setup(&matrix, &column_distribution);
 DoubleVector cached_result;
 matrix_vector_product.multiply(x, cached_result);
 passed = check_vector(
  cached_result, row_distribution, expected, 1.0e-12) &&
  passed;

 // Apply the same cached matrix again with a vector whose values are doubled.
 // The expected result is doubled as well. A prebuilt output initialized to
 // -13 checks both cache reuse and replacement of old output values.
 DoubleVector doubled_x(&column_distribution, 0.0);
 fill_global_values(doubled_x);
 for (unsigned local_index = 0; local_index < doubled_x.nrow_local();
      ++local_index)
  {
   doubled_x.values_pt()[local_index] *= 2.0;
  }
 std::vector<double> expected_doubled = expected;
 for (unsigned local_index = 0; local_index < expected_doubled.size();
      ++local_index)
  {
   expected_doubled[local_index] *= 2.0;
  }
 DoubleVector repeated_result(&row_distribution, -13.0);
 matrix_vector_product.multiply(doubled_x, repeated_result);
 passed = check_vector(repeated_result,
                       row_distribution,
                       expected_doubled,
                       1.0e-12) &&
  passed;

 // Test the direct transpose operation. The result is distributed over
 // columns, and the independently assembled reference includes contributions
 // from every global row, including rows owned by other MPI processes.
 DoubleVector transpose_input(&row_distribution, 0.0);
 fill_global_values(transpose_input);
 std::vector<double> expected_transpose =
  expected_distributed_transpose(
   column_distribution, nrow, ncol, 0.0);
 DoubleVector transpose_result;
 matrix.multiply_transpose(transpose_input, transpose_result);
 passed = check_vector(transpose_result,
                       column_distribution,
                       expected_transpose,
                       1.0e-12) &&
  passed;

 // Apply the transpose through the cached MatrixVectorProduct as well. This
 // checks that the cached operator preserves both its domain/range maps and
 // its transpose communication path.
 DoubleVector cached_transpose_result;
 matrix_vector_product.multiply_transpose(
  transpose_input, cached_transpose_result);
 passed = check_vector(cached_transpose_result,
                       column_distribution,
                       expected_transpose,
                       1.0e-12) &&
  passed;

 // Replace the source matrix by a positive-dimensional matrix with the
 // same row and column distributions but no stored CSR entries. Repeating
 // setup() must discard the previous nonzero Tpetra operator, so the cached
 // normal product must now be the correctly distributed zero vector.
 build_distributed_matrix(
  No_stored_entries, row_distribution, ncol, matrix);
 matrix_vector_product.setup(&matrix, &column_distribution);
 const std::vector<double> expected_empty(
  row_distribution.nrow_local(), 0.0);
 DoubleVector empty_cache_result(&row_distribution, 23.0);
 matrix_vector_product.multiply(x, empty_cache_result);
 passed = check_vector(empty_cache_result,
                       row_distribution,
                       expected_empty,
                       1.0e-12) &&
  passed;

 // Restore the original nonzero matrix and set up again. A successful
 // product here proves that the cached zero representation was replaced and
 // that no stale entries from either earlier representation survive.
 build_distributed_matrix(
  Nonzero_entries, row_distribution, ncol, matrix);
 matrix_vector_product.setup(&matrix, &column_distribution);
 DoubleVector restored_cache_result(&row_distribution, -23.0);
 matrix_vector_product.multiply(x, restored_cache_result);
 passed = check_vector(restored_cache_result,
                       row_distribution,
                       expected,
                       1.0e-12) &&
  passed;

 // Change every locally stored matrix value after setup. The cached Tpetra
 // representation must continue to describe the old operator until setup()
 // is called explicitly again.
 for (unsigned local_entry = 0; local_entry < matrix.nnz(); ++local_entry)
  {
   matrix.value()[local_entry] += 1.0;
  }

 // The source matrix has changed, but setup() has not. The cached product
 // must therefore still equal the original reference product; this verifies
 // the documented cache lifecycle rather than silently rebuilding per call.
 DoubleVector unchanged_cache_result;
 matrix_vector_product.multiply(x, unchanged_cache_result);
 passed = check_vector(unchanged_cache_result,
                       row_distribution,
                       expected,
                       1.0e-12) &&
  passed;

 // Explicitly repeat setup() after changing the source matrix. Every stored
 // coefficient was increased by one, so the independently computed expected
 // product uses value_offset=1. The new result proves that resetup replaces
 // the old cached representation.
 matrix_vector_product.setup(&matrix, &column_distribution);
 std::vector<double> expected_resetup =
  expected_distributed_product(row_distribution, ncol, 1.0);
 DoubleVector resetup_result;
 matrix_vector_product.multiply(x, resetup_result);
 passed = check_vector(
  resetup_result, row_distribution, expected_resetup, 1.0e-12) &&
  passed;

 if (!passed)
  {
   oomph_info << "Distributed nonzero product case failed on rank "
              << communicator_pt->my_rank() << std::endl;
  }
 return passed;
}


//=======================================================================
/// Exercise no-entry and explicit-zero distributed matrices.
///
/// Both matrices have positive dimensions and compatible nontrivial
/// distributions. The explicitly zero matrix deliberately stores entries so
/// that a zero result cannot be explained by an empty source matrix.
/// Return true for pass; false for failure.
//=======================================================================
bool test_distributed_zero_products(
 const OomphCommunicator* communicator_pt,
 const LinearAlgebraDistribution& row_distribution,
 const LinearAlgebraDistribution& column_distribution,
 const unsigned& ncol)
{
 // Test two representations of the same positive-dimensional zero
 // operator. Both must produce zero for normal and transpose products, both
 // through direct CRDoubleMatrix calls and through cached MatrixVectorProduct
 // calls.
 bool passed = true;
 const std::vector<double> expected_zero(
  row_distribution.nrow_local(), 0.0);
 const std::vector<double> expected_column_zero(
  column_distribution.nrow_local(), 0.0);

 MatrixKind kinds[2] = {No_stored_entries, Explicit_zero_entries};
 for (unsigned kind_index = 0; kind_index < 2; ++kind_index)
  {
   const MatrixKind kind = kinds[kind_index];
   CRDoubleMatrix matrix;
   build_distributed_matrix(kind, row_distribution, ncol, matrix);

   // Verify the representation itself before testing multiplication:
   // No_stored_entries must have global nnz()==0, whereas
   // Explicit_zero_entries must have at least one stored entry globally.
   // This prevents an accidentally identical test fixture from masking a
   // conversion bug.
   unsigned long long local_nnz =
    static_cast<unsigned long long>(matrix.nnz());
   unsigned long long global_nnz = local_nnz;
#ifdef OOMPH_HAS_MPI
   if (!communicator_pt->serial_communicator())
    {
     MPI_Allreduce(&local_nnz,
                   &global_nnz,
                   1,
                   MPI_UNSIGNED_LONG_LONG,
                   MPI_SUM,
                   communicator_pt->mpi_comm());
    }
#endif

   if (kind == No_stored_entries && global_nnz != 0)
    {
     oomph_info << "No-entry matrix has global nnz " << global_nnz
                << " on rank " << communicator_pt->my_rank() << std::endl;
     passed = false;
    }
   if (kind == Explicit_zero_entries && global_nnz == 0)
    {
     oomph_info << "Explicit-zero matrix has no global entries on rank "
                << communicator_pt->my_rank() << std::endl;
     passed = false;
    }

   // Direct normal multiplication must return a zero vector on the row
   // distribution, even when the matrix has no stored entries or when it
   // stores explicit zero coefficients.
   DoubleVector x(&column_distribution, 0.0);
   fill_global_values(x);
   DoubleVector direct_result;
   matrix.multiply(x, direct_result);
   bool check_passed = check_vector(
    direct_result, row_distribution, expected_zero, 1.0e-12);
   if (!check_passed)
    {
     oomph_info << "Direct zero product failed for kind " << kind_index
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   passed = check_passed && passed;

   // The cached normal product starts with a nonzero prebuilt output. It must
   // overwrite every local entry with zero for both matrix representations.
   MatrixVectorProduct matrix_vector_product;
   matrix_vector_product.setup(&matrix, &column_distribution);
   DoubleVector cached_result(&row_distribution, 12.0);
   matrix_vector_product.multiply(x, cached_result);
   check_passed = check_vector(
    cached_result, row_distribution, expected_zero, 1.0e-12);
   if (!check_passed)
    {
     oomph_info << "Cached zero product failed for kind " << kind_index
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   passed = check_passed && passed;

   // Direct transpose multiplication must return a zero vector on the
   // column distribution. This also exercises the transpose map selection
   // for empty and explicit-zero Tpetra matrices.
   DoubleVector transpose_input(&row_distribution, 0.0);
   fill_global_values(transpose_input);
   DoubleVector transpose_result;
   matrix.multiply_transpose(transpose_input, transpose_result);
   check_passed = check_vector(transpose_result,
                               column_distribution,
                               expected_column_zero,
                               1.0e-12);
   if (!check_passed)
    {
     oomph_info << "Direct zero transpose failed for kind " << kind_index
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   passed = check_passed && passed;

   // Repeat the transpose through the cached operator with another nonzero
   // prebuilt output, checking cache construction, output overwrite, and the
   // zero result independently of the direct path.
   DoubleVector cached_transpose_result(&column_distribution, 8.0);
   matrix_vector_product.multiply_transpose(
    transpose_input, cached_transpose_result);
   check_passed = check_vector(cached_transpose_result,
                               column_distribution,
                               expected_column_zero,
                               1.0e-12);
   if (!check_passed)
    {
     oomph_info << "Cached zero transpose failed for kind " << kind_index
                << " on rank " << communicator_pt->my_rank() << std::endl;
    }
   passed = check_passed && passed;
  }
 if (!passed)
  {
   oomph_info << "Distributed zero product case failed on rank "
              << communicator_pt->my_rank() << std::endl;
  }
 return passed;
}


//=======================================================================
/// Run the distributed Tpetra matrix-vector product cases.
/// Return true for pass; false for failure.
//=======================================================================
bool test_distributed_matrix_products(
 const OomphCommunicator* communicator_pt)
{
 // Use seven columns so the two modular column references in the reference
 // matrix wrap around. The row distribution is deliberately uneven and may
 // contain zero-row ranks, while the column distribution remains compatible
 // with the rectangular operator.
 const unsigned ncol = 7;
 LinearAlgebraDistribution row_distribution;
 unsigned nrow = 0;
 build_distributed_row_distribution(
  communicator_pt, row_distribution, nrow);
 LinearAlgebraDistribution column_distribution(
  communicator_pt, ncol, row_distribution.distributed());

 bool passed = true;
 // First test nonzero normal and transpose products, including the cached
 // MatrixVectorProduct lifecycle and explicit resetup after source mutation.
 passed = test_distributed_nonzero_products(communicator_pt,
                                            row_distribution,
                                            column_distribution,
                                            nrow,
                                            ncol) &&
  passed;
 // Then test both mathematically zero storage representations. Keeping this
 // as a separate case ensures that a nonzero reference product cannot hide a
 // failure to handle empty or explicit-zero CSR data.
 passed = test_distributed_zero_products(communicator_pt,
                                         row_distribution,
                                         column_distribution,
                                         ncol) &&
  passed;
 return passed;
}


//===start_of_main========================================================
/// Test driver to check handling of matrix vector products.
//========================================================================
int main(int argc, char* argv[])
{
 // Initialize oomph-lib's communicator before any distributed test. The same
 // executable is used with one or more MPI processes; in the one-process case
 // this still exercises the serial communicator path.
 MPI_Helpers::init(argc, argv, true);
 const OomphCommunicator* communicator_pt =
  MPI_Helpers::communicator_pt();

 LinearAlgebraDistribution::Suppress_warning_about_zero_row_distribution =
  true;

#ifdef OOMPH_HAS_MPI
 MPIOutputModifier* output_mod_pt =
  dynamic_cast<MPIOutputModifier*>(oomph_info.output_modifier_pt());
 if (output_mod_pt != 0)
  {
   output_mod_pt->restrict_output_to_single_processor();
  }
#endif


 bool test_passed = true;
 try
  {
   // Run the serial CRDoubleMatrix, CCDoubleMatrix and MatrixVectorProduct
   // checks first. They must pass on every rank before the distributed Tpetra
   // cases are considered successful.
   bool local_result = test_serial_matrix_products(communicator_pt);
   if (!collective_test_result(
        local_result, communicator_pt, "serial CR and CC products"))
    {
     test_passed = false;
    }

   // Run the distributed nonzero, transpose, zero-matrix, and cache-lifecycle
   // checks. The final collective result below makes failures on any rank
   // visible to the whole test.
   local_result = test_distributed_matrix_products(communicator_pt);
   if (!collective_test_result(
        local_result, communicator_pt, "distributed Tpetra products"))
    {
     test_passed = false;
    }
  }
 catch (const std::exception& error)
  {
   oomph_info << "Tpetra matrix-vector product test exception on rank "
              << communicator_pt->my_rank() << ": " << error.what()
              << std::endl;
#ifdef OOMPH_HAS_MPI
   // An unexpected exception may have occurred while another rank is still
   // inside a Tpetra or MPI collective. Do not attempt a recovery reduction:
   // abort the genuinely distributed test communicator after printing the
   // diagnostic so that the test cannot leave another rank blocked forever.
   if (communicator_pt->nproc() > 1)
    {
     MPI_Abort(communicator_pt->mpi_comm(), 1);
     return 1;
    }
#endif
   // A serial execution has no other rank that could be left in a
   // collective. Finalise normally and return failure to the test launcher.
   MPI_Helpers::finalize();
   return 1;
  }

 if (!collective_test_result(
      test_passed, communicator_pt, "complete matrix-vector product test"))
  {
   MPI_Helpers::finalize();
   return 1;
  }

 oomph_info << "Test for distributed Tpetra matrix-vector products passed"
            << std::endl;
 MPI_Helpers::finalize();
 return 0;
}
