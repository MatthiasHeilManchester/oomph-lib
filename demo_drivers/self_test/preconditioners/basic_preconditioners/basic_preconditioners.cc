//LIC// ====================================================================
//LIC// This file forms part of oomph-lib, the object-oriented,
//LIC// multi-physics finite-element library, available
//LIC// at http://www.oomph-lib.org.
//LIC//
//LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
//LIC//
//LIC// This library is free software; you can redistribute it and/or
//LIC// modify it under the terms of the GNU Lesser General Public
//LIC// License as published by the Free Software Foundation; either
//LIC// version 2.1 of the License, or (at your option) any later version.
//LIC//
//LIC// This library is distributed in the hope that it will be useful,
//LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
//LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//LIC// Lesser General Public License for more details.
//LIC//
//LIC// You should have received a copy of the GNU Lesser General Public
//LIC// License along with this library; if not, write to the Free Software
//LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
//LIC// 02110-1301  USA.
//LIC//
//LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
//LIC//
//LIC//====================================================================

// Oomph-lib includes
#include "generic.h"

// C++ includes
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

using namespace oomph;




//============================================================================
/// namespace for test helpers
//============================================================================
namespace Helpers
{

 // Problem size
 const unsigned N = 4;

 // Convergence tolerance
 const double Tolerance = 1.0e-12;


 //===========================================================================
 /// Check a boolean condition consistently on all MPI processes.
 //===========================================================================
 bool global_check(const bool local_result,
                   const OomphCommunicator* const communicator_pt,
                   const std::string& description)
 {
  int local_failure = 0;
  if (!local_result)
   {
    local_failure = 1;
   }
  int global_failure = local_failure;
#ifdef OOMPH_HAS_MPI
  MPI_Allreduce(&local_failure,
                &global_failure,
                1,
                MPI_INT,
                MPI_MAX,
                communicator_pt->mpi_comm());
#endif
  if (global_failure != 0 && communicator_pt->my_rank() == 0)
   {
    oomph_info << "FAILED: " << description << std::endl;
   }
  return global_failure == 0;
 }

 
 //===========================================================================
 /// Accumulate a finite pointwise error without allowing NaNs to be hidden.
 //===========================================================================
 void update_error(const double computed_value,
                   const double expected_value,
                   double& local_error)
 {
  if (!std::isfinite(computed_value) || !std::isfinite(expected_value))
   {
    local_error = std::numeric_limits<double>::infinity();
   }
  else
   {
    const double value_error = std::fabs(computed_value - expected_value);
    if (!std::isfinite(value_error))
     {
      local_error = std::numeric_limits<double>::infinity();
     }
    else if (value_error > local_error)
     {
      local_error = value_error;
     }
   }
 }


 //===========================================================================
 /// Fill a oomph-lib Vector from a small fixed-size array.
 //===========================================================================
 template<class TYPE>
 void fill_vector(const TYPE* const values,
                  const unsigned n_value,
                  Vector<TYPE>& vector)
 {
  // Start from an empty oomph-lib Vector. This makes the helper safe to
  // reuse for the several small index and value arrays assembled below.
  vector.clear();

  // Reserve the required storage up front. The arrays are tiny in this
  // test, but doing so also makes the intended final size explicit.
  vector.reserve(n_value);

  // Copy the entries one by one into oomph-lib's Vector representation.
  for (unsigned i = 0; i < n_value; i++)
   {
    vector.push_back(values[i]);
   }
 }


 //===========================================================================
 /// Build the sparse matrix used by all tests in compressed-row format.
 ///
 /// The matrix has the sparsity pattern
 ///
 ///   [ 4  1  0  0 ]
 ///   [ 2  3  1  0 ]
 ///   [ 0  2  4  1 ]
 ///   [ 1  0  3  5 ].
 ///
 /// The missing (3,1) entry is intentional. Elimination generates a
 /// non-zero value in this position, which is dropped by ILU(0). Consequently
 /// the ILU(0) action is distinguishable from the exact LU action.
 //===========================================================================
 void build_cr_matrix(const double scale,
                      const OomphCommunicator* const communicator_pt,
                      CRDoubleMatrix& matrix)
 {
  // First describe the fixed sparsity pattern in compressed-row format.
  // The row-start array identifies the entries belonging to each row,
  // while the column-index array identifies their column locations.
  const unsigned nnz = 11;
  const double unscaled_value[nnz] = {
   4.0, 1.0, 2.0, 3.0, 1.0, 2.0, 4.0, 1.0, 1.0, 3.0, 5.0};
  const int column_index_array[nnz] = {0, 1, 0, 1, 2, 1, 2, 3, 0, 2, 3};
  const int row_start_array[N + 1] = {0, 2, 5, 8, 11};

  // Apply the requested scaling to the matrix values without changing the
  // sparsity pattern. Scaling is used below to check that a preconditioner
  // is genuinely rebuilt when it is given a new matrix.
  double value_array[nnz];
  for (unsigned i = 0; i < nnz; i++)
   {
    value_array[i] = scale * unscaled_value[i];
   }

  // Convert the plain C-style arrays into oomph-lib Vectors, as required by
  // the matrix construction helper.
  Vector<double> value;
  Vector<int> column_index;
  Vector<int> row_start;
  fill_vector(value_array, nnz, value);
  fill_vector(column_index_array, nnz, column_index);
  fill_vector(row_start_array, N + 1, row_start);

  // Finally create a uniformly distributed CRDoubleMatrix. In serial this
  // gives the usual local matrix; in MPI each process receives its share of
  // the rows according to the supplied communicator.
  CRDoubleMatrixHelpers::create_uniformly_distributed_matrix(
   N, N, communicator_pt, value, column_index, row_start, matrix);
 }


 //===========================================================================
 /// Build the same sparse matrix in compressed-column format.
 //===========================================================================
 CCDoubleMatrix* build_cc_matrix(const double scale)
 {
  // Describe the same matrix in compressed-column format. The values and
  // row indices are grouped by column, and column_start_array marks the
  // beginning of each column in those arrays.
  const unsigned nnz = 11;
  const double unscaled_value[nnz] = {
   4.0, 2.0, 1.0, 1.0, 3.0, 2.0, 1.0, 4.0, 3.0, 1.0, 5.0};
  const int row_index_array[nnz] = {0, 1, 3, 0, 1, 2, 1, 2, 3, 2, 3};
  const int column_start_array[N + 1] = {0, 3, 6, 9, 11};

  Vector<double> value;
  Vector<int> row_index;
  Vector<int> column_start;
  fill_vector(unscaled_value, nnz, value);
  fill_vector(row_index_array, nnz, row_index);
  fill_vector(column_start_array, N + 1, column_start);

  // Use the same scaling convention as for the CR matrix. This lets the
  // resetup checks use the same independently calculated answers.
  for (unsigned i = 0; i < nnz; i++)
   {
    value[i] *= scale;
   }

  // A CCDoubleMatrix owns the serial-shaped compressed-column storage
  // supplied here, so return it to the caller for explicit cleanup.
  return new CCDoubleMatrix(
   value, row_index, column_start, N, N);
 }


 //===========================================================================
 /// Build a right-hand side with the distribution supplied by a matrix.
 //===========================================================================
 void build_rhs(const LinearAlgebraDistribution* const distribution_pt,
                const double* const values,
                DoubleVector& rhs)
 {
  // Build the vector using exactly the distribution associated with the
  // matrix under test. This is essential in MPI, where each process owns
  // only a local part of the global right-hand side.
  rhs.build(distribution_pt, 0.0);

  // Determine the global index of the first locally stored entry and the
  // number of entries held by this process.
  const unsigned first_row = rhs.first_row();
  const unsigned nrow_local = rhs.nrow_local();

  // Populate the local part from the global reference array.
  for (unsigned i = 0; i < nrow_local; i++)
   {
    rhs[i] = values[first_row + i];
   }
 }


 //===========================================================================
 /// Return the global maximum error for a distributed vector.
 //===========================================================================
 double global_max_error(const double local_error,
                         const OomphCommunicator* const communicator_pt)
 {
  double global_error = local_error;
#ifdef OOMPH_HAS_MPI
  // Each process has computed an error for the entries that it owns. The
  // test is successful only if the worst error over all processes is small.
  MPI_Allreduce(&local_error,
                &global_error,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                communicator_pt->mpi_comm());
#endif
  // A non-finite local or reduced error is converted into an explicitly
  // failing result rather than being allowed to pass the tolerance check.
  if (!std::isfinite(local_error) || !std::isfinite(global_error))
   {
    return std::numeric_limits<double>::infinity();
   }
  return global_error;
 }


 //===========================================================================
 /// Compare a preconditioner result with an independently calculated action.
 //===========================================================================
 double vector_error(const DoubleVector& result,
                     const double* const expected,
                     const OomphCommunicator* const communicator_pt)
 {
  // Compare only the local entries stored on this process. The expected
  // array is indexed globally, so first recover this vector's global offset.
  double local_error = 0.0;
  const unsigned first_row = result.first_row();
  const unsigned nrow_local = result.nrow_local();
  for (unsigned i = 0; i < nrow_local; i++)
   {
    update_error(result[i], expected[first_row + i], local_error);
   }

  // Convert the local maximum into a global maximum before the caller
  // applies the common numerical tolerance.
  return global_max_error(local_error, communicator_pt);
 }


 //===========================================================================
 /// Set up a preconditioner with a serial compressed-column matrix.
 ///
 /// CCDoubleMatrix is the serial-shaped matrix implementation. We provide
 /// the communicator explicitly here because the general preconditioner
 /// setup interface obtains its communicator from distributable matrices,
 /// whereas the CCDoubleMatrix setup routines still use the communicator
 /// when constructing their non-distributed vector distributions.
 //===========================================================================
 void setup_serial_preconditioner(
  Preconditioner& preconditioner,
  DoubleMatrixBase* const matrix_pt,
  const OomphCommunicator* const communicator_pt)
 {
  // Attach the matrix and communicator to the generic preconditioner
  // interface. The latter is needed even though the matrix itself is
  // serial-shaped, because setup constructs vector distributions.
  preconditioner.set_matrix_pt(matrix_pt);
  preconditioner.set_comm_pt(communicator_pt);

  // Perform the actual factorisation or diagonal construction.
  preconditioner.setup();
 }


 //===========================================================================
 /// Record a test result and return whether the numerical tolerance passed.
 //===========================================================================
 bool record_result(const std::string& name,
                    const double error,
                    const OomphCommunicator* const communicator_pt)
 {
  // Only rank zero reports the result, avoiding repeated lines in MPI
  // output. The error itself has already been reduced over all ranks.
  if (communicator_pt->my_rank() == 0)
   {
    oomph_info << name << " max_error " << std::setprecision(16) << error
               << std::endl;
   }

  // Return the boolean that is threaded through each test's sequence of
  // checks. Later checks must still run even if an earlier one failed.
  return std::isfinite(error) && error <= Tolerance;
 }


 //===========================================================================
 /// Check that a preconditioner output has the expected distribution.
 ///
 /// When the result vector is prebuilt, the CR preconditioners must preserve
 /// the right-hand-side distribution. Check the ownership metadata explicitly
 /// because the numerical comparison below alone would not detect a result
 /// stored on the wrong processes.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool check_output_distribution(
  const DoubleVector& result,
  const LinearAlgebraDistribution* const expected_distribution_pt,
  const OomphCommunicator* const communicator_pt,
  const std::string& description)
 {
  const LinearAlgebraDistribution* const actual_distribution_pt =
   result.distribution_pt();
  bool passed = true;

  bool distributions_are_built = false;
  if (actual_distribution_pt != 0 && expected_distribution_pt != 0 &&
      actual_distribution_pt->built() && expected_distribution_pt->built())
   {
    distributions_are_built = true;
   }
  bool distribution_metadata_ok = false;
  bool ownership_ok = false;
  if (distributions_are_built &&
      actual_distribution_pt->communicator_pt() != 0 &&
      expected_distribution_pt->communicator_pt() != 0)
   {
    const bool communicator_ok =
     *actual_distribution_pt->communicator_pt() ==
     *expected_distribution_pt->communicator_pt();
    distribution_metadata_ok =
     actual_distribution_pt->nrow() == expected_distribution_pt->nrow() &&
     actual_distribution_pt->nrow_local() ==
      expected_distribution_pt->nrow_local() &&
     actual_distribution_pt->first_row() ==
      expected_distribution_pt->first_row() &&
     communicator_ok;
    ownership_ok = *actual_distribution_pt == *expected_distribution_pt;
   }
  passed = global_check(distribution_metadata_ok,
                        communicator_pt,
                        description +
                         " global/local rows, first row and communicator") &&
   passed;
  passed = global_check(ownership_ok,
                        communicator_pt,
                        description + " ownership") &&
   passed;

  return passed;
 }


 //===========================================================================
 /// Safely check an initially unbuilt preconditioner result before indexing
 /// the fixed-size mathematical reference array.
 ///
 /// Unlike a prebuilt CR result, an initially unbuilt result is allowed to
 /// have a different valid distribution from the RHS. In particular, ILU may
 /// temporarily use a globalized distribution while applying its factors.
 /// We therefore check the global size, communicator and local ownership
 /// interval without requiring exact ownership equality with the RHS.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool record_unbuilt_result(
  const std::string& name,
  const DoubleVector& result,
  const double* const expected,
  const unsigned expected_global_size,
  const OomphCommunicator* const communicator_pt)
 {
  const LinearAlgebraDistribution* const result_distribution_pt =
   result.distribution_pt();
  bool result_built = result.built();
  bool result_distribution_ok = false;

  if (result_built && result_distribution_pt != 0 &&
      result_distribution_pt->built() &&
      result_distribution_pt->communicator_pt() != 0)
   {
    const bool communicator_ok =
     *result_distribution_pt->communicator_pt() == *communicator_pt;
    const bool global_size_ok =
     result_distribution_pt->nrow() == expected_global_size;

    // Check the interval before vector_error() uses first_row+i to index the
    // fixed-size expected array. This accepts both ordinary distributed
    // ownership and a valid globalized distribution with first_row()==0 and
    // all global rows stored locally.
    bool local_interval_ok = false;
    const unsigned first_row = result_distribution_pt->first_row();
    const unsigned nrow_local = result_distribution_pt->nrow_local();
    if (first_row <= expected_global_size &&
        nrow_local <= expected_global_size - first_row)
     {
      local_interval_ok = true;
     }

    result_distribution_ok =
     communicator_ok && global_size_ok && local_interval_ok;
   }

  bool passed = global_check(result_built,
                             communicator_pt,
                             name + " result is built");
  passed = global_check(result_distribution_ok,
                        communicator_pt,
                        name + " result distribution and ownership") &&
   passed;

  if (!passed)
   {
    // All ranks have completed the structural checks, so it is safe to
    // record a numerical failure without dereferencing the malformed result
    // distribution or indexing the reference array.
    record_result(name,
                  std::numeric_limits<double>::infinity(),
                  communicator_pt);
    return false;
   }

  return record_result(name,
                       vector_error(result, expected, communicator_pt),
                       communicator_pt);
 }


 //===========================================================================
 /// Check a CR preconditioner result and record its independently calculated
 /// mathematical error. This helper is used for the prebuilt-result paths;
 /// the separate unbuilt-result checks retain their existing coverage.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool record_cr_result(
  const std::string& name,
  const DoubleVector& result,
  const double* const expected,
  const LinearAlgebraDistribution* const expected_distribution_pt,
  const OomphCommunicator* const communicator_pt)
 {

  // Accumuluate tests with &&
  bool passed = check_output_distribution(result,
                                          expected_distribution_pt,
                                          communicator_pt,
                                          name + " output distribution");
  if (!passed)
   {
    // The reference values are indexed using the result distribution. Do not
    // attempt that comparison after a collective distribution failure.
    record_result(name,
                  std::numeric_limits<double>::infinity(),
                  communicator_pt);
    return false;
   }
  passed = record_result(name,
                         vector_error(result, expected, communicator_pt),
                         communicator_pt) &&
   passed;
  return passed;
 }


 //===========================================================================
 /// Test identity, including an unbuilt output vector and repeated setup.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool test_identity_preconditioner(const OomphCommunicator* const communicator_pt)
 {
  // Construct two differently scaled matrices. Identity does not depend on
  // the matrix entries, but the second matrix allows us to exercise resetup.
  CRDoubleMatrix matrix;
  CRDoubleMatrix second_matrix;
  build_cr_matrix(1.0, communicator_pt, matrix);
  build_cr_matrix(2.0, communicator_pt, second_matrix);

  // Use a simple, non-zero right-hand side whose identity action is known
  // exactly: the output must be equal to the input.
  const double rhs_values[N] = {1.0, 2.0, 3.0, 4.0};
  DoubleVector rhs;
  build_rhs(matrix.distribution_pt(), rhs_values, rhs);

  // Set up through the base-class pointer as well as the concrete object.
  // This verifies the normal polymorphic preconditioner interface.
  IdentityPreconditioner preconditioner;
  Preconditioner* const preconditioner_pt = &preconditioner;
  preconditioner_pt->setup(&matrix);

  // First solve with an entirely unbuilt result. A preconditioner is
  // expected to build its output vector when the caller has not done so.
  DoubleVector result;
  preconditioner.preconditioner_solve(rhs, result);
  bool passed = record_unbuilt_result(
   "identity_cr_unbuilt",
   result,
   rhs_values,
   rhs.nrow(),
   communicator_pt);

  // Now provide an already-built result vector and check the ordinary
  // repeated-application path.
  result.build(rhs.distribution_pt(), -1.0);
  preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "identity_cr",
   result,
   rhs_values,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;

  // Apply the same preconditioner a second time without changing anything.
  // This catches accidental consumption or mutation of setup data.
  preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "identity_cr_repeated",
   result,
   rhs_values,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;

  // Rebuild the preconditioner using a different matrix and solve again.
  // The identity action should remain unchanged, while the call exercises
  // the setup/resetup lifecycle.
  preconditioner_pt->setup(&second_matrix);
  preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "identity_cr_resetup",
   result,
   rhs_values,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;
  return passed;
 }


 //===========================================================================
 /// Test diagonal scaling for both matrix storage formats.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool test_diagonal_preconditioner(const OomphCommunicator* const communicator_pt)
 {
  // For diagonal scaling, the expected action is the input divided by the
  // diagonal entries 4, 3, 4 and 5 of the test matrix.
  const double rhs_values[N] = {1.0, -2.0, 3.0, 4.0};
  const double expected[N] = {0.25, -2.0 / 3.0, 0.75, 0.8};

  // Doubling the matrix doubles the diagonal, and therefore halves the
  // result. These values provide an independent resetup reference.
  const double expected_second[N] = {
   0.125, -1.0 / 3.0, 0.375, 0.4};

  // Exercise the distributed compressed-row implementation first.
  CRDoubleMatrix matrix;
  CRDoubleMatrix second_matrix;
  build_cr_matrix(1.0, communicator_pt, matrix);
  build_cr_matrix(2.0, communicator_pt, second_matrix);
  DoubleVector rhs;
  build_rhs(matrix.distribution_pt(), rhs_values, rhs);

  MatrixBasedDiagPreconditioner cr_preconditioner;
  Preconditioner* const cr_preconditioner_pt = &cr_preconditioner;
  cr_preconditioner_pt->setup(&matrix);

  // Check the first application, repeated application, and resetup in CR
  // storage. The result is deliberately rebuilt between selected calls.
  DoubleVector result;
  bool passed = true;
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_unbuilt_result(
   "diagonal_cr",
   result,
   expected,
   rhs.nrow(),
   communicator_pt) &&
   passed;
  result.build(rhs.distribution_pt(), -1.0);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "diagonal_cr_repeated",
   result,
   expected,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;
  cr_preconditioner_pt->setup(&second_matrix);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "diagonal_cr_resetup",
   result,
   expected_second,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;

  // Repeat the same mathematical checks for the serial compressed-column
  // implementation. The matrix values represent exactly the same operator.
  CCDoubleMatrix* const cc_matrix_pt = build_cc_matrix(1.0);
  CCDoubleMatrix* const cc_second_matrix_pt = build_cc_matrix(2.0);
  LinearAlgebraDistribution serial_distribution(communicator_pt, N, false);
  DoubleVector serial_rhs;
  build_rhs(&serial_distribution, rhs_values, serial_rhs);
  MatrixBasedDiagPreconditioner cc_preconditioner;
  setup_serial_preconditioner(
   cc_preconditioner, cc_matrix_pt, communicator_pt);
  DoubleVector serial_result;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_unbuilt_result(
   "diagonal_cc",
   serial_result,
   expected,
   serial_rhs.nrow(),
   communicator_pt) &&
   passed;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "diagonal_cc_repeated",
   vector_error(serial_result, expected, communicator_pt),
   communicator_pt) &&
   passed;
  setup_serial_preconditioner(
   cc_preconditioner, cc_second_matrix_pt, communicator_pt);
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "diagonal_cc_resetup",
   vector_error(serial_result, expected_second, communicator_pt),
   communicator_pt) &&
   passed;

  // The compressed-column matrices were allocated explicitly above and
  // therefore must be released explicitly here.
  delete cc_matrix_pt;
  delete cc_second_matrix_pt;
  return passed;
 }


 //===========================================================================
 /// Test row-sum lumping for both matrix storage formats.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool test_lumped_preconditioner(const OomphCommunicator* const communicator_pt)
 {
  // Row-sum lumping replaces each row by its row sum. For the matrix used
  // here the four row sums are 5, 6, 7 and 9, giving the references below.
  const double rhs_values[N] = {1.0, -2.0, 3.0, 4.0};
  const double expected[N] = {0.2, -1.0 / 3.0, 3.0 / 7.0, 4.0 / 9.0};

  // As above, scaling the matrix by two halves the preconditioner action.
  const double expected_second[N] = {
   0.1, -1.0 / 6.0, 3.0 / 14.0, 2.0 / 9.0};

  // Exercise the distributed compressed-row implementation and its
  // unbuilt-result, repeated-application, and resetup paths.
  CRDoubleMatrix matrix;
  CRDoubleMatrix second_matrix;
  build_cr_matrix(1.0, communicator_pt, matrix);
  build_cr_matrix(2.0, communicator_pt, second_matrix);
  DoubleVector rhs;
  build_rhs(matrix.distribution_pt(), rhs_values, rhs);

  MatrixBasedLumpedPreconditioner<CRDoubleMatrix> cr_preconditioner;
  Preconditioner* const cr_preconditioner_pt = &cr_preconditioner;
  cr_preconditioner_pt->setup(&matrix);
  DoubleVector result;
  bool passed = true;
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_unbuilt_result(
   "lumped_cr",
   result,
   expected,
   rhs.nrow(),
   communicator_pt) &&
   passed;
  result.build(rhs.distribution_pt(), -1.0);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "lumped_cr_repeated",
   result,
   expected,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;
  cr_preconditioner_pt->setup(&second_matrix);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "lumped_cr_resetup",
   result,
   expected_second,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;

  // Repeat the same independent checks for the serial compressed-column
  // representation of the matrix.
  CCDoubleMatrix* const cc_matrix_pt = build_cc_matrix(1.0);
  CCDoubleMatrix* const cc_second_matrix_pt = build_cc_matrix(2.0);
  LinearAlgebraDistribution serial_distribution(communicator_pt, N, false);
  DoubleVector serial_rhs;
  build_rhs(&serial_distribution, rhs_values, serial_rhs);
  MatrixBasedLumpedPreconditioner<CCDoubleMatrix> cc_preconditioner;
  setup_serial_preconditioner(
   cc_preconditioner, cc_matrix_pt, communicator_pt);
  DoubleVector serial_result;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_unbuilt_result(
   "lumped_cc",
   serial_result,
   expected,
   serial_rhs.nrow(),
   communicator_pt) &&
   passed;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "lumped_cc_repeated",
   vector_error(serial_result, expected, communicator_pt),
   communicator_pt) &&
   passed;
  setup_serial_preconditioner(
   cc_preconditioner, cc_second_matrix_pt, communicator_pt);
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "lumped_cc_resetup",
   vector_error(serial_result, expected_second, communicator_pt),
   communicator_pt) &&
   passed;

  // Release the explicitly allocated compressed-column matrices.
  delete cc_matrix_pt;
  delete cc_second_matrix_pt;
  return passed;
 }


 //===========================================================================
 /// Test the no-fill ILU action for both matrix storage formats.
 ///
 /// The expected values below are obtained by hand from the ILU(0)
 /// factors. The missing (3,1) fill is dropped, giving diagonal pivots
 /// 4, 2.5, 3.2 and 4.0625. This is deliberately not the exact LU
 /// factorisation of the same matrix.
 /// Return true for passed; false for failed.
 //===========================================================================
 bool test_ilu_preconditioner(const OomphCommunicator* const communicator_pt)
 {
  // Use a right-hand side for which the no-fill ILU(0) action is easy to
  // verify independently of the implementation under test.
  const double rhs_values[N] = {1.0, 2.0, 3.0, 4.0};

  // These values are the result of applying the independently calculated
  // ILU(0) factors to the right-hand side.
  const double expected[N] = {
   73.0 / 520.0, 57.0 / 130.0, 21.0 / 52.0, 33.0 / 65.0};

  // Scaling the matrix by two scales both triangular factors and hence
  // scales the preconditioner action by one half.
  const double expected_second[N] = {
   73.0 / 1040.0, 57.0 / 260.0, 21.0 / 104.0, 33.0 / 130.0};

  // Exercise ILU(0) with the distributed compressed-row storage.
  CRDoubleMatrix matrix;
  CRDoubleMatrix second_matrix;
  build_cr_matrix(1.0, communicator_pt, matrix);
  build_cr_matrix(2.0, communicator_pt, second_matrix);
  DoubleVector rhs;
  build_rhs(matrix.distribution_pt(), rhs_values, rhs);

  ILUZeroPreconditioner<CRDoubleMatrix> cr_preconditioner;
  Preconditioner* const cr_preconditioner_pt = &cr_preconditioner;
  cr_preconditioner_pt->setup(&matrix);

  // Check the first solve, a repeated solve using the same factors, and a
  // fresh setup using the scaled matrix.
  DoubleVector result;
  bool passed = true;
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_unbuilt_result(
   "ilu_cr",
   result,
   expected,
   rhs.nrow(),
   communicator_pt) &&
   passed;
  result.build(rhs.distribution_pt(), -1.0);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "ilu_cr_repeated",
   result,
   expected,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;
  cr_preconditioner_pt->setup(&second_matrix);
  cr_preconditioner.preconditioner_solve(rhs, result);
  passed = record_cr_result(
   "ilu_cr_resetup",
   result,
   expected_second,
   rhs.distribution_pt(),
   communicator_pt) &&
   passed;

  // Exercise the serial compressed-column implementation using the same
  // independently derived reference values.
  CCDoubleMatrix* const cc_matrix_pt = build_cc_matrix(1.0);
  CCDoubleMatrix* const cc_second_matrix_pt = build_cc_matrix(2.0);
  LinearAlgebraDistribution serial_distribution(communicator_pt, N, false);
  DoubleVector serial_rhs;
  build_rhs(&serial_distribution, rhs_values, serial_rhs);
  ILUZeroPreconditioner<CCDoubleMatrix> cc_preconditioner;
  setup_serial_preconditioner(
   cc_preconditioner, cc_matrix_pt, communicator_pt);
  DoubleVector serial_result;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_unbuilt_result(
   "ilu_cc",
   serial_result,
   expected,
   serial_rhs.nrow(),
   communicator_pt) &&
   passed;
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "ilu_cc_repeated",
   vector_error(serial_result, expected, communicator_pt),
   communicator_pt) &&
   passed;
  setup_serial_preconditioner(
   cc_preconditioner, cc_second_matrix_pt, communicator_pt);
  cc_preconditioner.preconditioner_solve(serial_rhs, serial_result);
  passed = record_result(
   "ilu_cc_resetup",
   vector_error(serial_result, expected_second, communicator_pt),
   communicator_pt) &&
   passed;

  // Release the explicitly allocated compressed-column matrices.
  delete cc_matrix_pt;
  delete cc_second_matrix_pt;
  return passed;
 }

} //end namespace


//===start_of_main=============================================================
/// Driver code: Independent mathematical-action tests for basic
/// oomph-lib preconditioners.
//=============================================================================
int main(int argc, char* argv[])
{
#ifdef OOMPH_HAS_MPI
 // Initialise MPI before obtaining the oomph-lib communicator. The false
 // argument leaves command-line parsing to this driver.
 MPI_Helpers::init(argc, argv, false);
#endif

 // All matrix, vector, and reduction operations in the tests use this
 // communicator, whether the executable is running serially or in MPI.
 const OomphCommunicator* const communicator_pt =
  MPI_Helpers::communicator_pt();

 // Run every test even after a failure. This gives one invocation a complete
 // diagnostic report instead of stopping at the first failed assertion: "&&" 
 // passes failure status on to the next test.
 bool passed = true;
 passed = Helpers::test_identity_preconditioner(communicator_pt) && passed;
 passed = Helpers::test_diagonal_preconditioner(communicator_pt) && passed;
 passed = Helpers::test_lumped_preconditioner(communicator_pt) && passed;
 passed = Helpers::test_ilu_preconditioner(communicator_pt) && passed;

 // Report the aggregate result once, from rank zero.
 if (communicator_pt->my_rank() == 0)
  {
   if (passed)
    {
     oomph_info << "preconditioner_tests PASS" << std::endl;
    }
   else
    {
     oomph_info << "preconditioner_tests FAIL" << std::endl;
    }
  }

#ifdef OOMPH_HAS_MPI
 // Turn the per-process result into a single process-wide exit status. A
 // failure on any rank must make the MPI test fail as a whole.
 int local_failure = 0;
 if (!passed)
  {
   local_failure = 1;
  }
 int global_failure = 0;
 MPI_Allreduce(&local_failure,
               &global_failure,
               1,
               MPI_INT,
               MPI_MAX,
               communicator_pt->mpi_comm());

 // Finalise MPI only after the final collective operation has completed.
 int return_code = 0;
 if (global_failure != 0)
  {
   return_code = 1;
  }
 MPI_Helpers::finalize();
 return return_code;
#else
 if (passed)
  {
   return 0;
  }
 return 1;
#endif
}
