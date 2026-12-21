//LIC// ====================================================================
//LIC// This file forms part of oomph-lib, the object-oriented,
//LIC// multi-physics finite-element library, available
//LIC// at http://www.oomph-lib.org.
//LIC//
//LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
//LIC//
//LIC// This program is free software; you can redistribute it and/or
//LIC// modify it under the terms of the GNU Lesser General Public
//LIC// License as published by the Free Software Foundation; either
//LIC// version 2.1 of the License, or (at your option) any later version.
//LIC//
//LIC//====================================================================

// Oomph-lib includes
#include "generic.h"

// C++ includes
#include <algorithm>
#include <cmath>
#include <iostream>
#include <list>
#include <limits>
#include <sstream>
#include <string>

using namespace oomph;


//============================================================================
/// Namespace containing the small helper classes and test functions used by
/// this self-test.
///
/// The test deliberately avoids a finite-element problem and third-party
/// solver. It constructs a two-equation CRDoubleMatrix directly so that the
/// generic block-preconditioner machinery can be tested in isolation.
//============================================================================
namespace Helpers
{

 //==========================================================================
 /// Minimal block-preconditionable element used to label two equations.
 ///
 /// Equation 0 belongs to dof type 0 and equation 1 belongs to dof type 1.
 /// The element has no residual or Jacobian implementation because the
 /// block-preconditioner setup only needs the dof classification supplied by
 /// these two virtual functions.
 //==========================================================================
 class TwoDofElement : public GeneralisedElement
 {
 public:
  /// Return the number of dof types associated with this element.
  unsigned ndof_types() const
   {
    return 2;
   }

  /// Return the global equation number and dof type for each unknown.
  void get_dof_numbers_for_unknowns(
   std::list<std::pair<unsigned long, unsigned>>& dof_lookup_list) const
   {
    dof_lookup_list.push_back(std::make_pair(0ul, 0u));
    dof_lookup_list.push_back(std::make_pair(1ul, 1u));
   }
 };


 //==========================================================================
 /// Identity block preconditioner used to exercise the generic framework.
 ///
 /// The preconditioner performs no subsidiary solve. Its preconditioner
 /// action extracts the block vectors and immediately reassembles them,
 /// providing an independently known identity action while still exercising
 /// the generic block-vector redistribution code.
 //==========================================================================
 class IdentityBlockPreconditioner : public BlockPreconditioner<CRDoubleMatrix>
 {
 public:
  // Make the base-class setup overload visible; the no-argument setup below
  // is only a convenience wrapper for the block setup used by this test.
  using Preconditioner::setup;

  /// Attach the one-element mesh used to classify the two equations.
  void set_mesh_for_test(Mesh* const mesh_pt)
   {
    this->set_nmesh(1);
    this->set_mesh(0, mesh_pt);
   }

  /// Build the generic block mappings and block distributions.
  void setup()
   {
    this->block_setup();
   }

  /// Apply the identity block action by extracting and reassembling vectors.
  void preconditioner_solve(const DoubleVector& r, DoubleVector& z)
   {
    Vector<DoubleVector> block_vectors;
    this->get_block_vectors(r, block_vectors);
    this->return_block_vectors(block_vectors, z);
   }
 };


 //==========================================================================
 /// Check a boolean condition consistently on all MPI processes.
 ///
 /// Each process contributes a failure flag and the maximum is reduced over
 /// the communicator. This is important for this test because a process
 /// owning zero rows must still enter every collective used by the test.
 //==========================================================================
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


 //==========================================================================
 /// Check that the global maximum of a distributed error is within tolerance.
 //==========================================================================
 bool check_global_max(const double local_error,
                       const double tolerance,
                       const OomphCommunicator* const communicator_pt,
                       const std::string& description)
 {
  const bool local_error_is_finite = std::isfinite(local_error);
  const bool all_errors_are_finite =
   global_check(local_error_is_finite,
                communicator_pt,
                description + " finite error");

  double global_error = local_error;
#ifdef OOMPH_HAS_MPI
  MPI_Allreduce(&local_error,
                &global_error,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                communicator_pt->mpi_comm());
#endif
  const bool error_is_small =
   all_errors_are_finite && std::isfinite(global_error) &&
   global_error <= tolerance;
  return global_check(error_is_small,
                      communicator_pt,
                      description);
 }


 //==========================================================================
 /// Return the sum of a value contributed by all MPI processes.
 //==========================================================================
 unsigned long global_sum(const unsigned long local_value,
                          const OomphCommunicator* const communicator_pt)
 {
  unsigned long global_value = local_value;
#ifdef OOMPH_HAS_MPI
  MPI_Allreduce(&local_value,
                &global_value,
                1,
                MPI_UNSIGNED_LONG,
                MPI_SUM,
                communicator_pt->mpi_comm());
#endif
  return global_value;
 }


 //==========================================================================
 /// Accumulate a finite pointwise error without allowing NaNs to be hidden.
 //==========================================================================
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


 //==========================================================================
 /// Build the two-equation test matrix in compressed-row format.
 ///
 /// With explicit_zero_couplings false, the matrix contains only its two
 /// diagonal entries. With it set true, both off-diagonal positions are
 /// stored explicitly with value zero. The latter case verifies that block
 /// extraction preserves stored entries rather than treating their numerical
 /// value as a sparsity decision.
 ///
 /// For multiple MPI processes the standard uniformly distributed matrix
 /// helper is used. Since the global matrix has only two rows, this produces
 /// legal zero-row process distributions when more than two processes are
 /// used.
 //==========================================================================
 void build_matrix(const bool explicit_zero_couplings,
                   const OomphCommunicator* const communicator_pt,
                   CRDoubleMatrix& matrix)
 {
  Vector<double> values;
  Vector<int> column_indices;
  Vector<int> row_start;

  // Describe either the diagonal-only sparsity pattern or the same matrix
  // with explicitly stored zero off-diagonal entries.
  if (explicit_zero_couplings)
   {
    values.resize(4);
    values[0] = 1.0;
    values[1] = 0.0;
    values[2] = 0.0;
    values[3] = 1.0;

    column_indices.resize(4);
    column_indices[0] = 0;
    column_indices[1] = 1;
    column_indices[2] = 0;
    column_indices[3] = 1;

    row_start.resize(3);
    row_start[0] = 0;
    row_start[1] = 2;
    row_start[2] = 4;
   }
  else
   {
    values.resize(2);
    values[0] = 1.0;
    values[1] = 1.0;

    column_indices.resize(2);
    column_indices[0] = 0;
    column_indices[1] = 1;

    row_start.resize(3);
    row_start[0] = 0;
    row_start[1] = 1;
    row_start[2] = 2;
   }

  // The helper below constructs a distributed matrix in MPI. In serial,
  // construct the equivalent non-distributed matrix directly.
  if (communicator_pt->nproc() == 1)
   {
    LinearAlgebraDistribution serial_distribution(
     communicator_pt, 2, false);
    matrix.build(&serial_distribution,
                 2,
                 values,
                 column_indices,
                 row_start);
   }
  else
   {
    CRDoubleMatrixHelpers::create_uniformly_distributed_matrix(
     2, 2, communicator_pt, values, column_indices, row_start, matrix);
   }
 }


 //==========================================================================
 /// Check that a distributed object has the expected ownership distribution.
 ///
 /// The comparison deliberately checks the global row count, the local row
 /// count, the first global row, the communicator and the complete ownership
 /// partition. This makes the intended distribution explicit in the self-test
 /// rather than relying on a redistribution call merely completing.
 /// Return true for passed; false for failed.
 //==========================================================================
 bool check_distribution(
  const LinearAlgebraDistribution* const actual_distribution_pt,
  const LinearAlgebraDistribution* const expected_distribution_pt,
  const OomphCommunicator* const communicator_pt,
  const std::string& description)
 {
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


 //==========================================================================
 /// Check the dimensions, sparsity and CSR row pointers of an extracted block.
 ///
 /// The expected nonzero count is global: each process contributes the
 /// entries in its locally owned block rows and global_sum() combines those
 /// contributions. The row-pointer check is local and also covers an empty
 /// local block, for which the only valid row pointer is row_start[0] == 0.
 /// Returns true for pass; false for fail.
 //==========================================================================
 bool check_block(const CRDoubleMatrix& block,
                  const unsigned expected_global_nnz,
                  const bool explicit_zero_coupling,
                  const unsigned block_row,
                  const unsigned block_column,
                  const LinearAlgebraDistribution* const
                   expected_distribution_pt,
                  const OomphCommunicator* const communicator_pt)
 {
  bool passed = true;

  // Extracted matrix block should be 1x1
  bool success=false;
  if (block.nrow() == 1 && block.ncol() == 1) success=true;
  // Accumulate tests via &&
  const bool dimensions_ok =
   global_check(success, communicator_pt, "extracted block dimensions");
  passed = dimensions_ok && passed;
  if (!dimensions_ok)
   {
    // The remaining checks use the one-row, one-column block structure.
    return passed;
   }

  // Check global number of entries
  unsigned long global_nnz =
   global_sum(static_cast<unsigned long>(block.nnz()), communicator_pt);
  bool nnz_ok = false;
  if (global_nnz == expected_global_nnz) nnz_ok=true;
  if (!nnz_ok && communicator_pt->my_rank() == 0)
   {
    oomph_info << "Block(" << block_row << "," << block_column
               << ") has " << global_nnz << " entries, expected "
               << expected_global_nnz << std::endl;
   }
  
  // Accumulate tests via &&
  passed = global_check(nnz_ok,
                        communicator_pt,
                        "extracted block nonzero count") &&
   passed;


  // Check the row distribution before inspecting the local CSR storage. This
  // also verifies the expected zero-row ownership on processes that do not
  // own any rows of this block.
  const bool distribution_ok =
   check_distribution(block.distribution_pt(),
                      expected_distribution_pt,
                      communicator_pt,
                      "extracted block distribution");
  passed = distribution_ok && passed;
  if (!distribution_ok)
   {
    // Do not inspect local CSR storage using invalid ownership metadata.
    return passed;
   }

  // CR storage always contains nrow_local + 1 row pointers, including the
  // single row_start[0] entry required when this process owns zero rows.
  const unsigned nrow_local = block.nrow_local();
  const unsigned long local_nnz = block.nnz();
  const int* row_start = block.row_start();
  bool row_pointer_ok = row_start != 0;
  if (row_pointer_ok)
   {
    if (row_start[0] != 0)
     {
      row_pointer_ok = false;
     }
    for (unsigned i = 0; i < nrow_local; i++)
     {
      if (row_start[i] < 0 || row_start[i + 1] < row_start[i] ||
          static_cast<unsigned long>(row_start[i]) > local_nnz ||
          static_cast<unsigned long>(row_start[i + 1]) > local_nnz)
       {
        row_pointer_ok = false;
       }
     }
    if (row_start[nrow_local] < 0 ||
        static_cast<unsigned long>(row_start[nrow_local]) != local_nnz)
     {
      row_pointer_ok = false;
     }
   }
  if (!row_pointer_ok)
   {
    oomph_info << "Block(" << block_row << "," << block_column
               << ") rank " << communicator_pt->my_rank()
               << " has invalid CSR row pointers for " << nrow_local
               << " local rows and " << local_nnz << " stored entries"
               << std::endl;
   }
  // This collective result, rather than the local flag, determines whether
  // it is safe for any process to inspect the column and value arrays below.
  // If one process has malformed row pointers, all processes return before
  // performing indexing based on the invalid CSR structure.
  const bool row_pointer_structure_ok =
   global_check(row_pointer_ok,
                communicator_pt,
                "extracted block CSR row-pointer invariants");
  passed = row_pointer_structure_ok && passed;
  if (!row_pointer_structure_ok)
   {
    return passed;
   }

  // Every stored column index must refer to a column of the extracted block.
  // Do not access the column array when the local block has no stored entries.
  const int* column_index = block.column_index();
  bool column_index_ok = true;
  if (local_nnz > 0 && column_index == 0)
   {
    column_index_ok = false;
   }
  if (column_index_ok)
   {
    for (unsigned long j = 0; j < local_nnz; j++)
     {
      if (column_index[j] < 0 ||
          static_cast<unsigned long>(column_index[j]) >= block.ncol())
       {
        column_index_ok = false;
       }
     }
   }
  passed = global_check(column_index_ok,
                        communicator_pt,
                        "extracted block column indices") &&
   passed;

  // Stored values must be finite even when their numerical value is zero.
  const double* values = block.value();
  bool stored_values_are_finite = true;
  if (local_nnz > 0 && values == 0)
   {
    stored_values_are_finite = false;
   }
  if (stored_values_are_finite)
   {
    for (unsigned long j = 0; j < local_nnz; j++)
     {
      if (!std::isfinite(values[j]))
       {
        stored_values_are_finite = false;
       }
     }
   }
  passed = global_check(stored_values_are_finite,
                        communicator_pt,
                        "extracted block stored values") &&
   passed;


  // Check the off diagonal entries
  double local_zero_value_error = 0.0;
  
  // Are we in an off-diagonal block which contains zeroes (or is
  // supposed to anyway -- that's what we're testing)
  if (explicit_zero_coupling && block_row != block_column)
   {
    // If we're storing values are they zero?
    if (local_nnz > 0 && values != 0)
     {
      for (unsigned long j = 0; j < local_nnz; j++)
       {
        const double value_error = std::fabs(values[j]);
        if (!std::isfinite(value_error))
         {
          local_zero_value_error =
           std::numeric_limits<double>::infinity();
        }
        else if (value_error > local_zero_value_error)
        {
         local_zero_value_error = value_error;
        }
       }
     }
    // Check over all processors; accumulate tests via &&
    passed = check_global_max(local_zero_value_error,
                              1.0e-14,
                              communicator_pt,
                              "explicitly stored zero coupling") &&
     passed;
   }
  
  return passed;
 }


 //==========================================================================
 /// Exercise generic block setup, extraction, vector movement and re-setup.
 ///
 /// The two equations form two one-equation blocks. The test checks both a
 /// compact diagonal-only matrix and a matrix containing explicit zero
 /// couplings. It also applies the identity block preconditioner and repeats
 /// setup to exercise the normal setup/application lifecycle.
 /// Returns true for pass; false for fail.
 //==========================================================================
 bool test_block_framework(const bool explicit_zero_couplings,
                           const OomphCommunicator* const communicator_pt)
 {
  // Build the matrix and the minimal mesh that labels equation 0 and
  // equation 1 as separate block types.
  CRDoubleMatrix matrix;
  build_matrix(explicit_zero_couplings, communicator_pt, matrix);

  bool matrix_distributed = false;
  if (communicator_pt->nproc() > 1)
   {
    matrix_distributed = true;
   }
  LinearAlgebraDistribution expected_matrix_distribution(
   communicator_pt, 2, matrix_distributed);

  Mesh mesh;
  mesh.add_element_pt(new TwoDofElement);

  // Set up the generic block mappings from the element classification.
  IdentityBlockPreconditioner preconditioner;
  preconditioner.set_mesh_for_test(&mesh);
  preconditioner.setup(&matrix);

  bool passed = true;

  // Accumulate tests via &&
  const bool matrix_distribution_ok =
   check_distribution(matrix.distribution_pt(),
                      &expected_matrix_distribution,
                      communicator_pt,
                      "test matrix distribution");
  passed = matrix_distribution_ok && passed;
  if (!matrix_distribution_ok)
   {
    // The remaining operations require a valid global matrix distribution.
    return passed;
   }

  // Do we have two blocks?
  bool success=false;
  if (preconditioner.nblock_types() == 2) success=true;
  
  // Accumulate tests via &&
  const bool block_count_ok =
   global_check(success, communicator_pt, "two-block setup");
  passed = block_count_ok && passed;
  if (!block_count_ok)
   {
    // The block extraction calls below require both block mappings.
    return passed;
   }

  // Each extracted block has one global row. Construct the expected
  // distribution independently of the distribution stored by the
  // preconditioner so that this check tests the ownership convention itself.
  LinearAlgebraDistribution expected_block_distribution(
   communicator_pt, 1, matrix_distributed);
  
  // In the explicit-zero case every extracted block contains one stored
  // entry. Otherwise only the diagonal blocks contain an entry.
  unsigned expected_block_nnz = 0;
  if (explicit_zero_couplings)
   {
    expected_block_nnz = 1;
   }
  // Extract all four one-by-one blocks and check their independent CSR
  // representations. Some MPI ranks own zero rows of each block.
  for (unsigned block_row = 0; block_row < 2; block_row++)
   {
    for (unsigned block_column = 0; block_column < 2; block_column++)
     {
      CRDoubleMatrix block;
      preconditioner.get_block(block_row, block_column, block);
      unsigned expected_nnz = expected_block_nnz;
      if (block_row == block_column)
       {
        expected_nnz = 1;
       }
      
      // Accumulate tests via &&
      passed = check_block(block,
                           expected_nnz,
                           explicit_zero_couplings,
                           block_row,
                           block_column,
                           &expected_block_distribution,
                           communicator_pt) &&
       passed;
     }
   }

  // Give equation i the value 10+i. Since the two equations are assigned to
  // different blocks, this also provides an independent reference for the
  // contents of each extracted block vector.
  DoubleVector rhs(matrix.distribution_pt(), 0.0);
  for (unsigned i = 0; i < rhs.nrow_local(); i++)
   {
    rhs[i] = 10.0 + double(rhs.first_row() + i);
   }

  // Extract the block vectors and verify their local entries against the
  // known global values. Empty local block vectors participate in the same
  // collective checks as non-empty ones.
  Vector<DoubleVector> block_vectors;
  preconditioner.get_block_vectors(rhs, block_vectors);
  const bool block_vector_count_ok =
   global_check(block_vectors.size() == 2,
                communicator_pt,
                "block-vector extraction");
  passed = block_vector_count_ok &&
   passed;
  if (!block_vector_count_ok)
   {
    // Reassembly and preconditioner application both require two block
    // vectors on every process.
    return passed;
   }
  for (unsigned block_number = 0; block_number < 2; block_number++)
   {
    const bool block_vector_distribution_ok = check_distribution(
     block_vectors[block_number].distribution_pt(),
     preconditioner.block_distribution_pt(block_number),
     communicator_pt,
     "block-vector distribution");
    passed = block_vector_distribution_ok && passed;
    if (!block_vector_distribution_ok)
     {
      // Do not index block-vector entries after an ownership failure.
      return passed;
     }

    double local_error = 0.0;
    for (unsigned i = 0;
         i < block_vectors[block_number].nrow_local();
         i++)
     {
      update_error(block_vectors[block_number][i],
                   10.0 + double(block_number),
                   local_error);
     }

    // Accumulate tests via &&
    passed = check_global_max(local_error,
                              1.0e-14,
                              communicator_pt,
                              "block-vector contents") &&
     passed;
   }

  // Reassemble the block vectors and verify that the original distributed
  // vector is recovered exactly.
  DoubleVector reassembled(matrix.distribution_pt(), 0.0);
  preconditioner.return_block_vectors(block_vectors, reassembled);
  double local_error = 0.0;
  for (unsigned i = 0; i < reassembled.nrow_local(); i++)
   {
    update_error(reassembled[i], rhs[i], local_error);
   }
  
  // Accumulate tests via &&
  passed = check_global_max(local_error,
                            1.0e-14,
                            communicator_pt,
                            "block-vector reassembly") &&
   passed;

  // The test preconditioner is the identity, so its application must return
  // the original right-hand side.
  DoubleVector applied(matrix.distribution_pt(), 0.0);
  preconditioner.preconditioner_solve(rhs, applied);
  local_error = 0.0;
  for (unsigned i = 0; i < applied.nrow_local(); i++)
   {
    update_error(applied[i], rhs[i], local_error);
   }
  
  // Accumulate tests via &&
  passed = check_global_max(local_error,
                            1.0e-14,
                            communicator_pt,
                            "generic block-preconditioner application") &&
   passed;

  // Repeat setup with the same matrix to exercise cleanup and reconstruction
  // of the generic block data.
  preconditioner.setup(&matrix);

  // A second setup must reconstruct usable mappings, not merely complete
  // without throwing. Recheck the block count and a representative extracted
  // coupling block before applying the identity action again.
  const bool resetup_block_count_ok =
   global_check(preconditioner.nblock_types() == 2,
                communicator_pt,
                "two-block resetup");
  passed = resetup_block_count_ok && passed;
  if (!resetup_block_count_ok)
   {
    // The repeated application requires the reconstructed block mappings.
    return passed;
   }

  CRDoubleMatrix resetup_block;
  preconditioner.get_block(0, 1, resetup_block);
  unsigned expected_resetup_nnz = 0;
  if (explicit_zero_couplings)
   {
    expected_resetup_nnz = 1;
   }
  const bool resetup_block_ok =
   check_block(resetup_block,
               expected_resetup_nnz,
               explicit_zero_couplings,
               0,
               1,
               &expected_block_distribution,
               communicator_pt);
  passed = resetup_block_ok && passed;
  if (!resetup_block_ok)
   {
    // Do not apply the preconditioner after its representative block failed
    // the structural and numerical checks above.
    return passed;
   }

  DoubleVector resetup_applied(matrix.distribution_pt(), 0.0);
  preconditioner.preconditioner_solve(rhs, resetup_applied);
  local_error = 0.0;
  for (unsigned i = 0; i < resetup_applied.nrow_local(); i++)
   {
    update_error(resetup_applied[i], rhs[i], local_error);
   }
  passed = check_global_max(local_error,
                            1.0e-14,
                            communicator_pt,
                            "resetup generic block-preconditioner application") &&
   passed;
  
  return passed;
 }


 //==========================================================================
 /// Test DoubleVector redistribution and output for empty local ownership.
 ///
 /// The two-row uniform distribution gives zero rows to at least one process
 /// when run on three or more MPI processes. The second distribution places
 /// both rows on rank zero and no rows on the other ranks. The vector is
 /// moved between these distributions in both directions and its values are
 /// checked after each move.
 /// Returns true for pass; false for fail.
 //==========================================================================
 bool test_vector_redistribution_and_output(
  const OomphCommunicator* const communicator_pt)
 {
  // Populate a uniformly distributed two-entry vector. The values are
  // defined from global row numbers so they remain identifiable after
  // redistribution.
  LinearAlgebraDistribution uniform_distribution(communicator_pt, 2, true);
  DoubleVector vector(&uniform_distribution, 0.0);
  for (unsigned i = 0; i < vector.nrow_local(); i++)
   {
    vector[i] = 20.0 + double(vector.first_row() + i);
   }

  // Streaming an empty local vector must not access v[0]. Every process
  // enters global_check(), including processes whose local vector is empty.
  std::ostringstream stream;
  stream << vector;
  bool passed = true;
  bool empty_output_ok = false;
  if (vector.nrow_local() != 0 || stream.str() == "[]") empty_output_ok=true;

  // Accumulate tests via &&
  passed = global_check(empty_output_ok,
                        communicator_pt,
                        "empty DoubleVector stream output") &&
   passed;

  passed = check_distribution(vector.distribution_pt(),
                              &uniform_distribution,
                              communicator_pt,
                              "uniform vector distribution before redistribution") &&
   passed;

  unsigned long local_zero_row_processor = 0;
  if (vector.nrow_local() == 0)
   {
    local_zero_row_processor = 1;
   }
  unsigned long expected_zero_row_processors = 0;
  if (communicator_pt->nproc() > 2)
   {
    expected_zero_row_processors =
     static_cast<unsigned long>(communicator_pt->nproc() - 2);
   }
  const bool zero_row_ownership_ok =
   global_sum(local_zero_row_processor, communicator_pt) ==
   expected_zero_row_processors;
  passed = global_check(zero_row_ownership_ok,
                        communicator_pt,
                        "uniform vector zero-row ownership") &&
   passed;

  // Construct a deliberately concentrated distribution: rank zero owns
  // both rows and every other rank owns an empty local interval.
  const unsigned my_rank = communicator_pt->my_rank();
  unsigned first_row = 2;
  unsigned nrow_local = 0;
  if (my_rank == 0)
   {
    first_row = 0;
    nrow_local = 2;
   }
  LinearAlgebraDistribution concentrated_distribution(
   communicator_pt, first_row, nrow_local, 2);
  vector.redistribute(&concentrated_distribution);

  passed = check_distribution(
   vector.distribution_pt(),
   &concentrated_distribution,
   communicator_pt,
   "concentrated vector distribution after redistribution") &&
   passed;

  local_zero_row_processor = 0;
  if (vector.nrow_local() == 0)
   {
    local_zero_row_processor = 1;
   }
  expected_zero_row_processors = 0;
  if (communicator_pt->nproc() > 1)
   {
    expected_zero_row_processors =
     static_cast<unsigned long>(communicator_pt->nproc() - 1);
   }
  const bool concentrated_zero_row_ownership_ok =
   global_sum(local_zero_row_processor, communicator_pt) ==
   expected_zero_row_processors;
  passed = global_check(concentrated_zero_row_ownership_ok,
                        communicator_pt,
                        "concentrated vector zero-row ownership") &&
   passed;

  double local_error = 0.0;
  for (unsigned i = 0; i < vector.nrow_local(); i++)
   {
    update_error(vector[i],
                 20.0 + double(vector.first_row() + i),
                 local_error);
   }

  // Accumulate tests via &&
  passed = check_global_max(local_error,
                            1.0e-14,
                            communicator_pt,
                            "redistribution to concentrated ownership") &&
   passed;

  // Move the values back to the original uneven distribution and check that
  // the global row values have not changed.
  vector.redistribute(&uniform_distribution);
  passed = check_distribution(
   vector.distribution_pt(),
   &uniform_distribution,
   communicator_pt,
   "uniform vector distribution after redistribution") &&
   passed;
  local_error = 0.0;
  for (unsigned i = 0; i < vector.nrow_local(); i++)
   {
    update_error(vector[i],
                 20.0 + double(vector.first_row() + i),
                 local_error);
   }
  
  // Accumulate tests via &&
  passed = check_global_max(local_error,
                            1.0e-14,
                            communicator_pt,
                            "redistribution back to uniform ownership") &&
   passed;

  return passed;
 }

} // namespace Helpers


//============================================================================
/// Run the generic block-preconditioner self-test.
///
/// The final MPI reduction ensures that a failure on any process causes the
/// executable to return failure, while only rank zero prints the summary.
//============================================================================
int main(int argc, char* argv[])
{
#ifdef OOMPH_HAS_MPI
 // Initialise the communicator used by all distributed test objects.
 MPI_Helpers::init(argc, argv, false);
#endif
 
 const OomphCommunicator* const communicator_pt =
  MPI_Helpers::communicator_pt();
 
 // Run the vector test first because it exercises the basic empty-row
 // redistribution support used by the block tests below.
 bool passed = true;
 
 // Accumulate tests via &&
 passed = Helpers::test_vector_redistribution_and_output(communicator_pt) &&
  passed;
 passed = Helpers::test_block_framework(false, communicator_pt) && passed;
 passed = Helpers::test_block_framework(true, communicator_pt) && passed;

 if (communicator_pt->my_rank() == 0)
  {
   if (passed)
    {
     oomph_info << "generic_block_preconditioner PASS" << std::endl;
    }
   else
    {
     oomph_info << "generic_block_preconditioner FAIL" << std::endl;
    }
  }

 // Pass around the good (bad?) news
#ifdef OOMPH_HAS_MPI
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
 MPI_Helpers::finalize();
 if (global_failure == 0)
  {
   return 0;
  }
 return 1;
#else
 if (passed)
  {
   return 0;
  }
 return 1;
#endif
}
