// LIC// ====================================================================
// LIC// This file forms part of oomph-lib, the object-oriented,
// LIC// multi-physics finite-element library, available
// LIC// at http://www.oomph-lib.org.
// LIC//
// LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
// LIC//
// LIC// This library is free software; you can redistribute it and/or
// LIC// modify it under the terms of the GNU Lesser General Public
// LIC// License as published by the Free Software Foundation, either
// LIC// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
// LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// LIC// Lesser General Public License for more details.
// LIC//
// LIC// You should have received a copy of the GNU Lesser General Public
// LIC// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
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

#include "generic.h"

using namespace oomph;

namespace TestHelper
{

  //===========================================================================
  /// Number of global rows in the small independent reference matrix.
  //===========================================================================
  const unsigned Nrow = 8;

  //===========================================================================
  /// Numerical tolerance used for all independent adapter comparisons.
  //===========================================================================
  const double Tolerance = 1.0e-12;

  //===========================================================================
  /// Identify the mathematical action used by a reference calculation.
  //===========================================================================
  enum ActionKind
  {
    Identity_action,
    Diagonal_action,
    Lumped_action
  };

  //===========================================================================
  /// Identify the row ownership patterns exercised by the MPI test.
  //===========================================================================
  enum DistributionLayout
  {
    Uneven_layout,
    Leading_zero_row_layout,
    Interior_zero_row_layout,
    Trailing_zero_row_layout
  };

  //===========================================================================
  /// Report whether every process passed a test.
  ///
  /// Every process calls this function, including one that has found a local
  /// failure. The reduction therefore completes before the next Tpetra or
  /// oomph-lib operation can enter a collective.
  /// Returns success or failure.
  //===========================================================================
  bool collective_test_result(const bool& local_result,
                              const OomphCommunicator* communicator_pt,
                              const std::string& test_name)
  {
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
        oomph_info << "Failed Tpetra preconditioner test: " << test_name
                   << " on rank " << communicator_pt->my_rank() << std::endl;
      }
      return false;
    }
    return true;
  }


  //===========================================================================
  /// Return the local row count for a deliberately chosen ownership layout.
  ///
  /// The layouts are rank ordered and their nonempty intervals are contiguous.
  /// They are constructed with zero local rows at the leading, interior or
  /// trailing rank while retaining a positive global problem dimension.
  //===========================================================================
  unsigned local_row_count_for_layout(
    const DistributionLayout& layout,
    const unsigned& nproc,
    const unsigned& rank)
  {
    if (nproc == 1)
    {
      return Nrow;
    }

    if (layout == Uneven_layout)
    {
      if (nproc == 2)
      {
        if (rank == 0)
        {
          return 3;
        }
        return 5;
      }
      if (nproc == 3)
      {
        if (rank == 0)
        {
          return 1;
        }
        if (rank == 1)
        {
          return 3;
        }
        return 4;
      }
      if (rank == 0)
      {
        return 1;
      }
      if (rank == 1)
      {
        return 3;
      }
      if (rank == 2)
      {
        return 2;
      }
      return 2;
    }

    if (layout == Leading_zero_row_layout)
    {
      if (rank == 0)
      {
        return 0;
      }
      if (nproc == 2)
      {
        return 8;
      }
      if (nproc == 3)
      {
        if (rank == 1)
        {
          return 3;
        }
        return 5;
      }
      if (rank == 1)
      {
        return 2;
      }
      if (rank == 2)
      {
        return 3;
      }
      return 3;
    }

    if (layout == Interior_zero_row_layout)
    {
      if (nproc == 2)
      {
        return local_row_count_for_layout(Uneven_layout, nproc, rank);
      }
      if (nproc == 3)
      {
        if (rank == 0)
        {
          return 3;
        }
        if (rank == 1)
        {
          return 0;
        }
        return 5;
      }
      if (rank == 0)
      {
        return 2;
      }
      if (rank == 1)
      {
        return 3;
      }
      if (rank == 2)
      {
        return 0;
      }
      return 3;
    }

    if (rank == nproc - 1)
    {
      return 0;
    }
    if (nproc == 2)
    {
      return 8;
    }
    if (nproc == 3)
    {
      if (rank == 0)
      {
        return 3;
      }
      return 5;
    }
    if (rank == 0)
    {
      return 2;
    }
    return 3;
  }


  //===========================================================================
  /// Build a positive-dimensional distribution for one test layout.
  //===========================================================================
  void build_distribution(const DistributionLayout& layout,
                          const OomphCommunicator* communicator_pt,
                          LinearAlgebraDistribution& distribution)
  {
    const unsigned nproc =
      static_cast<unsigned>(communicator_pt->nproc());
    const unsigned rank =
      static_cast<unsigned>(communicator_pt->my_rank());
    const unsigned local_row_count =
      local_row_count_for_layout(layout, nproc, rank);

    unsigned first_row = 0;
    unsigned global_row_count = Nrow;

#ifdef OOMPH_HAS_MPI
    if (!communicator_pt->serial_communicator())
    {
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
#else
    (void)rank;
#endif

    distribution.build(
      communicator_pt, first_row, local_row_count, global_row_count);
  }

  //===========================================================================
  /// Check collectively whether every MPI process has changed ownership.
  ///
  /// LinearAlgebraDistribution equality includes the local ownership range,
  /// so a local comparison is insufficient: one process may retain the same
  /// rows while another process changes. The MPI minimum reduction ensures
  /// that every process makes the same subsequent map-construction decision.
  //===========================================================================
  bool all_processes_have_different_ownership(
    const LinearAlgebraDistribution& original_distribution,
    const LinearAlgebraDistribution& candidate_distribution)
  {
    const OomphCommunicator* communicator_pt =
      original_distribution.communicator_pt();
    bool ownership_changed_on_every_process =
      candidate_distribution != original_distribution;
#ifdef OOMPH_HAS_MPI
    if (communicator_pt->nproc() > 1)
    {
      int local_ownership_is_different = 0;
      if (ownership_changed_on_every_process)
      {
        local_ownership_is_different = 1;
      }
      int global_ownership_is_different =
        local_ownership_is_different;
      MPI_Allreduce(&local_ownership_is_different,
                    &global_ownership_is_different,
                    1,
                    MPI_INT,
                    MPI_MIN,
                    communicator_pt->mpi_comm());
      ownership_changed_on_every_process =
        (global_ownership_is_different != 0);
    }
#endif
    return ownership_changed_on_every_process;
  }

  //===========================================================================
  /// Build an alternative ownership distribution for repeated-setup tests.
  ///
  /// All processes first construct the leading-zero-row layout. If that
  /// layout is not different from the original ownership on every process,
  /// all processes construct the trailing-zero-row layout instead. The
  /// fallback also handles tests whose initial layout already has a
  /// leading zero-row process. In a serial build no ownership change is
  /// possible, so the single process retains the same global distribution.
  //===========================================================================
  bool build_changed_distribution(
    const LinearAlgebraDistribution& original_distribution,
    LinearAlgebraDistribution& changed_distribution)
  {
    const OomphCommunicator* communicator_pt =
      original_distribution.communicator_pt();
    build_distribution(
      Leading_zero_row_layout,
      communicator_pt,
      changed_distribution);

    bool ownership_changed = all_processes_have_different_ownership(
      original_distribution, changed_distribution);
    if (!ownership_changed &&
        communicator_pt->nproc() > 1)
    {
      build_distribution(
        Trailing_zero_row_layout,
        communicator_pt,
        changed_distribution);

      ownership_changed = all_processes_have_different_ownership(
        original_distribution, changed_distribution);
    }

    if (communicator_pt->nproc() == 1)
    {
      return true;
    }
    return ownership_changed;
  }

  //===========================================================================
  /// Return the input value used by the independent preconditioner oracles.
  //===========================================================================
  double input_value(const unsigned& global_row,
                     const unsigned& column,
                     const double& seed);

  //===========================================================================
  /// Check an oomph-lib vector against independently calculated values.
  //===========================================================================
  bool check_oomph_vector(
    const DoubleVector& vector,
    const LinearAlgebraDistribution& expected_distribution,
    const Vector<double>& expected_values,
    const std::string& description);


  //===========================================================================
  /// Build the small distributed CR matrix used to set up every preconditioner.
  ///
  /// Row g contains two entries:
  ///
  ///   A(g,g) = 2+g,
  ///   A(g,(g+1) mod Nrow) = 0.5.
  ///
  /// The diagonal and row sums are therefore known independently as 2+g and
  /// 2.5+g. The off-diagonal entry makes the lumped action distinct from the
  /// diagonal action without requiring any matrix operation in the oracle.
  //===========================================================================
  void build_reference_matrix(const LinearAlgebraDistribution& distribution,
                              CRDoubleMatrix& matrix)
  {
    Vector<double> values;
    Vector<int> column_index;
    const unsigned nrow_local = distribution.nrow_local();
    Vector<int> row_start(nrow_local + 1);
    row_start[0] = 0;

    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      const unsigned off_diagonal_column = (global_row + 1) % Nrow;

      column_index.push_back(static_cast<int>(global_row));
      values.push_back(2.0 + static_cast<double>(global_row));
      column_index.push_back(static_cast<int>(off_diagonal_column));
      values.push_back(0.5);
      row_start[local_row + 1] = static_cast<int>(values.size());
    }

    matrix.build(
      &distribution, Nrow, values, column_index, row_start);
  }


  //===========================================================================
  /// Build a diagonal-only matrix with independently prescribed diagonal
  /// entries.
  ///
  /// Row g contains only A(g,g) = diagonal_offset + g. Removing the stored
  /// off-diagonal entries changes the matrix sparsity while leaving the
  /// diagonal action independently predictable.
  //===========================================================================
  void build_diagonal_only_matrix(
    const LinearAlgebraDistribution& distribution,
    CRDoubleMatrix& matrix,
    const double& diagonal_offset)
  {
    Vector<double> values;
    Vector<int> column_index;
    const unsigned nrow_local = distribution.nrow_local();
    Vector<int> row_start(nrow_local + 1);
    row_start[0] = 0;

    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      column_index.push_back(static_cast<int>(global_row));
      values.push_back(diagonal_offset + static_cast<double>(global_row));
      row_start[local_row + 1] = static_cast<int>(values.size());
    }

    matrix.build(
      &distribution, Nrow, values, column_index, row_start);
  }

  //===========================================================================
  /// Build a diagonal matrix with explicitly stored zero off-diagonal entries.
  ///
  /// The zero entries change the sparsity graph without changing the
  /// mathematical matrix. This is useful for checking that an explicit setup
  /// rebuilds Ifpack2 symbolic data rather than retaining the graph from the
  /// previous matrix.
  //===========================================================================
  void build_diagonal_with_explicit_zero_entries(
    const LinearAlgebraDistribution& distribution,
    CRDoubleMatrix& matrix,
    const double& diagonal_offset)
  {
    Vector<double> values;
    Vector<int> column_index;
    const unsigned nrow_local = distribution.nrow_local();
    Vector<int> row_start(nrow_local + 1);
    row_start[0] = 0;

    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      const unsigned zero_column = (global_row + 1) % Nrow;
      column_index.push_back(static_cast<int>(global_row));
      values.push_back(diagonal_offset + static_cast<double>(global_row));
      column_index.push_back(static_cast<int>(zero_column));
      values.push_back(0.0);
      row_start[local_row + 1] = static_cast<int>(values.size());
    }

    matrix.build(
      &distribution, Nrow, values, column_index, row_start);
  }

  //===========================================================================
  /// Build a block-lower-triangular matrix local to each MPI process.
  ///
  /// Every owned row contains its diagonal and, except for the first local
  /// row, one coupling to the preceding locally owned row. There are no
  /// off-process couplings. Consequently RILUK with level zero and ILUT with
  /// their original sparsity pattern both have an independently calculable
  /// forward-substitution action, including for uneven distributions and
  /// ranks with zero rows.
  //===========================================================================
  void build_local_lower_triangular_matrix(
    const LinearAlgebraDistribution& distribution,
    CRDoubleMatrix& matrix,
    const double& diagonal_offset,
    const double& lower_value)
  {
    Vector<double> values;
    Vector<int> column_index;
    const unsigned nrow_local = distribution.nrow_local();
    Vector<int> row_start(nrow_local + 1);
    row_start[0] = 0;

    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      if (local_row > 0)
      {
        const unsigned preceding_global_row = global_row - 1;
        column_index.push_back(static_cast<int>(preceding_global_row));
        values.push_back(lower_value);
      }
      column_index.push_back(static_cast<int>(global_row));
      values.push_back(diagonal_offset + static_cast<double>(global_row));
      row_start[local_row + 1] = static_cast<int>(values.size());
    }

    matrix.build(
      &distribution, Nrow, values, column_index, row_start);
  }

  //===========================================================================
  /// Return the reference relaxation factor for one diagonal entry.
  ///
  /// For a diagonal matrix, Richardson and damped Jacobi have the scalar
  /// recurrence
  ///
  ///   x_(k+1) = (1-w) x_k + w r / A_ii.
  ///
  /// Forward Gauss-Seidel has the same recurrence on this matrix. A symmetric
  /// Gauss-Seidel sweep consists of a forward and a backward sweep, so it
  /// applies the same scalar recurrence twice per requested sweep.
  //===========================================================================
  double relaxation_reference_factor(
    const TrilinosIfpack2Preconditioner::Ifpack2_preconditioner_types& type,
    const double& diagonal,
    const double& damping_factor,
    const unsigned& sweeps)
  {
    unsigned n_scalar_sweeps = sweeps;
    if (type == TrilinosIfpack2Preconditioner::Symmetric_Gauss_Seidel)
    {
      n_scalar_sweeps = 2 * sweeps;
    }

    double factor = 0.0;
    for (unsigned sweep = 0; sweep < n_scalar_sweeps; ++sweep)
    {
      if (type == TrilinosIfpack2Preconditioner::Richardson)
      {
        factor = (1.0 - damping_factor * diagonal) * factor +
                 damping_factor;
      }
      else
      {
        factor = (1.0 - damping_factor) * factor +
                 damping_factor / diagonal;
      }
    }
    return factor;
  }

  //===========================================================================
  /// Check one relaxation algorithm against its diagonal-matrix recurrence.
  ///
  /// The individual checks are deliberately kept in this one test so that
  /// every relaxation method is exercised through exactly the same lifecycle.
  ///
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_ifpack2_relaxation(
    const LinearAlgebraDistribution& distribution,
    const TrilinosIfpack2Preconditioner::Ifpack2_preconditioner_types& type,
    const std::string& description)
  {
    // Test 1: Construct the baseline distributed diagonal problem and set
    // up the selected relaxation method. Every global row has a different
    // diagonal value, so the expected action is sensitive to the row number.
    // Two sweeps and damping 0.5 are deliberately selected so that the
    // reference action exercises the configured relaxation recurrence rather
    // than a trivial one-step division. The wrapper always starts relaxation
    // from zero, matching the independent recurrence below.
    const double damping_factor = 0.5;
    const unsigned sweeps = 2;
    const double input_seed = 0.85;
    CRDoubleMatrix matrix;
    build_diagonal_only_matrix(distribution, matrix, 2.0);

    TrilinosIfpack2Preconditioner preconditioner;
    if (type == TrilinosIfpack2Preconditioner::Richardson)
    {
      preconditioner.set_preconditioner_richardson();
    }
    else if (type == TrilinosIfpack2Preconditioner::Jacobi)
    {
      preconditioner.set_preconditioner_jacobi();
    }
    else if (type == TrilinosIfpack2Preconditioner::Forward_Gauss_Seidel)
    {
      preconditioner.set_preconditioner_forward_gauss_seidel();
    }
    else
    {
      preconditioner.set_preconditioner_symmetric_gauss_seidel();
    }
    preconditioner.relaxation_damping_factor() = damping_factor;
    preconditioner.relaxation_sweeps() = sweeps;
    preconditioner.setup(&matrix);

    DoubleVector input(&distribution, 0.0);
    const unsigned nrow_local = distribution.nrow_local();
    Vector<double> expected(nrow_local, 0.0);
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
    {
      const unsigned global_row = distribution.first_row() + local_index;
      const double input_entry = input_value(global_row, 0, input_seed);
      const double diagonal = 2.0 + static_cast<double>(global_row);
      input.values_pt()[local_index] = input_entry;
      expected[local_index] =
        relaxation_reference_factor(type, diagonal, damping_factor, sweeps) *
        input_entry;
    }

    // Test 1 continued: Apply the completed preconditioner to an output
    // vector initially filled with NaNs. The checker verifies that the
    // wrapper overwrites those entries, preserves the expected distribution,
    // produces finite values and agrees with the independently evaluated
    // scalar recurrence.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    DoubleVector output(&distribution, nan);
    preconditioner.preconditioner_solve(input, output);
    bool passed =
      check_oomph_vector(output, distribution, expected, description);

    // Test 2: Apply the same completed Ifpack2 object again without setup().
    // A new output vector is used so that this test detects accidental
    // dependence on the previous output and confirms that the input vector
    // and retained preconditioner state are not modified by application.
    DoubleVector repeated_output;
    preconditioner.preconditioner_solve(input, repeated_output);
    passed = check_oomph_vector(
               repeated_output,
               distribution,
               expected,
               description + " repeated application") &&
             passed;

    // Test 3: Call setup() again with the unchanged matrix and apply the
    // rebuilt object. The comparison checks the explicit repeated-setup
    // lifecycle and confirms that rebuilding does not change the expected
    // mathematical action or invalidate the retained Tpetra distribution.
    preconditioner.setup(&matrix);
    DoubleVector repeated_setup_output;
    preconditioner.preconditioner_solve(input, repeated_setup_output);
    passed = check_oomph_vector(
               repeated_setup_output,
               distribution,
               expected,
               description + " repeated setup") &&
             passed;

    // Test 4: Change every diagonal value in the existing matrix, rebuild
    // the preconditioner and recompute the scalar reference action. This
    // checks that numerical relaxation data follows changed matrix values
    // rather than being reused from the first setup.
    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      matrix.value()[local_row] = 3.0 + static_cast<double>(global_row);
      const double input_entry = input.values_pt()[local_row];
      expected[local_row] =
        relaxation_reference_factor(
          type,
          3.0 + static_cast<double>(global_row),
          damping_factor,
          sweeps) *
        input_entry;
    }
    preconditioner.setup(&matrix);
    DoubleVector changed_value_output;
    preconditioner.preconditioner_solve(input, changed_value_output);
    passed = check_oomph_vector(
               changed_value_output,
               distribution,
               expected,
               description + " changed values") &&
             passed;

    // Test 5: Replace the matrix by one with a different sparsity graph,
    // including explicit zero off-diagonal entries. Rebuild the object and
    // compare with a reference based on the new diagonal. This checks that
    // symbolic matrix and Ifpack2 state are rebuilt when sparsity changes.
    CRDoubleMatrix changed_sparsity_matrix;
    build_diagonal_with_explicit_zero_entries(
      distribution, changed_sparsity_matrix, 4.0);
    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      const double input_entry = input.values_pt()[local_row];
      expected[local_row] =
        relaxation_reference_factor(
          type,
          4.0 + static_cast<double>(global_row),
          damping_factor,
          sweeps) *
        input_entry;
    }
    preconditioner.setup(&changed_sparsity_matrix);
    DoubleVector changed_sparsity_output;
    preconditioner.preconditioner_solve(input, changed_sparsity_output);
    passed = check_oomph_vector(
               changed_sparsity_output,
               distribution,
               expected,
               description + " changed sparsity") &&
             passed;

    // Test 6: Replace both the matrix and its row distribution with an
    // ownership distribution that differs from the original one in MPI
    // runs. Recompute the input and expected output from the new global row
    // numbers, then compare the result. This checks changed ownership,
    // local indexing, output-map construction and participation by ranks
    // that own no rows.
    LinearAlgebraDistribution changed_distribution;
    if (!build_changed_distribution(distribution, changed_distribution))
    {
      passed = false;
    }
    CRDoubleMatrix changed_distribution_matrix;
    build_diagonal_only_matrix(
      changed_distribution, changed_distribution_matrix, 5.0);
    preconditioner.setup(&changed_distribution_matrix);

    DoubleVector changed_distribution_input(&changed_distribution, 0.0);
    const unsigned changed_nrow_local =
      changed_distribution.nrow_local();
    Vector<double> changed_distribution_expected(
      changed_nrow_local, 0.0);
    for (unsigned local_index = 0;
         local_index < changed_nrow_local;
         ++local_index)
    {
      const unsigned global_row =
        changed_distribution.first_row() + local_index;
      const double input_entry =
        input_value(global_row, 0, input_seed);
      changed_distribution_input.values_pt()[local_index] = input_entry;
      changed_distribution_expected[local_index] =
        relaxation_reference_factor(
          type,
          5.0 + static_cast<double>(global_row),
          damping_factor,
          sweeps) *
        input_entry;
    }
    DoubleVector changed_distribution_output;
    preconditioner.preconditioner_solve(
      changed_distribution_input, changed_distribution_output);
    passed = check_oomph_vector(
               changed_distribution_output,
               changed_distribution,
               changed_distribution_expected,
               description + " changed distribution") &&
             passed;

    return passed;
  }

  //===========================================================================
  /// Check the independently known local forward-substitution action.
  ///
  /// The individual checks are deliberately kept in this one test so that
  /// RILUK and ILUT are compared through the same lifecycle.
  ///
  /// RILUK with level-of-fill one and ILUT with level-of-fill one retain the
  /// original local pattern in the first case, so their completed factors
  /// represent the test matrix exactly.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_ifpack2_factorization(
    const LinearAlgebraDistribution& distribution,
    const TrilinosIfpack2Preconditioner::Ifpack2_preconditioner_types& type,
    const std::string& description)
  {
    // Test 1: Construct the baseline distributed lower-triangular problem
    // and configure either RILUK or ILUT. The diagonal and subdiagonal are
    // known, level of fill is one, and the thresholds are fixed so that the
    // expected action can be calculated independently by forward
    // substitution without using Ifpack2.
    const double input_seed = 0.85;
    const double lower_value = 0.25;
    CRDoubleMatrix matrix;
    build_local_lower_triangular_matrix(
      distribution, matrix, 3.0, lower_value);

    TrilinosIfpack2Preconditioner preconditioner;
    if (type == TrilinosIfpack2Preconditioner::RILUK)
    {
      preconditioner.set_preconditioner_riluk();
      preconditioner.riluk_level_of_fill() = 1;
      preconditioner.riluk_relaxation_value() = 0.0;
    }
    else
    {
      preconditioner.set_preconditioner_ilut();
      preconditioner.ilut_level_of_fill() = 1.0;
      preconditioner.ilut_drop_tolerance() = 0.1;
    }
    preconditioner.factorization_absolute_threshold() = 0.0;
    preconditioner.factorization_relative_threshold() = 1.0;
    preconditioner.setup(&matrix);

    DoubleVector input(&distribution, 0.0);
    const unsigned nrow_local = distribution.nrow_local();
    Vector<double> expected(nrow_local, 0.0);
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
    {
      const unsigned global_row = distribution.first_row() + local_index;
      input.values_pt()[local_index] =
        input_value(global_row, 0, input_seed);
      double rhs_entry = input.values_pt()[local_index];
      if (local_index > 0)
      {
        rhs_entry -= lower_value * expected[local_index - 1];
      }
      expected[local_index] =
        rhs_entry / (3.0 + static_cast<double>(global_row));
    }

    // Test 1 continued: Apply the completed incomplete factorisation and
    // compare every output entry with the independently calculated forward
    // substitution result. The checker also verifies the output
    // distribution, local length and finiteness of the values.
    DoubleVector output;
    preconditioner.preconditioner_solve(input, output);
    bool passed =
      check_oomph_vector(output, distribution, expected, description);

    // Test 2: Apply the same factors a second time to a new output vector.
    // This checks repeated application, confirms that the input is unchanged
    // and verifies that the retained RILUK or ILUT factors remain usable.
    DoubleVector repeated_output;
    preconditioner.preconditioner_solve(input, repeated_output);
    passed = check_oomph_vector(
               repeated_output,
               distribution,
               expected,
               description + " repeated application") &&
             passed;

    // Test 3: Rebuild the factorisation from the unchanged matrix and apply
    // it again. Agreement with the same independent reference checks the
    // explicit repeated-setup lifecycle.
    preconditioner.setup(&matrix);
    DoubleVector repeated_setup_output;
    preconditioner.preconditioner_solve(input, repeated_setup_output);
    passed = check_oomph_vector(
               repeated_setup_output,
               distribution,
               expected,
               description + " repeated setup") &&
             passed;

    // Test 4: Change every diagonal value in the existing lower-triangular
    // matrix, rebuild the factors and recompute forward substitution. This
    // checks that the numerical factors follow changed matrix values and are
    // not stale copies of the first factorisation.
    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      unsigned diagonal_value_index =
        static_cast<unsigned>(matrix.row_start()[local_row]);
      if (local_row > 0)
      {
        ++diagonal_value_index;
      }
      matrix.value()[diagonal_value_index] =
        4.0 + static_cast<double>(global_row);
      double rhs_entry = input.values_pt()[local_row];
      if (local_row > 0)
      {
        rhs_entry -= lower_value * expected[local_row - 1];
      }
      expected[local_row] =
        rhs_entry / (4.0 + static_cast<double>(global_row));
    }
    preconditioner.setup(&matrix);
    DoubleVector changed_value_output;
    preconditioner.preconditioner_solve(input, changed_value_output);
    passed = check_oomph_vector(
               changed_value_output,
               distribution,
               expected,
               description + " changed values") &&
             passed;

    // Test 5: Replace the lower-triangular matrix by a diagonal matrix with
    // explicit zero off-diagonal entries. Rebuild the factors and compare
    // with direct diagonal division. This checks that the symbolic graph is
    // rebuilt rather than retained from the previous matrix.
    CRDoubleMatrix changed_sparsity_matrix;
    build_diagonal_with_explicit_zero_entries(
      distribution, changed_sparsity_matrix, 5.0);
    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      expected[local_row] =
        input.values_pt()[local_row] /
        (5.0 + static_cast<double>(global_row));
    }
    preconditioner.setup(&changed_sparsity_matrix);
    DoubleVector changed_sparsity_output;
    preconditioner.preconditioner_solve(input, changed_sparsity_output);
    passed = check_oomph_vector(
               changed_sparsity_output,
               distribution,
               expected,
               description + " changed sparsity") &&
             passed;

    // Test 6: Rebuild the factorisation for a genuinely different row
    // distribution in MPI runs and independently repeat forward
    // substitution using the new global row numbers. The comparison checks
    // changed ownership, local indexing, output-map construction and
    // participation by zero-row ranks.
    LinearAlgebraDistribution changed_distribution;
    if (!build_changed_distribution(distribution, changed_distribution))
    {
      passed = false;
    }
    CRDoubleMatrix changed_distribution_matrix;
    build_local_lower_triangular_matrix(
      changed_distribution, changed_distribution_matrix, 6.0, lower_value);
    preconditioner.setup(&changed_distribution_matrix);

    DoubleVector changed_distribution_input(&changed_distribution, 0.0);
    const unsigned changed_nrow_local =
      changed_distribution.nrow_local();
    Vector<double> changed_distribution_expected(
      changed_nrow_local, 0.0);
    for (unsigned local_index = 0;
         local_index < changed_nrow_local;
         ++local_index)
    {
      const unsigned global_row =
        changed_distribution.first_row() + local_index;
      changed_distribution_input.values_pt()[local_index] =
        input_value(global_row, 0, input_seed);
      double rhs_entry =
        changed_distribution_input.values_pt()[local_index];
      if (local_index > 0)
      {
        rhs_entry -=
          lower_value * changed_distribution_expected[local_index - 1];
      }
      changed_distribution_expected[local_index] =
        rhs_entry / (6.0 + static_cast<double>(global_row));
    }
    DoubleVector changed_distribution_output;
    preconditioner.preconditioner_solve(
      changed_distribution_input, changed_distribution_output);
    passed = check_oomph_vector(
               changed_distribution_output,
               changed_distribution,
               changed_distribution_expected,
               description + " changed distribution") &&
             passed;

    return passed;
  }

  //===========================================================================
  /// Exercise all selected Ifpack2 algorithms through the direct wrapper.
  ///
  /// Relaxation is checked against scalar recurrences on a diagonal matrix.
  /// RILUK and ILUT are checked against local forward substitution on a
  /// block-lower-triangular matrix. Every selected algorithm is also rebuilt
  /// from changed values and changed sparsity.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_extended_ifpack2_preconditioners(
    const LinearAlgebraDistribution& distribution)
  {
    bool passed = true;
    // Each algorithm test performs collective Tpetra and Ifpack2 operations.
    // Reconcile its numerical result before deciding whether every process
    // may enter the next algorithm, so a rank-local failure cannot make the
    // processes follow different collective call sequences.
    bool current_result = test_ifpack2_relaxation(
      distribution,
      TrilinosIfpack2Preconditioner::Richardson,
      "Ifpack2 Richardson");
    current_result = collective_test_result(
      current_result,
      distribution.communicator_pt(),
      "Ifpack2 Richardson");
    passed = current_result && passed;
    if (current_result)
    {
      current_result = test_ifpack2_relaxation(
        distribution,
        TrilinosIfpack2Preconditioner::Jacobi,
        "Ifpack2 Jacobi");
      current_result = collective_test_result(
        current_result,
        distribution.communicator_pt(),
        "Ifpack2 Jacobi");
      passed = current_result && passed;
    }
    if (current_result)
    {
      current_result = test_ifpack2_relaxation(
        distribution,
        TrilinosIfpack2Preconditioner::Forward_Gauss_Seidel,
        "Ifpack2 forward Gauss-Seidel");
      current_result = collective_test_result(
        current_result,
        distribution.communicator_pt(),
        "Ifpack2 forward Gauss-Seidel");
      passed = current_result && passed;
    }
    if (current_result)
    {
      current_result = test_ifpack2_relaxation(
        distribution,
        TrilinosIfpack2Preconditioner::Symmetric_Gauss_Seidel,
        "Ifpack2 symmetric Gauss-Seidel");
      current_result = collective_test_result(
        current_result,
        distribution.communicator_pt(),
        "Ifpack2 symmetric Gauss-Seidel");
      passed = current_result && passed;
    }
    if (current_result)
    {
      current_result = test_ifpack2_factorization(
        distribution,
        TrilinosIfpack2Preconditioner::RILUK,
        "Ifpack2 RILUK");
      current_result = collective_test_result(
        current_result,
        distribution.communicator_pt(),
        "Ifpack2 RILUK");
      passed = current_result && passed;
    }
    if (current_result)
    {
      current_result = test_ifpack2_factorization(
        distribution,
        TrilinosIfpack2Preconditioner::ILUT,
        "Ifpack2 ILUT");
      current_result = collective_test_result(
        current_result,
        distribution.communicator_pt(),
        "Ifpack2 ILUT");
      passed = current_result && passed;
    }
    return passed;
  }


  //===========================================================================
  /// Return the independently known scalar factor of one preconditioner action.
  //===========================================================================
  double action_factor(const ActionKind& action, const unsigned& global_row)
  {
    if (action == Identity_action)
    {
      return 1.0;
    }
    if (action == Diagonal_action)
    {
      return 1.0 / (2.0 + static_cast<double>(global_row));
    }
    return 1.0 / (2.5 + static_cast<double>(global_row));
  }


  //===========================================================================
  /// Return an input value defined by global row and multivector column.
  //===========================================================================
  double input_value(const unsigned& global_row,
                     const unsigned& column,
                     const double& seed)
  {
    return seed + 0.37 * static_cast<double>(global_row) +
           0.11 * static_cast<double>(column) + 1.0;
  }


  //===========================================================================
  /// Fill every local Tpetra multivector entry from a global formula.
  //===========================================================================
  void fill_multivector(
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector& multivector,
    const double& seed)
  {
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> map_pt =
      multivector.getMap();
    const unsigned n_vector =
      static_cast<unsigned>(multivector.getNumVectors());

    for (unsigned column = 0; column < n_vector; ++column)
    {
      Teuchos::ArrayRCP<TpetraHelper::TpetraScalar> values =
        multivector.getDataNonConst(column);
      const unsigned nvalue = static_cast<unsigned>(values.size());
      for (unsigned local_index = 0; local_index < nvalue; ++local_index)
      {
        const TpetraHelper::TpetraGlobalOrdinal global_index =
          map_pt->getGlobalElement(
            static_cast<TpetraHelper::TpetraLocalOrdinal>(local_index));
        values[local_index] =
          static_cast<TpetraHelper::TpetraScalar>(input_value(
            static_cast<unsigned>(global_index),
            static_cast<unsigned>(column),
            seed));
      }
    }
  }


  //===========================================================================
  /// Fill a multivector with a prescribed non-finite value.
  //===========================================================================
  void fill_nan(
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector& multivector)
  {
    multivector.putScalar(
      static_cast<TpetraHelper::TpetraScalar>(
        std::numeric_limits<double>::quiet_NaN()));
  }


  //===========================================================================
  /// Check an oomph-lib vector against independently calculated local values.
  ///
  /// The finite-value checks are unconditional so that NaN and infinity can
  /// never pass through the ordinary floating-point comparison accidentally.
  /// The distribution comparison also checks the global size, communicator,
  /// local ownership and serial/distributed mode.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool check_oomph_vector(const DoubleVector& vector,
                          const LinearAlgebraDistribution& expected_distribution,
                          const Vector<double>& expected_values,
                          const std::string& description)
  {
    bool passed = true;
    if (!vector.built())
    {
      passed = false;
    }
    else if (vector.distribution_pt() == 0 ||
             !vector.distribution_pt()->built() ||
             *vector.distribution_pt() != expected_distribution)
    {
      passed = false;
    }
    else if (vector.nrow() != expected_distribution.nrow() ||
             vector.nrow_local() != expected_values.size())
    {
      passed = false;
    }
    else
    {
      const unsigned nrow_local = vector.nrow_local();
      for (unsigned local_index = 0; local_index < nrow_local;
           ++local_index)
      {
        const double actual = vector.values_pt()[local_index];
        const double expected = expected_values[local_index];
        if (!std::isfinite(actual) || !std::isfinite(expected) ||
            std::fabs(actual - expected) > Tolerance)
        {
          passed = false;
        }
      }
    }

    if (!passed)
    {
      oomph_info << "Incorrect oomph-lib Ifpack2 result: " << description
                 << std::endl;
    }
    return passed;
  }


  //===========================================================================
  /// Apply an Ifpack2 wrapper and compare against z_i = r_i / A_ii.
  ///
  /// The input values are retained independently to verify that the wrapper
  /// does not modify its const input. The output starts prebuilt and contains
  /// NaNs, so a correct solve must construct the required result distribution
  /// and overwrite every locally owned entry, including the zero-row case.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool check_ifpack2_application(
    TrilinosIfpack2Preconditioner& preconditioner,
    const LinearAlgebraDistribution& distribution,
    const double& diagonal_offset,
    const std::string& description)
  {
    const double input_seed = 0.85;
    DoubleVector input(&distribution, 0.0);
    const unsigned nrow_local = distribution.nrow_local();
    Vector<double> original_input(nrow_local, 0.0);
    Vector<double> expected(nrow_local, 0.0);
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
    {
      const unsigned global_row = distribution.first_row() + local_index;
      const double input_value = TestHelper::input_value(
        global_row, 0, input_seed);
      input.values_pt()[local_index] = input_value;
      original_input[local_index] = input_value;
      expected[local_index] =
        input_value / (diagonal_offset + static_cast<double>(global_row));
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    DoubleVector output(&distribution, nan);
    preconditioner.preconditioner_solve(input, output);

    bool passed =
      check_oomph_vector(output, distribution, expected, description);
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
    {
      const double actual_input = input.values_pt()[local_index];
      if (!std::isfinite(actual_input) ||
          std::fabs(actual_input - original_input[local_index]) > Tolerance)
      {
        passed = false;
      }
    }

    DoubleVector repeated_output;
    preconditioner.preconditioner_solve(input, repeated_output);
    passed = check_oomph_vector(
               repeated_output,
               distribution,
               expected,
               description + " repeated application") &&
             passed;

    return passed;
  }


  //===========================================================================
  /// Exercise the complete Ifpack2 diagonal setup and application lifecycle.
  ///
  /// The matrix is first set up and applied, then set up again without
  /// changing its values. Its diagonal values are subsequently changed in
  /// place and the sparsity is finally changed by replacing the matrix with a
  /// diagonal-only representation. Each setup must rebuild the Tpetra and
  /// Ifpack2 state from the current matrix.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_ifpack2_preconditioner(
    const LinearAlgebraDistribution& distribution)
  {
    CRDoubleMatrix matrix;
    build_reference_matrix(distribution, matrix);

    TrilinosIfpack2Preconditioner preconditioner;
    preconditioner.setup(&matrix);
    bool passed = check_ifpack2_application(
      preconditioner, distribution, 2.0, "Ifpack2 initial setup");

    preconditioner.setup(&matrix);
    passed = check_ifpack2_application(
               preconditioner,
               distribution,
               2.0,
               "Ifpack2 repeated setup with unchanged matrix") &&
             passed;

    const unsigned nrow_local = distribution.nrow_local();
    for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
    {
      const unsigned global_row = distribution.first_row() + local_row;
      matrix.value()[2 * local_row] = 3.0 + static_cast<double>(global_row);
    }
    preconditioner.setup(&matrix);
    passed = check_ifpack2_application(
               preconditioner,
               distribution,
               3.0,
               "Ifpack2 setup after diagonal change") &&
             passed;

    CRDoubleMatrix diagonal_only_matrix;
    build_diagonal_only_matrix(distribution, diagonal_only_matrix, 4.0);
    preconditioner.setup(&diagonal_only_matrix);
    passed = check_ifpack2_application(
               preconditioner,
               distribution,
               4.0,
               "Ifpack2 setup after sparsity change") &&
             passed;

    return passed;
  }


  //===========================================================================
  /// Construct global expected values for one independent preconditioner
  /// action.
  //===========================================================================
  Vector<double> expected_action(const ActionKind& action,
                                 const unsigned& n_vector,
                                 const double& seed)
  {
    Vector<double> expected(Nrow * n_vector, 0.0);
    for (unsigned column = 0; column < n_vector; ++column)
    {
      for (unsigned global_row = 0; global_row < Nrow; ++global_row)
      {
        expected[column * Nrow + global_row] =
          action_factor(action, global_row) *
          input_value(global_row, column, seed);
      }
    }
    return expected;
  }


  //===========================================================================
  /// Check a Tpetra multivector's map, local ownership and values.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool check_multivector(
    const OomphLibPreconditionerTpetraOperator::TpetraMultiVector& multivector,
    const Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap>&
      expected_map_pt,
    const Vector<double>& expected_values,
    const unsigned& n_vector,
    const std::string& description)
  {
    bool passed = true;
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> map_pt =
      multivector.getMap();
    if (map_pt.is_null())
    {
      passed = false;
    }
    else
    {
      if (multivector.getNumVectors() != n_vector)
      {
        passed = false;
      }
      if (map_pt->getGlobalNumElements() != Nrow)
      {
        passed = false;
      }
      if (map_pt->getLocalNumElements() !=
          expected_map_pt->getLocalNumElements())
      {
        passed = false;
      }
      if (!map_pt->isSameAs(*expected_map_pt))
      {
        passed = false;
      }

      for (unsigned column = 0; column < n_vector; ++column)
      {
        Teuchos::ArrayRCP<const TpetraHelper::TpetraScalar> values =
          multivector.getData(column);
        const unsigned nvalue = static_cast<unsigned>(values.size());
        for (unsigned local_index = 0; local_index < nvalue; ++local_index)
        {
          const TpetraHelper::TpetraGlobalOrdinal global_index =
            map_pt->getGlobalElement(
              static_cast<TpetraHelper::TpetraLocalOrdinal>(local_index));
          const double actual = static_cast<double>(values[local_index]);
          const double expected =
            expected_values[column * Nrow + static_cast<unsigned>(global_index)];
          if (!std::isfinite(actual) || !std::isfinite(expected) ||
              std::fabs(actual - expected) > Tolerance)
          {
            passed = false;
          }
        }
      }
    }

    if (!passed)
    {
      oomph_info << "Incorrect Tpetra preconditioner result: " << description
                 << " on rank " << expected_map_pt->getComm()->getRank()
                 << std::endl;
    }
    return passed;
  }


  //===========================================================================
  /// Check the Tpetra map against the independently constructed oomph-lib
  /// distribution, including every locally owned global index.
  /// Returns success or failure.
  //===========================================================================
  bool check_map_ownership(
    const Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap>&
      map_pt,
    const LinearAlgebraDistribution& distribution,
    const std::string& description)
  {
    bool passed = true;
    if (map_pt.is_null())
    {
      passed = false;
    }
    else
    {
      if (map_pt->getGlobalNumElements() != distribution.nrow())
      {
        passed = false;
      }
      if (map_pt->getLocalNumElements() != distribution.nrow_local())
      {
        passed = false;
      }

      for (unsigned local_index = 0;
           local_index < distribution.nrow_local();
           ++local_index)
      {
        unsigned expected_global_index = local_index;
        if (distribution.distributed())
        {
          expected_global_index = distribution.first_row() + local_index;
        }
        const TpetraHelper::TpetraGlobalOrdinal actual_global_index =
          map_pt->getGlobalElement(
            static_cast<TpetraHelper::TpetraLocalOrdinal>(local_index));
        if (static_cast<unsigned>(actual_global_index) !=
            expected_global_index)
        {
          passed = false;
        }
      }
    }

    if (!passed)
    {
      oomph_info << "Incorrect Tpetra map ownership: " << description
                 << std::endl;
    }
    return passed;
  }


  //===========================================================================
  /// Compare two multivectors without using the preconditioner as an oracle.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool compare_multivectors(
    const OomphLibPreconditionerTpetraOperator::TpetraMultiVector& first,
    const OomphLibPreconditionerTpetraOperator::TpetraMultiVector& second,
    const std::string& description)
  {
    bool passed = true;
    if (first.getNumVectors() != second.getNumVectors())
    {
      passed = false;
    }
    if (first.getMap().is_null() || second.getMap().is_null())
    {
      passed = false;
    }
    else if (!first.getMap()->isSameAs(*second.getMap()))
    {
      passed = false;
    }

    if (passed)
    {
      const unsigned n_vector =
        static_cast<unsigned>(first.getNumVectors());
      for (unsigned column = 0; column < n_vector; ++column)
      {
        Teuchos::ArrayRCP<const TpetraHelper::TpetraScalar> first_values =
          first.getData(column);
        Teuchos::ArrayRCP<const TpetraHelper::TpetraScalar> second_values =
          second.getData(column);
        const unsigned nvalue = static_cast<unsigned>(first_values.size());
        for (unsigned local_index = 0; local_index < nvalue; ++local_index)
        {
          const double first_value =
            static_cast<double>(first_values[local_index]);
          const double second_value =
            static_cast<double>(second_values[local_index]);
          if (!std::isfinite(first_value) || !std::isfinite(second_value) ||
              std::fabs(first_value - second_value) > Tolerance)
          {
            passed = false;
          }
        }
      }
    }

    if (!passed)
    {
      oomph_info << "Tpetra multivector comparison failed: " << description
                 << std::endl;
    }
    return passed;
  }


  //===========================================================================
  /// Form a linear combination of two one-column multivectors.
  //===========================================================================
  void form_linear_combination(
    const OomphLibPreconditionerTpetraOperator::TpetraMultiVector& first,
    const OomphLibPreconditionerTpetraOperator::TpetraMultiVector& second,
    const double& first_coefficient,
    const double& second_coefficient,
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector& result)
  {
    Teuchos::ArrayRCP<const TpetraHelper::TpetraScalar> first_values =
      first.getData(0);
    Teuchos::ArrayRCP<const TpetraHelper::TpetraScalar> second_values =
      second.getData(0);
    Teuchos::ArrayRCP<TpetraHelper::TpetraScalar> result_values =
      result.getDataNonConst(0);

    const unsigned nvalue = static_cast<unsigned>(result_values.size());
    for (unsigned local_index = 0; local_index < nvalue; ++local_index)
    {
      result_values[local_index] =
        static_cast<TpetraHelper::TpetraScalar>(
          first_coefficient * static_cast<double>(first_values[local_index]) +
          second_coefficient *
            static_cast<double>(second_values[local_index]));
    }
  }


  //===========================================================================
  /// Exercise all Tpetra scaling, multivector, aliasing and repeatability
  /// semantics for one supported mathematical action.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_action_semantics(
    const ActionKind& action,
    OomphLibPreconditionerTpetraOperator& adapter,
    const LinearAlgebraDistribution& distribution,
    const std::string& action_name)
  {
    bool passed = true;
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> map_pt =
      adapter.getRangeMap();
    const TpetraHelper::TpetraScalar one =
      static_cast<TpetraHelper::TpetraScalar>(1.0);
    const TpetraHelper::TpetraScalar zero =
      static_cast<TpetraHelper::TpetraScalar>(0.0);
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap>
      domain_map_pt = adapter.getDomainMap();
    if (map_pt.is_null() || domain_map_pt.is_null() ||
        !domain_map_pt->isSameAs(*map_pt))
    {
      passed = false;
    }
    passed = check_map_ownership(map_pt, distribution, action_name) && passed;

    // Ordinary application: beta=0 must overwrite even a NaN-filled Y.
    {
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
        map_pt, 1, true);
      fill_multivector(X, 0.25);
      fill_nan(Y);
      adapter.apply(X, Y, Teuchos::NO_TRANS, one, zero);
      passed = check_multivector(
                 Y,
                 map_pt,
                 expected_action(action, 1, 0.25),
                 1,
                 action_name + " ordinary application") &&
               passed;
    }

    // Nontrivial alpha and beta with a finite, nonzero initial output.
    {
      const double alpha = 2.25;
      const double beta = -0.75;
      const double input_seed = 1.5;
      const double output_seed = -0.4;
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
        map_pt, 1, true);
      fill_multivector(X, input_seed);
      fill_multivector(Y, output_seed);
      adapter.apply(X,
                    Y,
                    Teuchos::NO_TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(alpha),
                    static_cast<TpetraHelper::TpetraScalar>(beta));

      Vector<double> expected(Nrow, 0.0);
      for (unsigned global_row = 0; global_row < Nrow; ++global_row)
      {
        expected[global_row] =
          alpha * action_factor(action, global_row) *
            input_value(global_row, 0, input_seed) +
          beta * input_value(global_row, 0, output_seed);
      }
      passed = check_multivector(
                 Y,
                 map_pt,
                 expected,
                 1,
                 action_name + " alpha beta combination") &&
               passed;
    }

    // alpha=0 and beta=0 must not inspect either input or prior output.
    {
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
        map_pt, 1, true);
      fill_nan(X);
      fill_nan(Y);
      adapter.apply(X, Y, Teuchos::NO_TRANS, zero, zero);
      Vector<double> expected(Nrow, 0.0);
      passed = check_multivector(
                 Y,
                 map_pt,
                 expected,
                 1,
                 action_name + " zero alpha and beta") &&
               passed;
    }

    // alpha=0 and nonzero beta must scale Y without inspecting X.
    {
      const double beta = -1.75;
      const double output_seed = 0.9;
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
        map_pt, 1, true);
      fill_nan(X);
      fill_multivector(Y, output_seed);
      adapter.apply(X,
                    Y,
                    Teuchos::NO_TRANS,
                    zero,
                    static_cast<TpetraHelper::TpetraScalar>(beta));

      Vector<double> expected(Nrow, 0.0);
      for (unsigned global_row = 0; global_row < Nrow; ++global_row)
      {
        expected[global_row] =
          beta * input_value(global_row, 0, output_seed);
      }
      passed = check_multivector(
                 Y,
                 map_pt,
                 expected,
                 1,
                 action_name + " zero alpha nonzero beta") &&
               passed;
    }

    // Three independent multivector columns must be processed separately.
    {
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 3, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
        map_pt, 3, true);
      fill_multivector(X, 2.1);
      fill_nan(Y);
      adapter.apply(X, Y, Teuchos::NO_TRANS, one, zero);
      passed = check_multivector(
                 Y,
                 map_pt,
                 expected_action(action, 3, 2.1),
                 3,
                 action_name + " multiple columns") &&
               passed;
    }

    // Exact input/output aliasing is tested with nontrivial alpha and beta.
    {
      const double alpha = 1.25;
      const double beta = -0.25;
      const double seed = -0.7;
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X_and_Y(
        map_pt, 2, true);
      fill_multivector(X_and_Y, seed);
      adapter.apply(X_and_Y,
                    X_and_Y,
                    Teuchos::NO_TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(alpha),
                    static_cast<TpetraHelper::TpetraScalar>(beta));

      Vector<double> expected(2 * Nrow, 0.0);
      for (unsigned column = 0; column < 2; ++column)
      {
        for (unsigned global_row = 0; global_row < Nrow; ++global_row)
        {
          const double original =
            input_value(global_row, column, seed);
          expected[column * Nrow + global_row] =
            alpha * action_factor(action, global_row) * original +
            beta * original;
        }
      }
      passed = check_multivector(
                 X_and_Y,
                 map_pt,
                 expected,
                 2,
                 action_name + " exact aliasing") &&
               passed;
    }

    // Repeated application and repeatability use the same input and must
    // produce the same independently calculated result each time.
    {
      const double seed = 3.2;
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
        map_pt, 2, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector first_result(
        map_pt, 2, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector second_result(
        map_pt, 2, true);
      fill_multivector(X, seed);
      fill_nan(first_result);
      fill_nan(second_result);
      adapter.apply(X, first_result, Teuchos::NO_TRANS, one, zero);
      adapter.apply(X, first_result, Teuchos::NO_TRANS, one, zero);
      adapter.apply(X, second_result, Teuchos::NO_TRANS, one, zero);
      passed = check_multivector(
                 first_result,
                 map_pt,
                 expected_action(action, 2, seed),
                 2,
                 action_name + " repeated application") &&
               passed;
      passed = compare_multivectors(
                 first_result, second_result, action_name + " repeatability") &&
               passed;
    }

    // Linearity is checked against an independently formed linear combination
    // of input vectors, not against another call used as the sole oracle.
    {
      const double first_seed = -1.1;
      const double second_seed = 0.6;
      const double first_coefficient = 1.75;
      const double second_coefficient = -0.45;
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector first_input(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector second_input(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector combined_input(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector first_result(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector second_result(
        map_pt, 1, true);
      OomphLibPreconditionerTpetraOperator::TpetraMultiVector combined_result(
        map_pt, 1, true);
      fill_multivector(first_input, first_seed);
      fill_multivector(second_input, second_seed);
      form_linear_combination(first_input,
                              second_input,
                              first_coefficient,
                              second_coefficient,
                              combined_input);
      fill_nan(first_result);
      fill_nan(second_result);
      fill_nan(combined_result);
      adapter.apply(first_input, first_result, Teuchos::NO_TRANS, one, zero);
      adapter.apply(second_input, second_result, Teuchos::NO_TRANS, one, zero);
      adapter.apply(
        combined_input, combined_result, Teuchos::NO_TRANS, one, zero);

      Vector<double> expected(Nrow, 0.0);
      for (unsigned global_row = 0; global_row < Nrow; ++global_row)
      {
        const double combined_value =
          first_coefficient * input_value(global_row, 0, first_seed) +
          second_coefficient * input_value(global_row, 0, second_seed);
        expected[global_row] =
          action_factor(action, global_row) * combined_value;
      }
      passed = check_multivector(
                 combined_result,
                 map_pt,
                 expected,
                 1,
                 action_name + " linearity reference") &&
               passed;

      OomphLibPreconditionerTpetraOperator::TpetraMultiVector linear_combination(
        map_pt, 1, true);
      form_linear_combination(first_result,
                              second_result,
                              first_coefficient,
                              second_coefficient,
                              linear_combination);
      passed = compare_multivectors(
                 combined_result,
                 linear_combination,
                 action_name + " linearity combination") &&
               passed;
    }

    return passed;
  }


#ifdef PARANOID
  //===========================================================================
  /// Check that TRANS and CONJ_TRANS are rejected explicitly.
  ///
  /// The adapter's defensive rejection checks are compiled only in PARANOID
  /// builds, so this validation test is compiled and run under the same guard.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_transpose_rejection(
    OomphLibPreconditionerTpetraOperator& adapter,
    const std::string& action_name)
  {
    bool passed = true;
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> map_pt =
      adapter.getRangeMap();
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
      map_pt, 1, true);
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
      map_pt, 1, true);
    fill_multivector(X, 0.4);
    fill_multivector(Y, -0.2);

    if (adapter.hasTransposeApply())
    {
      passed = false;
    }

    bool transpose_rejected = false;
    try
    {
      adapter.apply(X,
                    Y,
                    Teuchos::TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(1.0),
                    static_cast<TpetraHelper::TpetraScalar>(0.0));
    }
    catch (const std::exception&)
    {
      transpose_rejected = true;
    }
    if (!transpose_rejected)
    {
      passed = false;
    }

    bool conjugate_transpose_rejected = false;
    try
    {
      adapter.apply(X,
                    Y,
                    Teuchos::CONJ_TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(1.0),
                    static_cast<TpetraHelper::TpetraScalar>(0.0));
    }
    catch (const std::exception&)
    {
      conjugate_transpose_rejected = true;
    }
    if (!conjugate_transpose_rejected)
    {
      passed = false;
    }

    if (!passed)
    {
      oomph_info << "Transpose rejection failed for " << action_name
                 << std::endl;
    }
    return passed;
  }


  //===========================================================================
  /// Check incompatible input/output maps and a mismatched preconditioner
  /// distribution.
  /// Returns true for success; false for failure.
  //===========================================================================
  bool test_incompatible_maps(
    OomphLibPreconditionerTpetraOperator& adapter,
    Preconditioner& preconditioner,
    const OomphCommunicator* communicator_pt,
    const std::string& action_name)
  {
    bool passed = true;
    const bool distribute = communicator_pt->nproc() > 1;
    LinearAlgebraDistribution bad_distribution(
      communicator_pt, Nrow + 1, distribute);
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap>
      bad_map_pt = TpetraHelper::create_map(&bad_distribution);
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap>
      valid_map_pt = adapter.getRangeMap();

    OomphLibPreconditionerTpetraOperator::TpetraMultiVector valid_input(
      valid_map_pt, 1, true);
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector valid_output(
      valid_map_pt, 1, true);
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector bad_input(
      bad_map_pt, 1, true);
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector bad_output(
      bad_map_pt, 1, true);

    bool bad_input_rejected = false;
    try
    {
      adapter.apply(bad_input,
                    valid_output,
                    Teuchos::NO_TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(1.0),
                    static_cast<TpetraHelper::TpetraScalar>(0.0));
    }
    catch (const std::exception&)
    {
      bad_input_rejected = true;
    }
    if (!bad_input_rejected)
    {
      passed = false;
    }

    bool bad_output_rejected = false;
    try
    {
      adapter.apply(valid_input,
                    bad_output,
                    Teuchos::NO_TRANS,
                    static_cast<TpetraHelper::TpetraScalar>(1.0),
                    static_cast<TpetraHelper::TpetraScalar>(0.0));
    }
    catch (const std::exception&)
    {
      bad_output_rejected = true;
    }
    if (!bad_output_rejected)
    {
      passed = false;
    }

    // This adapter has a map that is valid for bad_distribution, but the
    // underlying preconditioner was set up on the original distribution.
    // Applying it must reject the mismatch rather than reinterpret entries.
    OomphLibPreconditionerTpetraOperator mismatched_adapter(
      &preconditioner, &bad_distribution);
    bool mismatched_preconditioner_rejected = false;
    try
    {
      mismatched_adapter.apply(bad_input,
                               bad_output,
                               Teuchos::NO_TRANS,
                               static_cast<TpetraHelper::TpetraScalar>(1.0),
                               static_cast<TpetraHelper::TpetraScalar>(0.0));
    }
    catch (const std::exception&)
    {
      mismatched_preconditioner_rejected = true;
    }
    if (!mismatched_preconditioner_rejected)
    {
      passed = false;
    }

    if (!passed)
    {
      oomph_info << "Incompatible map/distribution rejection failed for "
                 << action_name << std::endl;
    }
    return passed;
  }
#endif


  //===========================================================================
  /// Verify alpha=0 does not require an independent preconditioner setup.
  ///
  /// This is a direct test of the Tpetra contract: the operator may
  /// short-circuit when alpha is zero, so no oomph-lib preconditioner action
  /// should be invoked merely to compute beta*Y.
  //===========================================================================
  bool test_zero_alpha_without_setup(
    const LinearAlgebraDistribution& distribution)
  {
    IdentityPreconditioner unsetup_preconditioner;
    OomphLibPreconditionerTpetraOperator adapter(
      &unsetup_preconditioner, &distribution);
    Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> map_pt =
      adapter.getRangeMap();
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector X(
      map_pt, 1, true);
    OomphLibPreconditionerTpetraOperator::TpetraMultiVector Y(
      map_pt, 1, true);
    fill_nan(X);
    fill_nan(Y);
    adapter.apply(X,
                  Y,
                  Teuchos::NO_TRANS,
                  static_cast<TpetraHelper::TpetraScalar>(0.0),
                  static_cast<TpetraHelper::TpetraScalar>(0.0));
    Vector<double> expected(Nrow, 0.0);
    bool passed = check_map_ownership(
      map_pt, distribution, "alpha=0 without preconditioner setup");
    passed = check_multivector(
               Y,
               map_pt,
               expected,
               1,
               "alpha=0 without preconditioner setup") &&
             passed;
    return passed;
  }


  //===========================================================================
  /// Set up one selected oomph-lib preconditioner and exercise the adapter.
  /// Returns true for success; false for failure.
  //===========================================================================
  template<class PRECONDITIONER>
  bool test_preconditioner(
    const ActionKind& action,
    const std::string& action_name,
    const OomphCommunicator* communicator_pt,
    const LinearAlgebraDistribution& distribution)
  {
    CRDoubleMatrix matrix;
    build_reference_matrix(distribution, matrix);

    PRECONDITIONER preconditioner;
    Preconditioner* const preconditioner_pt = &preconditioner;
    preconditioner_pt->setup(&matrix);

    OomphLibPreconditionerTpetraOperator adapter(
      &preconditioner, &distribution);
    bool passed =
      test_action_semantics(action, adapter, distribution, action_name);
#ifdef PARANOID
    passed = test_transpose_rejection(adapter, action_name) && passed;
    passed = test_incompatible_maps(
               adapter, preconditioner, communicator_pt, action_name) &&
             passed;
#endif
    return passed;
  }

} // namespace

using namespace TestHelper;


//===start_of_main===========================================================
/// Test the Tpetra adapter independently of Belos convergence.
//===start_of_main===========================================================
int main(int argc, char** argv)
{
  MPI_Helpers::init(argc, argv, true);
  const OomphCommunicator* communicator_pt = MPI_Helpers::communicator_pt();
  const unsigned nproc =
    static_cast<unsigned>(communicator_pt->nproc());

  if (nproc > 4)
  {
    oomph_info << "The Tpetra preconditioner test supports at most four "
               << "MPI processes." << std::endl;
#ifdef OOMPH_HAS_MPI
    if (nproc > 1)
    {
      MPI_Abort(communicator_pt->mpi_comm(), 1);
      return 1;
    }
#endif
    MPI_Helpers::finalize();
    return 1;
  }

  // These layouts intentionally include ranks with no local entries. The
  // warning describes possible downstream limitations, but this adapter test
  // specifically verifies that its map and vector copies handle those ranks.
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

  try
  {
    bool all_tests_passed = true;

    Vector<DistributionLayout> layouts;
    layouts.push_back(Uneven_layout);
    if (nproc >= 2)
    {
      layouts.push_back(Leading_zero_row_layout);
      layouts.push_back(Trailing_zero_row_layout);
    }
    if (nproc >= 3)
    {
      layouts.push_back(Interior_zero_row_layout);
    }

    const unsigned nlayout = layouts.size();
    for (unsigned layout_index = 0; layout_index < nlayout;
         ++layout_index)
    {
      LinearAlgebraDistribution distribution;
      build_distribution(layouts[layout_index], communicator_pt, distribution);

      bool layout_passed = test_zero_alpha_without_setup(distribution);
      layout_passed = collective_test_result(
        layout_passed, communicator_pt, "alpha=0 short circuit");
      all_tests_passed = layout_passed && all_tests_passed;

      bool identity_passed = test_preconditioner<IdentityPreconditioner>(
        Identity_action, "identity", communicator_pt, distribution);
      identity_passed = collective_test_result(
        identity_passed, communicator_pt, "identity adapter");
      all_tests_passed = identity_passed && all_tests_passed;

      bool diagonal_passed = test_preconditioner<MatrixBasedDiagPreconditioner>(
        Diagonal_action, "diagonal", communicator_pt, distribution);
      diagonal_passed = collective_test_result(
        diagonal_passed, communicator_pt, "diagonal adapter");
      all_tests_passed = diagonal_passed && all_tests_passed;

      bool ifpack2_passed = test_ifpack2_preconditioner(distribution);
      ifpack2_passed = collective_test_result(
        ifpack2_passed, communicator_pt, "Ifpack2 diagonal preconditioner");
      all_tests_passed = ifpack2_passed && all_tests_passed;

      bool extended_ifpack2_passed =
        test_extended_ifpack2_preconditioners(distribution);
      extended_ifpack2_passed = collective_test_result(
        extended_ifpack2_passed,
        communicator_pt,
        "extended Ifpack2 preconditioners");
      all_tests_passed = extended_ifpack2_passed && all_tests_passed;

      bool lumped_passed =
        test_preconditioner<MatrixBasedLumpedPreconditioner<CRDoubleMatrix>>(
          Lumped_action, "lumped", communicator_pt, distribution);
      lumped_passed = collective_test_result(
        lumped_passed, communicator_pt, "lumped adapter");
      all_tests_passed = lumped_passed && all_tests_passed;
    }

    if (!all_tests_passed)
    {
      oomph_info << "Test for Tpetra preconditioner operator failed"
                 << std::endl;
      MPI_Helpers::finalize();
      return 1;
    }

    oomph_info << "Test for Tpetra preconditioner operator passed"
               << std::endl;
    oomph_info << "Test for Ifpack2 diagonal preconditioner passed"
               << std::endl;
    oomph_info << "Test for extended Ifpack2 preconditioners passed"
               << std::endl;
    MPI_Helpers::finalize();
    return 0;
  }
  catch (const std::exception& error)
  {
    oomph_info << "Tpetra preconditioner test exception on rank "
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
}
