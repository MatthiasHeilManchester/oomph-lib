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
// LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
// LIC// 02110-1301  USA.
// LIC//
// LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
// LIC//
// LIC//====================================================================

#ifndef OOMPH_TRILINOS_IFPACK2_PRECONDITIONER_HEADER
#define OOMPH_TRILINOS_IFPACK2_PRECONDITIONER_HEADER

#ifdef HAVE_CONFIG_H
#include <oomph-lib-config.h>
#endif

#ifdef OOMPH_HAS_NEW_TRILINOS

#include <string>

#include "Ifpack2_Diagonal.hpp"
#include "Ifpack2_ILUT.hpp"
#include "Ifpack2_RILUK.hpp"
#include "Ifpack2_Relaxation.hpp"
#include "Tpetra_RowMatrix.hpp"

#include "preconditioner.h"
#include "trilinos_tpetra_helper.h"

namespace oomph
{

  //===========================================================================
  /// Wrapper for selected Trilinos 17 Ifpack2 preconditioners.
  ///
  /// The wrapper implements the oomph-lib preconditioner action
  ///
  ///   z = P^{-1} r,
  ///
  /// by converting the oomph-lib CRDoubleMatrix to a cached Tpetra matrix and
  /// retaining a completed Ifpack2 object. The selected action is one of
  /// diagonal scaling, Richardson, Jacobi, forward Gauss-Seidel, symmetric
  /// Gauss-Seidel, RILUK or ILUT. The oomph-lib matrix, communicator and
  /// iterative solver remain caller-owned; the converted Tpetra matrix, map
  /// and Ifpack2 object are owned by this wrapper through Teuchos
  /// reference-counted pointers.
  ///
  /// The relaxation algorithms apply a fixed number of local relaxation
  /// sweeps. Richardson and Jacobi use Tpetra matrix-vector products, while
  /// Gauss-Seidel is sequential within each MPI process and Jacobi between
  /// processes. RILUK and ILUT factor only the locally owned diagonal block;
  /// consequently their distributed action is a nonoverlapping
  /// subdomain preconditioner and is generally nonsymmetric.
  ///
  /// Richardson applies
  /// \f$x^{(k+1)}=x^{(k)}+\omega(b-Ax^{(k)})\f$, while Jacobi applies
  /// damped diagonal correction and Gauss-Seidel applies damped triangular
  /// correction using updated values in the selected sweep direction.
  /// Symmetric Gauss-Seidel performs a forward and a backward sweep. The
  /// number of sweeps and the initial iterate are controlled by the
  /// corresponding Ifpack2 relaxation parameters.
  ///
  /// RILUK computes an incomplete local LU factorization with an integer
  /// level of fill. ILUT computes a thresholded incomplete local LU
  /// factorization: its Ifpack2 level-of-fill is a fill multiplier, not the
  /// integer ILU(k) parameter used by RILUK or the original Ifpack ILUT
  /// nomenclature. Neither factorization provides an explicit overlap
  /// parameter.
  ///
  /// The wrapper deliberately uses oomph-lib's established Preconditioner
  /// interface. The existing generic Tpetra operator adapter will provide the
  /// initial Belos integration path. Direct use of the underlying Ifpack2
  /// Tpetra operator could avoid intermediate oomph-lib DoubleVector
  /// conversions, but that optimization should only be considered after
  /// careful profiling demonstrates a worthwhile benefit. Any future
  /// optimization must preserve this preconditioner's setup lifecycle and
  /// ownership semantics.
  ///
  //===========================================================================
  class TrilinosIfpack2Preconditioner : public Preconditioner
  {
  public:
    /// The Ifpack2 algorithms exposed through this oomph-lib wrapper.
    enum Ifpack2_preconditioner_types
    {
      Diagonal,
      Richardson,
      Jacobi,
      Forward_Gauss_Seidel,
      Symmetric_Gauss_Seidel,
      RILUK,
      ILUT
    };

    // Shorthands

    /// Tpetra scalar type used by the Trilinos 17 configuration.
    using TpetraScalar = TpetraHelper::TpetraScalar;

    /// Tpetra local ordinal type used by the Trilinos 17 configuration.
    using TpetraLocalOrdinal = TpetraHelper::TpetraLocalOrdinal;

    /// Tpetra global ordinal type used by the Trilinos 17 configuration.
    using TpetraGlobalOrdinal = TpetraHelper::TpetraGlobalOrdinal;

    /// Tpetra node type used by the Trilinos 17 configuration.
    using TpetraNode = TpetraHelper::TpetraNode;

    /// Tpetra map type used by the preconditioner.
    using TpetraMap = TpetraHelper::TpetraMap;

    /// Tpetra vector type used for the oomph-lib input and output.
    using TpetraVector = TpetraHelper::TpetraVector;

    /// Tpetra row-matrix type required by Ifpack2::Diagonal.
    using TpetraRowMatrix = Tpetra::RowMatrix<TpetraScalar,
                                              TpetraLocalOrdinal,
                                              TpetraGlobalOrdinal,
                                              TpetraNode>;

    /// Ifpack2 diagonal preconditioner type used by this wrapper.
    using Ifpack2Diagonal = Ifpack2::Diagonal<TpetraRowMatrix>;

    /// Ifpack2 relaxation preconditioner type used by this wrapper.
    using Ifpack2Relaxation = Ifpack2::Relaxation<TpetraRowMatrix>;

    /// Ifpack2 RILUK preconditioner type used by this wrapper.
    using Ifpack2RILUK = Ifpack2::RILUK<TpetraRowMatrix>;

    /// Ifpack2 ILUT preconditioner type used by this wrapper.
    using Ifpack2ILUT = Ifpack2::ILUT<TpetraRowMatrix>;

    /// Common Ifpack2 preconditioner interface retained after setup.
    using Ifpack2Preconditioner = Ifpack2::Preconditioner<TpetraScalar,
                                                          TpetraLocalOrdinal,
                                                          TpetraGlobalOrdinal,
                                                          TpetraNode>;

    /// Constructor. No Tpetra or Ifpack2 state is created before setup().
    TrilinosIfpack2Preconditioner();

    /// Destructor. Release all owned Tpetra and Ifpack2 resources.
    ~TrilinosIfpack2Preconditioner() override;

    /// Broken copy constructor.
    TrilinosIfpack2Preconditioner(const TrilinosIfpack2Preconditioner&) =
      delete;

    /// Broken assignment operator.
    void operator=(const TrilinosIfpack2Preconditioner&) = delete;

    /// Make the base-class setup overload visible.
    using Preconditioner::setup;

    /// Select the diagonal preconditioner.
    void set_preconditioner_diagonal()
    {
      Preconditioner_type = Diagonal;
    }

    /// Select the Richardson relaxation preconditioner.
    void set_preconditioner_richardson()
    {
      Preconditioner_type = Richardson;
    }

    /// Select the Jacobi relaxation preconditioner.
    void set_preconditioner_jacobi()
    {
      Preconditioner_type = Jacobi;
    }

    /// Select the forward Gauss-Seidel relaxation preconditioner.
    void set_preconditioner_forward_gauss_seidel()
    {
      Preconditioner_type = Forward_Gauss_Seidel;
    }

    /// Select the symmetric Gauss-Seidel relaxation preconditioner.
    void set_preconditioner_symmetric_gauss_seidel()
    {
      Preconditioner_type = Symmetric_Gauss_Seidel;
    }

    /// Select the RILUK incomplete factorization preconditioner.
    void set_preconditioner_riluk()
    {
      Preconditioner_type = RILUK;
    }

    /// Select the ILUT incomplete factorization preconditioner.
    void set_preconditioner_ilut()
    {
      Preconditioner_type = ILUT;
    }

    /// Access the selected Ifpack2 preconditioner type.
    unsigned& preconditioner_type()
    {
      return Preconditioner_type;
    }

    /// Access the selected Ifpack2 preconditioner type (const version).
    const unsigned& preconditioner_type() const
    {
      return Preconditioner_type;
    }

    /// Access the Ifpack2 "relaxation: damping factor" \f$\omega\f$.
    ///
    /// The default is 1.0. For Richardson this is the Richardson step
    /// length; for Jacobi and Gauss-Seidel it is the damping or SOR factor.
    double& relaxation_damping_factor()
    {
      return Relaxation_damping_factor;
    }

    /// Access the Ifpack2 "relaxation: sweeps" parameter.
    ///
    /// The default is one sweep. Symmetric Gauss-Seidel performs one forward
    /// and one backward sweep for each requested sweep.
    unsigned& relaxation_sweeps()
    {
      return Relaxation_sweeps;
    }

    /// Enable Ifpack2's "relaxation: zero starting solution" parameter.
    ///
    /// With the default setting, every application starts from zero rather
    /// than from the values already present in the output vector.
    void enable_relaxation_zero_starting_solution()
    {
      Relaxation_zero_starting_solution = true;
    }

    /// Disable a zero initial iterate for every relaxation application.
    void disable_relaxation_zero_starting_solution()
    {
      Relaxation_zero_starting_solution = false;
    }

    /// Does relaxation applications start from zero?
    bool relaxation_zero_starting_solution() const
    {
      return Relaxation_zero_starting_solution;
    }

    /// Get/set the RILUK "fact: iluk level-of-fill" integer.
    ///
    /// This is the incomplete-factorization level k. The conservative default
    /// is zero; larger values retain more fill in the local L and U factors.
    unsigned& riluk_level_of_fill()
    {
      return RILUK_level_of_fill;
    }

    /// Get/set the RILUK "fact: relax value" parameter.
    ///
    /// This controls the modified incomplete-factorization diagonal
    /// relaxation. The default is zero.
    double& riluk_relaxation_value()
    {
      return RILUK_relaxation_value;
    }

    /// Get/set the ILUT "fact: ilut level-of-fill" multiplier.
    ///
    /// Ifpack2 requires this value to be at least 1.0. It controls additional
    /// fill relative to the original local sparsity pattern and is not the
    /// integer ILU(k) level. The default is 1.0.
    double& ilut_level_of_fill()
    {
      return ILUT_level_of_fill;
    }

    /// Get/set the ILUT "fact: drop tolerance" parameter.
    ///
    /// Entries below this magnitude threshold are eligible for dropping. The
    /// default is zero, which disables threshold dropping.
    double& ilut_drop_tolerance()
    {
      return ILUT_drop_tolerance;
    }

    /// Get/set Ifpack2's "fact: absolute threshold" parameter.
    ///
    /// This perturbs incomplete-factorization diagonal entries by an absolute
    /// threshold. The default is zero.
    double& factorization_absolute_threshold()
    {
      return Factorization_absolute_threshold;
    }

    /// Get/set Ifpack2's "fact: relative threshold" parameter.
    ///
    /// This scales incomplete-factorization diagonal entries relatively. The
    /// default is one.
    double& factorization_relative_threshold()
    {
      return Factorization_relative_threshold;
    }

    /// Set up the selected Ifpack2 preconditioner for matrix_pt.
    void setup() override;

    /// Apply z = P^{-1} r using the completed Ifpack2 object.
    void preconditioner_solve(const DoubleVector& r, DoubleVector& z) override;

    /// Release the converted matrix, map and Ifpack2 preconditioner.
    void clean_up_memory() override;

  private:
#ifdef PARANOID
    /// Check matrix and distribution inputs before Tpetra collectives.
    void validate_setup_inputs(const DoubleMatrixBase* matrix_pt,
                               const CRDoubleMatrix* cr_matrix_pt) const;

    /// Check selected algorithm parameters before Ifpack2 setup.
    void validate_configuration(const OomphCommunicator* communicator_pt) const;

    /// Check an input vector before constructing a Tpetra vector.
    void validate_application_inputs(const DoubleVector& r) const;

    /// Propagate a local validation failure over the active communicator.
    void validate_collectively(const OomphCommunicator* communicator_pt,
                               const bool& local_validation_failed,
                               const std::string& local_error) const;
#endif

    /// Return a descriptive name for the selected Ifpack2 algorithm.
    std::string preconditioner_type_name() const;

    /// Cached Tpetra matrix converted from the user-owned oomph-lib matrix.
    Teuchos::RCP<TpetraHelper::TpetraMatrix> Tpetra_matrix_pt;

    /// Cached square map used by the input and output Tpetra vectors.
    Teuchos::RCP<const TpetraMap> Tpetra_map_pt;

    /// Selected Ifpack2 algorithm.
    unsigned Preconditioner_type;

    /// Relaxation damping factor.
    double Relaxation_damping_factor;

    /// Number of relaxation sweeps.
    unsigned Relaxation_sweeps;

    /// Whether relaxation starts every application from zero.
    bool Relaxation_zero_starting_solution;

    /// RILUK level of fill.
    unsigned RILUK_level_of_fill;

    /// RILUK modified-factorization relaxation value.
    double RILUK_relaxation_value;

    /// ILUT level-of-fill multiplier.
    double ILUT_level_of_fill;

    /// ILUT drop tolerance.
    double ILUT_drop_tolerance;

    /// Absolute threshold used to perturb incomplete-factorization diagonals.
    double Factorization_absolute_threshold;

    /// Relative threshold used to perturb incomplete-factorization diagonals.
    double Factorization_relative_threshold;

    /// Completed Ifpack2 preconditioner.
    Teuchos::RCP<Ifpack2Preconditioner> Ifpack2_preconditioner_pt;
  };

} // namespace oomph

#endif

#endif
