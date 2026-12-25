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
#include "Tpetra_RowMatrix.hpp"

#include "preconditioner.h"
#include "trilinos_tpetra_helper.h"

namespace oomph
{

  //===========================================================================
  /// Wrapper for the Trilinos 17 Ifpack2 diagonal preconditioner.
  ///
  /// The wrapper implements the oomph-lib preconditioner action
  ///
  ///   z = P^{-1} r,  with  P = diag(A),
  ///
  /// by converting the oomph-lib CRDoubleMatrix to a cached Tpetra matrix and
  /// retaining a completed Ifpack2::Diagonal object. The oomph-lib matrix,
  /// communicator and iterative solver remain caller-owned; the converted
  /// Tpetra matrix, map and Ifpack2 object are owned by this wrapper through
  /// Teuchos reference-counted pointers.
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
    using TpetraRowMatrix =
      Tpetra::RowMatrix<TpetraScalar,
                        TpetraLocalOrdinal,
                        TpetraGlobalOrdinal,
                        TpetraNode>;

    /// Ifpack2 diagonal preconditioner type used by this wrapper.
    using Ifpack2Diagonal = Ifpack2::Diagonal<TpetraRowMatrix>;

    /// Constructor. No Tpetra or Ifpack2 state is created before setup().
    TrilinosIfpack2Preconditioner();

    /// Destructor. Release all owned Tpetra and Ifpack2 resources.
    ~TrilinosIfpack2Preconditioner() override;

    /// Broken copy constructor.
    TrilinosIfpack2Preconditioner(
      const TrilinosIfpack2Preconditioner&) = delete;

    /// Broken assignment operator.
    void operator=(const TrilinosIfpack2Preconditioner&) = delete;

    /// Make the base-class setup overload visible.
    using Preconditioner::setup;

    /// Set up the Ifpack2 diagonal preconditioner for matrix_pt.
    void setup() override;

    /// Apply z = P^{-1} r using the completed Ifpack2 diagonal object.
    void preconditioner_solve(const DoubleVector& r, DoubleVector& z) override;

    /// Release the converted matrix, map and Ifpack2 preconditioner.
    void clean_up_memory() override;

  private:
#ifdef PARANOID
    /// Check matrix and distribution inputs before Tpetra collectives.
    void validate_setup_inputs(const DoubleMatrixBase* matrix_pt,
                               const CRDoubleMatrix* cr_matrix_pt) const;

    /// Check an input vector before constructing a Tpetra vector.
    void validate_application_inputs(const DoubleVector& r) const;

    /// Propagate a local validation failure over the active communicator.
    void validate_collectively(const OomphCommunicator* communicator_pt,
                               const bool& local_validation_failed,
                               const std::string& local_error) const;
#endif

    /// Cached Tpetra matrix converted from the user-owned oomph-lib matrix.
    Teuchos::RCP<TpetraHelper::TpetraMatrix> Tpetra_matrix_pt;

    /// Cached square map used by the input and output Tpetra vectors.
    Teuchos::RCP<const TpetraMap> Tpetra_map_pt;

    /// Completed Ifpack2 diagonal preconditioner.
    Teuchos::RCP<Ifpack2Diagonal> Ifpack2_preconditioner_pt;
  };

} // namespace oomph

#endif

#endif
