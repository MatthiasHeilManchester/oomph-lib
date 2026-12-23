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

#ifndef OOMPH_TRILINOS_TPETRA_PRECONDITIONER_HEADER
#define OOMPH_TRILINOS_TPETRA_PRECONDITIONER_HEADER

#ifdef HAVE_CONFIG_H
#include <oomph-lib-config.h>
#endif

#ifdef OOMPH_HAS_NEW_TRILINOS

#include <string>

#include "general_purpose_preconditioners.h"
#include "preconditioner.h"
#include "trilinos_tpetra_helper.h"

#include "Tpetra_MultiVector.hpp"
#include "Tpetra_Operator.hpp"

namespace oomph
{

  //===========================================================================
  /// Thin Tpetra operator adapter for selected oomph-lib preconditioners.
  ///
  /// The operator represented by this class is the fixed mathematical action
  ///
  ///   z = P^{-1} r,
  ///
  /// supplied by Preconditioner::preconditioner_solve(). The adapter does not
  /// own the oomph-lib preconditioner and does not call its setup() method.
  /// The caller must keep the preconditioner and its expected distribution
  /// alive and unchanged for at least as long as this adapter is used, and
  /// must complete preconditioner setup before applying the adapter with a
  /// nonzero alpha.
  ///
  /// The initial implementation deliberately accepts only
  /// IdentityPreconditioner, MatrixBasedDiagPreconditioner and
  /// MatrixBasedLumpedPreconditioner<CRDoubleMatrix>. In particular, it does
  /// not alter or globalise the existing CR ILU implementation.
  //===========================================================================
  class OomphLibPreconditionerTpetraOperator
    : public Tpetra::Operator<TpetraHelper::TpetraScalar,
                              TpetraHelper::TpetraLocalOrdinal,
                              TpetraHelper::TpetraGlobalOrdinal,
                              TpetraHelper::TpetraNode>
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

    /// Tpetra map type used by this square operator.
    using TpetraMap = TpetraHelper::TpetraMap;

    /// Tpetra multivector type used by apply().
    using TpetraMultiVector = Tpetra::MultiVector<TpetraScalar,
                                                  TpetraLocalOrdinal,
                                                  TpetraGlobalOrdinal,
                                                  TpetraNode>;

    /// Constructor. The preconditioner and distribution are non-owning.
    OomphLibPreconditionerTpetraOperator(
      Preconditioner* const preconditioner_pt,
      const LinearAlgebraDistribution* const distribution_pt);

    /// Destructor. The adapter does not delete the preconditioner or
    /// distribution supplied to its constructor.
    ~OomphLibPreconditionerTpetraOperator() override {}

    /// Broken copy constructor.
    OomphLibPreconditionerTpetraOperator(
      const OomphLibPreconditionerTpetraOperator&) = delete;

    /// Broken assignment operator.
    void operator=(const OomphLibPreconditionerTpetraOperator&) = delete;

    /// Return the map of the input multivector.
    Teuchos::RCP<const TpetraMap> getDomainMap() const override;

    /// Return the map of the output multivector.
    Teuchos::RCP<const TpetraMap> getRangeMap() const override;

    /// Transpose application is not provided by this adapter.
    bool hasTransposeApply() const override
    {
      return false;
    }

    /// Apply the oomph-lib preconditioner to every column of X.
    ///
    /// For Teuchos::NO_TRANS this computes
    ///
    ///   Y <- alpha P^{-1} X + beta Y,
    ///
    /// where P^{-1} is supplied by the already set-up oomph-lib
    /// preconditioner. In PARANOID builds, TRANS and CONJ_TRANS are rejected
    /// explicitly because these preconditioners do not provide transpose
    /// actions.
    void apply(const TpetraMultiVector& X,
               TpetraMultiVector& Y,
               Teuchos::ETransp mode,
               TpetraScalar alpha,
               TpetraScalar beta) const override;

  private:
#ifdef PARANOID
    /// Check that the supplied preconditioner is one of the supported types.
    void validate_supported_preconditioner() const;

    /// Check maps and column counts before accessing multivector entries.
    void validate_application_inputs(const TpetraMultiVector& X,
                                     const TpetraMultiVector& Y) const;

    /// Check that the caller completed preconditioner setup.
    void validate_preconditioner_distribution() const;

    /// Check a preconditioner result on every MPI process before continuing.
    void validate_preconditioner_result(const DoubleVector& output) const;

    /// Propagate local validation failures consistently over the communicator.
    void validate_collectively(const bool& local_validation_failed,
                               const std::string& local_error) const;
#endif

    /// Non-owning pointer to the oomph-lib preconditioner.
    Preconditioner* Preconditioner_pt;

    /// Non-owning pointer to the distribution used by the preconditioner.
    const LinearAlgebraDistribution* Distribution_pt;

    /// The square Tpetra map for both the domain and range.
    Teuchos::RCP<const TpetraMap> Map_pt;
  };

} // namespace oomph

#endif

#endif
