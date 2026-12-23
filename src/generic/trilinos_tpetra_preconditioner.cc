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

#ifdef OOMPH_HAS_NEW_TRILINOS

#ifdef OOMPH_HAS_MPI
#include "mpi.h"
#endif

#include <sstream>
#include <string>

#include "oomph_definitions.h"
#include "oomph_utilities.h"
#include "trilinos_tpetra_preconditioner.h"

namespace oomph
{

  //===========================================================================
  /// Constructor. Store non-owning pointers and construct the compatible
  /// square Tpetra map without setting up the oomph-lib preconditioner.
  //===========================================================================
  OomphLibPreconditionerTpetraOperator::OomphLibPreconditionerTpetraOperator(
    Preconditioner* const preconditioner_pt,
    const LinearAlgebraDistribution* const distribution_pt)
    : Preconditioner_pt(preconditioner_pt),
      Distribution_pt(distribution_pt),
      Map_pt(Teuchos::null)
  {
#ifdef PARANOID
    if (Preconditioner_pt == 0)
    {
      throw OomphLibError(
        "Cannot construct an oomph-lib Tpetra preconditioner operator from a "
        "null preconditioner pointer.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }

    if (Distribution_pt == 0)
    {
      throw OomphLibError(
        "Cannot construct an oomph-lib Tpetra preconditioner operator from a "
        "null distribution pointer.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }

    if (Distribution_pt->communicator_pt() == 0)
    {
      throw OomphLibError(
        "The distribution supplied to the oomph-lib Tpetra preconditioner "
        "operator has no communicator.",
        OOMPH_CURRENT_FUNCTION,
        OOMPH_EXCEPTION_LOCATION);
    }

    bool local_validation_failed = false;
    std::string validation_error;
    if (!Distribution_pt->built())
    {
      local_validation_failed = true;
      validation_error =
        "The distribution supplied to the oomph-lib Tpetra preconditioner "
        "operator has not been built.";
    }
    validate_collectively(local_validation_failed, validation_error);

    validate_supported_preconditioner();
#endif

    // The helper performs the Tpetra-specific collective map construction.
    // It does not access or set up the preconditioner's internal state.
    Map_pt = TpetraHelper::create_map(Distribution_pt);
  }


  //===========================================================================
  /// Return the Tpetra map describing the input space.
  //===========================================================================
  Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> OomphLibPreconditionerTpetraOperator::
    getDomainMap() const
  {
    return Map_pt;
  }


  //===========================================================================
  /// Return the Tpetra map describing the output space.
  //===========================================================================
  Teuchos::RCP<const OomphLibPreconditionerTpetraOperator::TpetraMap> OomphLibPreconditionerTpetraOperator::
    getRangeMap() const
  {
    return Map_pt;
  }


#ifdef PARANOID

  //===========================================================================
  /// The supported-preconditioner restriction below is deliberately temporary.
  ///
  /// Stage IA has independently validated the identity, diagonal and lumped
  /// preconditioners only. The mathematical Tpetra adapter interface is not
  /// inherently restricted to those classes, so this check must be revisited
  /// when generic block preconditioners are introduced. We do not intend to
  /// maintain an ever-growing list of dynamic_cast checks; the future
  /// extension should provide a more general capability-based restriction.
  /// Check that the adapter has only been constructed around one of the
  /// fixed linear preconditioners supported in Stage IA.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::validate_supported_preconditioner()
    const
  {
    const bool is_identity =
      dynamic_cast<IdentityPreconditioner*>(Preconditioner_pt) != 0;
    const bool is_diagonal =
      dynamic_cast<MatrixBasedDiagPreconditioner*>(Preconditioner_pt) != 0;
    const bool is_lumped =
      dynamic_cast<MatrixBasedLumpedPreconditioner<CRDoubleMatrix>*>(
        Preconditioner_pt) != 0;

    bool local_validation_failed = false;
    std::string validation_error;
    if (!is_identity && !is_diagonal && !is_lumped)
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib Tpetra preconditioner operator currently supports "
        "only IdentityPreconditioner, MatrixBasedDiagPreconditioner and "
        "MatrixBasedLumpedPreconditioner<CRDoubleMatrix>.";
    }
    validate_collectively(local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Validate the Tpetra maps before any oomph-lib vector is constructed.
  ///
  /// Tpetra::Map::isSameAs() includes communicator congruence and the global
  /// and local global-ID lists. Its collective use is delayed until the
  /// inexpensive local checks have succeeded on every process. This prevents
  /// one process with an obviously incompatible communicator from skipping a
  /// collective entered by the other processes.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::validate_application_inputs(
    const TpetraMultiVector& X, const TpetraMultiVector& Y) const
  {
    bool local_validation_failed = false;
    std::string validation_error;

    // The column-count check prevents the per-column loop below from reading
    // or writing a column that exists in only one multivector. The map checks
    // are split into two stages. First, local communicator sizes, ranks and
    // local lengths are checked without entering a Tpetra collective. Only
    // after every process has passed those checks do we call isSameAs(), which
    // compares the communicator and the complete global-ID ownership lists.
    // This ordering prevents one process with an obviously incompatible map
    // from skipping a collective operation entered by its peers.
    if (X.getNumVectors() != Y.getNumVectors())
    {
      local_validation_failed = true;
      validation_error =
        "The input and output Tpetra multivectors must have the same number "
        "of columns.";
    }

    Teuchos::RCP<const TpetraMap> input_map_pt = X.getMap();
    Teuchos::RCP<const TpetraMap> output_map_pt = Y.getMap();
    if (input_map_pt.is_null())
    {
      local_validation_failed = true;
      validation_error = "The input Tpetra multivector has a null map.";
    }
    if (output_map_pt.is_null())
    {
      local_validation_failed = true;
      validation_error = "The output Tpetra multivector has a null map.";
    }

    if (!input_map_pt.is_null())
    {
      if (input_map_pt->getComm()->getSize() != Map_pt->getComm()->getSize())
      {
        local_validation_failed = true;
        validation_error =
          "The input Tpetra multivector communicator has the wrong size.";
      }
      else if (input_map_pt->getComm()->getRank() !=
               Map_pt->getComm()->getRank())
      {
        local_validation_failed = true;
        validation_error =
          "The input Tpetra multivector communicator has the wrong rank.";
      }
      else if (input_map_pt->getLocalNumElements() !=
               Map_pt->getLocalNumElements())
      {
        local_validation_failed = true;
        validation_error =
          "The input Tpetra multivector has the wrong local map size.";
      }
    }

    if (!output_map_pt.is_null())
    {
      if (output_map_pt->getComm()->getSize() != Map_pt->getComm()->getSize())
      {
        local_validation_failed = true;
        validation_error =
          "The output Tpetra multivector communicator has the wrong size.";
      }
      else if (output_map_pt->getComm()->getRank() !=
               Map_pt->getComm()->getRank())
      {
        local_validation_failed = true;
        validation_error =
          "The output Tpetra multivector communicator has the wrong rank.";
      }
      else if (output_map_pt->getLocalNumElements() !=
               Map_pt->getLocalNumElements())
      {
        local_validation_failed = true;
        validation_error =
          "The output Tpetra multivector has the wrong local map size.";
      }
    }

    validate_collectively(local_validation_failed, validation_error);

    // All ranks have passed the local communicator checks, so these calls are
    // safe collective map comparisons. They also reject a map with the right
    // dimensions but a different local ownership interval.
    local_validation_failed = false;
    validation_error.clear();
    if (!input_map_pt->isSameAs(*Map_pt))
    {
      local_validation_failed = true;
      validation_error =
        "The input Tpetra multivector map is incompatible with the "
        "preconditioner domain map.";
    }
    if (!output_map_pt->isSameAs(*Map_pt))
    {
      local_validation_failed = true;
      validation_error =
        "The output Tpetra multivector map is incompatible with the "
        "preconditioner range map.";
    }
    validate_collectively(local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Validate that the caller has set up the underlying preconditioner with
  /// the same distribution used to construct the Tpetra operator.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::
    validate_preconditioner_distribution() const
  {
    const LinearAlgebraDistribution* preconditioner_distribution_pt =
      Preconditioner_pt->distribution_pt();

    // Preconditioner::setup() records the distribution on which the
    // preconditioner was assembled. The adapter copies local Tpetra entries
    // directly into oomph-lib vectors, so it cannot repair a mismatch by
    // redistributing entries. Reject an unbuilt or differently distributed
    // preconditioner before the first call to preconditioner_solve().
    bool local_validation_failed = false;
    std::string validation_error;
    if (preconditioner_distribution_pt == 0 ||
        !preconditioner_distribution_pt->built())
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner has not been set up with a built "
        "distribution. Call Preconditioner::setup() before applying the "
        "Tpetra operator.";
    }
    else if (*preconditioner_distribution_pt != *Distribution_pt)
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner distribution does not match the "
        "distribution used by the Tpetra operator.";
    }

    validate_collectively(local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Validate the distribution returned by preconditioner_solve().
  ///
  /// The selected preconditioners are expected to preserve the input
  /// distribution. In PARANOID builds, check this contract before copying a
  /// result with different local ownership into a Tpetra multivector, which
  /// would either lose entries or access invalid local storage.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::validate_preconditioner_result(
    const DoubleVector& output) const
  {
    bool local_validation_failed = false;
    std::string validation_error;

    // preconditioner_solve() is expected to preserve the distribution of its
    // input. Check that contract before copying any output entries back into
    // Tpetra: a result with different ownership would make a local copy lose
    // entries or access the wrong local storage. These checks are collective
    // so that all MPI processes reject the same invalid application.
    if (!output.built())
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner returned an unbuilt output vector.";
    }
    else if (output.distribution_pt() == 0 ||
             !output.distribution_pt()->built())
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner returned an output vector without a "
        "built distribution.";
    }
    else if (*output.distribution_pt() != *Distribution_pt)
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner returned an output vector with an "
        "unexpected distribution.";
    }
    else if (output.nrow() != Distribution_pt->nrow() ||
             output.nrow_local() != Distribution_pt->nrow_local())
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib preconditioner returned an output vector with an "
        "unexpected local or global length.";
    }

    validate_collectively(local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Reduce local validation failures over the operator communicator.
  ///
  /// Every process enters this routine for the same validation stage. If one
  /// process rejects an input, all processes throw before any subsequent
  /// column-wise application can diverge.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::validate_collectively(
    const bool& local_validation_failed, const std::string& local_error) const
  {
    int local_failure = 0;
    if (local_validation_failed)
    {
      local_failure = 1;
    }
    int any_failure = local_failure;

#ifdef OOMPH_HAS_MPI
    if (!Distribution_pt->communicator_pt()->serial_communicator())
    {
      MPI_Allreduce(&local_failure,
                    &any_failure,
                    1,
                    MPI_INT,
                    MPI_MAX,
                    Distribution_pt->communicator_pt()->mpi_comm());
    }
#endif

    if (any_failure != 0)
    {
      std::string error_message = local_error;
      if (error_message.empty())
      {
        error_message =
          "Another MPI process rejected the Tpetra preconditioner "
          "operator inputs.";
      }
      throw OomphLibError(
        error_message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }
  }

#endif


  //===========================================================================
  /// Apply the fixed oomph-lib preconditioner action to a Tpetra multivector.
  ///
  /// The oomph-lib interface accepts one DoubleVector at a time, whereas the
  /// Tpetra interface accepts multiple columns and supplies alpha/beta
  /// scaling. For NO_TRANS, Tpetra requires
  ///
  ///   Y <- alpha P^{-1} X + beta Y.
  ///
  /// The oomph-lib preconditioner interface supplies only P^{-1}X, so this
  /// method performs the alpha and beta operations around each independent
  /// column solve. If alpha is zero, no preconditioner call is needed:
  /// beta=0 overwrites Y with zero, while nonzero beta scales the existing Y.
  /// If beta is zero after a nonzero alpha, the old Y values are not read.
  /// A mode other than NO_TRANS is rejected because the selected oomph-lib
  /// preconditioners do not expose transpose actions.
  /// One input and one output DoubleVector are therefore allocated
  /// once per apply() call and reused for every column. The input is copied
  /// before preconditioner_solve() is called and the output is copied back
  /// only afterwards, so exact X/Y aliasing does not overwrite an input
  /// column before its preconditioner action has completed.
  //===========================================================================
  void OomphLibPreconditionerTpetraOperator::apply(const TpetraMultiVector& X,
                                                   TpetraMultiVector& Y,
                                                   Teuchos::ETransp mode,
                                                   TpetraScalar alpha,
                                                   TpetraScalar beta) const
  {
#ifdef PARANOID
    bool local_validation_failed = false;
    std::string validation_error;
    if (mode != Teuchos::NO_TRANS)
    {
      local_validation_failed = true;
      validation_error =
        "The oomph-lib Tpetra preconditioner operator supports only "
        "Teuchos::NO_TRANS; transpose and conjugate-transpose application "
        "are not implemented.";
    }
    validate_collectively(local_validation_failed, validation_error);

    validate_application_inputs(X, Y);
#endif

    const TpetraScalar zero = static_cast<TpetraScalar>(0.0);
    if (alpha == zero)
    {
      // Tpetra requires beta=0 to overwrite Y without reading its previous
      // contents. putScalar() provides that guarantee even when Y contains
      // NaNs. For nonzero beta, scale() intentionally preserves the supplied
      // beta*Y contribution and does not inspect X.
      if (beta == zero)
      {
        Y.putScalar(zero);
      }
      else
      {
        Y.scale(beta);
      }
      return;
    }

#ifdef PARANOID
    validate_preconditioner_distribution();
#endif

    // These vectors are deliberately local to apply(). The adapter has no
    // persistent mutable scratch state, so repeated applications and
    // independent operator objects cannot share or overwrite workspace.
    DoubleVector oomph_input(Distribution_pt, 0.0);
    DoubleVector oomph_output(Distribution_pt, 0.0);

    const unsigned n_vector = static_cast<unsigned>(X.getNumVectors());
    const unsigned nrow_local = Distribution_pt->nrow_local();
    const bool beta_is_zero = beta == zero;

    for (unsigned column = 0; column < n_vector; ++column)
    {
      Teuchos::ArrayRCP<const TpetraScalar> input_values = X.getData(column);
      Teuchos::ArrayRCP<TpetraScalar> output_values = Y.getDataNonConst(column);

      // Copy all locally owned input entries before invoking the oomph-lib
      // operation. This is essential when X and Y are the same MultiVector.
      for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
      {
        oomph_input.values_pt()[local_index] =
          static_cast<double>(input_values[local_index]);
      }

      // Do the actual preconditioner solve using the underlying
      // oomph-lib preconditioner.
      Preconditioner_pt->preconditioner_solve(oomph_input, oomph_output);
#ifdef PARANOID
      validate_preconditioner_result(oomph_output);
#endif

      if (beta_is_zero)
      {
        // Do not read the previous Tpetra output when beta is zero. Besides
        // matching the Tpetra contract, this prevents a NaN already present
        // in Y from contaminating an otherwise finite preconditioner result.
        for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
        {
          output_values[local_index] =
            alpha *
            static_cast<TpetraScalar>(oomph_output.values_pt()[local_index]);
        }
      }
      else
      {
        // For nonzero beta, preserve the original Y entry until its complete
        // alpha*P^{-1}X + beta*Y combination has been evaluated.
        for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
        {
          output_values[local_index] =
            alpha *
              static_cast<TpetraScalar>(oomph_output.values_pt()[local_index]) +
            beta * output_values[local_index];
        }
      }
    }
  }

} // namespace oomph

#endif
