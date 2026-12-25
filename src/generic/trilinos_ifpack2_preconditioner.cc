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
// Lesser General Public License for more details.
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

#include <exception>
#include <sstream>
#include <stdexcept>
#include <string>

#include "oomph_definitions.h"
#include "oomph_utilities.h"
#include "trilinos_ifpack2_preconditioner.h"

namespace oomph
{

  //===========================================================================
  /// Constructor. Leave all converted Trilinos objects empty until setup().
  //===========================================================================
  TrilinosIfpack2Preconditioner::TrilinosIfpack2Preconditioner()
    : Tpetra_matrix_pt(Teuchos::null),
      Tpetra_map_pt(Teuchos::null),
      Ifpack2_preconditioner_pt(Teuchos::null)
  {
  }


  //===========================================================================
  /// Destructor. The oomph-lib matrix and communicator are not owned here.
  //===========================================================================
  TrilinosIfpack2Preconditioner::~TrilinosIfpack2Preconditioner()
  {
    clean_up_memory();
  }


  //===========================================================================
  /// Release all Tpetra and Ifpack2 state owned by this wrapper.
  ///
  /// The Teuchos RCP objects release their resources when their reference
  /// counts reach zero. Clearing the oomph-lib distribution as well prevents
  /// a failed or repeated setup from retaining a stale ownership description.
  /// The matrix pointer and communicator pointer stored by Preconditioner are
  /// deliberately not deleted because they remain caller-owned.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::clean_up_memory()
  {
    Ifpack2_preconditioner_pt = Teuchos::null;
    Tpetra_map_pt = Teuchos::null;
    Tpetra_matrix_pt = Teuchos::null;
    clear_distribution();
  }


#ifdef PARANOID

  //===========================================================================
  /// Validate matrix type, dimensions and distribution before Tpetra setup.
  ///
  /// The Tpetra matrix conversion and fillComplete() operations are
  /// collective. These local checks therefore complete on every process
  /// before any process enters those operations.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::validate_setup_inputs(
    const DoubleMatrixBase* matrix_pt, const CRDoubleMatrix* cr_matrix_pt) const
  {
    const DistributableLinearAlgebraObject* distributable_matrix_pt =
      dynamic_cast<const DistributableLinearAlgebraObject*>(matrix_pt);
    const LinearAlgebraDistribution* matrix_distribution_pt = 0;
    const OomphCommunicator* communicator_pt = 0;
    if (distributable_matrix_pt != 0)
    {
      matrix_distribution_pt = distributable_matrix_pt->distribution_pt();
      if (matrix_distribution_pt != 0)
      {
        communicator_pt = matrix_distribution_pt->communicator_pt();
      }
    }

    bool local_validation_failed = false;
    std::string validation_error;
    
    // Matrix must be a distributable linear algebra object
    if (matrix_pt == 0)
    {
      local_validation_failed = true;
      validation_error = "Cannot set up an Ifpack2 preconditioner from a null "
                         "matrix pointer.";
    }
    // ... and a CRDoubleMatrix
    else if (cr_matrix_pt == 0)
    {
      local_validation_failed = true;
      validation_error =
        "The Ifpack2 preconditioner requires a CRDoubleMatrix.";
    }
    // ...and square
    else if (cr_matrix_pt->nrow() != cr_matrix_pt->ncol())
    {
      local_validation_failed = true;
      std::ostringstream error_message;
      error_message << "The Ifpack2 diagonal preconditioner requires a square "
                    << "matrix, but the matrix is " << cr_matrix_pt->nrow()
                    << " by " << cr_matrix_pt->ncol() << ".";
      validation_error = error_message.str();
    }
    // ... and built
    else if (!cr_matrix_pt->built())
    {
      local_validation_failed = true;
      validation_error =
        "The CRDoubleMatrix passed to the Ifpack2 preconditioner has not "
        "been built.";
    }
    // ... and have the same distribution as the rhs
    else if (matrix_distribution_pt == 0 || !matrix_distribution_pt->built())
    {
      local_validation_failed = true;
      validation_error =
        "The CRDoubleMatrix passed to the Ifpack2 preconditioner has no "
        "built distribution.";
    }
    // and have a communicator
    else if (communicator_pt == 0)
    {
      local_validation_failed = true;
      validation_error =
        "The CRDoubleMatrix passed to the Ifpack2 preconditioner has no "
        "communicator.";
    }

    // Synchronise outcome of test
    validate_collectively(
      communicator_pt, local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Validate the vector distribution before constructing Tpetra vectors.
  ///
  /// The wrapper copies entries directly between matching local maps. It does
  /// not redistribute vector data, so a mismatched communicator, global size
  /// or local ownership pattern must be rejected before the Ifpack2 apply().
  //===========================================================================
  void TrilinosIfpack2Preconditioner::validate_application_inputs(
    const DoubleVector& r) const
  {
    const OomphCommunicator* communicator_pt = 0;
    if (distribution_pt() != 0)
    {
      communicator_pt = distribution_pt()->communicator_pt();
    }

    bool local_validation_failed = false;
    std::string validation_error;
    if (Ifpack2_preconditioner_pt.is_null() || Tpetra_map_pt.is_null())
    {
      local_validation_failed = true;
      validation_error =
        "The Ifpack2 preconditioner has not been set up.";
    }
    else if (!r.built())
    {
      local_validation_failed = true;
      validation_error =
        "The input vector passed to the Ifpack2 preconditioner has not been "
        "built.";
    }
    else if (r.distribution_pt() == 0 || !r.distribution_pt()->built())
    {
      local_validation_failed = true;
      validation_error =
        "The input vector passed to the Ifpack2 preconditioner has no built "
        "distribution.";
    }
    else if (distribution_pt() == 0 || !distribution_pt()->built() ||
             *r.distribution_pt() != *distribution_pt())
    {
      local_validation_failed = true;
      validation_error =
        "The input vector distribution does not match the Ifpack2 "
        "preconditioner distribution.";
    }
    else if (r.nrow() != distribution_pt()->nrow() ||
             r.nrow_local() != distribution_pt()->nrow_local())
    {
      local_validation_failed = true;
      validation_error =
        "The input vector dimensions do not match the Ifpack2 "
        "preconditioner distribution.";
    }

    validate_collectively(
      communicator_pt, local_validation_failed, validation_error);
  }


  //===========================================================================
  /// Propagate a local validation failure consistently over the communicator.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::validate_collectively(
    const OomphCommunicator* communicator_pt,
    const bool& local_validation_failed,
    const std::string& local_error) const
  {
    int local_failure = 0;
    if (local_validation_failed)
    {
      local_failure = 1;
    }
    int any_failure = local_failure;

#ifdef OOMPH_HAS_MPI
    if (communicator_pt != 0 && !communicator_pt->serial_communicator())
    {
      MPI_Allreduce(&local_failure,
                    &any_failure,
                    1,
                    MPI_INT,
                    MPI_MAX,
                    communicator_pt->mpi_comm());
    }
#endif

    if (any_failure != 0)
    {
      std::string error_message = local_error;
      if (error_message.empty())
      {
        error_message =
          "Another MPI process rejected the Ifpack2 preconditioner inputs.";
      }
      throw OomphLibError(
        error_message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }
  }

#endif


  //===========================================================================
  /// Set up a fresh Tpetra matrix and Ifpack2 diagonal preconditioner.
  ///
  /// The Tpetra helper performs the collective map construction, CSR
  /// insertion and fillComplete(). Ifpack2::Diagonal then extracts the local
  /// diagonal, forms its reciprocal and retains that vector for later
  /// applications. Every process executes the same lifecycle, including
  /// processes whose local row map is empty.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::setup()
  {
    // Explicit setup always starts from empty converted state. This makes
    // changed matrix values, changed sparsity and changed distributions use
    // the current matrix without graph caching or stale Ifpack2 factors.
    clean_up_memory();

    DoubleMatrixBase* input_matrix_pt = matrix_pt();
    CRDoubleMatrix* cr_matrix_pt =
      dynamic_cast<CRDoubleMatrix*>(input_matrix_pt);

#ifdef PARANOID
    validate_setup_inputs(input_matrix_pt, cr_matrix_pt);
#endif

    // The base Preconditioner interface has already stored matrix_pt and its
    // communicator. The distribution copied here is owned by this
    // preconditioner, while the CRDoubleMatrix remains user-owned.
    build_distribution(cr_matrix_pt->distribution_pt());
    TpetraHelper::setup_tpetra(distribution_pt()->communicator_pt());

    try
    {
      // The helper converts the local CSR rows to a fill-complete Tpetra
      // matrix. It uses global column indices and the same square row/domain
      // distribution, so no additional redistribution is needed by
      // Ifpack2::Diagonal::apply().
      Tpetra_matrix_pt =
        TpetraHelper::create_tpetra_matrix(cr_matrix_pt, distribution_pt());
      Tpetra_map_pt = Tpetra_matrix_pt->getRowMap();

      // Ifpack2::Diagonal is instantiated with Tpetra::RowMatrix as required
      // by Trilinos 17, while its constructor accepts the converted
      // Tpetra::CrsMatrix. The RCP keeps the matrix alive for the complete
      // preconditioner lifetime.
      Teuchos::RCP<const TpetraRowMatrix> row_matrix_pt =
        Teuchos::rcp_static_cast<const TpetraRowMatrix>(Tpetra_matrix_pt);
      Ifpack2_preconditioner_pt =
        Teuchos::rcp(new Ifpack2Diagonal(row_matrix_pt));

      // The diagonal implementation currently has no tunable parameters,
      // but the established Ifpack2 lifecycle still requires setParameters,
      // initialize and compute in this order.
      Teuchos::ParameterList ifpack2_parameters;
      Ifpack2_preconditioner_pt->setParameters(ifpack2_parameters);
      Ifpack2_preconditioner_pt->initialize();
      if (!Ifpack2_preconditioner_pt->isInitialized())
      {
        throw std::runtime_error(
          "Ifpack2::Diagonal did not initialize successfully.");
      }
      Ifpack2_preconditioner_pt->compute();
      if (!Ifpack2_preconditioner_pt->isComputed())
      {
        throw std::runtime_error(
          "Ifpack2::Diagonal did not compute successfully.");
      }
    }
    catch (const std::exception& error)
    {
      clean_up_memory();
      std::string error_message =
        "Ifpack2 diagonal preconditioner setup failed: ";
      error_message += error.what();
      throw OomphLibError(
        error_message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }
  }


  //===========================================================================
  /// Apply z = P^{-1} r through the retained Ifpack2 diagonal object.
  ///
  /// The input is copied into a Tpetra vector with the cached row map. The
  /// Ifpack2 operation is local for this diagonal preconditioner and returns a
  /// vector with the same map. Only after the application has completed is
  /// the oomph-lib output vector rebuilt and populated, which also makes
  /// aliasing of r and z safe.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::preconditioner_solve(
    const DoubleVector& r, DoubleVector& z)
  {
#ifdef PARANOID
    validate_application_inputs(r);
#endif

    /// Copy r into Tpetra storage
    Teuchos::RCP<TpetraVector> tpetra_r_pt =
      Teuchos::rcp(new TpetraVector(Tpetra_map_pt, false));
    Teuchos::ArrayRCP<TpetraScalar> tpetra_r_values =
      tpetra_r_pt->getDataNonConst();
    for (unsigned local_index = 0; local_index < r.nrow_local();
         ++local_index)
    {
      tpetra_r_values[local_index] =
        static_cast<TpetraScalar>(r.values_pt()[local_index]);
    }

    // (Try to) apply preconditioner in Tpetra land
    Teuchos::RCP<TpetraVector> tpetra_z_pt =
      Teuchos::rcp(new TpetraVector(Tpetra_map_pt, true));
    try
    {
      const TpetraScalar one = static_cast<TpetraScalar>(1.0);
      const TpetraScalar zero = static_cast<TpetraScalar>(0.0);
      Ifpack2_preconditioner_pt->apply(
        *tpetra_r_pt, *tpetra_z_pt, Teuchos::NO_TRANS, one, zero);
    }
    catch (const std::exception& error)
    {
      std::string error_message =
        "Ifpack2 diagonal preconditioner application failed: ";
      error_message += error.what();
      throw OomphLibError(
        error_message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }

    // z owns an oomph-lib distribution and storage after build(). The
    // Tpetra result is copied by local index because the maps were created
    // from the same distribution and therefore have identical local global
    // IDs, including an empty local range.
    z.build(distribution_pt(), 0.0);
    Teuchos::ArrayRCP<const TpetraScalar> tpetra_z_values =
      tpetra_z_pt->getData();
    for (unsigned local_index = 0; local_index < z.nrow_local();
         ++local_index)
    {
      z.values_pt()[local_index] =
        static_cast<double>(tpetra_z_values[local_index]);
    }
  }

} // namespace oomph

#endif
