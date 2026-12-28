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

#include <cmath>
#include <climits>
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
      Preconditioner_type(Diagonal),
      Relaxation_damping_factor(1.0),
      Relaxation_sweeps(1),
      RILUK_level_of_fill(0),
      RILUK_relaxation_value(0.0),
      ILUT_level_of_fill(1.0),
      ILUT_drop_tolerance(0.0),
      Factorization_absolute_threshold(0.0),
      Factorization_relative_threshold(1.0),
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

  //===========================================================================
  /// Return a descriptive name for the selected Ifpack2 algorithm.
  //===========================================================================
  std::string TrilinosIfpack2Preconditioner::preconditioner_type_name() const
  {
    if (Preconditioner_type == Diagonal)
    {
      return "diagonal";
    }
    if (Preconditioner_type == Richardson)
    {
      return "Richardson relaxation";
    }
    if (Preconditioner_type == Jacobi)
    {
      return "Jacobi relaxation";
    }
    if (Preconditioner_type == Forward_Gauss_Seidel)
    {
      return "forward Gauss-Seidel relaxation";
    }
    if (Preconditioner_type == Symmetric_Gauss_Seidel)
    {
      return "symmetric Gauss-Seidel relaxation";
    }
    if (Preconditioner_type == RILUK)
    {
      return "RILUK";
    }
    if (Preconditioner_type == ILUT)
    {
      return "ILUT";
    }
    return "unknown Ifpack2";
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
      error_message << "The selected Ifpack2 preconditioner requires a square "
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
      validation_error = "The Ifpack2 preconditioner has not been set up.";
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
      validation_error = "The input vector dimensions do not match the Ifpack2 "
                         "preconditioner distribution.";
    }

    validate_collectively(
      communicator_pt, local_validation_failed, validation_error);
  }

  //===========================================================================
  /// Validate selected algorithm parameters before Ifpack2 collectives.
  ///
  /// The public interface intentionally exposes only parameters whose
  /// meanings are stable and useful for the supported algorithms. In
  /// particular, ILUT's level-of-fill is a multiplier in Ifpack2 and must be
  /// at least one; it is not the old Ifpack ILU(k) integer level.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::validate_configuration(
    const OomphCommunicator* communicator_pt) const
  {
    bool local_validation_failed = false;
    std::string validation_error;

    if (Preconditioner_type > ILUT)
    {
      local_validation_failed = true;
      validation_error =
        "The selected Ifpack2 preconditioner type is not supported.";
    }
    else if ((Preconditioner_type == Richardson ||
              Preconditioner_type == Jacobi ||
              Preconditioner_type == Forward_Gauss_Seidel ||
              Preconditioner_type == Symmetric_Gauss_Seidel) &&
             Relaxation_sweeps == 0)
    {
      local_validation_failed = true;
      validation_error =
        "Ifpack2 relaxation requires at least one sweep per application.";
    }
    else if ((Preconditioner_type == Richardson ||
              Preconditioner_type == Jacobi ||
              Preconditioner_type == Forward_Gauss_Seidel ||
              Preconditioner_type == Symmetric_Gauss_Seidel) &&
             !std::isfinite(Relaxation_damping_factor))
    {
      local_validation_failed = true;
      validation_error =
        "The Ifpack2 relaxation damping factor must be finite.";
    }
    else if ((Preconditioner_type == Richardson ||
              Preconditioner_type == Jacobi ||
              Preconditioner_type == Forward_Gauss_Seidel ||
              Preconditioner_type == Symmetric_Gauss_Seidel) &&
             Relaxation_sweeps > static_cast<unsigned>(INT_MAX))
    {
      local_validation_failed = true;
      validation_error = "The Ifpack2 relaxation sweep count is too large.";
    }
    else if (Preconditioner_type == RILUK &&
             RILUK_level_of_fill > static_cast<unsigned>(INT_MAX))
    {
      local_validation_failed = true;
      validation_error = "The Ifpack2 RILUK level of fill is too large.";
    }
    else if (Preconditioner_type == RILUK &&
             !std::isfinite(RILUK_relaxation_value))
    {
      local_validation_failed = true;
      validation_error = "The Ifpack2 RILUK relaxation value must be finite.";
    }
    else if (Preconditioner_type == ILUT &&
             (!std::isfinite(ILUT_level_of_fill) || ILUT_level_of_fill < 1.0))
    {
      local_validation_failed = true;
      validation_error =
        "The Ifpack2 ILUT level of fill must be finite and at least 1.0.";
    }
    else if (Preconditioner_type == ILUT &&
             (!std::isfinite(ILUT_drop_tolerance) || ILUT_drop_tolerance < 0.0))
    {
      local_validation_failed = true;
      validation_error =
        "The Ifpack2 ILUT drop tolerance must be finite and non-negative.";
    }
    else if ((Preconditioner_type == RILUK || Preconditioner_type == ILUT) &&
             (!std::isfinite(Factorization_absolute_threshold) ||
              !std::isfinite(Factorization_relative_threshold)))
    {
      local_validation_failed = true;
      validation_error = "Ifpack2 factorization thresholds must be finite.";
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
  /// Set up a fresh Tpetra matrix and selected Ifpack2 preconditioner.
  ///
  /// The Tpetra helper performs the collective map construction, CSR
  /// insertion and fillComplete(). The selected Ifpack2 object then performs
  /// its symbolic and numerical setup and retains the resulting relaxation
  /// data or incomplete factors for later applications. Every process
  /// executes the same lifecycle, including processes whose local row map is
  /// empty. RILUK and ILUT factor only the locally owned diagonal block, as
  /// specified by their Ifpack2 interfaces; they do not provide overlap.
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
    validate_configuration(cr_matrix_pt->distribution_pt()->communicator_pt());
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

      // All selected Ifpack2 classes are instantiated with
      // Tpetra::RowMatrix, as required by their Trilinos 17 interfaces,
      // while their constructors accept the converted Tpetra::CrsMatrix
      // through the base-class RCP. The RCP keeps the matrix alive for the
      // complete preconditioner lifetime.
      Teuchos::RCP<const TpetraRowMatrix> row_matrix_pt =
        Teuchos::rcp_static_cast<const TpetraRowMatrix>(Tpetra_matrix_pt);

      Teuchos::ParameterList ifpack2_parameters;
      if (Preconditioner_type == Diagonal)
      {
        Ifpack2_preconditioner_pt =
          Teuchos::rcp(new Ifpack2Diagonal(row_matrix_pt));
      }
      else if (Preconditioner_type == Richardson ||
               Preconditioner_type == Jacobi ||
               Preconditioner_type == Forward_Gauss_Seidel ||
               Preconditioner_type == Symmetric_Gauss_Seidel)
      {
        // Ifpack2::Relaxation retains a fixed relaxation action. Richardson
        // uses x_(k+1)=x_k+omega*(r-A*x_k), Jacobi uses the current diagonal
        // correction and Gauss-Seidel uses updated values in the selected
        // sweep direction. Symmetric Gauss-Seidel performs both directions.
        Ifpack2_preconditioner_pt =
          Teuchos::rcp(new Ifpack2Relaxation(row_matrix_pt));
        std::string relaxation_type = "Jacobi";
        if (Preconditioner_type == Richardson)
        {
          relaxation_type = "Richardson";
        }
        else if (Preconditioner_type == Forward_Gauss_Seidel)
        {
          relaxation_type = "Gauss-Seidel";
        }
        else if (Preconditioner_type == Symmetric_Gauss_Seidel)
        {
          relaxation_type = "Symmetric Gauss-Seidel";
        }
        // These are the exact Trilinos 17 Ifpack2 parameter names. The
        // wrapper always requests a zero starting solution because
        // preconditioner_solve() constructs a fresh zero-initialised output
        // vector for every application. This gives the public wrapper a
        // fixed action that does not depend on the caller's previous output.
        ifpack2_parameters.set("relaxation: type", relaxation_type);
        ifpack2_parameters.set(
          "relaxation: damping factor",
          static_cast<TpetraScalar>(Relaxation_damping_factor));
        ifpack2_parameters.set("relaxation: sweeps",
                               static_cast<int>(Relaxation_sweeps));
        ifpack2_parameters.set("relaxation: zero starting solution",
                               true);
      }
      else if (Preconditioner_type == RILUK)
      {
        // RILUK computes an incomplete LU factorization of the locally owned
        // diagonal block. The integer level of fill controls the symbolic
        // L/U pattern; the threshold and relax parameters control numerical
        // diagonal treatment. No overlap is exposed by RILUK.
        Ifpack2_preconditioner_pt =
          Teuchos::rcp(new Ifpack2RILUK(row_matrix_pt));
        ifpack2_parameters.set("fact: iluk level-of-fill",
                               static_cast<int>(RILUK_level_of_fill));
        ifpack2_parameters.set(
          "fact: absolute threshold",
          static_cast<TpetraScalar>(Factorization_absolute_threshold));
        ifpack2_parameters.set(
          "fact: relative threshold",
          static_cast<TpetraScalar>(Factorization_relative_threshold));
        ifpack2_parameters.set(
          "fact: relax value",
          static_cast<TpetraScalar>(RILUK_relaxation_value));
      }
      else if (Preconditioner_type == ILUT)
      {
        // ILUT also factors the locally owned diagonal block, but its
        // Ifpack2 level-of-fill is a multiplier for additional retained
        // entries and its drop tolerance is the magnitude threshold for
        // dropping entries. It is not the old Ifpack ILUT integer fill
        // parameter. The absolute and relative thresholds perturb factor
        // diagonals consistently with the RILUK interface.
        Ifpack2_preconditioner_pt =
          Teuchos::rcp(new Ifpack2ILUT(row_matrix_pt));
        ifpack2_parameters.set("fact: ilut level-of-fill",
                               static_cast<TpetraScalar>(ILUT_level_of_fill));
        ifpack2_parameters.set("fact: drop tolerance",
                               static_cast<TpetraScalar>(ILUT_drop_tolerance));
        ifpack2_parameters.set(
          "fact: absolute threshold",
          static_cast<TpetraScalar>(Factorization_absolute_threshold));
        ifpack2_parameters.set(
          "fact: relative threshold",
          static_cast<TpetraScalar>(Factorization_relative_threshold));
      }
      else
      {
        throw std::runtime_error(
          "The selected Ifpack2 preconditioner type is not supported.");
      }

      // Ifpack2 requires parameters, symbolic initialization and numerical
      // computation in this order. The completed object is retained for
      // repeated applications and is never rebuilt by preconditioner_solve().
      Ifpack2_preconditioner_pt->setParameters(ifpack2_parameters);
      Ifpack2_preconditioner_pt->initialize();
      if (!Ifpack2_preconditioner_pt->isInitialized())
      {
        throw std::runtime_error(
          "The selected Ifpack2 preconditioner did not initialize "
          "successfully.");
      }
      Ifpack2_preconditioner_pt->compute();
      if (!Ifpack2_preconditioner_pt->isComputed())
      {
        throw std::runtime_error(
          "The selected Ifpack2 preconditioner did not compute successfully.");
      }
    }
    catch (const std::exception& error)
    {
      clean_up_memory();
      std::string error_message = "Ifpack2 ";
      error_message += preconditioner_type_name();
      error_message += " setup failed: ";
      error_message += error.what();
      throw OomphLibError(
        error_message, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
    }
  }


  //===========================================================================
  /// Apply z = P^{-1} r through the retained Ifpack2 object.
  ///
  /// The input is copied into a Tpetra vector with the cached row map. The
  /// Ifpack2 operation returns a vector with the same map. Only after the
  /// application has completed is the oomph-lib output vector rebuilt and
  /// populated, which also makes aliasing of r and z safe. The selected
  /// algorithm is never reconstructed during application. Every rank,
  /// including a rank with zero owned rows, enters the same Tpetra apply()
  /// call and receives an output with the original distribution.
  //===========================================================================
  void TrilinosIfpack2Preconditioner::preconditioner_solve(
    const DoubleVector& r, DoubleVector& z)
  {
#ifdef PARANOID
    validate_application_inputs(r);
#endif

    const unsigned nrow_local = r.nrow_local();

    // Copy r into Tpetra storage
    Teuchos::RCP<TpetraVector> tpetra_r_pt =
      Teuchos::rcp(new TpetraVector(Tpetra_map_pt, false));
    Teuchos::ArrayRCP<TpetraScalar> tpetra_r_values =
      tpetra_r_pt->getDataNonConst();
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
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
      std::string error_message = "Ifpack2 ";
      error_message += preconditioner_type_name();
      error_message += " application failed: ";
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
    for (unsigned local_index = 0; local_index < nrow_local; ++local_index)
    {
      z.values_pt()[local_index] =
        static_cast<double>(tpetra_z_values[local_index]);
    }
  }

} // namespace oomph

#endif
