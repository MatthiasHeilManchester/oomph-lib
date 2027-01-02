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
// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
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

#ifdef OOMPH_HAS_MPI
#include "mpi.h"
#endif

#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>

#include "Kokkos_Core.hpp"
#ifdef OOMPH_HAS_MPI
#include "Teuchos_DefaultMpiComm.hpp"
#endif
#include "Teuchos_DefaultSerialComm.hpp"
#include "Tpetra_Core.hpp"
#include "TpetraExt_MatrixMatrix.hpp"

#include "matrices.h"
#include "oomph_definitions.h"
#include "oomph_utilities.h"
#include "trilinos_tpetra_helper.h"

namespace oomph
{
  namespace TpetraHelper
  {
    /// Whether oomph-lib initialized Tpetra.
    static bool Tpetra_was_initialised_by_oomph = false;

    /// Whether oomph-lib initialized Kokkos.
    static bool Kokkos_was_initialised_by_oomph = false;

    /// Whether coordinated shutdown has already completed.
    static bool Finalization_was_completed = false;

    /// Whether the exit fallback has been registered.
    static bool Finalization_at_exit_was_registered = false;


    //=======================================================================
    /// Check that oomph-lib has initialized an active MPI runtime.
    //=======================================================================
    static void check_mpi_runtime_state()
    {
#ifdef OOMPH_HAS_MPI
      if (!MPI_Helpers::mpi_has_been_initialised())
      {
        throw OomphLibError(
          "Tpetra use in an MPI-enabled oomph-lib build requires "
          "MPI_Helpers::init(...) to have been called.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      int mpi_is_initialised = 0;
      int mpi_is_finalised = 0;
      const int initialized_error = MPI_Initialized(&mpi_is_initialised);

      if (initialized_error != MPI_SUCCESS)
      {
        throw OomphLibError(
          "MPI_Initialized() failed while checking the MPI runtime before "
          "Tpetra use.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (mpi_is_initialised == 0)
      {
        throw OomphLibError(
          "MPI_Helpers reports initialized MPI, but MPI_Initialized() "
          "reports that MPI is not active.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      const int finalized_error = MPI_Finalized(&mpi_is_finalised);
      if (finalized_error != MPI_SUCCESS)
      {
        throw OomphLibError(
          "MPI_Finalized() failed while checking the MPI runtime before "
          "Tpetra use.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (mpi_is_finalised != 0)
      {
        throw OomphLibError(
          "MPI has already been finalized and cannot be used by Tpetra.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (MPI_Helpers::communicator_pt() == 0)
      {
        throw OomphLibError(
          "MPI_Helpers has no communicator available for Tpetra use.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }
#endif
    }


    //=======================================================================
    /// Finalize Tpetra and Kokkos at process exit if oomph-lib still owns
    /// their initialization.
    //=======================================================================
    static void finalize_at_exit()
    {
      finalize();
    }


    //=======================================================================
    /// Set up Tpetra using the supplied oomph-lib communicator.
    //=======================================================================
    void setup_tpetra(const OomphCommunicator* communicator_pt)
    {
      check_mpi_runtime_state();

      if (communicator_pt == 0)
      {
        throw OomphLibError(
          "Cannot initialize Tpetra without an oomph-lib communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

#ifdef OOMPH_HAS_MPI
      if (!communicator_pt->serial_communicator() &&
          communicator_pt->mpi_comm() == MPI_COMM_NULL)
      {
        throw OomphLibError("Cannot initialize Tpetra with MPI_COMM_NULL.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }
#endif

      OomphCommunicator* oomph_communicator_pt = MPI_Helpers::communicator_pt();
      if (oomph_communicator_pt == 0)
      {
        throw OomphLibError(
          "MPI_Helpers has no communicator available for Tpetra use.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (*communicator_pt != *oomph_communicator_pt)
      {
        throw OomphLibError(
          "The communicator associated with the Tpetra object does not "
          "match oomph-lib's active communicator. Communicator identity "
          "must be MPI_IDENT.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (Finalization_was_completed)
      {
        throw OomphLibError(
          "Tpetra cannot be initialized after oomph-lib has completed its "
          "coordinated Tpetra shutdown.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (!Tpetra::isInitialized())
      {
        const bool kokkos_was_initialized = Kokkos::is_initialized();

        Teuchos::RCP<const Teuchos::Comm<int>> communicator =
          create_teuchos_communicator(communicator_pt);

        int argc = 0;
        char** argv = 0;
        Tpetra::initialize(&argc, &argv, communicator);

        Tpetra_was_initialised_by_oomph = true;
        if (!kokkos_was_initialized && Kokkos::is_initialized())
        {
          Kokkos_was_initialised_by_oomph = true;
        }

        if (!Finalization_at_exit_was_registered)
        {
          std::atexit(finalize_at_exit);
          Finalization_at_exit_was_registered = true;
        }

        oomph_info << "oomph-lib initialized Tpetra; it will be finalized "
                   << "by oomph-lib during coordinated shutdown." << std::endl;
      }
    }


    //=======================================================================
    /// Finalize Tpetra and Kokkos if oomph-lib initialized them.
    //=======================================================================
    void finalize()
    {
      if (!Tpetra_was_initialised_by_oomph)
      {
        return;
      }

#ifdef OOMPH_HAS_MPI
      int mpi_is_initialised = 0;
      int mpi_is_finalised = 0;
      MPI_Initialized(&mpi_is_initialised);
      if (mpi_is_initialised != 0)
      {
        MPI_Finalized(&mpi_is_finalised);
      }

      if ((mpi_is_initialised == 0) || (mpi_is_finalised != 0))
      {
        OomphLibWarning(
          "MPI was finalized before oomph-lib could finalize its owned "
          "Tpetra state. The Tpetra shutdown was skipped.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
        Tpetra_was_initialised_by_oomph = false;
        Kokkos_was_initialised_by_oomph = false;
        Finalization_was_completed = true;
        return;
      }
#endif

      if (Tpetra::isInitialized())
      {
        Tpetra::finalize();
      }

      if (Kokkos_was_initialised_by_oomph && Kokkos::is_initialized() &&
          !Kokkos::is_finalized())
      {
        Kokkos::finalize();
      }

      Tpetra_was_initialised_by_oomph = false;
      Kokkos_was_initialised_by_oomph = false;
      Finalization_was_completed = true;
    }


    //=======================================================================
    /// Construct a Teuchos communicator corresponding to an oomph-lib
    /// communicator.
    //=======================================================================
    Teuchos::RCP<const Teuchos::Comm<int>> create_teuchos_communicator(
      const OomphCommunicator* communicator_pt)
    {
      if (communicator_pt == 0)
      {
        throw OomphLibError(
          "Cannot construct a Teuchos communicator from a null "
          "oomph-lib communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

#ifdef OOMPH_HAS_MPI
      if (!communicator_pt->serial_communicator() &&
          communicator_pt->mpi_comm() == MPI_COMM_NULL)
      {
        throw OomphLibError(
          "Cannot construct a Teuchos communicator from MPI_COMM_NULL.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (!communicator_pt->serial_communicator())
      {
        return Teuchos::rcp(
          new Teuchos::MpiComm<int>(communicator_pt->mpi_comm()));
      }
#endif

      return Teuchos::rcp(new Teuchos::SerialComm<int>());
    }


#ifdef PARANOID
    //=======================================================================
    /// Append a local validation error to an existing diagnostic.
    //=======================================================================
    static void append_validation_error(std::string& validation_error,
                                        const std::string& additional_error)
    {
      if (validation_error.empty())
      {
        validation_error = additional_error;
      }
      else
      {
        validation_error += "\n";
        validation_error += additional_error;
      }
    }


    //=======================================================================
    /// Perform the validation that must complete before entering a
    /// collective Tpetra map constructor.
    //=======================================================================
    static void validate_map_inputs(
      const LinearAlgebraDistribution* distribution_pt,
      const OomphCommunicator* communicator_pt)
    {
      bool local_validation_failed = false;
      std::string validation_error;

      try
      {
        if (!distribution_pt->built())
        {
          local_validation_failed = true;
          append_validation_error(
            validation_error,
            "The LinearAlgebraDistribution passed to Tpetra has not been "
            "built.");
        }
        else
        {
          distribution_pt->validate_distribution();
        }
      }
      catch (OomphLibError& error)
      {
        error.disable_error_message();
        local_validation_failed = true;
        append_validation_error(validation_error, error.what());
      }
      catch (const std::exception& error)
      {
        local_validation_failed = true;
        append_validation_error(validation_error, error.what());
      }

      if (distribution_pt->nrow() == 0)
      {
        local_validation_failed = true;
        append_validation_error(
          validation_error,
          "Tpetra map construction does not support a globally empty "
          "linear system.");
      }

#ifdef OOMPH_HAS_MPI
      if (communicator_pt->nproc() > 1 && !distribution_pt->distributed())
      {
        local_validation_failed = true;
        append_validation_error(
          validation_error,
          "Tpetra map construction does not support a locally replicated "
          "MPI distribution.");
      }

      if (!communicator_pt->serial_communicator())
      {
        unsigned long long local_global_row_count =
          static_cast<unsigned long long>(distribution_pt->nrow());
        unsigned long long minimum_global_row_count = 0;
        unsigned long long maximum_global_row_count = 0;

        MPI_Allreduce(&local_global_row_count,
                      &minimum_global_row_count,
                      1,
                      MPI_UNSIGNED_LONG_LONG,
                      MPI_MIN,
                      communicator_pt->mpi_comm());
        MPI_Allreduce(&local_global_row_count,
                      &maximum_global_row_count,
                      1,
                      MPI_UNSIGNED_LONG_LONG,
                      MPI_MAX,
                      communicator_pt->mpi_comm());

        if (minimum_global_row_count != maximum_global_row_count)
        {
          local_validation_failed = true;
          append_validation_error(
            validation_error,
            "The global row count differs between MPI processes.");
        }
      }
#else
      (void)communicator_pt;
#endif

#ifdef OOMPH_HAS_MPI
      if (!communicator_pt->serial_communicator())
      {
        int local_failure = 0;
        if (local_validation_failed)
        {
          local_failure = 1;
        }

        int any_failure = 0;
        MPI_Allreduce(&local_failure,
                      &any_failure,
                      1,
                      MPI_INT,
                      MPI_MAX,
                      communicator_pt->mpi_comm());

        if (any_failure != 0)
        {
          if (validation_error.empty())
          {
            validation_error =
              "Another MPI process rejected the Tpetra map inputs.";
          }

          throw OomphLibError(
            validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
        }
      }
      else if (local_validation_failed)
      {
        throw OomphLibError(
          validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }
#else
      if (local_validation_failed)
      {
        throw OomphLibError(
          validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }
#endif
    }
#endif


    //=======================================================================
    /// Construct a Tpetra map corresponding to an oomph-lib distribution.
    //=======================================================================
    Teuchos::RCP<const TpetraMap> create_map(
      const LinearAlgebraDistribution* distribution_pt)
    {
      if (distribution_pt == 0)
      {
        throw OomphLibError(
          "Cannot construct a Tpetra map from a null distribution.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      const OomphCommunicator* communicator_pt =
        distribution_pt->communicator_pt();
      if (communicator_pt == 0)
      {
        throw OomphLibError(
          "Cannot construct a Tpetra map without an oomph-lib "
          "communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      setup_tpetra(communicator_pt);
#ifdef PARANOID
      validate_map_inputs(distribution_pt, communicator_pt);
#endif

      Teuchos::RCP<const Teuchos::Comm<int>> communicator =
        create_teuchos_communicator(communicator_pt);

      const Tpetra::global_size_t global_size =
        static_cast<Tpetra::global_size_t>(distribution_pt->nrow());
      const unsigned local_row_count = distribution_pt->nrow_local();
      const unsigned first_row = distribution_pt->first_row();

      Teuchos::Array<TpetraGlobalOrdinal> global_ids(local_row_count);
      for (unsigned local_row = 0; local_row < local_row_count; ++local_row)
      {
        global_ids[local_row] =
          static_cast<TpetraGlobalOrdinal>(first_row + local_row);
      }

      return Teuchos::rcp(new TpetraMap(global_size,
                                        global_ids(),
                                        static_cast<TpetraGlobalOrdinal>(0),
                                        communicator));
    }


    //=======================================================================
    /// Check the local CSR data before entering Tpetra matrix collectives.
    //=======================================================================
#ifdef PARANOID
    static void validate_tpetra_matrix_inputs(
      const CRDoubleMatrix* matrix_pt,
      const LinearAlgebraDistribution* domain_distribution_pt)
    {
      // The conversion routine dereferences both arguments immediately and
      // therefore cannot produce a useful diagnostic if either object is
      // absent. These checks also make the ownership of the two maps
      // explicit: the matrix supplies the range/row distribution, while the
      // caller supplies the domain/input distribution.
      if (matrix_pt == 0)
      {
        throw OomphLibError(
          "Cannot construct a Tpetra matrix from a null CRDoubleMatrix.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (domain_distribution_pt == 0)
      {
        throw OomphLibError(
          "Cannot construct a Tpetra matrix with a null domain "
          "distribution.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      // The row distribution is needed to determine which local CSR rows are
      // owned by this process. A matrix without that distribution cannot be
      // represented by a distributed Tpetra row map.
      const LinearAlgebraDistribution* row_distribution_pt =
        matrix_pt->distribution_pt();
      if (row_distribution_pt == 0)
      {
        throw OomphLibError(
          "The CRDoubleMatrix passed to Tpetra has no row distribution.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      // All Tpetra map, insertion and fillComplete operations below use the
      // row-distribution communicator. It must exist before any MPI
      // collective validation is attempted.
      const OomphCommunicator* communicator_pt =
        row_distribution_pt->communicator_pt();
      if (communicator_pt == 0)
      {
        throw OomphLibError(
          "The CRDoubleMatrix passed to Tpetra has no communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      bool local_validation_failed = false;
      std::string validation_error;

      // Conversion requires a completed source matrix because the CSR row
      // pointers, column indices and values are read below.
      if (!matrix_pt->built())
      {
        local_validation_failed = true;
        validation_error = "The CRDoubleMatrix passed to Tpetra has not "
                           "been built.";
      }

      // The domain distribution supplies the ownership of the input vector.
      // It must be built before its local row count and global size can be
      // used to construct the Tpetra domain map.
      if (!domain_distribution_pt->built())
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The Tpetra domain distribution has not been built.";
      }

      // The row map must describe exactly the number of rows in the source
      // matrix. This check prevents a valid-looking map from being paired
      // with CSR data for a different global row count.
      if (row_distribution_pt->built() &&
          row_distribution_pt->nrow() != matrix_pt->nrow())
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The CRDoubleMatrix row distribution has the wrong global size.";
      }

      // The domain map owns entries of the input vector, so its global size
      // must equal the number of matrix columns. This is deliberately
      // separate from the row check because rectangular matrices have
      // different range and domain dimensions.
      if (domain_distribution_pt->built() &&
          domain_distribution_pt->nrow() != matrix_pt->ncol())
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The Tpetra domain distribution has the wrong global size.";
      }

      // Tpetra requires the row and domain maps to use the same communicator.
      // Comparing the oomph-lib communicator objects catches a mismatch
      // before either map constructor can enter a collective on the wrong
      // communicator.
      if (row_distribution_pt->built() && domain_distribution_pt->built() &&
          row_distribution_pt->communicator_pt() != 0 &&
          domain_distribution_pt->communicator_pt() != 0 &&
          *row_distribution_pt->communicator_pt() !=
            *domain_distribution_pt->communicator_pt())
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The Tpetra row and domain distributions use different "
          "communicators.";
      }

      // Inspect the local CSR structure before inserting any values. The
      // row-pointer array must exist, start at zero, contain monotone ranges
      // bounded by nnz(), and end at exactly nnz(). The column array is only
      // required when at least one local row stores an entry. Every column
      // index must lie in the half-open global range [0,ncol).
      if (matrix_pt->built() && row_distribution_pt->built())
      {
        const unsigned nrow_local = row_distribution_pt->nrow_local();
        const unsigned long nnz = matrix_pt->nnz();
        const int* row_start = matrix_pt->row_start();
        const int* column_index = matrix_pt->column_index();

        if (row_start == 0)
        {
          local_validation_failed = true;
          if (!validation_error.empty())
          {
            validation_error += "\n";
          }
          validation_error += "The CRDoubleMatrix has no CSR row-pointer "
                              "array.";
        }
        else
        {
          // CSR offsets are relative to the beginning of the local storage,
          // so the first offset must be zero.
          if (row_start[0] != 0)
          {
            local_validation_failed = true;
            if (!validation_error.empty())
            {
              validation_error += "\n";
            }
            validation_error +=
              "The CRDoubleMatrix CSR row-pointer array does not start at "
              "zero.";
          }

          for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
          {
            const int row_begin = row_start[local_row];
            const int row_end = row_start[local_row + 1];

            // A negative offset, a decreasing pair of offsets, or an offset
            // beyond nnz() would make the subsequent CSR traversal invalid.
            if (row_begin < 0 || row_end < row_begin ||
                static_cast<unsigned long long>(row_end) >
                  static_cast<unsigned long long>(nnz))
            {
              local_validation_failed = true;
              if (!validation_error.empty())
              {
                validation_error += "\n";
              }
              validation_error +=
                "The CRDoubleMatrix contains an invalid CSR row-pointer "
                "range.";
              break;
            }

            // An empty CSR row does not dereference column_index. This
            // permits a positive-dimensional matrix with no stored entries.
            if (column_index == 0 && row_end > row_begin)
            {
              local_validation_failed = true;
              if (!validation_error.empty())
              {
                validation_error += "\n";
              }
              validation_error +=
                "The CRDoubleMatrix has no column-index array for a "
                "nonempty CSR row.";
              break;
            }

            for (int entry = row_begin; entry < row_end; ++entry)
            {
              const int column = column_index[entry];
              // Tpetra receives global column ordinals, so accepting a
              // negative or too-large source index would corrupt the
              // mathematical operator or fail later inside fillComplete().
              if (column < 0 ||
                  static_cast<unsigned long long>(column) >=
                    static_cast<unsigned long long>(matrix_pt->ncol()))
              {
                local_validation_failed = true;
                if (!validation_error.empty())
                {
                  validation_error += "\n";
                }
                std::ostringstream error_message;
                error_message
                  << "The CRDoubleMatrix contains an out-of-range column "
                  << "index " << column << ".";
                validation_error += error_message.str();
                break;
              }
            }
          }

          // The final offset must account for every locally stored entry;
          // otherwise either some values would be silently ignored or the
          // insertion loop would read beyond the CSR arrays.
          if (row_start[nrow_local] < 0 ||
              static_cast<unsigned long long>(row_start[nrow_local]) !=
                static_cast<unsigned long long>(nnz))
          {
            local_validation_failed = true;
            if (!validation_error.empty())
            {
              validation_error += "\n";
            }
            validation_error +=
              "The CRDoubleMatrix CSR row-pointer array has the wrong "
              "terminal value.";
          }
        }
      }

      // Tpetra local ordinals index entries owned by one process. Check the
      // local row count before converting the oomph-lib size to that possibly
      // narrower type.
      if (row_distribution_pt->built() &&
          static_cast<unsigned long long>(row_distribution_pt->nrow_local()) >
            static_cast<unsigned long long>(
              std::numeric_limits<TpetraLocalOrdinal>::max()))
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The local row count cannot be represented by Tpetra's local "
          "ordinal type.";
      }

      // The domain map also uses local ordinals for its locally owned input
      // entries, so perform the corresponding local column-count check.
      if (domain_distribution_pt->built() &&
          static_cast<unsigned long long>(
            domain_distribution_pt->nrow_local()) >
            static_cast<unsigned long long>(
              std::numeric_limits<TpetraLocalOrdinal>::max()))
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The local column count cannot be represented by Tpetra's local "
          "ordinal type.";
      }

      // Tpetra global ordinals identify rows and columns across all
      // processes. Check the global row count before casting it to the
      // selected Tpetra global ordinal type.
      if (matrix_pt->built() &&
          static_cast<unsigned long long>(matrix_pt->nrow()) >
            static_cast<unsigned long long>(
              std::numeric_limits<TpetraGlobalOrdinal>::max()))
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The global row count cannot be represented by Tpetra's global "
          "ordinal type.";
      }

      // Perform the same representability check for the global column count,
      // which is needed for every global column index inserted below.
      if (matrix_pt->built() &&
          static_cast<unsigned long long>(matrix_pt->ncol()) >
            static_cast<unsigned long long>(
              std::numeric_limits<TpetraGlobalOrdinal>::max()))
      {
        local_validation_failed = true;
        if (!validation_error.empty())
        {
          validation_error += "\n";
        }
        validation_error +=
          "The global column count cannot be represented by Tpetra's global "
          "ordinal type.";
      }

      // In an MPI build, a validation error on only one rank must not cause
      // that rank to throw while the other ranks enter Tpetra collectives.
      // Reduce the failure flag first so every rank makes the same decision.
#ifdef OOMPH_HAS_MPI
      if (!communicator_pt->serial_communicator())
      {
        int local_failure = 0;
        if (local_validation_failed)
        {
          local_failure = 1;
        }

        int any_failure = 0;
        MPI_Allreduce(&local_failure,
                      &any_failure,
                      1,
                      MPI_INT,
                      MPI_MAX,
                      communicator_pt->mpi_comm());

        if (any_failure != 0)
        {
          if (validation_error.empty())
          {
            validation_error =
              "Another MPI process rejected the Tpetra matrix inputs.";
          }
          throw OomphLibError(
            validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
        }
      }
      else if (local_validation_failed)
      {
        throw OomphLibError(
          validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }
#else
      if (local_validation_failed)
      {
        throw OomphLibError(
          validation_error, OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }
#endif
    }
#endif


    //=======================================================================
    /// Convert an oomph-lib CRDoubleMatrix into a fill-complete Tpetra
    /// CrsMatrix.
    //=======================================================================
    Teuchos::RCP<TpetraMatrix> create_tpetra_matrix(
      const CRDoubleMatrix* matrix_pt,
      const LinearAlgebraDistribution* domain_distribution_pt)
    {
#ifdef PARANOID
      validate_tpetra_matrix_inputs(matrix_pt, domain_distribution_pt);
#endif

      // The row map owns the rows stored by this process. The domain map
      // describes ownership of the input vector and may have a different
      // global size for a rectangular matrix. Passing global column indices
      // to insertGlobalValues allows Tpetra to construct its column map and
      // import off-process input entries during apply().
      const Teuchos::RCP<const TpetraMap> row_map_pt =
        create_map(matrix_pt->distribution_pt());
      const Teuchos::RCP<const TpetraMap> domain_map_pt =
        create_map(domain_distribution_pt);

      const unsigned nrow_local = matrix_pt->distribution_pt()->nrow_local();
      const int* row_start = matrix_pt->row_start();
      const int* column_index = matrix_pt->column_index();
      const double* values = matrix_pt->value();

      // Tpetra's per-row allocation constructor requires one bound for each
      // local row. Supplying the actual local CSR row lengths avoids treating
      // the global number of entries as a per-row estimate and also handles
      // ranks that own no rows.
      Teuchos::Array<size_t> entries_per_row(nrow_local);
      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        entries_per_row[local_row] =
          static_cast<size_t>(row_start[local_row + 1] - row_start[local_row]);
      }

      Teuchos::RCP<TpetraMatrix> matrix_tpetra_pt =
        Teuchos::rcp(new TpetraMatrix(row_map_pt, entries_per_row()));

      const unsigned first_row = matrix_pt->distribution_pt()->first_row();
      for (unsigned local_row = 0; local_row < nrow_local; ++local_row)
      {
        const int row_begin = row_start[local_row];
        const int row_end = row_start[local_row + 1];
        const int nentry = row_end - row_begin;

        if (nentry > 0)
        {
          Teuchos::Array<TpetraGlobalOrdinal> columns(nentry);
          Teuchos::Array<TpetraScalar> entries(nentry);
          for (int entry = 0; entry < nentry; ++entry)
          {
            columns[entry] =
              static_cast<TpetraGlobalOrdinal>(column_index[row_begin + entry]);
            entries[entry] =
              static_cast<TpetraScalar>(values[row_begin + entry]);
          }

          matrix_tpetra_pt->insertGlobalValues(
            static_cast<TpetraGlobalOrdinal>(first_row + local_row),
            columns(),
            entries());
        }
      }

      // fillComplete is collective. It sums duplicate entries and may choose
      // a different internal sparse representation, but preserves the
      // mathematical operator represented by the oomph-lib CSR data.
      matrix_tpetra_pt->fillComplete(domain_map_pt, row_map_pt);
      return matrix_tpetra_pt;
    }


    //=======================================================================
    /// Apply a fill-complete Tpetra matrix to oomph-lib vectors.
    //=======================================================================
    void apply_tpetra_matrix(const TpetraMatrix* matrix_pt,
                             const DoubleVector& x,
                             DoubleVector& y,
                             const bool& transpose)
    {
#ifdef PARANOID
      // A null pointer would make the map queries below invalid. This is a
      // caller-contract check rather than part of the Tpetra operation and
      // is therefore enabled only in PARANOID builds.
      if (matrix_pt == 0)
      {
        throw OomphLibError("Cannot apply a null Tpetra matrix.",
                            OOMPH_CURRENT_FUNCTION,
                            OOMPH_EXCEPTION_LOCATION);
      }
#endif

      Teuchos::RCP<const TpetraMap> input_map_pt;
      Teuchos::RCP<const TpetraMap> output_map_pt;
      Teuchos::ETransp transpose_mode = Teuchos::NO_TRANS;

      if (transpose)
      {
        // For A^T*x, the input has one value per matrix row and the output
        // has one value per matrix column. Tpetra records these ownership
        // choices as the range and domain maps, respectively.
        input_map_pt = matrix_pt->getRangeMap();
        output_map_pt = matrix_pt->getDomainMap();
        transpose_mode = Teuchos::TRANS;
      }
      else
      {
        // For A*x, the input has one value per matrix column and the output
        // has one value per matrix row.
        input_map_pt = matrix_pt->getDomainMap();
        output_map_pt = matrix_pt->getRangeMap();
      }

#ifdef PARANOID
      // A matrix produced by create_tpetra_matrix() is fill-complete and has
      // both maps. This check catches misuse of the helper with an unrelated
      // or incompletely assembled Tpetra matrix before vector construction.
      if (input_map_pt.is_null() || output_map_pt.is_null())
      {
        throw OomphLibError(
          "The Tpetra matrix has no complete domain or range map.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }
#endif

      // Construct a Tpetra vector with exactly the map that describes the
      // oomph-lib input distribution. The values are copied explicitly
      // because x is a const oomph-lib vector and Tpetra::Vector owns its
      // local storage. The local global IDs are identical because the maps
      // were built from the same LinearAlgebraDistribution.
      Teuchos::RCP<TpetraVector> tpetra_x_pt =
        Teuchos::rcp(new TpetraVector(input_map_pt, false));
      Teuchos::ArrayRCP<TpetraScalar> tpetra_x_values =
        tpetra_x_pt->getDataNonConst();
      for (size_t local_index = 0; local_index < tpetra_x_values.size();
           ++local_index)
      {
        tpetra_x_values[local_index] =
          static_cast<TpetraScalar>(x.values_pt()[local_index]);
      }

      // Start the output at zero so that beta=0 below overwrites every output
      // entry, including entries from a caller-provided prebuilt vector. The
      // output map also ensures that Tpetra owns the result on the correct
      // row or column distribution.
      Teuchos::RCP<TpetraVector> tpetra_y_pt =
        Teuchos::rcp(new TpetraVector(output_map_pt, true));

      // Tpetra performs all required import/export communication for
      // off-process columns. alpha=1 requests the mathematical product and
      // beta=0 prevents any previous output value from contributing.
      matrix_pt->apply(*tpetra_x_pt,
                       *tpetra_y_pt,
                       transpose_mode,
                       static_cast<TpetraScalar>(1.0),
                       static_cast<TpetraScalar>(0.0));

      // Copy the locally owned Tpetra result back into the already-built
      // oomph-lib output vector. Tpetra has completed any communication
      // before apply() returns, so no additional MPI operation is required
      // here.
      Teuchos::ArrayRCP<const TpetraScalar> tpetra_y_values =
        tpetra_y_pt->getData();
      for (size_t local_index = 0; local_index < tpetra_y_values.size();
           ++local_index)
      {
        y.values_pt()[local_index] =
          static_cast<double>(tpetra_y_values[local_index]);
      }
    }


    //=======================================================================
    /// Convert a CRDoubleMatrix for one operation and apply it to vectors.
    //=======================================================================
    void multiply_tpetra_matrix(
      const CRDoubleMatrix* matrix_pt,
      const DoubleVector& x,
      DoubleVector& y,
      const LinearAlgebraDistribution* domain_distribution_pt,
      const bool& transpose)
    {
      // Direct CRDoubleMatrix multiplication does not own a persistent
      // converted matrix. Keep the conversion local to this call, while
      // sharing the same construction and application code as the cached
      // MatrixVectorProduct implementation.
      Teuchos::RCP<TpetraMatrix> tpetra_matrix_pt =
        create_tpetra_matrix(matrix_pt, domain_distribution_pt);
      apply_tpetra_matrix(tpetra_matrix_pt.getRawPtr(), x, y, transpose);
    }


    //=======================================================================
    /// Multiply two oomph-lib CRDoubleMatrix objects using Tpetra.
    //=======================================================================
    void multiply_tpetra_matrices(const CRDoubleMatrix& matrix_1,
                                  const CRDoubleMatrix& matrix_2,
                                  CRDoubleMatrix& matrix_result)
    {
#ifdef PARANOID
      if (!matrix_1.built() || !matrix_2.built())
      {
        throw OomphLibError(
          "Both input matrices must be built before Tpetra multiplication.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (matrix_1.ncol() != matrix_2.nrow())
      {
        std::ostringstream error_message;
        error_message
          << "Matrix dimensions incompatible for Tpetra matrix multiplication: "
          << matrix_1.ncol() << " columns in the first matrix and "
          << matrix_2.nrow() << " rows in the second matrix.";
        throw OomphLibError(
          error_message.str(), OOMPH_CURRENT_FUNCTION, OOMPH_EXCEPTION_LOCATION);
      }

      OomphCommunicator temporary_communicator(
        matrix_1.distribution_pt()->communicator_pt());
      if (temporary_communicator !=
          *matrix_2.distribution_pt()->communicator_pt())
      {
        throw OomphLibError(
          "The input matrices must use the same communicator.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (matrix_result.distribution_pt()->built() &&
          *matrix_result.distribution_pt() != *matrix_1.distribution_pt())
      {
        throw OomphLibError(
          "The result matrix must use the row distribution of the first "
          "input matrix.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }
#endif

      LinearAlgebraDistribution matrix_2_column_distribution(
        matrix_2.distribution_pt()->communicator_pt(), matrix_2.ncol(), true);

      Teuchos::RCP<TpetraMatrix> tpetra_matrix_1_pt =
        create_tpetra_matrix(&matrix_1, matrix_2.distribution_pt());
      Teuchos::RCP<TpetraMatrix> tpetra_matrix_2_pt =
        create_tpetra_matrix(&matrix_2, &matrix_2_column_distribution);

      TpetraMatrix tpetra_result(
        tpetra_matrix_1_pt->getRowMap(), static_cast<size_t>(0));
      Tpetra::MatrixMatrix::Multiply(*tpetra_matrix_1_pt,
                                     false,
                                     *tpetra_matrix_2_pt,
                                     false,
                                     tpetra_result);

      const unsigned nrow_local = matrix_1.nrow_local();
      const unsigned nnz_local =
        static_cast<unsigned>(tpetra_result.getLocalNumEntries());
      double* value = new double[nnz_local];
      int* column_index = new int[nnz_local];
      int* row_start = new int[nrow_local + 1];

      unsigned entry = 0;
      for (unsigned local_row = 0; local_row < nrow_local; local_row++)
      {
        row_start[local_row] = entry;

        const TpetraGlobalOrdinal global_row =
          static_cast<TpetraGlobalOrdinal>(matrix_1.first_row() + local_row);
        const size_t row_nnz =
          tpetra_result.getNumEntriesInGlobalRow(global_row);
        TpetraMatrix::nonconst_global_inds_host_view_type columns(
          "Tpetra global columns", row_nnz);
        TpetraMatrix::nonconst_values_host_view_type values(
          "Tpetra row values", row_nnz);
        size_t copied_nnz = 0;
        tpetra_result.getGlobalRowCopy(
          global_row, columns, values, copied_nnz);

        for (size_t local_entry = 0; local_entry < copied_nnz;
             local_entry++)
        {
          column_index[entry] = static_cast<int>(columns[local_entry]);
          value[entry] = static_cast<double>(values[local_entry]);
          entry++;
        }
      }
      row_start[nrow_local] = entry;

      matrix_result.build(matrix_1.distribution_pt());
      matrix_result.build_without_copy(
        matrix_2.ncol(), entry, value, column_index, row_start);
    }


    //=======================================================================
    /// Construct and check a Tpetra map from the given distribution.
    /// Throws an oomph-lib error if the generated Tpetra map is inconsistent
    /// with the specified oomph-lib distribution.
    //=======================================================================
    void check_map_construction(
      const LinearAlgebraDistribution* distribution_pt)
    {
      Teuchos::RCP<const TpetraMap> map_pt = create_map(distribution_pt);

      const unsigned expected_local_row_count = distribution_pt->nrow_local();
      if (map_pt->getLocalNumElements() != expected_local_row_count)
      {
        throw OomphLibError(
          "The Tpetra map has the wrong number of local elements.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      if (map_pt->getGlobalNumElements() != distribution_pt->nrow())
      {
        throw OomphLibError(
          "The Tpetra map has the wrong number of global elements.",
          OOMPH_CURRENT_FUNCTION,
          OOMPH_EXCEPTION_LOCATION);
      }

      const unsigned first_row = distribution_pt->first_row();
      for (unsigned local_row = 0; local_row < expected_local_row_count;
           ++local_row)
      {
        const TpetraGlobalOrdinal expected_global_row =
          static_cast<TpetraGlobalOrdinal>(first_row + local_row);
        const TpetraGlobalOrdinal actual_global_row =
          map_pt->getGlobalElement(static_cast<TpetraLocalOrdinal>(local_row));
        if (actual_global_row != expected_global_row)
        {
          throw OomphLibError(
            "The Tpetra map contains an unexpected local global-ID list.",
            OOMPH_CURRENT_FUNCTION,
            OOMPH_EXCEPTION_LOCATION);
        }
      }
    }
  } // namespace TpetraHelper
} // namespace oomph
