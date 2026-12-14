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
#include <string>

#include "Kokkos_Core.hpp"
#ifdef OOMPH_HAS_MPI
#include "Teuchos_DefaultMpiComm.hpp"
#endif
#include "Teuchos_DefaultSerialComm.hpp"
#include "Tpetra_Core.hpp"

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
      validate_map_inputs(distribution_pt, communicator_pt);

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
