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

#ifndef OOMPH_TRILINOS_TPETRA_HELPER_HEADER
#define OOMPH_TRILINOS_TPETRA_HELPER_HEADER

#include "linear_algebra_distribution.h"

#include "Teuchos_Comm.hpp"
#include "Teuchos_RCP.hpp"
#include "Tpetra_Details_DefaultTypes.hpp"
#include "Tpetra_Map.hpp"

namespace oomph
{
  //===========================================================================
  /// Helper functions for Tpetra initialisation, shutdown and map
  /// construction.
  //===========================================================================
  namespace TpetraHelper
  {
    using TpetraLocalOrdinal =
      Tpetra::Details::DefaultTypes::local_ordinal_type;
    using TpetraGlobalOrdinal =
      Tpetra::Details::DefaultTypes::global_ordinal_type;
    using TpetraNode = Tpetra::Details::DefaultTypes::node_type;
    using TpetraMap =
      Tpetra::Map<TpetraLocalOrdinal, TpetraGlobalOrdinal, TpetraNode>;

    /// Set up Tpetra using the supplied oomph-lib communicator.
    void setup_tpetra(const OomphCommunicator* communicator_pt);

    /// Finalize Tpetra and Kokkos if oomph-lib initialized and owns them.
    void finalize();

    /// Construct a Teuchos communicator corresponding to an oomph-lib
    /// communicator. The returned communicator does not own the underlying
    /// MPI communicator.
    Teuchos::RCP<const Teuchos::Comm<int>> create_teuchos_communicator(
      const OomphCommunicator* communicator_pt);

    /// Construct a Tpetra map corresponding to an oomph-lib distribution.
    /// This performs the Tpetra-specific collective validation required
    /// before entering the collective Tpetra map constructor.
    Teuchos::RCP<const TpetraMap> create_map(
      const LinearAlgebraDistribution* distribution_pt);

    /// Construct and check a Tpetra map for the Stage 1 prerequisite tests.
    void check_map_construction(
      const LinearAlgebraDistribution* distribution_pt);

  } // namespace TpetraHelper
} // namespace oomph

#endif
