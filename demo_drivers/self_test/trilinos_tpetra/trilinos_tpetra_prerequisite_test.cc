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
// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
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

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Kokkos_Core.hpp"
#include "Tpetra_Core.hpp"
#include "generic.h"

using namespace oomph;

//=======================================================================
/// Report whether all processors passed a test. All processors must
/// call this function, including those on which the local test failed.
//=======================================================================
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
  MPI_Allreduce(&local_failure, &global_failure, 1, MPI_INT, MPI_MAX,
                communicator_pt->mpi_comm());
 }
#endif

 if (global_failure != 0)
 {
  if (!local_result)
  {
   oomph_info << "Failed Tpetra prerequisite test: " << test_name
             << " (local failure on rank " << communicator_pt->my_rank()
             << ")" << std::endl;
  }
  return false;
 }
 return true;
}

//=======================================================================
/// Enumerate legal layouts used to test Tpetra map construction. Each processor
/// owns a consecutive block of global rows, possibly an empty block.
//=======================================================================
enum RowLayout
{
 Leading_empty_block,
 Interior_empty_block,
 Trailing_empty_block,
 Uneven_blocks
};


//=======================================================================
/// Construct a valid row distribution. For multiple processors, each
/// nonempty block normally has two rows. The first three layouts place
/// a zero-row block at the indicated rank. The fourth uses 1, 3, 2,
/// 2, ... rows. A single-process run uses six rows in every case.
/// MPI_Exscan sums the counts on preceding ranks to obtain first_row;
/// rank zero has no predecessor, so its first_row is set explicitly.
/// MPI_Allreduce obtains the total number of rows on all ranks.
//=======================================================================
void build_layout(const RowLayout& layout,
                  const OomphCommunicator* communicator_pt,
                  unsigned& first_row,
                  unsigned& local_row_count,
                  unsigned& global_row_count)
{
 const unsigned my_rank =
  static_cast<unsigned>(communicator_pt->my_rank());
 const unsigned nproc =
  static_cast<unsigned>(communicator_pt->nproc());


 // Single processor: 6 rows; all on one processor
 if (nproc == 1)
 {
  first_row = 0;
  local_row_count = 6;
  global_row_count = 6;
  return;
 }

 local_row_count = 2;
 if (layout == Leading_empty_block && my_rank == 0)
 {
  local_row_count = 0;
 }
 else if ( (layout == Interior_empty_block) && (my_rank == nproc / 2))
 {
  local_row_count = 0;
 }
 else if ((layout == Trailing_empty_block) && (my_rank == nproc - 1))
 {
  local_row_count = 0;
 }
 else if (layout == Uneven_blocks)
 {
  if (my_rank == 0)
  {
   local_row_count = 1;
  }
  else if (my_rank == 1)
  {
   local_row_count = 3;
  }
 }

#ifdef OOMPH_HAS_MPI
 if (!communicator_pt->serial_communicator())
 {
  MPI_Exscan(&local_row_count, &first_row, 1, MPI_UNSIGNED, MPI_SUM,
             communicator_pt->mpi_comm());
  if (my_rank == 0)
  {
   first_row = 0;
  }
  MPI_Allreduce(&local_row_count, &global_row_count, 1, MPI_UNSIGNED,
                MPI_SUM, communicator_pt->mpi_comm());
  return;
 }
#endif

 first_row = 0;
 global_row_count = local_row_count;
}


//=======================================================================
/// Check that a valid oomph-lib row distribution can be used to
/// construct a Tpetra map, including on ranks with no local rows.
/// The helper performs the actual map-construction checks.
//=======================================================================
bool test_valid_layout(const RowLayout& layout,
                       const OomphCommunicator* communicator_pt,
                       const std::string& test_name)
{

 // Define the required distribution of rows, as enumerated by layout
 unsigned first_row = 0;
 unsigned local_row_count = 0;
 unsigned global_row_count = 0;
 build_layout(layout, communicator_pt, first_row, local_row_count,
              global_row_count);

 // Make an oomph-lib distribution from it
 LinearAlgebraDistribution distribution(
  communicator_pt, first_row, local_row_count, global_row_count);

 // Check if we can construct a valid tepetra map from it (we should, so
 // if the test throws an error we've failed. We catch the error and
 // issue a specific explanation. 
 bool local_result = true;
 try
 {
  TpetraHelper::check_map_construction(&distribution);
 }
 catch (const std::exception& error)
 {
  local_result = false;
  oomph_info << "Unexpected map-construction exception: " << error.what()
            << std::endl;
 }

 // Collate pass/fail from all processors
 return collective_test_result(local_result, communicator_pt, test_name);
}


//=======================================================================
/// Check that the map-construction helper rejects an unsupported
/// distribution. This tests rejection, not the precise error reason.
//=======================================================================
bool test_rejected_distribution(
 const LinearAlgebraDistribution* distribution_pt,
 const OomphCommunicator* communicator_pt,
 const std::string& test_name)
{
 bool local_result = false;
 try
 {
  TpetraHelper::check_map_construction(distribution_pt);
 }
 catch (const OomphLibError&)
 {
  local_result = true;
 }
 return collective_test_result(local_result, communicator_pt, test_name);
}

//=======================================================================
/// Check the rank and size of the Teuchos communicator constructed
/// from oomph-lib's communicator. This is a basic consistency test;
/// rank and size alone do not establish communicator identity but
/// it's better than nothing. 
//=======================================================================
bool test_teuchos_communicator(const OomphCommunicator* communicator_pt)
{
 Teuchos::RCP<const Teuchos::Comm<int>> teuchos_communicator =
  TpetraHelper::create_teuchos_communicator(communicator_pt);

 bool local_result = true;
 if (teuchos_communicator->getSize() != communicator_pt->nproc())
 {
  local_result = false;
 }
 if (teuchos_communicator->getRank() != communicator_pt->my_rank())
 {
  local_result = false;
 }
 return collective_test_result(
  local_result, communicator_pt, "Teuchos communicator rank and size");
}



//=======================================================================
/// Verify that oomph-lib does not take ownership of an externally
/// initialized Tpetra/Kokkos runtime. This test must run in its own
/// process, since the runtimes must not be reinitialized after shutdown.
//=======================================================================
bool test_external_owned_tpetra_setup(
 int argc, char** argv, const OomphCommunicator* communicator_pt)
{

 // Set up Kokkos/tepetra from outside oomph-lib
 Kokkos::initialize(argc, argv);
 Teuchos::RCP<const Teuchos::Comm<int>> teuchos_communicator =
  TpetraHelper::create_teuchos_communicator(communicator_pt);
 Tpetra::initialize(&argc, &argv, teuchos_communicator);

 // Now setup tpetra via oomph-lib (should do nothing!)
 TpetraHelper::setup_tpetra(communicator_pt);

 // ... and finalise it again (this should leave Kokkos and tpetra alone)
 TpetraHelper::finalize();

 // Check if kokkos and tpetra are still around
 bool local_result = Tpetra::isInitialized() && Kokkos::is_initialized();
 bool test_passed = collective_test_result(
  local_result, communicator_pt, "externally owned runtime remains active");

 // External owner performs shutdown, while MPI is still active.
 Tpetra::finalize();
 if (Kokkos::is_initialized() && !Kokkos::is_finalized())
 {
  Kokkos::finalize();
 }
 return test_passed;
}

//=======================================================================
/// Verify that oomph-lib initializes Tpetra/Kokkos once and retains
/// them after repeated setup calls and destruction of solver objects.
/// MPI_Helpers::finalize() performs the eventual owned shutdown.
//=======================================================================
bool test_oomph_owned_tpetra_setup(
 const OomphCommunicator* communicator_pt)
{
  
 // Let's fire up tpetra
 TpetraHelper::setup_tpetra(communicator_pt);
  
 // Did that work, i.e. are tepetra ad kokkos alive?
 bool local_result = Tpetra::isInitialized() && Kokkos::is_initialized();
 if (!collective_test_result(
      local_result, communicator_pt, "oomph-owned runtime initialization"))
 {
  return false;
 }

 // Set up Tpetra again (shouldn't do anything!)
TpetraHelper::setup_tpetra(communicator_pt);
 {
  // Instantiate some tpetra based solvers and let them go out of 
  // scope. tpetra should stay alive during this process.
  TrilinosBelosSolver first_solver;
  TrilinosBelosSolver second_solver;
 }

// Are tpetra and kokkos still around?
 local_result = Tpetra::isInitialized() && Kokkos::is_initialized();
 if (!collective_test_result(
      local_result, communicator_pt, "runtime survives solver destruction"))
 {
  return false;
 }

 
// Test the teuchos communicator
if (!test_teuchos_communicator(communicator_pt))
 {
  return false;
 }

 // The uneven layout tests different nonzero local row counts.
 if (!test_valid_layout(Uneven_blocks, communicator_pt, 
                        "uneven row ownership"))
 {
  return false;
 }

 const unsigned nproc = static_cast<unsigned>(communicator_pt->nproc());
 if (nproc >= 2)
 {
  // Test layout where the leading block of rows is empty
  if (!test_valid_layout(Leading_empty_block, communicator_pt,
                         "leading zero-row rank"))
  {
   return false;
  }
  // Test layout where trailing block of rows is empty
  if (!test_valid_layout(Trailing_empty_block, communicator_pt,
                         "trailing zero-row rank"))
  {
   return false;
  }
 }
 if (nproc >= 3)
 {
  // Test layout where an interior block of rows is empty
  if (!test_valid_layout(Interior_empty_block, communicator_pt,
                         "interior zero-row rank"))
  {
   return false;
  }
 }

#ifdef PARANOID
 // The following are negative tests for the defensive validation performed
 // by the Tpetra map helper. Oomph-lib only promises these input checks in
 // PARANOID builds, so they must not be run in a non-PARANOID test: without
 // PARANOID, constructing a map from an invalid distribution is outside the
 // supported contract and need not throw an OomphLibError.
 if (nproc > 1)
 {
  // Create a replicated distribution, i.e. a distribution where, even
  // though MPI is running, every processor holds the entire set of rows.
  // Tpetra does not support this layout in the distributed MPI path.
  LinearAlgebraDistribution replicated(communicator_pt, 4, false);
  if (!test_rejected_distribution(&replicated, communicator_pt,
                                  "replicated MPI distribution rejection"))
  {
   return false;
  }
 }

 // Test a distribution where no processor holds any rows. Tpetra map
 // construction rejects a globally empty map in PARANOID builds.
 LinearAlgebraDistribution empty(communicator_pt, 0, true);
 if (!test_rejected_distribution(&empty, communicator_pt,
                                 "zero-global-row rejection"))
 {
  return false;
 }
#endif

 // If we got here all the enabled tests have passed.
 return true;
}

//===start_of_main========================================================
/// Test Tpetra prerequisites in separate oomph-owned and externally
/// owned runtime modes. Run each mode in a separate process.
//===start_of_main========================================================
int main(int argc, char* argv[])
{

 // check command line args
 if (argc != 2)
 {
  oomph_info << "Usage: trilinos_tpetra_prerequisite_test <owned|external>"
            << std::endl;
  return 1;
 }
 const std::string test_mode = argv[1];
 if (test_mode != "owned" && test_mode != "external")
 {
  oomph_info << "Unknown test mode: " << test_mode << std::endl;
  return 1;
 }


 // Initialise MPI, using duplicate of MPI_COMM_WORLD
 MPI_Helpers::init(argc, argv, true);
 const OomphCommunicator* communicator_pt = MPI_Helpers::communicator_pt();

 // We know what we're doing: any zero row distributions are deliberate
 // so we can suppress the warning. right from the start
 LinearAlgebraDistribution::Suppress_warning_about_zero_row_distribution = true;


 // Only output from processor 0.
#ifdef OOMPH_HAS_MPI
 MPIOutputModifier* output_mod_pt=dynamic_cast<MPIOutputModifier*>
  (oomph_info.output_modifier_pt());
 oomph_info << "modpt " << output_mod_pt << std::endl;
 output_mod_pt->restrict_output_to_single_processor();
#endif
 
 // MPI, Tpetra etc. should only be inialised once per run so we have to
 // test the two cases (oomph-lib or externally initialised) in
 // separate runs
 bool test_passed = false;
 std::string explain_string="";
 try
 {
  if (test_mode == "owned")
  {
   explain_string=" oomph-lib initialised ";
   test_passed = test_oomph_owned_tpetra_setup(communicator_pt);
  }
  else
  {
   explain_string=" externally initialised ";
   test_passed = test_external_owned_tpetra_setup(argc, argv,
                                                  communicator_pt);
  }
 }
 catch (const std::exception& error)
 {
  oomph_info << "Tpetra prerequisite test exception: " << error.what()
             << std::endl;
  test_passed = false;
 }

 // Tell us what happened: Careful -- don't change these messages
 // they're used for the validation.
 if (!test_passed)
 {
  oomph_info << "Test for tepetra setup failed ("
             << explain_string << ")" << std::endl;
  MPI_Helpers::finalize();
  return 1;
 }
 oomph_info << "Test for tepetra setup passed ("
            << explain_string << ")" << std::endl;
 MPI_Helpers::finalize();
 return 0;
}
