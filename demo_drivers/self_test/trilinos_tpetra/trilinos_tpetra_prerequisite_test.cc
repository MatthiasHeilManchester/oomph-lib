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
#include <stdexcept>
#include <string>

#include "Kokkos_Core.hpp"
#include "Tpetra_Core.hpp"

#include "generic.h"

using namespace oomph;

namespace
{
  //=======================================================================
  /// Complete a local test result collectively before any rank returns.
  //=======================================================================
 bool collective_test_result(const bool& local_result,
                             const OomphCommunicator* communicator_pt,
                             const std::string& test_name)
 {
  // use ints because of mpi interfaces
  int local_failure = 0;
  if (!local_result)
   {
    local_failure = 1;
   }
  
  int global_failure = local_failure;
#ifdef OOMPH_HAS_MPI
  if (!communicator_pt->serial_communicator())
   {
    MPI_Allreduce(&local_failure,
                  &global_failure,
                  1,
                  MPI_INT,
                  MPI_MAX,
                  communicator_pt->mpi_comm());
   }
#else
  (void)communicator_pt;
#endif
  
  if (global_failure != 0)
   {
    if (!local_result)
     {
      std::cerr << "Failed Tpetra prerequisite test: " << test_name
                << std::endl;
     }
    return false;
   }
  return true;
 }
 
 
 //=======================================================================
 /// Build a rank-ordered local row layout for a prerequisite test.
 //=======================================================================
 void build_layout(const unsigned& layout,
                   const OomphCommunicator* communicator_pt,
                   unsigned& first_row,
                   unsigned& local_row_count,
                   unsigned& global_row_count)
 {
  const unsigned my_rank =
   static_cast<unsigned>(communicator_pt->my_rank());
  const unsigned nproc =
   static_cast<unsigned>(communicator_pt->nproc());
  
  if (nproc == 1)
   {
    first_row = 0;
    local_row_count = 6;
    global_row_count = 6;
    return;
   }
  
  if (layout == 0)
   {
    if (my_rank == 0)
     {
      local_row_count = 0;
     }
    else
     {
      local_row_count = 2;
     }
   }
  else if (layout == 1)
   {
    if (my_rank == nproc / 2)
     {
      local_row_count = 0;
     }
    else
     {
      local_row_count = 2;
     }
   }
  else if (layout == 2)
   {
    if (my_rank == nproc - 1)
     {
      local_row_count = 0;
     }
    else
     {
      local_row_count = 2;
     }
   }
  else
   {
    if (my_rank == 0)
     {
      local_row_count = 1;
     }
    else if (my_rank == 1)
     {
      local_row_count = 3;
     }
    else
     {
      local_row_count = 2;
     }
   }
  
#ifdef OOMPH_HAS_MPI
  if (!communicator_pt->serial_communicator())
   {
    MPI_Exscan(&local_row_count,
               &first_row,
               1,
               MPI_UNSIGNED,
               MPI_SUM,
               communicator_pt->mpi_comm());
    if (my_rank == 0)
     {
      first_row = 0;
     }
    
    MPI_Allreduce(&local_row_count,
                  &global_row_count,
                  1,
                  MPI_UNSIGNED,
                  MPI_SUM,
                  communicator_pt->mpi_comm());
    return;
   }
#endif
  
  first_row = 0;
  global_row_count = local_row_count;
 }
 
 
 //=======================================================================
 /// Exercise a valid explicit local global-ID map.
 //=======================================================================
 bool test_valid_layout(const unsigned& layout,
                        const OomphCommunicator* communicator_pt)
 {
  unsigned first_row = 0;
  unsigned local_row_count = 0;
  unsigned global_row_count = 0;
  build_layout(layout,
               communicator_pt,
               first_row,
               local_row_count,
               global_row_count);
  
  LinearAlgebraDistribution distribution(
   communicator_pt, first_row, local_row_count, global_row_count);
  
  bool local_result = true;
  try
   {
    TpetraHelper::check_map_construction(&distribution);
   }
  catch (const std::exception& error)
   {
    local_result = false;
    std::cerr << "Valid map construction threw: " << error.what()
              << std::endl;
   }
  
  std::string test_name = "valid explicit local global-ID map";
  return collective_test_result(local_result, communicator_pt, test_name);
 }
 
 
 //=======================================================================
 /// Exercise a map input that must be rejected collectively.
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
  catch (const std::exception&)
   {
    local_result = true;
   }
  
  return collective_test_result(local_result, communicator_pt, test_name);
 }
 
 
 //=======================================================================
 /// Check that the Teuchos communicator has the expected rank and size.
 //=======================================================================
 bool test_teuchos_communicator(
  const OomphCommunicator* communicator_pt)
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
   local_result, communicator_pt, "Teuchos communicator construction");
 }
 
 
 //=======================================================================
 /// Exercise Tpetra/Kokkos ownership when an external runtime is present.
 //=======================================================================
 bool test_external_runtime(int argc,
                            char** argv,
                            const OomphCommunicator* communicator_pt)
 {
  Kokkos::initialize(argc, argv);
  
  Teuchos::RCP<const Teuchos::Comm<int>> teuchos_communicator =
   TpetraHelper::create_teuchos_communicator(communicator_pt);
  Tpetra::initialize(&argc, &argv, teuchos_communicator);
  
  TpetraHelper::setup_tpetra(communicator_pt);
  TpetraHelper::finalize();
  
  bool local_result = Tpetra::isInitialized() &&
   Kokkos::is_initialized();
  
  Tpetra::finalize();
  if (Kokkos::is_initialized() && !Kokkos::is_finalized())
   {
    Kokkos::finalize();
   }
  
  return collective_test_result(
   local_result, communicator_pt, "externally initialized runtime ownership");
 }
 
 
 //=======================================================================
 /// Exercise oomph-owned tpetra setup and map construction. Returns true
 /// if test successful.
 //=======================================================================
 bool test_oomph_owned_tepetra_setup(
  const OomphCommunicator* communicator_pt)
 {
  
  // Let's fire up tpetra
  TpetraHelper::setup_tpetra(communicator_pt);
  
  // Did that work, i.e. are tepetra ad kokkos alive?
  bool local_result = Tpetra::isInitialized() && Kokkos::is_initialized();
  if (!collective_test_result(
       local_result, communicator_pt, "oomph-owned runtime setup"))
   {
    return false;
   }


  // Make two solvers and set up tepetra again (shouldn't do anything)
  {
   TrilinosBelosSolver first_solver;
   TrilinosBelosSolver second_solver;
   TpetraHelper::setup_tpetra(communicator_pt);

   // Check that the Teuchos communicator has the expected rank and size.
   if (!test_teuchos_communicator(communicator_pt))
    {
     return false;
    }
  }


  if (!test_valid_layout(3, communicator_pt))
   {
    return false;
   }
  
  const unsigned nproc =
   static_cast<unsigned>(communicator_pt->nproc());
  if (nproc >= 2)
   {
    if (!test_valid_layout(0, communicator_pt))
     {
      return false;
     }
    if (!test_valid_layout(2, communicator_pt))
     {
      return false;
     }
   }
  if (nproc >= 3)
   {
    if (!test_valid_layout(1, communicator_pt))
     {
      return false;
     }
   }
  
  LinearAlgebraDistribution replicated(communicator_pt, 4, false);
  if (nproc > 1)
   {
    if (!test_rejected_distribution(
         &replicated,
         communicator_pt,
         "replicated MPI distribution rejection"))
     {
      return false;
     }
   }
  else if (!test_valid_layout(3, communicator_pt))
   {
    return false;
   }
  
  LinearAlgebraDistribution empty(communicator_pt, 0, true);
  if (!test_rejected_distribution(
       &empty, communicator_pt, "zero-global-row rejection"))
   {
    return false;
   }
  
  return true;
 }
} // namespace





//===start_of_main=============================================================
/// Test tpetra
//===start_of_main=============================================================
int main(int argc, char* argv[])
{


 // Need the test mode: "owned" (i.e. oomph-lib initialised *** hierher)
 // or "external"(i.e. ***).
 if (argc != 2)
  {
   std::stringstream error_message;
   error_message
    << "Usage: trilinos_tpetra_prerequisite_test "
    "<owned|external>"
    << std::endl;
   throw OomphLibError(error_message.str(),
                       OOMPH_CURRENT_FUNCTION,
                       OOMPH_EXCEPTION_LOCATION);
   return 1;
  }
 const std::string test_mode = argv[1];
 if (test_mode != "owned" && test_mode != "external")
  {
   std::stringstream error_message;
   error_message
    << "Unknown test mode: " << test_mode << std::endl;
   throw OomphLibError(error_message.str(),
                       OOMPH_CURRENT_FUNCTION,
                       OOMPH_EXCEPTION_LOCATION);
   return 1;
  }


 // Setup MPI and get oomph-lib's communicator
 MPI_Helpers::init(argc, argv, true);
 const OomphCommunicator* communicator_pt =
  MPI_Helpers::communicator_pt();
 LinearAlgebraDistribution::Suppress_warning_about_zero_row_distribution =
  true;


 // do the tests
 bool test_passed = false;
 try
  {
   if (test_mode == "owned")
    {
     test_passed = test_oomph_owned_tepetra_setup(communicator_pt);
    }
   else
    {
     test_passed = test_external_runtime(argc, argv, communicator_pt);
    }
  }
 catch (const std::exception& error)
  {
   oomph_info << "Uncaught Tpetra prerequisite test exception: "
              << error.what() << std::endl;
   test_passed = false;
  }

 // Cleanup and return success or otherwise
 if (!test_passed)
  {
   MPI_Helpers::finalize();
   return 1;
  }
 MPI_Helpers::finalize();
 return 0;
}
