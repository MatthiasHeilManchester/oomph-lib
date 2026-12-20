# ------------------------------------------------------------------------------
# OOMPH auto-inserted: warn once if user configures inside an existing build.
if(EXISTS "${CMAKE_CURRENT_BINARY_DIR}/CMakeCache.txt"
   AND CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  message(
    WARNING
      "You're re-configuring an existing build tree. For a clean configuration, "
      "delete the whole build folder and start with a fresh directory.")
endif()
# ------------------------------------------------------------------------------
list(APPEND CMAKE_MESSAGE_INDENT " ")
message(VERBOSE "Entered generic block preconditioner subdirectory")

cmake_minimum_required(VERSION 3.24 FATAL_ERROR)
project(generic_block_preconditioner C CXX Fortran)

if(NOT oomphlib_FOUND)
  find_package(oomphlib CONFIG REQUIRED PATHS "../../../../install")
endif()

include(CTest)

oomph_add_executable(
  NAME generic_block_preconditioner
  SOURCES generic_block_preconditioner.cc
  LIBRARIES oomph::generic)

set(BLOCK_PRECONDITIONER_MPI_RUN_COMMAND "")
if(OOMPH_HAS_MPI)
  include(ProcessorCount)
  ProcessorCount(NUM_PROCESSORS)
  if(NUM_PROCESSORS GREATER_EQUAL 4)
    set(BLOCK_PRECONDITIONER_MPI_RUN_COMMAND
        "${OOMPH_MPI_VARIABLENP_RUN_COMMAND}")
  else()
    message(
      STATUS
        "The MPI part of 'self_test.preconditioners.generic_block_preconditioner' "
        "will be skipped because fewer than four processors are available.")
  endif()
endif()

oomph_add_test(
  TEST_NAME self_test.preconditioners.generic_block_preconditioner
  DEPENDS_ON generic_block_preconditioner
  COMMAND ./validate.sh ${OOMPH_ROOT_DIR}
          "${BLOCK_PRECONDITIONER_MPI_RUN_COMMAND}"
  TEST_FILES validate.sh
  SILENCE_MISSING_VALIDATA_WARNING)

if(OOMPH_HAS_MPI AND NUM_PROCESSORS GREATER_EQUAL 4)
  set_tests_properties(self_test.preconditioners.generic_block_preconditioner
                       PROPERTIES PROCESSORS 4)
endif()

message(VERBOSE "Leaving generic block preconditioner subdirectory")
# ------------------------------------------------------------------------------
