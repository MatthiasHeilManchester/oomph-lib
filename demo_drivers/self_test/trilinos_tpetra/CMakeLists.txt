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
message(VERBOSE "Entered trilinos_tpetra subdirectory")

cmake_minimum_required(VERSION 3.24 FATAL_ERROR)
project(trilinos_tpetra C CXX Fortran)

if(NOT oomphlib_FOUND)
  find_package(oomphlib CONFIG REQUIRED PATHS "../../../install")
endif()

include(CTest)

oomph_add_executable(
  NAME trilinos_tpetra_prerequisite_test
  SOURCES trilinos_tpetra_prerequisite_test.cc
  LIBRARIES oomph::generic)

oomph_add_executable(
  NAME trilinos_tpetra_belos_test
  SOURCES trilinos_tpetra_belos_test.cc
  LIBRARIES oomph::generic)

oomph_add_executable(
  NAME trilinos_tpetra_matvec_test
  SOURCES trilinos_tpetra_matvec_test.cc
  LIBRARIES oomph::generic)

oomph_add_executable(
  NAME trilinos_tpetra_preconditioner_test
  SOURCES trilinos_tpetra_preconditioner_test.cc
  LIBRARIES oomph::generic)

if(OOMPH_HAS_MPI)
  set(TRILINOS_TPETRA_MPI_COMMAND "${OOMPH_MPI_VARIABLENP_RUN_COMMAND}")
else()
  set(TRILINOS_TPETRA_MPI_COMMAND "")
endif()

oomph_add_test(
  TEST_NAME self_test.trilinos_tpetra
  DEPENDS_ON trilinos_tpetra_prerequisite_test trilinos_tpetra_belos_test
             trilinos_tpetra_matvec_test trilinos_tpetra_preconditioner_test
  COMMAND ./validate.sh ${OOMPH_ROOT_DIR} "${TRILINOS_TPETRA_MPI_COMMAND}"
  TEST_FILES validate.sh validata
  SILENCE_MISSING_VALIDATA_WARNING)

if(OOMPH_HAS_MPI)
  set_tests_properties(self_test.trilinos_tpetra
                       PROPERTIES PROCESSORS ${OOMPH_MPI_NUM_PROC} TIMEOUT 300)
else()
  set_tests_properties(self_test.trilinos_tpetra PROPERTIES TIMEOUT 300)
endif()

message(VERBOSE "Leaving trilinos_tpetra subdirectory")
# ------------------------------------------------------------------------------
