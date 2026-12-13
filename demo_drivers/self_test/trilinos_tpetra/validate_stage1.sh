#! /bin/sh

set -eu

MPI_RUN_COMMAND=$1

rm -rf Validation
mkdir Validation

for TEST_MODE in owned external; do
  if test -n "$MPI_RUN_COMMAND"; then
    $MPI_RUN_COMMAND ./trilinos_tpetra_prerequisite_test "$TEST_MODE"
  else
    ./trilinos_tpetra_prerequisite_test "$TEST_MODE"
  fi
done

echo "Trilinos Tpetra prerequisite tests: OK" > Validation/validation.log
