#!/bin/sh

# Get the OOMPH-LIB root directory and the optional MPI command from CMake.
OOMPH_ROOT_DIR=$1
MPI_VARIABLENP_RUN_COMMAND="$2"

NUM_TESTS=1

# Keep validation output in the conventional per-test Validation directory.
touch Validation
rm -r -f Validation
mkdir Validation
cd Validation

# Run the serial executable first. A non-zero exit status is a test failure.
../generic_block_preconditioner > OUTPUT
STATUS=$?
if test "$STATUS" -ne 0; then
  exit "$STATUS"
fi
echo "Generic block preconditioner serial validation [OK]" >> validation.log

# If MPI support and at least four processors are available, repeat the test
# with one, two, three and four ranks. The executable itself performs the
# numerical and collective-safety checks.
if test -n "$MPI_VARIABLENP_RUN_COMMAND"; then
  NUM_TESTS=5
  for NPROC in 1 2 3 4
  do
    MPI_RUN_ON_NP_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | \
      sed -e "s/OOMPHNP/$NPROC/g"`
    $MPI_RUN_ON_NP_COMMAND ../generic_block_preconditioner > OUTPUT_NP$NPROC
    STATUS=$?
    if test "$STATUS" -ne 0; then
      exit "$STATUS"
    fi
    echo "Generic block preconditioner MPI validation on $NPROC ranks [OK]" \
      >> validation.log
  done
fi

cat validation.log >> $OOMPH_ROOT_DIR/validation.log

cd ..

. $OOMPH_ROOT_DIR/scripts/validate_ok_count

exit 10
