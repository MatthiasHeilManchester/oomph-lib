#!/bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1
MPI_VARIABLENP_RUN_COMMAND="$2"

NUM_TESTS=1

touch Validation
rm -r -f Validation
mkdir Validation
cd Validation

../basic_preconditioners > OUTPUT_RAW
STATUS=$?
sed -e '/^Oomph-lib communicator is /d' \
  -e 's/^Processor [0-9][0-9]*:[[:space:]]*//' OUTPUT_RAW > OUTPUT
rm -f OUTPUT_RAW
if test "$STATUS" -ne 0; then
  exit "$STATUS"
fi

echo " " >> validation.log
echo "Basic preconditioner validation" >> validation.log
echo "--------------------------------" >> validation.log
echo " " >> validation.log
echo "Validation directory: " >> validation.log
echo " " >> validation.log
echo "  " `pwd` >> validation.log
echo " " >> validation.log

if test "$1" = "no_fpdiff"; then
  echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" \
    >> validation.log
else
  $OOMPH_ROOT_DIR/scripts/fpdiff.py ../validata/basic_preconditioners.dat.gz \
    OUTPUT >> validation.log
fi

if test -n "$MPI_VARIABLENP_RUN_COMMAND"; then
  NUM_TESTS=5
  for NPROC in 1 2 3 4
  do
    MPI_RUN_ON_NP_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | \
      sed -e "s/OOMPHNP/$NPROC/g"`
    $MPI_RUN_ON_NP_COMMAND ../basic_preconditioners > OUTPUT_NP_RAW$NPROC
    STATUS=$?
    sed -e '/^Oomph-lib communicator is /d' \
      -e 's/^Processor [0-9][0-9]*:[[:space:]]*//' OUTPUT_NP_RAW$NPROC \
      > OUTPUT_NP$NPROC
    rm -f OUTPUT_NP_RAW$NPROC
    if test "$STATUS" -ne 0; then
      exit "$STATUS"
    fi

    if test "$1" = "no_fpdiff"; then
      echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" \
        >> validation.log
    else
      $OOMPH_ROOT_DIR/scripts/fpdiff.py ../validata/basic_preconditioners.dat.gz \
        OUTPUT_NP$NPROC >> validation.log
    fi
  done
fi

cat validation.log >> $OOMPH_ROOT_DIR/validation.log

cd ..

. $OOMPH_ROOT_DIR/scripts/validate_ok_count

exit 10
