#! /bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1

# Receive the mpirun command as the second argument
MPI_VARIABLENP_RUN_COMMAND="$2"

#Set the number of tests to be checked
NUM_TESTS=1

# Doc what we're using to run tests on two processors
echo " " 
echo "Running trilinos tpetra test with mpi run comand: " $MPI_RUN_COMMAND
echo " " 

# Setup validation directory
#---------------------------
touch Validation
rm -r -f Validation
mkdir Validation

cd Validation




# Validation for trilinos tpetra  tests
#---------------------------------
echo "Running trilinos tpetra tests "
np_list="1 2 3 4"
for np in `echo $np_list`; do
    MPI_RUN_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | sed -e "s/OOMPHNP/$np/g"`
    echo "mpi run command: " $MPI_RUN_COMMAND
    for TEST_MODE in owned external; do
        # Note: test -n checks if string is empty, so no mpi launch if there's no command
        if test -n "$MPI_RUN_COMMAND"; then
            $MPI_RUN_COMMAND ../trilinos_tpetra_prerequisite_test "$TEST_MODE" > OUTPUT_"$TEST_MODE"_np$np
        else
            ../trilinos_tpetra_prerequisite_test "$TEST_MODE" > OUTPUT_"$TEST_MODE"_np$np
        fi
    done
done
echo "done"
echo " " >> validation.log
echo "trilinos tpetra  tests validation" >> validation.log
echo "---------------------------------" >> validation.log
echo " " >> validation.log
echo "Validation directory: " >> validation.log
echo " " >> validation.log
echo "  " `pwd` >> validation.log
echo " " >> validation.log
npass=`cat OUTPUT_*  | grep -c "Test for tepetra setup passed"`


if [ $npass -eq 8 ]; then
    echo "   [OK] -- 8 sub-tests passed" >> validation.log
else
    echo "   [FAILED] -- only "$npass" sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

# Append log to main validation log
cat validation.log >> $OOMPH_ROOT_DIR/validation.log

cd ..



#######################################################################


#Check that we get the correct number of OKs
# validate_ok_count will exit with status
# 0 if all tests has passed.
# 1 if some tests failed.
# 2 if there are more 'OK' than expected.
. $OOMPH_ROOT_DIR/scripts/validate_ok_count

# Never get here
exit 10
