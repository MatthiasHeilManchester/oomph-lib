#! /bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1

# Receive the mpirun command as the second argument
MPI_VARIABLENP_RUN_COMMAND="$2"

# Set the number of validation groups whose successful completion is checked
# by validate_ok_count below. The prerequisite group, distributed Belos solve
# group, distributed matrix-vector product group, preconditioner adapter group
# and direct Ifpack2 diagonal wrapper group each contribute one OK entry to the
# validation log.
NUM_TESTS=5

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




# First validate the Tpetra runtime, communicator and distribution
# prerequisites. Each of the four process counts is tested with both the
# oomph-lib-owned and externally supplied communicator configurations.
# There are therefore eight prerequisite executions in total.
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
npass=`cat OUTPUT_owned_np* OUTPUT_external_np* 2>/dev/null | grep -c "Test for tepetra setup passed"`

if [ $npass -eq 8 ]; then
    echo "   [OK] -- 8 sub-tests passed" >> validation.log
else
    echo "   [FAILED] -- only "$npass" sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

echo " " >> validation.log
echo "trilinos belos distributed solve validation" >> validation.log
echo "------------------------------------------" >> validation.log

# Run the direct distributed Belos test with one, two, three and four
# processes. The test itself exercises uneven ownership, leading/trailing
# zero-row ranks, an interior zero-row rank where possible, off-process
# matrix couplings, known-solution verification, invalid-column rejection
# and mismatched-distribution rejection.
echo " " >> validation.log

for np in `echo $np_list`; do
    MPI_RUN_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | sed -e "s/OOMPHNP/$np/g"`
    if test -n "$MPI_RUN_COMMAND"; then
        $MPI_RUN_COMMAND ../trilinos_tpetra_belos_test > OUTPUT_BELOS_np$np
    else
        ../trilinos_tpetra_belos_test > OUTPUT_BELOS_np$np
    fi
done

nbelos=`cat OUTPUT_BELOS_np* 2>/dev/null | grep -c "Test for distributed belos gmres passed"`
if [ $nbelos -eq 4 ]; then
    echo "   [OK] -- 4 distributed Belos sub-tests passed" >> validation.log
else
    echo "   [FAILED] -- only "$nbelos" distributed Belos sub-tests passed." \
        >> validation.log
fi

#----------------------------------------------------------------------

echo " " >> validation.log
echo "distributed Tpetra matrix-vector product validation" >> validation.log
echo "--------------------------------------------------" >> validation.log
echo " " >> validation.log

# Exercise serial and distributed CR/CC matrix products, off-process column
# references, rectangular operators, zero-row ranks, empty and explicit-zero
# matrices, transpose products and cached MatrixVectorProduct resetup. The
# executable is run with each process count used by the Tpetra self-tests.
for np in `echo $np_list`; do
    MPI_RUN_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | sed -e "s/OOMPHNP/$np/g"`
    if test -n "$MPI_RUN_COMMAND"; then
        $MPI_RUN_COMMAND ../trilinos_tpetra_matvec_test > OUTPUT_MATVEC_np$np
    else
        ../trilinos_tpetra_matvec_test > OUTPUT_MATVEC_np$np
    fi
done

nmatvec=`cat OUTPUT_MATVEC_np* 2>/dev/null | \
    grep -c "Test for distributed Tpetra matrix-vector products passed"`
if [ $nmatvec -eq 4 ]; then
    echo "   [OK] -- 4 distributed Tpetra matrix-vector product sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$nmatvec" distributed Tpetra matrix-vector product \
sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

# Exercise the selected oomph-lib preconditioners through the independent
# Tpetra operator adapter. The executable covers alpha/beta semantics,
# multivectors, aliasing, transpose rejection, incompatible distributions and
# zero-row MPI ranks.
echo " " >> validation.log
echo "Tpetra oomph-lib preconditioner adapter validation" >> validation.log
echo "--------------------------------------------------" >> validation.log
echo " " >> validation.log

for np in `echo $np_list`; do
    MPI_RUN_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | sed -e "s/OOMPHNP/$np/g"`
    if test -n "$MPI_RUN_COMMAND"; then
        $MPI_RUN_COMMAND ../trilinos_tpetra_preconditioner_test \
            > OUTPUT_PRECONDITIONER_np$np
    else
        ../trilinos_tpetra_preconditioner_test > OUTPUT_PRECONDITIONER_np$np
    fi
done

npreconditioner=`cat OUTPUT_PRECONDITIONER_np* 2>/dev/null | \
    grep -c "Test for Tpetra preconditioner operator passed"`
if [ $npreconditioner -eq 4 ]; then
    echo "   [OK] -- 4 Tpetra preconditioner adapter sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$npreconditioner" Tpetra preconditioner adapter \
sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

# The same executable also applies the Trilinos 17 Ifpack2 diagonal wrapper
# directly through the established oomph-lib Preconditioner interface. This
# covers independent mathematical references, repeated setup/application,
# changed values, changed sparsity and zero-row ownership.
nifpack2=`cat OUTPUT_PRECONDITIONER_np* 2>/dev/null | \
    grep -c "Test for Ifpack2 diagonal preconditioner passed"`
if [ $nifpack2 -eq 4 ]; then
    echo "   [OK] -- 4 Ifpack2 diagonal preconditioner sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$nifpack2" Ifpack2 diagonal preconditioner \
sub-tests passed." >> validation.log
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
