#! /bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1

# Receive the mpirun command as the second argument
MPI_VARIABLENP_RUN_COMMAND="$2"

# Set the number of validation groups whose successful completion is checked
# by validate_ok_count below. The prerequisite group, distributed Belos solve
# group, distributed matrix-vector product group, preconditioner adapter group,
# direct Ifpack2 diagonal wrapper group, extended Ifpack2 wrapper group and
# advection-diffusion Belos iteration-reference group each contribute one OK
# entry to the validation log.
NUM_TESTS=7

# Document what we're using to run the tests.
echo " " 
echo "Running trilinos tpetra test with mpi run command: " \
    "$MPI_VARIABLENP_RUN_COMMAND"
echo " " 

# Setup validation directory
#---------------------------
touch Validation
rm -r -f Validation
mkdir Validation

cd Validation




# First validate the Tpetra runtime, communicator and distribution
# prerequisites. MPI-enabled builds are tested with each of the four process
# counts and with both the oomph-lib-owned and externally supplied communicator
# configurations. A genuinely non-MPI executable cannot represent different
# process counts, so it is run once and compared only with the serial result.
#---------------------------------
echo "Running trilinos tpetra tests "
if test -n "$MPI_VARIABLENP_RUN_COMMAND"; then
    np_list="1 2 3 4"
    number_of_process_counts=4
else
    np_list="1"
    number_of_process_counts=1
fi
expected_prerequisite_tests=$((2 * number_of_process_counts))
# BiCGStab with the unchanged Richardson parameters is still executed and
# reported. It contributes no iteration reference because it is expected to
# stop without convergence. The C++ test accepts that case only when Belos
# reports MaxItersReached or BreakdownDetected; another termination status
# remains a test failure. Consequently, only the seven successful BiCGStab
# configurations contribute iteration references: eight GMRES, seven BiCGStab
# and two CG configurations.
expected_iteration_reference_count=$((17 * number_of_process_counts))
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

if [ $npass -eq $expected_prerequisite_tests ]; then
    echo "   [OK] -- "$expected_prerequisite_tests" sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$npass" sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

echo " " >> validation.log
echo "trilinos belos distributed solve validation" >> validation.log
echo "------------------------------------------" >> validation.log

# Run the direct distributed Belos test with one, two, three and four
# processes. The test applies every mathematically appropriate preconditioner
# for GMRES, CG and BiCGStab to the shared fixed advection-diffusion problems,
# checks the independently calculated residual and solution error, and in
# PARANOID mode checks collective invalid-column and distribution-mismatch
# rejection.
echo " " >> validation.log

for np in `echo $np_list`; do
    MPI_RUN_COMMAND=`echo $MPI_VARIABLENP_RUN_COMMAND | sed -e "s/OOMPHNP/$np/g"`
    if test -n "$MPI_RUN_COMMAND"; then
        $MPI_RUN_COMMAND ../trilinos_tpetra_belos_test > OUTPUT_BELOS_np$np
    else
        ../trilinos_tpetra_belos_test > OUTPUT_BELOS_np$np
    fi
done

nbelos=`cat OUTPUT_BELOS_np* 2>/dev/null | \
    grep -c "Test for distributed belos Krylov solvers passed"`
if [ $nbelos -eq $number_of_process_counts ]; then
    echo "   [OK] -- "$number_of_process_counts" distributed Belos sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$nbelos" distributed Belos sub-tests passed." \
        >> validation.log
fi

# Extract the diagnostic iteration counts for converged configurations from
# the output files produced by the Belos executable. Non-converged
# configurations remain visible in the output. Unexpected non-convergence
# determines the Belos test result, but non-converged configurations are not
# valid sources for regression references. The expected values are kept
# separately in compressed validata data, rather than being duplicated in this
# validation script.
iteration_counts_file=belos_advection_diffusion_iteration_counts.dat
iteration_reference_file=belos_advection_diffusion_iteration_reference.dat
rm -f "$iteration_counts_file" "$iteration_reference_file"
for np in `echo $np_list`; do
    awk -v np="$np" '
      /Belos (GMRES|CG|BiCGStab) 2-D advection-diffusion 20x20 with / {
       line=$0
       sub(/^.*Belos /, "", line)
       split(line, fields, " ")
       solver=fields[1]
       convergence=line
       sub(/^.*converged=/, "", convergence)
       sub(/,.*/, "", convergence)
       if (convergence != 1)
        {
         next
        }
       sub(/^.*with /, "", line)
       split(line, name, ":")
       sub(/^.*iterations=/, "", line)
       sub(/,.*/, "", line)
       print np "|" solver "|" name[1] "|" line
      }' OUTPUT_BELOS_np$np >> "$iteration_counts_file"
done

gzip -cd \
    ../validata/belos_advection_diffusion_iteration_counts.dat.gz \
    > "$iteration_reference_file"

# Compare every extracted count with its corresponding solver/preconditioner
# reference count. The common relative tolerance is deliberately applied to
# the iteration values, not to the number of records in the extracted file. A
# serial executable uses only the rank-one records from the same compressed
# reference file; it must not be compared with the rank-two, rank-three and
# rank-four MPI records produced by different ownership distributions.
advection_diffusion_iteration_tolerance=0.30
awk -F'|' \
    -v tolerance="$advection_diffusion_iteration_tolerance" \
    -v allowed_process_counts="$np_list" '
      BEGIN {
       split(allowed_process_counts, allowed, " ")
      }
      NR == FNR {
       if (!($1 in allowed))
        {
         next
        }
       reference[$1 "|" $2 "|" $3] = $4
       reference_count++;
       next
      }
      {
       key=$1 "|" $2 "|" $3
       if (!(key in reference))
        {
         print "Missing iteration reference for " key
         failures++;
        }
       else if ($4 < reference[key] * (1.0 - tolerance) ||
                $4 > reference[key] * (1.0 + tolerance))
        {
         print "Iteration count " $4 " for " key \
               " is outside the tolerance around " reference[key]
         failures++;
        }
       actual_count++;
      }
      END {
       if (actual_count != reference_count)
        {
         print "Expected " reference_count " iteration counts but found " \
               actual_count
         failures++;
        }
       if (failures != 0)
        {
         exit 1
        }
      }' "$iteration_reference_file" "$iteration_counts_file" \
    >> validation.log
if [ $? -eq 0 ]; then
    echo "   [OK] -- "$expected_iteration_reference_count" advection-diffusion" \
        "iteration references passed" \
        >> validation.log
else
    echo "   [FAILED] -- advection-diffusion iteration references failed." \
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
if [ $nmatvec -eq $number_of_process_counts ]; then
    echo "   [OK] -- "$number_of_process_counts" distributed Tpetra matrix-vector product sub-tests passed" \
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
if [ $npreconditioner -eq $number_of_process_counts ]; then
    echo "   [OK] -- "$number_of_process_counts" Tpetra preconditioner adapter sub-tests passed" \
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
if [ $nifpack2 -eq $number_of_process_counts ]; then
    echo "   [OK] -- "$number_of_process_counts" Ifpack2 diagonal preconditioner sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$nifpack2" Ifpack2 diagonal preconditioner \
sub-tests passed." >> validation.log
fi

#----------------------------------------------------------------------

# The same executable exercises Richardson, Jacobi, forward and symmetric
# Gauss-Seidel relaxation, RILUK and ILUT. The direct tests use independent
# scalar or triangular reference actions and cover resetup, changed values,
# changed sparsity and zero-row ownership.
nextended_ifpack2=`cat OUTPUT_PRECONDITIONER_np* 2>/dev/null | \
    grep -c "Test for extended Ifpack2 preconditioners passed"`
if [ $nextended_ifpack2 -eq $number_of_process_counts ]; then
    echo "   [OK] -- "$number_of_process_counts" extended Ifpack2 sub-tests passed" \
        >> validation.log
else
    echo "   [FAILED] -- only "$nextended_ifpack2" extended Ifpack2 \
preconditioner sub-tests passed." >> validation.log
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
