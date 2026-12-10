#!/bin/bash
# Checks that the pathchimes keyword leaves a tabulated or decomposed 4-body term alone. pathchimes evaluates the
# analytic polynomial, so for a parameter file that requests a 4-body CPD or SVD evaluation it must step
# aside: the run has to print that pathchimes is ignored and give the same thermodynamic output as the run
# without the keyword. Uses the files of ../example-tabulate_4b_cpd_direct.
# Requires a LAMMPS executable built with ./install.sh TABULATION PATHCHIMES (../../exe/lmp_mpi_chimes), or set LMP.
#
#   usage: ./tabulation_check.sh [nprocs] [mpi launcher, default "srun -n"]

NP=${1:-4}
LAUNCH=${2:-"srun -n"}
LMP=${LMP:-../../exe/lmp_mpi_chimes}
case $LMP in /*) ;; *) LMP=../$LMP ;; esac          # the runs happen one directory down
SRC=../example-tabulate_4b_cpd_direct

rm -rf current_tab; mkdir current_tab
cp $SRC/data.in $SRC/params.txt $SRC/*.dat $SRC/in.lammps current_tab/
cd current_tab
sed 's/^pair_style .*/pair_style      chimesFF pathchimes/' in.lammps > in.pathchimes.lammps

$LAUNCH $NP $LMP -in in.lammps        -log log.default -screen none > out.default 2>&1
$LAUNCH $NP $LMP -in in.pathchimes.lammps -log log.pathchimes  -screen none > out.pathchimes  2>&1

status=0
if ! grep -q "Loop time" log.default; then
    echo "FAIL  the run without pathchimes did not finish; is LAMMPS built with ./install.sh TABULATION PATHCHIMES?"
    status=1
elif ! grep -q "pathchimes ignored for a tabulated or decomposed" out.pathchimes; then
    echo "FAIL  the pathchimes run did not report that pathchimes is ignored for the decomposed 4-body term"
    status=1
else
    # Thermodynamic output between the "Step" header and "Loop time", which must be identical
    block() { awk '/^ *Step /{f=1} /^Loop time/{f=0} f' $1; }
    if [ -n "$(block log.default)" ] && [ "$(block log.default)" == "$(block log.pathchimes)" ]; then
        echo "PASS  pathchimes ignored for the 4-body CPD example; thermodynamic output identical"
    else
        echo "FAIL  thermodynamic output differs between the runs with and without the pathchimes keyword"
        status=1
    fi
fi

[ $status -eq 0 ] && echo "pathchimes tabulation check passed" || echo "pathchimes tabulation check FAILED"
exit $status
