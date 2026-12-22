#!/bin/bash
# Checks that "pair_style chimesFF pathchimes" reproduces the per-atom energies and per-atom virials of the
# default evaluation (compute pe/atom and compute stress/atom) to floating-point roundoff. Steps with
# per-atom tallies do not use the same code as ordinary steps: the 2-body batches tally pair by pair and
# the 3-body term falls back from pair-level reuse to the tree sweep, so they need a test of their own.
# Requires a LAMMPS executable built with ./install.sh PATHCHIMES (../../exe/lmp_mpi_chimes), or set LMP.
#
#   usage: ./peratom_check.sh [nprocs] [mpi launcher, default "srun -n"]

NP=${1:-4}
LAUNCH=${2:-"srun -n"}
LMP=${LMP:-../../exe/lmp_mpi_chimes}
FF=../../../../serial_interface/tests/force_fields
status=0

run() { # tag style data param rep
    $LAUNCH $NP $LMP -in in.peratom -var style "$2" -var data $3 -var param_file $4 -var rep $5 -var tag $1 \
        -log log.$1 -screen none > out.$1 2>&1
}
check() { # name data param rep
    local name=$1 data=$2 param=$3 rep=$4
    run ${name}_peratom_default "chimesFF" $data $param $rep
    for opts in "" "nok3" "nok4" "no2bsimd" "nosimd" "nocache" "csfonly"; do
        local t=${name}_peratom_pathchimes_$(echo "x $opts" | tr -d ' ')
        run $t "chimesFF pathchimes $opts" $data $param $rep
        python3 peratom_compare.py "$name pathchimes $opts" log.${name}_peratom_default log.$t peratom_${name}_peratom_default.dump peratom_$t.dump || status=1
    done
}

check carbon2.0-small liqC_2.5gcc_6000K.data.in $FF/published_params.Carbon-2.0.Small.2+3+4b.Tersoff.txt      2
check HN3             ../example-basic_HN3/data.in $FF/published_params.HN3.2+3+4b.Tersoff.special.offsets.txt 1
check water           water_1.5gcc_2000K.data.in $FF/published_params.ambH2O.2+3b.cubic.txt                   3

[ $status -eq 0 ] && echo "pathchimes per-atom check passed" || echo "pathchimes per-atom check FAILED"
exit $status
