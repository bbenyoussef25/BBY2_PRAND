#!/bin/bash
# run1.sh BIN NP OUTDIR [env...]: as validation/mpi_wound/run.sh (cylinder R = 16, case B, 30 days)
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
bin=$1; np=$2; d=$3; shift 3
rm -rf $d; mkdir -p $d; cd $d; cp $ROOT/extras/adhesion/cell3d_r16.data cell3d.data
set -a; source <(sed 's/#.*//' $ROOT/kit/inputs/sweep.env); set +a
export CA_OUT=0 CA_SPEED=20 CA_TP_H=1 CA_MAXDAYS=30
for a in "$@"; do export "$a"; done
mpirun --allow-run-as-root --oversubscribe --bind-to none -np $np $bin > stdout.txt 2>&1
