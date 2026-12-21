#!/bin/bash
# run.sh BIN NP OUTDIR [env...]: as adh/run1.sh (cylinder R = 16, case B, 30 days); NP = 0 runs the serial binary
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
bin=$1; np=$2; d=$3; shift 3
rm -rf $d; mkdir -p $d; cd $d; cp $ROOT/extras/adhesion/cell3d_r16.data cell3d.data
set -a; source <(sed 's/#.*//' $ROOT/kit/inputs/sweep.env); set +a
export CA_OUT=0 CA_SPEED=20 CA_TP_H=1 CA_MAXDAYS=30 OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
for a in "$@"; do export "$a"; done
if [ "$np" = 0 ]; then $bin > stdout.txt 2>&1; else mpirun --oversubscribe --bind-to none -np $np $bin > stdout.txt 2>&1; fi
