#!/bin/bash
# run_viz.sh BIN DIR CASE RADIUS  (2 MPI ranks, Philox stream 1, wound axis x)
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
B=$1; d=$2; c=$3; R=$4; K=$ROOT/kit
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
if [ $c = A ]; then S=60; TP=2; else S=20; TP=1; fi
rm -rf $d; mkdir -p $d; cd $d
sed -e "s/^40\t\t! cir/$R\t\t! cir/" -e "s/^25\t\t! end_height/999\t\t! end_height/" -e "s/^0.99999\t\t! conf/2.0\t\t! conf/" $K/inputs/cell3d_wound_template.data > cell3d.data
( set -a; source <(sed 's/#.*//' $K/inputs/sweep.env); set +a
  export CA_OUT=0 CA_SPEED=$S CA_TP_H=$TP CA_RNG=philox CA_STREAM=1 CA_STOPFILL=0.9999 CA_MAXDAYS=${MAXD:-120} CA_WAXIS=x
  mpirun -np 2 $B/product > stdout.txt 2>&1 )
echo finished > FINISHED
