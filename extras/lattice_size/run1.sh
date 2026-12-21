#!/bin/bash
# run1.sh N R STREAM : case B, cylinder radius R along x, lattice 100 x N x N (P = 1), env as the laptop wound runs
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
N=$1; R=$2; k=$3; d=$ROOT/extras/lattice_size/n${N}_R${R}/s$k; mkdir -p $d; cd $d
sed "s/^100\t\t! cir/$R\t\t! cir/" $ROOT/extras/lattice_size/cell3d_B_R100.data > cell3d.data
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
export CA_TPMAP=run CA_COUNT=time CA_RANDAGE=1 CA_DIVDIST=normal CA_TDMEAN=20 CA_TDSD=1.4142135624 CA_PAUSE_H=2 CA_COLL_H=1 \
  CA_ADH=none CA_WEVEN=1 CA_RNG=philox CA_STOPFILL=0.9999 CA_OUT=0 CA_SPEED=20 CA_TP_H=1 CA_STREAM=$k CA_MAXDAYS=120 CA_WAXIS=x
mpirun --oversubscribe -np 1 $ROOT/kit/bin/wca_100x${N}x${N}_dt6/product > stdout.txt 2>&1
touch DONE
