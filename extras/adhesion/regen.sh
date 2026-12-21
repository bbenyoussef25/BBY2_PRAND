#!/bin/bash
# regenerate the 20-replicate cylz / slabx runs of validation/mpi_wound (alt, 64x64x32) and
# validation/mpi_wound_split (split, 64x64x40): same binaries, inputs and streams as adh/runall.sh
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
cd $ROOT/extras/adhesion; export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
jobs=()
for k in $(seq 1 20); do for c in cylz slabx; do for P in 1 2 4 8; do
  jobs+=("alt $P $k 32 $c") ; jobs+=("split $P $k 40 $c")
done; done; done
one(){ m=$1; P=$2; k=$3; Z=$4; c=$5; d=rg_$m/$c/P$P/s$k
  [ -s $d/front.dat ] && grep -q 'Time steps' $d/stdout.txt 2>/dev/null && return
  if [ $c = cylz ]; then X="CA_WAXIS=z"; else X="CA_WAXIS=x CA_WOUND=slab"; fi
  ./run1.sh $ROOT/kit/bin/wca_64x64x$((Z/P))_dt6/product $P $d CA_RNG=philox CA_STREAM=$k $X CA_XMODE=$m; }
export -f one
printf '%s\n' "${jobs[@]}" | xargs -P 2 -L 1 bash -c 'one $0 $1 $2 $3 $4'
echo done > RG_DONE
