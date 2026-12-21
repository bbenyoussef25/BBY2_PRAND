#!/bin/bash
# adhesion (move, q = 0.6), cylinder along z: 80 Philox streams x P = 1, 2, 4, 8
#   alt:   global 64 x 64 x 32, CA_XMODE=alt   (as validation/mpi_wound/eq.sh)
#   split: global 64 x 64 x 40, split update  (as validation/mpi_wound_split/eq2.sh)
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
cd $ROOT/extras/adhesion; export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
jobs=()
for k in $(seq 1 80); do for P in 1 2 4 8; do
  jobs+=("alt $P $k 32") ; jobs+=("split $P $k 40")
done; done
one(){ m=$1; P=$2; k=$3; Z=$4; d=eq_$m/P$P/s$k
  [ -s $d/front.dat ] && grep -q 'Time steps' $d/stdout.txt 2>/dev/null && return
  ./run1.sh $ROOT/kit/bin/wca_64x64x$((Z/P))_dt6/product $P $d CA_RNG=philox CA_STREAM=$k CA_WAXIS=z CA_ADH=move CA_ADHQ=0.6 CA_XMODE=$m; }
export -f one
printf '%s\n' "${jobs[@]}" | xargs -P 2 -L 1 bash -c 'one $0 $1 $2 $3'
echo done > ALLDONE
