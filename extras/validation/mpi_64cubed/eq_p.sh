#!/bin/bash
# time to confluence at 64^3 (262 seeds) for arms mrg and philox on P = 1, 2, 4, 8 ranks
cd "$(dirname "$0")"; H=$PWD; ROOT=$(cd ../../.. && pwd)
# binaries: $ROOT/kit/build.sh 64 64 64 64 64 32 64 64 16 64 64 8
for k in $(seq 0 9); do for arm in mrg philox; do for P in 1 2 4 8; do
  d=$H/eqp/$arm/P$P/rep$k; [ -s $d/run_summary.dat ] && continue; mkdir -p $d
  sed 's/^210\t/262\t/' $ROOT/kit/inputs/cell3d.data > $d/cell3d.data; printf '%s\n123\n%d\n6500000\n' $arm $k > $d/rng.data
  (cd $d && mpirun --allow-run-as-root --oversubscribe -np $P $ROOT/kit/bin/ca_64x64x$((64/P))/product > stdout.txt 2>&1)
done; done; done
