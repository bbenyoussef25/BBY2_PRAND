#!/bin/bash
# build_wound.sh NPX NPY NPZ DTINV [NPX NPY NPZ DTINV ...]: MPI wound code, bin/wca_<NPX>x<NPY>x<NPZ>_dt<DTINV>
# (slab per rank; global z = NPZ * P). Paper 1 settings use DTINV = 6. FC/CC as for build.sh.
set -e
H=$(cd "$(dirname "$0")" && pwd); SRC=$H/src_wound
FC=${FC:-mpif90}; CC=${CC:-mpicc}
while [ $# -ge 4 ]; do
  nx=$1; ny=$2; nz=$3; dti=$4; shift 4
  b=$H/bin/wca_${nx}x${ny}x${nz}_dt${dti}
  [ -x $b/product ] && { echo "have $b"; continue; }
  rm -rf $b; mkdir -p $b; cp -r $SRC/. $b/
  ( cd $b && sed -i "s/^FC      = mpif90/FC      = $FC/; s/^CC      = mpicc/CC      = $CC/" Makefile && make -s NPX=$nx NPY=$ny NPZ=$nz DTINV=$dti product >build.log 2>&1 ) || { echo "build failed: $b/build.log"; exit 1; }
  echo "built $b"
done
