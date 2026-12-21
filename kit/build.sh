#!/bin/bash
# build.sh NPX NPY NPZ [NPX NPY NPZ ...]: one executable per slab size, bin/ca_<NPX>x<NPY>x<NPZ>
# (sizes are compile-time; NPZ is the slab thickness per rank, global z = NPZ * P).
# On the cluster load the compiler and MPI modules first, e.g. (names differ per site):
#   module load PrgEnv-gnu cray-mpich      (Cray)     or     module load gcc openmpi
# On Cray systems set FC=ftn CC=cc:  FC=ftn CC=cc ./build.sh 512 512 8
set -e
H=$(cd "$(dirname "$0")" && pwd); SRC=$H/src
FC=${FC:-mpif90}; CC=${CC:-mpicc}
while [ $# -ge 3 ]; do
  nx=$1; ny=$2; nz=$3; shift 3
  b=$H/bin/ca_${nx}x${ny}x${nz}
  [ -x $b/product ] && { echo "have $b"; continue; }
  rm -rf $b; mkdir -p $b; cp -r $SRC/. $b/
  ( cd $b && sed -i "s/^FC      = mpif90/FC      = $FC/; s/mpicc -O2/$CC -O2/" Makefile && make -s NPX=$nx NPY=$ny NPZ=$nz product >build.log 2>&1 ) || { echo "build failed: $b/build.log"; exit 1; }
  echo "built $b"
done
