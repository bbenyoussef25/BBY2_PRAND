#!/bin/bash
# build.sh: the check build of the serial and MPI wound codes (64 x 64 lattices, DTINV = 6) used by checks.py
set -e
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd)
mk() {  # mk NAME SRC PATCH NPZ
  b=$H/$1; [ -x $b/product ] && return
  rm -rf $b; mkdir -p $b; cp -r $ROOT/$2/. $b/
  (cd $b && sed -n '/^---/,$p' $H/$3 | sed "s#a/$2/##; s#b/$2/##" | patch -p0 -s && make -s NPX=64 NPY=64 NPZ=$4 DTINV=6 product > build.log 2>&1)
  echo "built $b"
}
for z in 32 40; do mk b_ser_$z serial check_build_serial_main3d.diff $z; done
for z in 4 5 8 10 16 20 32 40; do mk b_mpi_$z kit/src_wound check_build_mpi_main3d.diff $z; done
