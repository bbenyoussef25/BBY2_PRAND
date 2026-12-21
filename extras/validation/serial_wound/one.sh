#!/bin/bash
# one.sh BIN OUTDIR [env...]: one 64x64x32 cylinder wound (radius 16 sites), sweep settings, case B
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)   # repository root
bin=$1; d=$2; shift 2
rm -rf $d; mkdir -p $d; cd $d
sed -e 's/^sparse\t/empcyl\t/' -e 's/^32\t\t! cir/16\t\t! cir/' -e 's/^129\t\t! end_height/999\t\t! end_height/' \
  $ROOT/serial/cell3d.data > cell3d.data
set -a; source <(sed 's/#.*//' $ROOT/kit/inputs/sweep.env); set +a
env CA_OUT=0 CA_SPEED=20 CA_TP_H=1 CA_MAXDAYS=30 "$@" $bin > stdout.txt 2>&1
python3 -c "
import numpy as np; a=np.loadtxt('front.dat',ndmin=2); t,f=a[:,1],a[:,4]
print(' '.join('%s %.4f'%(n,t[np.argmax(f>=l)]) for n,l in (('t50',.5),('t90',.9),('t99',.99),('t999',.999))))"
