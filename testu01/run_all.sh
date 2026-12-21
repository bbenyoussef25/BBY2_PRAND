#!/bin/bash
# Crush on all generators (1 and 64 interleaved streams), then BigCrush on MRG32k3a and Philox
cd "$(dirname "$0")"
{ for g in 1 2 3; do for p in 1 64; do echo "$g $p crush"; done; done
  for g in 2 3; do for p in 1 64; do echo "$g $p big"; done; done; } |
xargs -P 2 -L 1 bash -c 'f=$2_g$0_p$1.txt; [ -s $f ] && grep -q "Total CPU time" $f && exit 0; ./run_battery $0 $1 $2 > $f 2>&1'
echo ALL DONE > done.flag
