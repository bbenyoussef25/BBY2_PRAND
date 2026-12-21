#!/bin/bash
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
cd $ROOT/extras/lattice_size
printf "300 100 %s\n" 1 2 3 4 5 6 7 8 9 10 > jobs1.txt
xargs -P 2 -L 1 ./run1.sh < jobs1.txt; touch R100_DONE
printf "500 200 %s\n" 1 2 3 > jobs2.txt
xargs -P 2 -L 1 ./run1.sh < jobs2.txt; touch R200_DONE
