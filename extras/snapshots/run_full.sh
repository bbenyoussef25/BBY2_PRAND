#!/bin/bash
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)   # repository root
cd $ROOT/extras/snapshots
./run_viz.sh $ROOT/kit/bin/wca_100x1000x500_dt6 $ROOT/extras/snapshots/fullA A 300
./run_viz.sh $ROOT/kit/bin/wca_100x1000x500_dt6 $ROOT/extras/snapshots/fullB B 300
echo all > $ROOT/extras/snapshots/FULL_DONE
