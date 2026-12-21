#!/bin/bash
# make_figures.sh: Figures 1, 2, 4 and 7 from the tables in results/ (written to figures/out).
# Figures 3, 5 and 6 need the lattice snapshots of the visualization runs (extras/snapshots), see README.md.
set -e; H=$(cd "$(dirname "$0")" && pwd); mkdir -p $H/out; cd $H/out
python3 $H/fig_period.py
python3 $H/fig_equiv.py
python3 $H/fig_speedup.py
python3 $H/fig_healing_radius.py $H/../results/laptop/wounds_mm.csv fig_healing_radius
ls
