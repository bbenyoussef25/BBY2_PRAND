# Results

| File | Contents |
|---|---|
| `laptop/equiv_growth.csv` | growth code, 512^3, uniform seeding, P = 1, 2, 4, 8, ten replicates per P: time to confluence and conservation |
| `laptop/equiv_wound.csv` | wound code, 200 x 200 x 100, cylinder along z, planar wound, cylinder with adhesion (q = 0.6), P = 1, 2, 4, 10, 20 replicates: t50, t90, t99, t99.9 |
| `laptop/perf_wound.csv`, `perf_growth.csv` | wall times, exchange and barrier shares (Tables 2 and 6) |
| `laptop/wounds_mm.csv` | wounds of radius 1-3 mm in the 10^8-site block, cases A and B, three replicates (Table 7, Figure 7) |
| `laptop/large_run_summary.dat` | the 800^3 growth run |
| `laptop/check_report.txt`, `machine.txt` | kit check on the laptop and the machine description |
| `reanalysis/regenerated_small_lattice_replicates.csv` | 320 small-lattice wound runs without adhesion (alternating 64x64x32, split 64x64x40, P = 1, 2, 4, 8, streams 1-20) |
| `reanalysis/adhesion_replicates.csv` | 640 small-lattice wound runs with adhesion (rule move, q = 0.6), 80 streams per P and protocol |
| `reanalysis/ana26.json` | output of `analysis/ana26.py`: every comparison of Section 5 with TOST p-values, Fieller 90 % intervals and matched-stream correlations |
| `checks/checks.json` | check build: serial against MPI on one process, replays, per-step conservation |

Times are in days. `python3 analysis/ana26.py` rebuilds `ana26.json` from these tables. With `P4_RAW` set to the
folder of the raw small-lattice runs it reads the per-step fronts instead.
