# Other experiments

These are the scripts we ran, with their paths changed to this repository. Run outputs are written next to the
scripts (they are listed in `.gitignore`). Build the executables first, from the repository root:

| Folder | Experiment | Executables |
|---|---|---|
| `validation/serial_wound/` | generators in the serial code: 100 replicates of a 64x64x32 wound per generator (`eq_runs.sh`, `eq_ana.py`) | `(cd serial && make product)` |
| `validation/mpi_64cubed/` | growth code at 64^3, MRG32k3a and Philox, P = 1, 2, 4, 8 (`eq_p.sh`, `eq_p.py`) | `kit/build.sh 64 64 64 64 64 32 64 64 16 64 64 8` |
| `adhesion/` | small-lattice wounds across P: `regen.sh` (cylinder and planar, alternating and split), `runall.sh` (adhesion q = 0.6, 80 replicates) | `kit/build_wound.sh 64 64 32 6 64 64 16 6 64 64 8 6 64 64 4 6 64 64 40 6 64 64 20 6 64 64 10 6 64 64 5 6` |
| `checks/` | check build: per-step conservation and invalid states, final lattice for state hashes (`checks.py`, `run.sh`) | `extras/checks/build.sh` (applies the two patches to copies of the code and builds them) |
| `lattice_size/` | case B, 1 mm wound in 100 x 300 x 300 sites against the 1 cm block (Section 7.2) | `kit/build_wound.sh 100 300 300 6 100 500 500 6` (the paper reports the 300 x 300 runs) |
| `snapshots/` | lattice snapshots for Figures 3, 5 and 6 | apply `growth_snapshots.diff` (with `gsnap.f`) or `wound_snapshots.diff` (with `wsnap.f`) to a copy of the code |

The patches in `checks/` and `snapshots/` only add output. They do not change the dynamics or the random draws.
Each patch applies from the repository root, for example `patch -p1 --dry-run < extras/checks/check_build_mpi_main3d.diff`.
