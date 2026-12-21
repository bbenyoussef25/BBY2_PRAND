# Paper 4 v27, phase 3 checks (review R10, R11)
The check build adds, without changing the dynamics (the diffs show every change):
* per step: global cells against seeded cells + divisions, and a count of states that cannot encode a cell;
* at the end: the final lattice of every process (`lattice_NNNN.bin`), for state hashes.
`checks.py` runs: (A) serial code vs MPI code on one process, final lattice and front columns 1-11 (3 generators x
cylinder, planar, adhesion move/stat/entry, full and 1.5-day runs; the planar wound with the default axis is in A2,
since the serial code has no CA_WAXIS); (B) replays on P = 2, 4, 8, alternating and split; (C) per-step conservation on
4 and 8 processes (five-plane slabs at 64x64x40 on 8). Results in `checks.json`:
A+A2 30/30 identical lattices and fronts, B 12/12 identical lattices, C 60 runs, 45 306 steps, 0 mismatches, 0 invalid.
