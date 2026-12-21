#### Parallel random-number streams for 3D tissue growth and wound healing simulation

Code, run scripts, analysis scripts and summary results for the paper

> B. Ben Youssef, \*Parallel Random-Number Streams for Millimeter-Scale Three-Dimensional Tissue Growth Simulation:
> Jump-Ahead and Counter-Based Generators, Reproducibility, and Statistical Equivalence\*, submitted to \*Electronics\*
> (MDPI), 2026.

The repository contains a three-dimensional cellular automaton of tissue growth and wound healing in a serial version
and in two MPI versions on a slab decomposition. All three draw their random numbers through one stream layer that
offers three generators:

|Generator|Streams|Use in the paper|
|-|-|-|
|31-bit MLCG, m = 2^31 - 1, a = 62089911|leaping (leapfrog) or block splitting of one sequence|original generator, reference|
|MRG32k3a (L'Ecuyer 1999)|RngStreams streams 2^127 numbers apart, reached by jump-ahead|new|
|Philox4x32-10 (Salmon et al. 2011, Random123)|one key per replicate and process, counter 0, 1, 2, ...|new, default for the large runs|

##### Contents

|Folder|Contents|
|-|-|
|`stream\_layer/`|`ca\_streams.f90` (the three generators, jump-ahead, keyed draws), `prng\_streams.f90`, the C wrapper of Random123 (`philox\_c.c`) and the unit tests with the cost per draw (`test\_streams.f90`, Table 3)|
|`serial/`|serial wound healing code of the earlier study (version 1.3) with the stream layer (`CA\_RNG=mlcg\|mrg\|philox`)|
|`kit/`|the laptop kit that produced the results of Sections 5-7: MPI growth code (`src/`), MPI wound code (`src\_wound/`, alternating and split update), inputs, the reference run, and the driver `p4kit.py`|
|`testu01/`|TestU01 driver for single and 64 interleaved streams, and the battery reports (Table 4)|
|`extras/`|scripts of the other experiments: generator and 64^3 growth validation, small-lattice equivalence with and without adhesion, the check build (per-step conservation, final-lattice identity), lattice-size control, visualization snapshots|
|`analysis/`|`tost.py` (relative-margin two one-sided tests, Fieller intervals) and `ana26.py` (every equivalence comparison of Section 5)|
|`figures/`|scripts of Figures 1-7 and the small volume renderer `vox2.c`|
|`results/`|summary tables of the laptop runs, per-replicate tables of the small-lattice runs, the re-analysis output and the check results|

##### Requirements

Linux (tested on Ubuntu 24.04 and on Ubuntu under WSL 2), gfortran and gcc (tested with 13.3 and 15.2), Open MPI,
Python 3 with NumPy, SciPy, pandas and Matplotlib. TestU01 1.2.3 for `testu01/`.

&#x20;   sudo apt install build-essential gfortran openmpi-bin libopenmpi-dev python3-numpy python3-scipy python3-pandas python3-matplotlib


We compile with `-O2` and without `-ffast-math`, so that runs are reproducible bit for bit.

##### Quick start

&#x20;   # 1. stream layer: unit tests and cost per draw
    cd stream\_layer
    gcc -O2 -I. -c philox\_c.c
    gfortran -O2 prng\_streams.f90 ca\_streams.f90 test\_streams.f90 philox\_c.o -o test\_streams \&\& ./test\_streams
    cd ..

    # 2. the MPI codes against the reference runs (5-10 min); must report IDENTICAL
    cd kit \&\& ./p4kit.py check \&\& cd ..

    # 3. Figures 1, 2, 4 and 7 and the equivalence re-analysis from the tables in results/
    figures/make\_figures.sh
    python3 analysis/ana26.py


`kit/README.md` describes the batches (`wounds`, `equiv`, `perf`, `large`) and how to run them in the background.

##### From the paper to the code:

|Paper|Script|Data|
|-|-|-|
|Sec. 2.3, Figure 1 (period budget)|`figures/fig\_period.py`|numbers of draws per site from the runs|
|Sec. 3, Table 3 (cost per draw)|`stream\_layer/test\_streams.f90`|printed by the test|
|Sec. 4, Table 4 (TestU01)|`testu01/run\_all.sh`|`testu01/reports/`, summary in `testu01/README.md`|
|Sec. 5, generators (serial code)|`extras/validation/serial\_wound/`|`eq\_summary.txt`|
|Sec. 5, growth 64^3 across P|`extras/validation/mpi\_64cubed/`|`eq\_p\_summary.txt`|
|Sec. 5, small-lattice wounds across P, adhesion|`extras/adhesion/regen.sh`, `runall.sh`|`results/reanalysis/\*\_replicates.csv`|
|Sec. 5, laptop runs across P, Table 5, Figure 2|`kit/p4kit.py equiv`, `analysis/ana26.py`, `figures/fig\_equiv.py`|`results/laptop/equiv\_\*.csv`, `results/reanalysis/ana26.json`|
|Sec. 5, conservation and lattice identity|`extras/checks/`|`results/checks/checks.json`|
|Sec. 5, Figure 3 (growth at 512^3)|`extras/snapshots/` (growth patch), `figures/fig\_growth\_uniform.py`|snapshots, see Data|
|Sec. 6, Tables 2 and 6, Figure 4|`kit/p4kit.py perf`, `large`, `figures/fig\_speedup.py`|`results/laptop/perf\_\*.csv`, `large\_run\_summary.dat`|
|Sec. 7, Table 7, Figures 5-7|`kit/p4kit.py wounds`, `extras/lattice\_size/`, `extras/snapshots/`, `figures/fig\_wound.py`, `figures/fig\_healing\_radius.py`|`results/laptop/wounds\_mm.csv`|

##### Run-time settings

The lattice size is fixed at compile time (`make NPX=... NPY=... NPZ=...`, slab per process, global
z = NPZ x P), and the wound code also takes `DTINV` (time steps per hour, 6 for the 10-minute step of the wound model).
`kit/build.sh` and `kit/build\_wound.sh` build one executable per size under `kit/bin/`. The model reads
`cell3d.data` and the environment. The most important variables:

|Variable|Meaning|
|-|-|
|`CA\_RNG`|`mlcg`, `mrg` or `philox` (wound and serial codes)|
|`CA\_STREAM`|replicate index k: MRG32k3a stream kP + r, Philox key (k, r) for process r|
|`CA\_XMODE`|`split` (default) or `alt`, the exchange protocol of the MPI wound code|
|`CA\_WAXIS`, `CA\_WOUND`|wound axis (`z` or `x`) and shape (cylinder, `slab` for a planar wound)|
|`CA\_ADH`, `CA\_ADHQ`|cell-cell adhesion rule (`none`, `move`, `stat`, `entry`) and its parameter q|
|`CA\_SPEED`, `CA\_TP\_H`|cell speed (um/h) and persistence time (h), cases A (60, 2) and B (20, 1)|

`kit/inputs/sweep.env` holds the frozen settings of the wound model. The growth code selects its generator through
the file `rng.data` (scheme `leap`, `block`, `mrg` or `philox`, base seed, replicate, block length), described at the top
of `kit/src/rng\_arms.f90`.

##### Reproducibility:

For a fixed generator, key or stream index, lattice, protocol and number of processes, a run is reproducible bit for
bit. We obtained the same 512^3 growth run with gfortran 13.3 and 15.2 on two machines. Runs on different numbers of
processes visit the sites in different orders, so they agree statistically, not bit for bit (Section 5). On one
process, the MPI wound code reproduces the serial code bit for bit (`extras/checks/`).

The scripts in `extras/` are the scripts we ran, with their paths changed to this layout. They expect the executables
named in each script, which `kit/build.sh`, `kit/build\_wound.sh` or `make` in `serial/` builds. `extras/README.md`
lists the sizes.

##### Data:

`results/` holds the summary tables from which the tables and figures of the paper are computed. The raw outputs
(per-step fronts of every run and the lattice snapshots of Figures 3, 5 and 6) are archived separately:
**\[DOI to be added]**.

##### License

Our code is released under the MIT License (`LICENSE`). The Random123 headers in `stream\_layer/Random123`,
`serial/Random123`, `kit/src/Random123` and `kit/src\_wound/Random123` are copyright D. E. Shaw Research and are
distributed under their own BSD-style license (`LICENSE.Random123`).

##### Citation

Please cite the paper above (see `CITATION.cff`).

##### Contact

Belgacem Ben Youssef, Department of Computer Engineering, College of Computer and Information Sciences, King Saud
University, Riyadh, Saudi Arabia, bbenyoussef@ksu.edu.sa

