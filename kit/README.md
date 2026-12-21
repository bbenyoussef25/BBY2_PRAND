# Paper 4 — laptop kit

Runs the remaining experiments of Paper 4 on one computer (Ubuntu, or Ubuntu inside Windows).
Everything is driven by `p4kit.py`. Results go into `results/` inside this folder, and the last step
packs them into one zip file to send back.

## 1. Unpack and set up (once, about 5 minutes)

Unzip `P4_laptop_kit.zip` in your Downloads folder, open a terminal there, and run:

```bash
cd P4_laptop_kit          # the folder created by unzipping
./setup.sh                # installs gfortran, gcc, Open MPI, numpy (asks for your password once)
./p4kit.py check          # 5-10 minutes
```

`check` must end with lines saying **IDENTICAL** (the wound code against the Paper 1 reference run,
and the growth code against three archived runs). If it says DIFFERS or a run FAILED, stop and send
the folder `results/check`.

## 2. The batches

Start each batch with `./run_bg.sh <batch>`. It runs in the background, keeps going if you close
the terminal, and keeps the computer awake where it can. Follow it with `tail -f results/<batch>.log`
(press Ctrl+C to stop watching; the runs continue). Check progress any time with `./p4kit.py status`.

| Order | Command | What it is | Time (estimate) |
|---|---|---|---|
| 1 | `./run_bg.sh wounds` | Section 7.2: wounds of radius 1, 1.5, 2, 2.5, 3 mm in a 1 cm x 1 cm x 1 mm block (10^8 sites), cases A and B, 3 replicates = 30 runs, 5-6 at a time | 8-12 h (overnight) |
| 2 | `./run_bg.sh equiv` | Section 5: equivalence across 1, 2, 4, 8 processes for the growth code at 512^3 (40 runs) and 1, 2, 4, 10 processes for the wound code at 200 x 200 x 100 (240 runs) | 7-9 h (overnight) |
| 3 | `./run_bg.sh perf` | Section 6: timings of the wound code (alternating vs split update, 1-8 processes), the growth code at 512^3, and five serial runs side by side (task farm). **Leave the computer otherwise idle.** | 2-2.5 h |
| 4 | `./run_bg.sh large` | Section 6: one growth run at 800^3 (5.1 x 10^8 sites; it needs 7 times the period of the 31-bit MLCG). Needs about 13 GB free memory | 2-3 h |
| 5 | `./p4kit.py collect` | Summary tables in `results/summary/` and the zip file to send back | 1 min |

Run one batch at a time. Batches 1, 2 and 4 can run while you use the computer lightly; batch 3
measures speed and needs the computer to itself.

## Good to know

* **Interrupted?** (power cut, restart, closed laptop): run the same command again. Finished runs are
  skipped; runs that were cut off start again from the beginning.
* **How many at a time:** `--slots 6` is the default (the six performance cores). Use `--slots 4` to
  keep the computer more responsive, e.g. `./run_bg.sh wounds --slots 4` (takes longer).
* **Memory:** each wound run of batch 1 needs about 2.1 GB, each 512^3 growth run about 3.3 GB. The
  queue never starts more than fits in 80 % of the free memory. `--size 1024` for batch 4 needs
  about 26 GB and is only possible on a native Ubuntu with 32 GB and nothing else running.
* **Ubuntu inside Windows (WSL):** Windows must not sleep while batches run (Settings > System >
  Power & battery > Screen and sleep > Never while plugged in). Keep the laptop plugged in.
* **To stop a batch:** `pkill -f p4kit.py; pkill -f product` (then restart it later as above).
* **Testing the kit itself:** add `--smoke` to any batch for tiny sizes (seconds); results go to
  `results_smoke/` and do not mix with the real ones.

## What is inside

| Path | Contents |
|---|---|
| `p4kit.py` | Driver: builds the executables it needs, runs the batches in a queue, collects the results |
| `src/` | MPI growth code with the stream layer (MLCG leap/block, MRG32k3a, Philox) — the cluster-kit version, with `-mcmodel=medium` added so that one process can hold a whole 512^3-1024^3 array |
| `src_wound/` | MPI wound code (Paper 1 wound model on the slab decomposition, alternating and split update) |
| `inputs/`, `reference/` | Model settings (`sweep.env`), input templates, the Paper 1 reference run |
| `build.sh`, `build_wound.sh` | Build one executable per array size (called by `p4kit.py`) |
| `setup.sh`, `run_bg.sh` | Installation; background runs |
