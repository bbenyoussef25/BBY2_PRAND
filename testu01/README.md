# TestU01 batteries (Section 4, Table 4)

`run_battery GEN NSTREAMS BATTERY` feeds TestU01 1.2.3 with binary64 values from the stream layer: GEN 1 is the MLCG
(leaping), 2 MRG32k3a, 3 Philox4x32-10, and NSTREAMS streams (processes r = 0, ..., P-1 of replicate 0) are
interleaved number by number. BATTERY is `small`, `crush` or `big`. Seeds: 12345 for the MLCG, the package seed for
MRG32k3a, keys (0, r) for Philox.

Build (with TestU01 installed under `$TU`):

    S=../stream_layer
    gfortran -O2 -c $S/prng_streams.f90 $S/ca_streams.f90 gen_bind.f90
    gcc -O2 -I$S -c $S/philox_c.c
    gcc -O2 -I$TU/include -c run_battery.c
    gfortran run_battery.o gen_bind.o ca_streams.o prng_streams.o philox_c.o -L$TU/lib -ltestu01 -lprobdist -lmylib -lm -o run_battery

`run_all.sh` runs Crush on the three generators and BigCrush on MRG32k3a and Philox. SmallCrush: `./run_battery G P small`.

## Results (reports in `reports/`, file names `<battery>_g<GEN>_p<NSTREAMS>.txt`)

A statistic is flagged when its p-value lies outside [1e-3, 1 - 1e-3], a clear failure when it lies outside
[1e-10, 1 - 1e-10].

| Generator | Streams | SmallCrush | Crush | BigCrush |
|---|---|---|---|---|
| MLCG (leaping) | 1 | 2 of 15 | 41 of 139 | not run |
| | 64 interleaved | 2 of 15 | 41 of 139 | not run |
| MRG32k3a | 1 | 0 of 15 | 0 of 144 | 0 of 160 |
| | 64 interleaved | 0 of 15 | 1 of 144 | 0 of 160 |
| Philox4x32-10 | 1 | 0 of 15 | 0 of 144 | 0 of 160 |
| | 64 interleaved | 0 of 15 | 0 of 144 | 0 of 160 |

MLCG, Crush: 36 clear failures and 5 suspicious values among 139 computed statistics. Its ClosePairs test could not
compute the mNP2 statistics. TestU01 omits four of them from the count, reports 140 statistics, and lists the fifth,
mNP2 for t = 2, as failed with p < 1e-300, although the detailed report shows that it was not computed. We exclude it.
The 64 leaped MLCG streams give the same results as one stream, because interleaving them in rank order rebuilds the
parent sequence. The one flagged statistic of the 64 interleaved MRG32k3a streams (BirthdaySpacings, p = 5.3e-4) is
suspicious, not a clear failure.
