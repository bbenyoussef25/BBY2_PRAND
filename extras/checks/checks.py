#!/usr/bin/env python3
"""Paper 4 v26, phase 3 (review R10, R11): full-state hashes and per-step conservation with the check build."""
import subprocess, hashlib, os, glob, re, itertools, json
H = os.path.dirname(os.path.abspath(__file__)); RES = {}
def run(binz, np_, d, env):
    subprocess.run([f'{H}/run.sh', f'{H}/{binz}/product', str(np_), f'{H}/runs/{d}'] + env, check=True)
    return f'{H}/runs/{d}'
def md5(files):
    h = hashlib.md5()
    for f in files: h.update(open(f, 'rb').read())
    return h.hexdigest()
def state(d): return md5(sorted(glob.glob(d + '/lattice_*.bin')))
def front(d): return md5([d + '/front.dat'])
def ck(d):
    s = open(d + '/stdout.txt').read()
    m = re.search(r'Per-step check: steps\s+(\d+)\s+conservation mismatches\s+(\d+)\s+invalid states\s+(\d+)', s)
    return tuple(map(int, m.groups())) if m else None
CFG = {'cylz': ['CA_WAXIS=z'], 'slabx': ['CA_WAXIS=x', 'CA_WOUND=slab'],
       'move06': ['CA_WAXIS=z', 'CA_ADH=move', 'CA_ADHQ=0.6'], 'stat06': ['CA_WAXIS=z', 'CA_ADH=stat', 'CA_ADHQ=0.6'],
       'entry06': ['CA_WAXIS=z', 'CA_ADH=entry', 'CA_ADHQ=0.6']}
GEN = {'mrg': ['CA_RNG=mrg', 'CA_STREAM=4'], 'philox': ['CA_RNG=philox', 'CA_STREAM=4'], 'mlcg': ['CA_RNG=mlcg', 'CA_SEED=123457']}
# A. serial code against the MPI code on one process: final lattice state, full run and partial run (1.5 days)
A = []
for g, c, dur in itertools.product(GEN, CFG, ('full', 'part')):
    e = GEN[g] + CFG[c] + (['CA_MAXDAYS=1.5'] if dur == 'part' else [])
    a = run('b_ser_32', 0, f'A_{g}_{c}_{dur}_ser', e); b = run('b_mpi_32', 1, f'A_{g}_{c}_{dur}_mpi', e + ['CA_XMODE=alt'])
    A.append(dict(gen=g, cfg=c, dur=dur, state_equal=state(a) == state(b), front_equal=front(a) == front(b)))
    print('A', g, c, dur, A[-1]['state_equal'], A[-1]['front_equal'], flush=True)
RES['A_serial_vs_mpi_P1'] = A
# B. replay: the same run twice, P = 2, 4, 8, alternating (64x64x32) and split (64x64x40)
B = []
for mode, P, c in itertools.product(('alt', 'split'), (2, 4, 8), ('cylz', 'move06')):
    z = (32 if mode == 'alt' else 40) // P
    e = ['CA_RNG=philox', 'CA_STREAM=7', f'CA_XMODE={mode}'] + CFG[c]
    a = run(f'b_mpi_{z}', P, f'B_{mode}_{P}_{c}_1', e); b = run(f'b_mpi_{z}', P, f'B_{mode}_{P}_{c}_2', e)
    B.append(dict(mode=mode, P=P, cfg=c, state_equal=state(a) == state(b), front_equal=front(a) == front(b)))
    print('B', mode, P, c, B[-1]['state_equal'], B[-1]['front_equal'], flush=True)
RES['B_replay'] = B
# C. per-step conservation and state validity, five-plane slabs (64x64x40 on 8 processes) and 10-plane slabs
C = []
for mode, P, c, k in itertools.product(('split', 'alt'), (8, 4), ('cylz', 'slabx', 'move06'), range(1, 6)):
    z = 40 // P
    d = run(f'b_mpi_{z}', P, f'C_{mode}_{P}_{c}_{k}', ['CA_RNG=philox', f'CA_STREAM={k}', f'CA_XMODE={mode}'] + CFG[c])
    st, bad, inv = ck(d); C.append(dict(mode=mode, P=P, cfg=c, stream=k, steps=st, mismatches=bad, invalid=inv,
                                        final_conserved='(conserved)' in open(d + '/stdout.txt').read()))
    print('C', mode, P, c, k, st, bad, inv, flush=True)
RES['C_per_step'] = C
json.dump(RES, open(f'{H}/checks.json', 'w'), indent=1)
print('ALL DONE', flush=True)
