"""Paper 4 v26: re-analysis of every equivalence comparison with tost.tost_rel (review R07-R09, R23)."""
import glob, csv, json, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, 'results')
sys.path.insert(0, HERE)
from tost import tost_rel, tost_samples
LAB = ('t50', 't90', 't99', 't99.9')
OUT = {}
def times(d):
    a = np.loadtxt(d + '/front.dat', ndmin=2); t, f = a[:, 1], a[:, 4]
    return [t[np.argmax(f >= l)] if f.max() >= l else np.nan for l in (.5, .9, .99, .999)]
def stream_of(d): return int(d.rstrip('/').split('/s')[-1])
def load_dir(pat):
    T = {}
    for P in (1, 2, 4, 8):
        ds = [d for d in glob.glob(pat.format(P=P)) if 'Time steps' in open(d + '/stdout.txt').read()]
        ds.sort(key=stream_of)
        T[P] = (np.array([stream_of(d) for d in ds]), np.array([times(d) for d in ds]),
                sum('(conserved)' in open(d + '/stdout.txt').read() for d in ds))
    return T
def load_csv(fn, protocol, config):
    # same structure as load_dir, from the per-replicate tables in results/reanalysis
    rows = [r for r in csv.DictReader(open(fn)) if r['protocol'] == protocol and r['config'] == config]
    T = {}
    for P in (1, 2, 4, 8):
        rs = sorted((r for r in rows if int(r['P']) == P), key=lambda r: int(r['stream']))
        T[P] = (np.array([int(r['stream']) for r in rs]),
                np.array([[float(r[k]) for k in ('t50_d', 't90_d', 't99_d', 't99.9_d')] for r in rs]),
                sum(r['conserved'] == 'True' for r in rs))
    return T
RAW = os.environ.get('P4_RAW')   # optional: directory with the raw run folders rg_* and eq_* (Zenodo archive)
def compare(name, T, Ps, nmax=None, refP=1):
    rows = []; corr = []
    s1, x1, _ = T[refP]
    if nmax: s1, x1 = s1[:nmax], x1[:nmax]
    for P in Ps:
        s, x, _ = T[P]
        if nmax: s, x = s[:nmax], x[:nmax]
        for j, lab in enumerate(LAB):
            r = tost_samples(x[:, j], x1[:, j]); r.update(name=name, P=P, endpoint=lab, n=len(x), nref=len(x1))
            rows.append(r)
            common = np.intersect1d(s, s1)
            if len(common) > 3:
                a = x[np.searchsorted(s, common), j]; b = x1[np.searchsorted(s1, common), j]
                corr.append(np.corrcoef(a, b)[0, 1])
    return rows, corr
def summarize(name, rows, corr=None, extra=''):
    md = max(abs(r['theta']) for r in rows) * 100; mw = min(r['p_welch'] for r in rows); mt = max(r['p_tost'] for r in rows)
    ci = max(max(abs(r['ci90'][0]), abs(r['ci90'][1])) for r in rows) * 100
    c = f', matched-stream correlation {np.min(corr):+.2f} to {np.max(corr):+.2f} (median {np.median(corr):+.2f})' if corr else ''
    print(f'{name:38s} max|diff| {md:.2f} %  min Welch p {mw:.2g}  max TOST p {mt:.2g}  max|90% CI| {ci:.2f} %{c} {extra}')
    OUT[name] = dict(maxdiff=md, minwelch=mw, maxtost=mt, maxci=ci, corr=(list(map(float, corr)) if corr else None),
                     rows=[{k: (list(map(float, v)) if isinstance(v, tuple) else (float(v) if isinstance(v, (float, np.floating)) else v)) for k, v in r.items()} for r in rows])
# 1. serial generators (summary statistics, n = 100 each, reference MRG32k3a)
S = {'mrg': [(1.0824, .0067), (2.1927, .0137), (2.7683, .0171), (3.1074, .0329)],
     'philox': [(1.0803, .0067), (2.1905, .0133), (2.7689, .0153), (3.1109, .0364)],
     'mlcg': [(1.0817, .0077), (2.1908, .0124), (2.7678, .0146), (3.1103, .0332)]}
for g in ('philox', 'mlcg'):
    rows = []
    for j, lab in enumerate(LAB):
        r = tost_rel(S[g][j][0], S[g][j][1], 100, S['mrg'][j][0], S['mrg'][j][1], 100); r.update(name='gen_' + g, endpoint=lab); rows.append(r)
    summarize(f'serial generators: {g} vs mrg', rows)
# 2. growth 64^3 (summary statistics, n = 10, reference MRG32k3a on one process)
G = {('mrg', 1): (8.7333, .0500), ('mrg', 2): (8.7092, .0548), ('mrg', 4): (8.7100, .0601), ('mrg', 8): (8.7125, .0819),
     ('philox', 1): (8.7466, .0864), ('philox', 2): (8.7108, .0676), ('philox', 4): (8.7400, .0813), ('philox', 8): (8.7500, .0863)}
rows = []
for k, v in G.items():
    if k == ('mrg', 1): continue
    r = tost_rel(v[0], v[1], 10, G[('mrg', 1)][0], G[('mrg', 1)][1], 10); r.update(name='growth64', arm=k[0], P=k[1]); rows.append(r)
summarize('growth 64^3 (vs mrg P=1, n=10)', rows)
rows_m = [r for r in rows if r['arm'] == 'mrg' or r['P'] == 1]
# 3. small-lattice wound, regenerated (alt 64x64x32, split 64x64x40), 20 replicates
for m in ('alt', 'split'):
    for c in ('cylz', 'slabx'):
        T = (load_dir(f'{RAW}/rg_{m}/{c}/P{{P}}/s*') if RAW else
             load_csv(f'{RES}/reanalysis/regenerated_small_lattice_replicates.csv', m, c))
        rows, corr = compare(f'{m} {c}', T, (2, 4, 8))
        means = {P: T[P][1].mean(0).round(4).tolist() for P in T}
        summarize(f'{m} {c} (n={len(T[1][0])})', rows, corr, f'cons {sum(T[P][2] for P in T)}/{sum(len(T[P][0]) for P in T)}')
        OUT[list(OUT)[-1]]['means'] = means
    # 4. adhesion, 20 and 80 replicates
    T = (load_dir(f'{RAW}/eq_{m}/P{{P}}/s*') if RAW else
         load_csv(f'{RES}/reanalysis/adhesion_replicates.csv', m, 'move06'))
    for nmax in (20, 80):
        rows, corr = compare(f'{m} adhesion n={nmax}', T, (2, 4, 8), nmax=nmax)
        summarize(f'{m} adhesion (n={nmax})', rows, corr)
# 5. 512^3 growth (raw, 10 replicates)
R = list(csv.DictReader(open(f'{RES}/laptop/equiv_growth.csv')))
gr = {P: np.array([float(r['T_conf_days']) for r in R if int(r['P']) == P]) for P in (1, 2, 4, 8)}
rows = []
for P in (2, 4, 8):
    r = tost_samples(gr[P], gr[1]); r.update(name='growth512', P=P); rows.append(r)
reps = {P: [int(r['rep']) for r in R if int(r['P']) == P] for P in (1, 2, 4, 8)}
corr = [np.corrcoef(gr[P], gr[1])[0, 1] for P in (2, 4, 8)] if all(reps[P] == reps[1] for P in (2, 4, 8)) else None
summarize('growth 512^3 (n=10)', rows, corr)
# 6. 200x200x100 wound, split (raw, 20 replicates; P = 1, 2, 4, 10)
W = list(csv.DictReader(open(f'{RES}/laptop/equiv_wound.csv')))
for c in ('cylz', 'slabx', 'move06'):
    T = {}
    for P in (1, 2, 4, 10):
        rr = sorted([r for r in W if r['config'] == c and int(r['P']) == P], key=lambda r: int(r['stream']))
        T[P] = (np.array([int(r['stream']) for r in rr]), np.array([[float(r[k + '_d']) for k in LAB] for r in rr]),
                sum(r['conserved'] == 'True' for r in rr))
    rows, corr = compare(f'wound200 {c}', T, (2, 4, 10))
    summarize(f'wound200 {c} (n=20)', rows, corr)
json.dump(OUT, open(os.environ.get('P4_OUT', f'{RES}/reanalysis/ana26.json'), 'w'), indent=1, default=float)
