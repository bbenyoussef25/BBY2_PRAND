import glob, numpy as np
from scipy import stats
def times(d):
    a = np.loadtxt(d + '/front.dat', ndmin=2); t, f = a[:, 1], a[:, 4]
    return [t[np.argmax(f >= l)] if f.max() >= l else np.nan for l in (.5, .9, .99, .999)]
def tost(a, b, m=0.01):
    d = a.mean() - b.mean(); se = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b)); df = len(a) + len(b) - 2; dl = m * b.mean()
    return max(stats.t.sf((d + dl)/se, df), stats.t.cdf((d - dl)/se, df))
for mode in ('alt', 'split'):
    T = {}; cons = 0; n = 0
    for P in (1, 2, 4, 8):
        ds = [d for d in [f"eq_{mode}/P{P}/s{k}" for k in range(1,21)] if 'Time steps' in open(d + '/stdout.txt').read()]
        T[P] = np.array([times(d) for d in ds]); cons += sum('(conserved)' in open(d + '/stdout.txt').read() for d in ds); n += len(ds)
    md = 0; mw = 1; mt = 0
    print(f'{mode}: n per P = {[len(T[P]) for P in T]}, conserved {cons}/{n}')
    for P in (2, 4, 8):
        for j, lab in enumerate(('t50', 't90', 't99', 't99.9')):
            a, b = T[P][:, j], T[1][:, j]; d = 100 * (a.mean() - b.mean()) / b.mean()
            w = stats.ttest_ind(a, b, equal_var=False).pvalue; t = tost(a, b)
            md = max(md, abs(d)); mw = min(mw, w); mt = max(mt, t)
            print(f'   P={P} {lab:6s} mean {a.mean():.4f} (P1 {b.mean():.4f}) diff {d:+.2f} %  Welch p {w:.2f}  TOST p {t:.1e}')
    print(f'  -> max diff {md:.2f} %, min Welch p {mw:.2f}, max TOST p {mt:.2g}')
