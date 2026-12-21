#!/usr/bin/env python3
"""Turn the laptop results (results/ folder or the P4_results_*.zip from ./p4kit.py collect) into the
numbers, tables and figure of Paper 4.  usage: python3 analyze_results.py RESULTS_DIR_OR_ZIP [OUTDIR]
Writes OUTDIR/report.txt (numbers + LaTeX table rows) and OUTDIR/fig_healing_radius.pdf/.png."""
import sys, os, re, glob, zipfile, tempfile, csv, warnings, numpy as np
warnings.filterwarnings('ignore')
from scipy import stats

src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else 'analysis'
os.makedirs(out, exist_ok=True)
if src.endswith('.zip'):
    tmp = tempfile.mkdtemp(); zipfile.ZipFile(src).extractall(tmp)
    cands = glob.glob(f'{tmp}/**/summary', recursive=True)
    root = os.path.dirname(cands[0]) if cands else tmp
else:
    root = src
S = f'{root}/summary'
L = []
def say(s=''): print(s); L.append(s)
def rd(name):
    f = f'{S}/{name}'
    return list(csv.DictReader(open(f))) if os.path.exists(f) else []
def tost(a, b, margin=0.01):
    d = a.mean() - b.mean(); se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)); df = len(a) + len(b) - 2
    dl = margin * b.mean()
    return max(stats.t.sf((d + dl) / se, df), stats.t.cdf((d - dl) / se, df))

# ---------------- machine ----------------
mt = f'{root}/machine.txt'
if os.path.exists(mt):
    t = open(mt).read()
    m = re.search(r'Model name:\s*(.+)', t); g = re.search(r'GNU Fortran.*?(\d+\.\d+\.\d+)', t); o = re.search(r'Open MPI\)? (\d+\.\d+\.\d+)', t)
    say(f'Machine: {m.group(1).strip() if m else "?"}; gfortran {g.group(1) if g else "?"}; Open MPI {o.group(1) if o else "?"}; WSL: {"True" in t.split("WSL:")[1][:6] if "WSL:" in t else "?"}')
if os.path.exists(f'{S}/check_report.txt'):
    say('\nCHECK\n' + open(f'{S}/check_report.txt').read().strip())

# ---------------- Section 7.2: mm wounds ----------------
W = rd('wounds_mm.csv')
if W:
    say('\nSECTION 7.2  wounds of 1-3 mm (100 x 1000 x 1000 sites), mean ± sd over replicates')
    levels = ['t50_d', 't90_d', 't99_d', 't99.9_d', 't99.99_d']
    rows = {}
    for r in W: rows.setdefault((r['case'], int(r['radius_sites'])), []).append(r)
    say('case  R(mm)  n   ' + '  '.join(f'{l[:-2]:>13s}' for l in levels) + '   steps     wall (h)')
    tex = []
    for (c, R), rr in sorted(rows.items()):
        T = np.array([[float(x[l]) for l in levels] for x in rr]); st = np.array([float(x['steps']) for x in rr]); wl = np.array([float(x['wall_s']) for x in rr]) / 3600
        say(f'{c:4s}  {R / 100:4.1f}  {len(rr)}   ' + '  '.join(f'{m:6.2f}±{s:5.2f}' for m, s in zip(np.nanmean(T, 0), np.nanstd(T, 0, ddof=1) if len(rr) > 1 else [0] * 5))
            + f'   {st.mean():7.0f}   {wl.mean():6.2f}')
        tex.append(f'{c} & {R / 100:.1f} & ' + ' & '.join(f'{m:.2f}' for m in np.nanmean(T, 0)) + f' & {wl.mean():.1f}\\\\')
    say('LaTeX rows (case & radius mm & t50 & t90 & t99 & t99.9 & t99.99 (d) & wall h):'); [say('  ' + x) for x in tex]
    # figure
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans'})
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=False)
    cols = {'t50_d': '#9ecae1', 't90_d': '#4292c6', 't99.9_d': '#08519c'}
    for ax, c in zip(axs, ('A', 'B')):
        Rs = sorted(R for (cc, R) in rows if cc == c)
        for l, col in cols.items():
            m = [np.nanmean([float(x[l]) for x in rows[(c, R)]]) for R in Rs]
            s = [np.nanstd([float(x[l]) for x in rows[(c, R)]], ddof=1) if len(rows[(c, R)]) > 1 else 0 for R in Rs]
            ax.errorbar([R / 100 for R in Rs], m, yerr=s, marker='o', ms=4, lw=1.6, capsize=2, color=col, label=l.replace('_d', '').replace('t', '$t_{') + '}$')
        ax.set_title(f'case {c}', fontsize=9); ax.set_xlabel('wound radius (mm)'); ax.grid(alpha=0.25, lw=0.5)
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].set_ylabel('time (days)'); axs[0].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f'{out}/fig_healing_radius.pdf'); fig.savefig(f'{out}/fig_healing_radius.png', dpi=300)
    say(f'figure: {out}/fig_healing_radius.pdf')

# ---------------- Section 5: equivalence at larger sizes ----------------
G = rd('equiv_growth.csv')
if G:
    say('\nSECTION 5  growth code, equivalence across P (confluence time; Welch, TOST ±1 % against P = 1)')
    byP = {}
    for r in G: byP.setdefault(int(r['P']), []).append(float(r['T_conf_days']))
    ref = np.array(byP[1])
    for P in sorted(byP):
        a = np.array(byP[P])
        if P == 1: say(f'  P=1: {a.mean():.4f} ± {a.std(ddof=1):.4f} d (n={len(a)})'); continue
        say(f'  P={P}: {a.mean():.4f} d, diff {100 * (a.mean() - ref.mean()) / ref.mean():+.2f} %, Welch p={stats.ttest_ind(a, ref, equal_var=False).pvalue:.2f}, TOST p={tost(a, ref):.1e} (n={len(a)})')
    # R from the raw run summaries (column 14; the collect step of the first kit wrote column 13)
    Rv = [float(open(f).read().split()[13]) for f in glob.glob(f'{root}/equiv/growth*/P*/rep*/run_summary.dat')]
    if Rv: say(f'  draws per site R: {min(Rv):.2f}-{max(Rv):.2f}')
E = rd('equiv_wound.csv')
if E:
    say('\nSECTION 5  wound code (split), equivalence across P; per configuration: max |diff|, min Welch p, max TOST p, conservation')
    cfgs = sorted({r['config'] for r in E})
    for c in cfgs:
        rr = [r for r in E if r['config'] == c]; Ps = sorted({int(r['P']) for r in rr})
        T = {P: np.array([[float(r[l]) for l in ('t50_d', 't90_d', 't99_d', 't99.9_d')] for r in rr if int(r['P']) == P]) for P in Ps}
        ref = T[Ps[0]]; md, mw, mt = 0, 1, 0
        for P in Ps[1:]:
            for j in range(4):
                a, b = T[P][:, j], ref[:, j]
                md = max(md, abs(100 * (a.mean() - b.mean()) / b.mean())); mw = min(mw, stats.ttest_ind(a, b, equal_var=False).pvalue); mt = max(mt, tost(a, b))
        cons = sum(r['conserved'] == 'True' for r in rr)
        say(f'  {c:7s} P={Ps}: max diff {md:.2f} %, min Welch p {mw:.2f}, max TOST p {mt:.1e}, conserved {cons}/{len(rr)}')

# ---------------- Section 6: timings ----------------
PW = {r['run']: r for r in rd('perf_wound.csv')}
if PW:
    say('\nSECTION 6  wound code, 100 x 1000 x 1000, 600 steps (wall s; speedup; exchange share)')
    t1 = float(PW['perf/wound_scaling/split_P1']['wall_s']) if 'perf/wound_scaling/split_P1' in PW else np.nan
    tex = []
    for P in (1, 2, 4, 5, 8):
        cells = []
        for m in ('alt', 'split'):
            k = f'perf/wound_scaling/{m}_P{P}' if P > 1 else 'perf/wound_scaling/split_P1'
            if k in PW:
                w, x = float(PW[k]['wall_s']), float(PW[k]['exchange_s'])
                cells.append(f'{w:.0f} & {t1 / w:.2f}'); say(f'  {m:5s} P={P}: {w:8.1f} s  speedup {t1 / w:5.2f}  exchange {100 * x / w:5.1f} %  wait {100 * float(PW[k]["barrier_wait_s"]) / w:4.1f} %')
            else: cells.append('-- & --')
        tex.append((P, cells))
    farm = [float(PW[k]['wall_s']) for k in PW if k.startswith('farm/')]
    if farm and 'perf/wound_scaling/split_P5' in PW:
        t5 = float(PW['perf/wound_scaling/split_P5']['wall_s'])
        say(f'  task farm: 5 serial runs side by side, max wall {max(farm):.1f} s vs 5 x P=5 runs {5 * t5:.1f} s -> throughput ratio {5 * t5 / max(farm):.2f}')
    PG = {r['run']: r for r in rd('perf_growth.csv')}
    g = {int(k.split('P')[-1]): float(v['wall_max']) for k, v in PG.items() if k.startswith('perf/growth_scaling/')}
    if g:
        say('  growth 512^3, 300 steps: ' + ', '.join(f'P={P}: {w:.1f} s ({g[1] / w:.2f}x)' for P, w in sorted(g.items())))
        r1 = next(v for k, v in PG.items() if k.endswith('growth_scaling/P1'))
        N = int(r1['nx']) * int(r1['ny']) * int(r1['nz']); steps = int(r1['steps'])
        say(f'  growth cost on one process: {1e9 * g[1] / (N * steps):.1f} ns per site and step')
    say('LaTeX rows for Table perf (P & alt time & alt speedup & split time & split speedup & growth time):')
    for P, cells in tex:
        say(f'  {P} & {cells[0]} & {cells[1]} & ' + (f'{g[P]:.0f}' if P in g else '--') + '\\\\')
LG = [r for r in rd('perf_growth.csv') if r['run'].startswith('large/')]
if LG:
    r = LG[0]; N = int(r['nx']) * int(r['ny']) * int(r['nz'])
    rs = open(f'{S}/large_run_summary.dat').read().split() if os.path.exists(f'{S}/large_run_summary.dat') else None
    say(f'\nSECTION 6  large run: {r["nx"]}^3 = {N:.3g} sites, {r["steps"]} steps, wall {float(r["wall_max"]) / 3600:.2f} h')
    if rs:
        R = float(rs[13]); say(f'  confluence {rs[7]} d; R = {R:.2f} draws per site; draws {R * N:.3g} = {R * N / (2 ** 31 - 2):.1f} MLCG periods')
open(f'{out}/report.txt', 'w').write('\n'.join(L) + '\n')
print(f'\nreport: {out}/report.txt')
