"""Paper 4 (v26): equivalence across process counts (laptop runs): relative difference theta = mean_P / mean_1 - 1
with its 90 % interval (Fieller, Welch df), the interval that the TOST at alpha = 0.05 compares with the +-1 % margin."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'analysis')); from tost import tost_samples
plt.rcParams.update({"font.size": 9.5, "font.family": "DejaVu Sans"})
S = os.path.join(ROOT, "results", "laptop") + "/"
g = pd.read_csv(S + "equiv_growth.csv"); w = pd.read_csv(S + "equiv_wound.csv")
COL = {"t50_d": "#2f6db3", "t90_d": "#e08a2e", "t99_d": "#3a9a5b", "t99.9_d": "#c4473f", "T_conf_days": "#555555"}
LAB = {"t50_d": "$t_{50}$", "t90_d": "$t_{90}$", "t99_d": "$t_{99}$", "t99.9_d": "$t_{99.9}$", "T_conf_days": "confluence"}
def diffci(a, b):
    m = b.mean(); d = a.mean() - m; va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    if se == 0: return 100 * d / m, 0.0
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)) if va + vb > 0 else len(a) + len(b) - 2
    return 100 * d / m, 100 * stats.t.ppf(0.975, df) * se / m
panels = [("(a) growth, $512^3$, uniform seeding", g, ["T_conf_days"], [2, 4, 8]),
          ("(b) wound, cylinder along $z$", w[w.config == "cylz"], ["t50_d", "t90_d", "t99_d", "t99.9_d"], [2, 4, 10]),
          ("(c) wound, planar", w[w.config == "slabx"], ["t50_d", "t90_d", "t99_d", "t99.9_d"], [2, 4, 10]),
          ("(d) wound, cylinder, adhesion $q=0.6$", w[w.config == "move06"], ["t50_d", "t90_d", "t99_d", "t99.9_d"], [2, 4, 10])]
fig, axs = plt.subplots(4, 1, figsize=(5.4, 7.4), sharey=True)
for ax, (title, d, cols, Ps) in zip(axs, panels):
    ax.axhspan(-1, 1, color="#e8eef6", zorder=0); ax.axhline(0, color="0.5", lw=0.6, zorder=1)
    for lim in (-1, 1): ax.axhline(lim, color="#7f9cc4", lw=0.8, ls=(0, (3, 2)), zorder=1)
    k = len(cols); off = (np.arange(k) - (k - 1) / 2) * 0.14
    for i, P in enumerate(Ps):
        Pk = "P"
        for j, c in enumerate(cols):
            ref = d[d[Pk] == 1][c].values; a = d[d[Pk] == P][c].values
            r = tost_samples(a, ref); m = 100 * r['theta']; lo, hi = 100 * r['ci90'][0], 100 * r['ci90'][1]; x = i + off[j]
            rel = 100 * (a / ref.mean() - 1)
            ax.scatter(x + np.random.default_rng(j + 10 * i).uniform(-0.04, 0.04, len(rel)), rel, s=5, color=COL[c], alpha=0.25, lw=0, zorder=2)
            ax.errorbar(x, m, yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=COL[c], lw=1.1, capsize=1.8, zorder=3,
                        label=LAB[c] if i == 0 else None)
    ax.set_xticks(range(len(Ps))); ax.set_xticklabels([f"$P={P}$" for P in Ps]); ax.set_xlim(-0.6, len(Ps) - 0.4)
    ax.set_ylim(-1.3, 1.3); ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.5, -0.27, title, transform=ax.transAxes, ha="center", va="top", fontsize=9.5)
    ax.set_ylabel("difference from $P=1$ (%)", fontsize=9)
h1, l1 = axs[0].get_legend_handles_labels(); h2, l2 = axs[1].get_legend_handles_labels()
fig.legend(h1 + h2, l1 + l2, loc="upper center", ncol=5, frameon=False, fontsize=9.5, bbox_to_anchor=(0.55, 1.0), handletextpad=0.3)
axs[0].text(1.0, 1.02, "shaded: equivalence margin $\\pm1\\%$", transform=axs[0].transAxes, ha="right", va="bottom", fontsize=8.5, color="0.35")
fig.subplots_adjust(left=0.12, right=0.985, top=0.93, bottom=0.075, hspace=0.6)
fig.savefig("fig_equiv.pdf"); fig.savefig("fig_equiv.png", dpi=200); print("ok")
