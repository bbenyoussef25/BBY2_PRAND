"""Paper 4: healing time against wound radius (laptop runs, 3 replicates) with the scaling law of Paper 1.
usage: python3 fig_healing_radius.py wounds_mm.csv OUTSTEM"""
import sys, csv, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
rows = list(csv.DictReader(open(sys.argv[1]))); out = sys.argv[2]
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
r = 0.034718                                                     # 1/h, Paper 1
LAW = {"A": (151.8, lambda P: P / 2 + 0.50 * np.log(P) + 1.60, "Eq. (20) of [Paper 1]"),
       "B": (35.8, lambda P: P / 2 + 0.31, "Eq. (21) of [Paper 1]")}
COL = {"A": [(0.86, 0.62, 0.58), (0.80, 0.38, 0.32), (0.62, 0.17, 0.13)],     # reds, as Figure 3
       "B": [(0.66, 0.74, 0.88), (0.38, 0.51, 0.78), (0.14, 0.28, 0.62)]}     # blues, as Figure 4
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
for ax, c in zip(axs, "AB"):
    Rs = sorted({int(x["radius_sites"]) for x in rows if x["case"] == c})
    for (key, lab, mk), col in zip((("t50_d", "$t_{50}$", "o"), ("t90_d", "$t_{90}$", "s"), ("t99.9_d", "$t_{99.9}$", "D")), COL[c]):
        m = [np.mean([float(x[key]) for x in rows if x["case"] == c and int(x["radius_sites"]) == R]) for R in Rs]
        ax.plot([R / 100 for R in Rs], m, marker=mk, ms=4.5, lw=1.3, color=col, label=lab, zorder=3)
    l, f, _ = LAW[c]
    rr = np.linspace(0.85, 3.15, 100); P = rr * 1000 / l
    ax.plot(rr, f(P) / r / 24, ls=(0, (4, 2.5)), lw=1.0, color="0.15", label="$t_{99.9}$, scaling law", zorder=2)
    ax.set_xlabel("wound radius (mm)"); ax.set_xticks([1, 1.5, 2, 2.5, 3]); ax.set_xlim(0.85, 3.15)
    ax.set_ylim(0, None); ax.grid(alpha=0.25, lw=0.5); ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.text(0.5, -0.27, f"({'a' if c == 'A' else 'b'}) case {c}", transform=ax.transAxes, ha="center", va="top", fontsize=9)
axs[0].set_ylabel("time (days)")
fig.tight_layout(); fig.subplots_adjust(bottom=0.25, wspace=0.22)
fig.savefig(f"{out}.pdf"); fig.savefig(f"{out}.png", dpi=300); print("saved", out)
