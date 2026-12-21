"""Paper 4: speedup on the laptop (Table 5): wound code (10^8 sites) with the alternating and split protocols,
growth code (512^3)."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
P = np.array([1, 2, 4, 5, 8])
alt = 1062.186 / np.array([1062.186, 877.976, 522.864, 471.142, 442.417])
spl = 1062.186 / np.array([1062.186, 576.237, 372.934, 332.435, 303.192])
Pg = np.array([1, 2, 4, 8]); gro = 146.5464 / np.array([146.5464, 116.6976, 73.2391, 62.5107])
fig, ax = plt.subplots(figsize=(3.5, 2.6))
ax.plot([1, 8], [1, 8], color="0.6", lw=0.8, ls=(0, (3, 2)), label="ideal")
ax.plot(P, spl, "o-", color="#2f6db3", ms=4, lw=1.4, label="wound $10^8$ sites, split update")
ax.plot(P, alt, "s-", color="#e08a2e", ms=4, lw=1.4, label="wound $10^8$ sites, alternating")
ax.plot(Pg, gro, "^-", color="#3a9a5b", ms=4, lw=1.4, label="growth $512^3$ sites, alternating")
for x, y, dy in ((8, spl[-1], 0), (8, alt[-1], 0.18), (8, gro[-1], -0.18)): ax.text(x + 0.15, y + dy, f"{y:.2f}", va="center", fontsize=7)
ax.set(xlabel="processes $P$", ylabel="speedup over $P=1$", xlim=(0.7, 9.0), ylim=(0.8, 8.3), xticks=[1, 2, 4, 5, 8])
ax.grid(alpha=0.25, lw=0.5); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=6.8, loc="upper left")
fig.tight_layout(); fig.savefig("fig_speedup.pdf"); fig.savefig("fig_speedup.png", dpi=300); print("ok")
