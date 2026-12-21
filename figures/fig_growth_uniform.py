"""Paper 4: tissue growth from uniform (sparse random) seeding, 512^3 sites, 0.1 % seeding, P = 2.
Row (a): section x = N/2 through both slabs (dotted: boundary between the two processes' slabs);
row (b): the lattice as a block with the octant nearest the viewer removed; its faces show the state of each site.  usage: python3 fig_growth_uniform.py RUNDIR OUTSTEM"""
import os, sys, glob, subprocess, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from scipy.ndimage import binary_dilation

run, out = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 512
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
snaps = [l.split() for l in open(f"{run}/snaps.txt")]
CELL = np.array([28, 110, 125]) / 255
EMPTY = np.array([250, 249, 246]) / 255
LIGHT = [1, .62, .62, .80, .80, .55, 1.0]
CAM, VOX, W, H = np.array((1.0, -0.85, 1.25)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "vox2"), 1100, 1300

def volume(n):                                   # returns (z, y, x)
    a = [np.fromfile(p, np.uint8) for p in sorted(glob.glob(f"{run}/gsnap_{n}_r*.raw"))]
    return np.concatenate([x.reshape(-1, N, N) for x in a], axis=0)

def section(v, seeds):
    p = v[:, :, N // 2].astype(bool)             # (z, y)
    if seeds: p = binary_dilation(p, iterations=2)
    img = np.empty(p.shape + (3,)); img[:] = EMPTY; img[p] = CELL
    return img

# camera frame as in vox2.c, to draw the outline of the cut cube
cam = CAM / np.linalg.norm(CAM); d = -cam
r = np.cross(d, [0, 0, 1.0]); r /= np.linalg.norm(r); u = np.cross(r, d)
S = N * 0.75 / (W / 2.0); ctr = np.array([N / 2.0] * 3)
def proj(P):
    q = np.asarray(P, float) - ctr
    return q @ r / S + W / 2 - 0.5, H / 2 - q @ u / S - 0.5
h = N / 2
def solid(i, j, k):                              # 2x2x2 sub-cubes; the (+a, -b, +c) one is removed
    return 0 <= i < 2 and 0 <= j < 2 and 0 <= k < 2 and not (i == 1 and j == 0 and k == 1)
faces = []                                       # visible boundary faces: (axis, sign, cell)
for i in range(2):
    for j in range(2):
        for k in range(2):
            if not solid(i, j, k): continue
            for ax in range(3):
                for sg in (-1, 1):
                    nb = [i, j, k]; nb[ax] += sg
                    nrm = np.zeros(3); nrm[ax] = sg
                    if not solid(*nb) and nrm @ CAM > 0: faces.append((ax, sg, (i, j, k)))
from collections import Counter
cnt = Counter(); planes = {}
for ax, sg, c in faces:
    lo_ = np.array(c, float) * h; P = lo_.copy(); P[ax] += h if sg > 0 else 0
    o = [q for q in range(3) if q != ax]
    pts = []
    for da, db in ((0, 0), (1, 0), (1, 1), (0, 1)):
        Q = P.copy(); Q[o[0]] += da * h; Q[o[1]] += db * h; pts.append(tuple(Q))
    for m in range(4):
        e = tuple(sorted((pts[m], pts[(m + 1) % 4]))); cnt[e] += 1; planes.setdefault(e, set()).add((ax, sg, P[ax]))
EDGES = [e[0] + e[1] for e in cnt if not (cnt[e] == 2 and len(planes[e]) == 1)]
corners = np.array([proj(c) for c in [(a, b, c) for a in (0, N) for b in (0, N) for c in (0, N)]])
X0, Y0 = corners.min(0) - 12; X1, Y1 = corners.max(0) + 12

def render3d(v, seeds):
    occ = np.ascontiguousarray(v.transpose(2, 1, 0)).astype(bool)     # (a=x, b=y, c=z)
    if seeds: occ = binary_dilation(occ, iterations=2)
    lab = np.where(occ, 2, 1).astype(np.uint8)    # opaque block: the surface shows each site's state
    lab[N // 2:, :N // 2, N // 2:] = 0
    lab.tofile("/tmp/gvol.raw")
    subprocess.run([VOX, "/tmp/gvol.raw", str(N), str(N), str(N), str(W), str(H), *map(str, CAM), "/tmp/gimg.bin", "1.0"],
                   capture_output=True, text=True, check=True)
    b = open("/tmp/gimg.bin", "rb").read(); M = W * H
    L = np.frombuffer(b[:M], np.uint8).reshape(H, W); F = np.frombuffer(b[M:2 * M], np.uint8).reshape(H, W)
    AO = np.frombuffer(b[2 * M:3 * M], np.uint8).reshape(H, W).astype(float)
    shade = np.choose(F, LIGHT) * (1 - 0.045 * AO)
    img = np.ones((H, W, 4)); img[..., :3] = np.where((L == 2)[..., None], CELL * shade[..., None], EMPTY * (0.72 + 0.28 * shade)[..., None]); img[..., 3] = L > 0
    return img

ns = len(snaps)
fig, axs = plt.subplots(2, ns, figsize=(7.2, 3.75), squeeze=False, gridspec_kw={"height_ratios": [1, 1.0]})
for i, (n, it, day, cov) in enumerate(snaps):
    n = int(n); v = volume(n)
    lab = "seeding (0.1%)" if n == 0 else f"{100 * float(cov):.0f}% coverage"
    a = axs[0, i]
    a.imshow(section(v, n == 0), interpolation="antialiased", origin="lower")
    a.axhline(N / 2 - 0.5, ls=(0, (1, 1.5)), lw=0.8, color="0.15")
    a.set_title(f"{lab}\n$t$ = {float(day):.2f} d", fontsize=8.5, pad=3)
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_linewidth(0.5); s.set_color("0.5")
    b = axs[1, i]
    b.imshow(render3d(v, n == 0), interpolation="antialiased")
    for e in EDGES:
        (xa, ya), (xb, yb) = proj(e[:3]), proj(e[3:])
        b.plot([xa, xb], [ya, yb], color="0.35", lw=0.35, zorder=3)
    cx2, cy2 = corners.mean(0)
    for (p0, p1, lab_) in (((0, 0, 0), (N, 0, 0), "x"), ((N, 0, 0), (N, N, 0), "y"), ((0, 0, 0), (0, 0, N), "z")):
        (xa, ya), (xb, yb) = proj(p0), proj(p1); mx, my = (xa + xb) / 2, (ya + yb) / 2
        vx, vy = mx - cx2, my - cy2; nv = np.hypot(vx, vy); vx, vy = vx / nv, vy / nv
        if lab_ == "z": vx, vy = -1.0, 0.0
        ang = -np.degrees(np.arctan2(yb - ya, xb - xa))
        if ang > 90: ang -= 180
        if ang < -90: ang += 180
        off = 85 if lab_ == "z" else 135
        b.text(mx + off * vx, my + off * vy, f"$N_{lab_}$ = {N}", fontsize=6.3, color="0.15", rotation=ang,
               rotation_mode="anchor", ha="center", va="center", zorder=5)
    b.set_xlim(X0 - 130, X1 + 60); b.set_ylim(Y1 + 175, Y0 - 10); b.axis("off")
a = axs[0, 0]
a.set_xlabel(f"$y$ ($N_y$ = {N})", fontsize=7, labelpad=1.5); a.set_ylabel(f"$z$ ($N_z$ = {N})", fontsize=7, labelpad=1.5)
a.add_patch(Rectangle((0.06 * N, 0.05 * N), 100, 0.025 * N, color="0.1", lw=0, zorder=4))
a.text(0.06 * N + 50, 0.09 * N, "1 mm", ha="center", va="bottom", fontsize=7.5,
       bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.8), zorder=4)
fig.text(0.003, 0.89, "(a)", fontsize=9, weight="bold"); fig.text(0.003, 0.46, "(b)", fontsize=9, weight="bold")
fig.legend(handles=[Patch(fc=CELL, ec="0.5", lw=0.4, label="cell"), Patch(fc=EMPTY, ec="0.5", lw=0.4, label="empty site"),
                    plt.Line2D([], [], ls=(0, (1, 1.5)), lw=0.8, color="0.15", label="boundary between the two slabs")],
           loc="lower center", ncol=3, frameon=False, fontsize=8, handlelength=1.6, bbox_to_anchor=(0.5, -0.01))
fig.subplots_adjust(left=0.045, right=0.997, top=0.88, bottom=0.075, wspace=0.05, hspace=0.06)
fig.savefig(f"{out}.pdf", dpi=300); fig.savefig(f"{out}.png", dpi=300)
print("saved", out)
