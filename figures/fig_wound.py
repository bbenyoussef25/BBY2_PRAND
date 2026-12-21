"""Paper 4: closure of a 3 mm wound in the 1 cm x 1 cm x 1 mm block (10^8 sites).
Row (a): mid-depth cross-section along the wound axis; row (b): 3D view with the octant nearest the viewer removed
(depth drawn 3x). usage: python3 fig_wound_combo.py RUNDIR OUTSTEM"""
import os, sys, glob, re, subprocess, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Patch

run, out = sys.argv[1], sys.argv[2]
NX, NY, NZ = 100, 1000, 1000
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
R = int(re.search(r"^(\d+)\t\t! cir", open(f"{run}/cell3d.data").read(), re.M).group(1))
snaps = [l.split() for l in open(f"{run}/snaps.txt")]
PAL = sys.argv[3] if len(sys.argv) > 3 else "red"      # colour set: red (Fig. 3), violet or blue (Fig. 4)
INTACT, NEW = {"red": ([214, 160, 150], [190, 60, 48]), "violet": ([196, 184, 220], [98, 62, 150]), "blue": ([178, 198, 230], [37, 78, 168])}[PAL]
INTACT, NEW = np.array(INTACT) / 255, np.array(NEW) / 255
EMPTY = np.array([250, 249, 246]) / 255
LIGHT = [1, .62, .62, .80, .80, .55, 1.0]           # none, faces -a,+a,-b,+b,-c,+c (c = depth, drawn upwards)
CAM, VEXAG, VOX = (1.0, -0.85, 1.25), 3, os.path.join(os.path.dirname(os.path.abspath(__file__)), "vox2")

c = (NY + 1) / 2.0
lo, hi = 0, NY; n_c = hi - lo                   # whole lattice
CAMV = np.array(CAM) / np.linalg.norm(CAM); dv = -CAMV
rv = np.cross(dv, [0, 0, 1.0]); rv /= np.linalg.norm(rv); uv = np.cross(rv, dv)
DIMS = np.array([n_c, n_c, NX * VEXAG], float)
zz, yy = np.meshgrid(np.arange(lo + 1, hi + 1), np.arange(lo + 1, hi + 1), indexing="ij")
inw2 = (yy - c) ** 2 + (zz - c) ** 2 <= R ** 2
cut = np.zeros((n_c, n_c, NX), bool); cut[n_c // 2:, :n_c // 2, NX // 2:] = True

def volume(n):
    a = [np.fromfile(p, np.uint8) for p in sorted(glob.glob(f"{run}/snap3d_{n}_r*.raw"))]
    nzl = a[0].size // (NY * NX)
    return np.concatenate([x.reshape(nzl, NY, NX) for x in a], axis=0)[lo:hi, lo:hi, :]   # (z, y, x)

def plane2d(n):
    a = [np.fromfile(p, np.uint8) for p in sorted(glob.glob(f"{run}/snap_{n}_r*.raw"))]
    nzl = a[0].size // NY
    p = np.concatenate([x.reshape(nzl, NY) for x in a], axis=0)[lo:hi, lo:hi].astype(bool)
    img = np.empty(p.shape + (3,)); img[:] = EMPTY; img[p & ~inw2] = INTACT; img[p & inw2] = NEW
    return img

def render3d(v, W=1100, H=900, labels=True):
    lab = np.where(v > 0, np.where(inw2[:, :, None], 2, 1), 0).astype(np.uint8)
    lab[cut] = 0
    np.repeat(lab, VEXAG, axis=2).tofile("/tmp/vol.raw")
    shape = (n_c, n_c, NX * VEXAG)
    subprocess.run([VOX, "/tmp/vol.raw", *map(str, shape), str(W), str(H), *map(str, CAM), "/tmp/img.bin", "1.0"],
                   capture_output=True, text=True, check=True)
    b = open("/tmp/img.bin", "rb").read(); N = W * H
    L = np.frombuffer(b[:N], np.uint8).reshape(H, W); F = np.frombuffer(b[N:2 * N], np.uint8).reshape(H, W)
    AO = np.frombuffer(b[2 * N:3 * N], np.uint8).reshape(H, W).astype(float)
    shade = np.choose(F, LIGHT) * (1 - 0.045 * AO)
    img = np.ones((H, W, 4)); img[..., :3] = np.where((L == 2)[..., None], NEW, INTACT) * shade[..., None]; img[..., 3] = L > 0
    S = DIMS.max() * 0.75 / (W / 2.0); ctr = DIMS / 2
    def proj(P):
        q = np.asarray(P, float) - ctr
        return q @ rv / S + W / 2 - 0.5, H / 2 - q @ uv / S - 0.5
    ys, xs = np.nonzero(L); y0, x0 = max(ys.min() - 10, 0), max(xs.min() - 10, 0)
    A_, B_, C_ = DIMS
    lab3 = []                                    # (edge start, edge end, text): a = z, b = y, c = x (depth, drawn up)
    for p0, p1, t in (((0, 0, 0), (A_, 0, 0), f"$N_z$ = {NY}"), ((A_, 0, 0), (A_, B_, 0), f"$N_y$ = {NY}"),
                      ((0, 0, 0), (0, 0, C_), f"$N_x$ = {NX}")):
        (xa, ya), (xb, yb) = proj(p0), proj(p1); lab3.append((xa - x0, ya - y0, xb - x0, yb - y0, t))
    return img[y0:ys.max() + 10, x0:xs.max() + 10], lab3

ns = len(snaps)
fig, axs = plt.subplots(2, ns, figsize=(7.2, 3.55), squeeze=False, gridspec_kw={"height_ratios": [1, 0.92]})
for i, (n, it, day, fill) in enumerate(snaps):
    lab = "initial" if int(n) == 0 else f"{100 * float(fill):.0f}% filled"
    a = axs[0, i]
    a.imshow(plane2d(int(n)), interpolation="antialiased", origin="lower")
    a.add_patch(Circle((c - 1 - lo, c - 1 - lo), R, fill=False, ls=(0, (3, 2)), lw=0.7, color="0.15"))
    a.set_title(f"{lab}\n$t$ = {float(day):.1f} d", fontsize=8.5, pad=3)
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_linewidth(0.5); s.set_color("0.5")
    b = axs[1, i]
    im3, lab3 = render3d(volume(int(n)))
    b.imshow(im3, interpolation="antialiased"); b.axis("off")
    hh, ww = im3.shape[:2]; cx2, cy2 = ww / 2, hh / 2
    for xa, ya, xb, yb, t in lab3:
        mx, my = (xa + xb) / 2, (ya + yb) / 2
        vx, vy = mx - cx2, my - cy2; nv = np.hypot(vx, vy); vx, vy = vx / nv, vy / nv
        if t.startswith("$N_x"): vx, vy = -1.0, 0.0
        ang = -np.degrees(np.arctan2(yb - ya, xb - xa))
        ang = ang - 180 if ang > 90 else (ang + 180 if ang < -90 else ang)
        off = 70 if t.startswith("$N_x") else (160 if t.startswith("$N_z") else 120)
        b.text(mx + off * vx, my + off * vy, t, fontsize=6.3, color="0.15", rotation=ang, rotation_mode="anchor",
               ha="center", va="center", zorder=5)
    b.set_xlim(-150, ww + 50); b.set_ylim(hh + 160, -10)
a = axs[0, 0]; w = n_c
a.set_xlabel(f"$y$ ($N_y$ = {NY})", fontsize=7, labelpad=1.5); a.set_ylabel(f"$z$ ($N_z$ = {NY})", fontsize=7, labelpad=1.5)
a.add_patch(Rectangle((0.09 * w, 0.05 * w), 100, 0.025 * w, color="0.1", lw=0))
a.text(0.09 * w + 50, 0.09 * w, "1 mm", ha="center", va="bottom", fontsize=7.5)
fig.text(0.003, 0.88, "(a)", fontsize=9, weight="bold"); fig.text(0.003, 0.44, "(b)", fontsize=9, weight="bold")
fig.legend(handles=[Patch(fc=INTACT, ec="0.5", lw=0.4, label="original tissue"),
                    Patch(fc=NEW, ec="0.5", lw=0.4, label="cells in the wound"),
                    Patch(fc=EMPTY, ec="0.5", lw=0.4, label="empty site")],
           loc="lower center", ncol=3, frameon=False, fontsize=8, handlelength=1.2, bbox_to_anchor=(0.5, -0.01))
fig.subplots_adjust(left=0.045, right=0.997, top=0.875, bottom=0.08, wspace=0.05, hspace=0.06)
fig.savefig(f"{out}.pdf", dpi=300); fig.savefig(f"{out}.png", dpi=300)
print("saved", out)
