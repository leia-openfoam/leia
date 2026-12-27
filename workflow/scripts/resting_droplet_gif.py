#!/usr/bin/env python3
"""Animation of a resting droplet: volume fraction (colour), zero level set (line), false velocity (glyphs), largest velocity over time.

usage: resting_droplet_gif.py SLICES.npz HISTORY.csv RUN OUT.gif [--fps F] [--zoom Y Z W] [--still OUT.png] [--h 7.5e-5]
SLICES from resting_droplet_slices.py, HISTORY with the columns run,t_ms,umax,... The arrows are scaled with |U| in the slice; one scale per frame, given
by the reference arrow, because the velocity grows over many orders. Lengths are in cells from the centre of the droplet.
"""
import argparse, csv
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
a = argparse.ArgumentParser(); a.add_argument("slices"); a.add_argument("hist"); a.add_argument("run"); a.add_argument("out"); a.add_argument("--fps", type=float, default=3)
a.add_argument("--zoom", nargs=3, type=float, default=(-10., -6.5, 4.5)); a.add_argument("--still"); a.add_argument("--h", type=float, default=7.5e-5); a = a.parse_args()
d = np.load(a.slices); t = d["t"] * 1e3; psi, al, U = d["psi"], d["alpha"], d["U"]; N = psi.shape[1]; x = np.arange(N) - N / 2 + .5
H = [(float(q[1]), float(q[2])) for q in csv.reader(open(a.hist)) if len(q) > 2 and q[0] == a.run]; ht, hu = np.array(H).T
nm = [q for q in "xyz" if q != "xyz"[int(d["axis"])]]
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13})
fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.6), gridspec_kw={"width_ratios": [1, 1, .85]}); fig.subplots_adjust(.045, .12, .985, .84, .2)
cz, cy, w = a.zoom[0], a.zoom[1], a.zoom[2]; box = [(-17, 17, -17, 17), (cy - w, cy + w, cz - w, cz + w)]
def nice(v):
    e = 10 ** np.floor(np.log10(v)); return e * max(q for q in (1, 2, 5) if q <= v / e)
def draw(i):
    for k, q in enumerate(ax[:2]):
        q.clear(); b = box[k]; q.pcolormesh(x, x, al[i], cmap="Blues", vmin=0, vmax=1.35, shading="nearest", edgecolors="#ffffff" if k else "none", linewidth=.6 if k else 0)
        q.contour(x, x, psi[i], levels=[0], colors="#e34948", linewidths=2.2)
        X, Y = np.meshgrid(x, x); m = (X > b[0]) & (X < b[1]) & (Y > b[2]) & (Y < b[3]); s = np.hypot(U[i][..., 0], U[i][..., 1]); top = s[m].max(); L = (5.5, 2.0)[k]
        Q = q.quiver(X[m], Y[m], U[i][..., 0][m] * L / top, U[i][..., 1][m] * L / top, angles="xy", scale_units="xy", scale=1, color="#222", width=(.0035, .006)[k])
        r = nice(top); q.quiverkey(Q, .84, 1.035, r * L / top, f"{r:.0e} m/s", labelpos="W", coordinates="axes")
        q.set_xlim(b[0], b[1]); q.set_ylim(b[2], b[3]); q.set_aspect("equal"); q.set_xlabel(f"{nm[0]}/h"); q.set_ylabel(f"{nm[1]}/h"); q.set_title(("droplet", "zoom")[k], loc="left")
    q = ax[2]; q.clear(); q.semilogy(ht, hu, color="#f47230", lw=2); j = np.abs(ht - t[i]).argmin(); q.plot(ht[j], hu[j], "o", ms=10, color="#222"); q.set_xlabel("time, ms"); q.set_title("largest false velocity, m/s", loc="left")
    q.grid(axis="y", color="#e3e3e3"); q.set_axisbelow(True); q.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"t = {t[i]:.0f} ms     blue: volume fraction, red: zero level set, arrows: velocity in the plane {'xyz'[int(d['axis'])]} = {float(d['layer']):+.1f} h", x=.045, ha="left", fontsize=13)
draw(len(t) - 1)
if a.still: fig.savefig(a.still, dpi=100, facecolor="white")
FuncAnimation(fig, draw, frames=len(t)).save(a.out, writer=PillowWriter(fps=a.fps), dpi=75)
