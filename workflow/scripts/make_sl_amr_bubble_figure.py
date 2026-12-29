#!/usr/bin/env python3
"""The rising bubble, case A, N = 64 (pre-print, fig:bubble).

    make_sl_amr_bubble_figure.py <dir with bubble_{leia,basilisk,interflow}.npz> <out.png>
(a) the computed interface at t = 0, 1, 2, 3 in the closed box, (b) the volume fraction of the gas, the interface and the velocity in the middle plane
at t = 3, the mean of the two cell layers next to it, (c) the contour 0.5 of the volume fraction in the middle plane at t = 3 for the three solvers.
Input from workflow/scripts/rising_bubble/extract_bubble_slices.py (studies fgBubbleAN64, A_bas_64, A_ifhf_64_dtc, STATUS 11.49 items 115, 138).
The snapshots lie within 0.005 of these times. Needs pyvista and matplotlib."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.colors import LinearSegmentedColormap

src, out = sys.argv[1:3]
INK, MUTED = "#1a1a1a", "#6b6b6b"
SOLVERS = (("leia", "this work", "#257de0", "-", 1.7), ("basilisk", "Basilisk", "#f47230", (0, (5, 2)), 1.3), ("interflow", "interFlow", "#00b894", (0, (1.2, 1.4)), 1.5))
d = {k: np.load(os.path.join(src, "bubble_%s.npz" % k)) for k, *_ in SOLVERS}
N = int(d["leia"]["N"])
xc, yc = (np.arange(N) + .5)/N, (np.arange(2*N) + .5)/N
LAST = max(q for q in range(4) if "g%d" % q in d["leia"])          # 3 for the finished run
for k in d:
    print(k, ["%.4f" % d[k]["t%d" % q] for q in range(4) if "t%d" % q in d[k]])


def box(q):
    z = d["leia"]; b, lo = z["psi%d" % q], z["lo%d" % q]
    g = pv.ImageData(dimensions=b.shape[::-1], spacing=(1/N,)*3, origin=tuple((lo + .5)/N)); g["psi"] = b.ravel()
    s = g.contour([0.0], scalars="psi").compute_normals(consistent_normals=True, split_vertices=False)
    p = pv.Plotter(off_screen=True, window_size=(1000, 1800), lighting="three lights")
    p.add_mesh(s, color="#6aabf1", smooth_shading=True, specular=.35, specular_power=25, ambient=.18, diffuse=.85)
    p.add_mesh(pv.Box((0, 1, 0, 2, 0, 1)).extract_all_edges(), color="#8a8a8a", line_width=3.5)
    v = np.array((.27, .25, 1.)); f = np.array((.5, 1., .5))
    p.camera.position = tuple(f + 6*v/np.linalg.norm(v)); p.camera.focal_point = tuple(f); p.camera.up = (0, 1, 0)
    p.enable_parallel_projection(); p.camera.parallel_scale = 1.14
    p.enable_anti_aliasing("ssaa"); p.set_background("white")
    im = p.screenshot(return_img=True); p.close()
    return im


def ends(g):
    """Heights of the contour 0.5 below and above the bubble in the 16 cell columns next to its axis."""
    r = []
    for q in g[:, N//2 - 8:N//2 + 8].T:
        i = np.nonzero(q > .5)[0]
        lo, hi = i[0], i[-1]
        r.append((yc[lo] - (q[lo] - .5)/(q[lo] - q[lo - 1])/N, yc[hi] + (q[hi] - .5)/(q[hi] - q[hi + 1])/N))
    return np.array(r).T


W, H = 7.1, 2.42
fig = plt.figure(figsize=(W, H))
h, w = 2.1/H, 1.05/W                                # the slice panel: 1 x 2 units of length, 1.05 x 2.1 inch
b0 = .01
for q in range(LAST + 1):
    a = fig.add_axes((.012 + q*.130, b0, .130, 1.8*.130*W/H)); a.imshow(box(q)); a.axis("off")
    a.set_title(("(a) " if q == 0 else "") + "$t = %d$" % q, fontsize=8, pad=3)
z = d["leia"]
a = fig.add_axes((.565, b0 + .008, w, h))
a.pcolormesh(np.arange(N + 1)/N, np.arange(2*N + 1)/N, z["g%d" % LAST], cmap=LinearSegmentedColormap.from_list("g", ["#ffffff", "#cce3fd", "#9dc8f7"]), vmin=0, vmax=1, rasterized=True)
a.contour(xc, yc, z["g%d" % LAST], [.5], colors=["#257de0"], linewidths=1.1)
u, v = z["u%d" % LAST], z["v%d" % LAST]
i, j = np.meshgrid(np.arange(4, N, 5), np.arange(1, 2*N, 5))
k = np.hypot(u, v)[j, i] > .03; i, j = i[k], j[k]
print("largest speed in the middle plane %.3f" % np.hypot(u, v).max())
Q = a.quiver(xc[i], yc[j], u[j, i], v[j, i], color=INK, scale=5.2, width=.0085, headwidth=3.6, headlength=4.2, headaxislength=3.8, minlength=.6)
a.quiverkey(Q, .70, 1.045, .5, "$0.5$", labelpos="E", labelsep=.03, fontproperties=dict(size=7), coordinates="axes")
a.set_title("(b) $t = %d$" % LAST, fontsize=8, pad=4, loc="left")
c = fig.add_axes((.742, b0 + .008, .250, h))
x0, y0 = .16, (1.02 if LAST == 3 else .33)
for k, name, col, ls, lw in SOLVERS:
    g = d[k]["g%d" % LAST]
    c.contour(xc, yc, g, [.5], colors=[col], linestyles=[ls], linewidths=lw)
    c.plot([], [], color=col, ls=ls, lw=lw, label=name)
    if k != "leia":
        e = (ends(g) - ends(d["leia"]["g%d" % LAST])).mean(1)*N
        print("%s: bottom and top of the bubble near its axis minus this work, in cells: %+.2f %+.2f" % (k, *e))
c.set_xlim(x0, 1 - x0); c.set_ylim(y0, y0 + (1 - 2*x0)*2.1/(.250*W))
c.plot([.72, .72 + 4/N], [y0 + .045]*2, color=INK, lw=1.4, solid_capstyle="butt")
c.text(.72 + 2/N, y0 + .06, "$4h$", fontsize=7, ha="center", va="bottom", color=INK)
c.legend(fontsize=7, frameon=False, loc="lower left", handlelength=2.4, labelspacing=.35)
c.set_title("(c) $t = %d$" % LAST, fontsize=8, pad=4, loc="left")
for b in (a, c):
    b.set_aspect("equal"); b.set_xticks([]); b.set_yticks([])
    for sp in b.spines.values():
        sp.set_color("#8a8a8a"); sp.set_linewidth(.7)
fig.savefig(out, dpi=300)
