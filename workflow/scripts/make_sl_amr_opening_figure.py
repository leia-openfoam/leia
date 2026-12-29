#!/usr/bin/env python3
"""The opening figure of the pre-print: the oscillating droplet on its adapted mesh (fig:opening).

    make_sl_amr_opening_figure.py <oscillating_cuts.txz> <out.png>
Input: <time>/{cut,cutX,cutY,zero}.vtp, the slices z, x, y = const through the center (cells of the adapted mesh with U and psi) and the
surface psi = 0, sampled with the function object `surfaces` from the study omOsc10AmrN104 (STATUS 11.49 item 146) at t = 2.5 ms.
(a) The interface in the box; the three slices are drawn on the back faces of the box. (b) The slice z = const near the interface with the cells,
the velocity and level sets of psi. Needs pyvista and matplotlib."""
import os
import sys
import tarfile
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize

src, out = sys.argv[1:3]
pv.OFF_SCREEN = True
SPEED = LinearSegmentedColormap.from_list("speed", ["#ffffff", "#fdeadd", "#f9c9a8", "#f59a63", "#f47230", "#c94a10", "#7f2a05"])
LIQ, INK, EDGE = "#257de0", "#191919", "#9aa7b8"
C, L, VMAX = 3.0, 6.0, 60.0          # mm, mm, mm/s

tmp = tempfile.mkdtemp()
tarfile.open(src).extractall(tmp, filter="data")
d = os.path.join(tmp, sorted(x for x in os.listdir(tmp) if x[0].isdigit())[0])


def cut(n):
    m = pv.read(os.path.join(d, n + ".vtp"))
    m.points = np.asarray(m.points, dtype=float)*1e3
    m["speed"] = np.linalg.norm(m.cell_data["U"], axis=1)*1e3
    return m


cz, cx, cy = cut("cut"), cut("cutX"), cut("cutY")
s = pv.read(os.path.join(d, "zero.vtp"))
s.points = np.asarray(s.points, dtype=float)*1e3
s = s.clean().compute_normals(consistent_normals=True, split_vertices=False)
print("t = %s s, cells of the slices %d %d %d, largest speed %.1f mm/s, interface" % (os.path.basename(d), cz.n_cells, cx.n_cells, cy.n_cells, cz["speed"].max()), np.round(s.bounds, 3))

p = pv.Plotter(off_screen=True, window_size=(2000, 1900), lighting="three lights")
for m, a, x in ((cz, 2, 0.0), (cx, 0, 0.0), (cy, 1, L)):
    m = m.copy(); q = m.points.copy(); q[:, a] = x; m.points = q
    p.add_mesh(m, scalars="speed", cmap=SPEED, clim=(0, VMAX), show_edges=True, edge_color=EDGE, line_width=1.3, lighting=False, show_scalar_bar=False)
    c = s.slice(normal=np.eye(3)[a], origin=(C, C, C)); q = c.points.copy(); q[:, a] = x + (.02 if x == 0 else -.02); c.points = q
    p.add_mesh(c, color=LIQ, line_width=6, lighting=False)
p.add_mesh(s, color=LIQ, smooth_shading=True, specular=.55, specular_power=35, ambient=.22, diffuse=.85)
f, v = np.array((C, C, C - .12)), np.array((1.75, -1.95, 1.25))
p.camera.position = tuple(f + 10*v); p.camera.focal_point = tuple(f); p.camera.up = (0, 0, 1)
p.enable_parallel_projection(); p.camera.parallel_scale = 4.75
p.enable_anti_aliasing("ssaa"); p.set_background("white")
im = p.screenshot(return_img=True); p.close()
nz = np.argwhere((im < 250).any(2)); im = im[nz[:, 0].min():nz[:, 0].max() + 1, nz[:, 1].min():nz[:, 1].max() + 1]

plt.rcParams.update({"font.size": 8.5, "mathtext.fontset": "cm", "font.family": "sans-serif"})
fig = plt.figure(figsize=(7.1, 3.35))
a = fig.add_axes((0.0, .02, .50, .90)); a.imshow(im); a.axis("off")
b = fig.add_axes((.545, .10, .36, .763))
x0, x1, y0, y1 = 3.05, 5.05, 2.55, 4.55
P, sp, U, X = [], [], [], []
fc = cz.regular_faces if cz.is_all_triangles else None
k = 0; F = cz.faces
for i in range(cz.n_cells):
    n = F[k]; q = cz.points[F[k + 1:k + 1 + n], :2]; k += n + 1
    if q[:, 0].max() > x0 and q[:, 0].min() < x1 and q[:, 1].max() > y0 and q[:, 1].min() < y1:
        P.append(q); sp.append(cz["speed"][i]); U.append(cz.cell_data["U"][i][:2]*1e3); X.append(q.mean(0))
b.add_collection(PolyCollection(P, array=np.array(sp), cmap=SPEED, norm=Normalize(0, VMAX), edgecolors=EDGE, linewidths=.35))
X, U = np.array(X), np.array(U)
pts = cz.cell_centers().points[:, :2]
b.tricontour(pts[:, 0], pts[:, 1], cz.cell_data["psi"]*1e3, levels=[-.4, -.2, .2, .4, .6, .8], colors="#5f6b7a", linewidths=.7, linestyles="dashed")
c = s.slice(normal=(0, 0, 1), origin=(C, C, C)); th = np.arctan2(c.points[:, 1] - C, c.points[:, 0] - C); o = np.argsort(th)
b.plot(np.r_[c.points[o, 0], c.points[o[0], 0]], np.r_[c.points[o, 1], c.points[o[0], 1]], color=LIQ, lw=2.2)
g = np.array([[np.argmin((X[:, 0] - u)**2 + (X[:, 1] - w)**2) for u in np.arange(x0 + .09, x1, .17)] for w in np.arange(y0 + .09, y1, .17)]).ravel()
g = np.unique(g); g = g[np.linalg.norm(U[g], axis=1) > 3]
b.quiver(X[g, 0], X[g, 1], U[g, 0], U[g, 1], color=INK, scale=560, width=.0045, headwidth=4, headlength=4.5, headaxislength=4)
b.set(xlim=(x0, x1), ylim=(y0, y1), xticks=(), yticks=(), aspect="equal")
for q in b.spines.values(): q.set_edgecolor("#777")
fig.text(.005, .955, "(a)", fontsize=9.5); fig.text(.545, .905, "(b)", fontsize=9.5)
cb = fig.colorbar(matplotlib.cm.ScalarMappable(Normalize(0, VMAX), SPEED), cax=fig.add_axes((.92, .10, .014, .763)), ticks=(0, 20, 40, 60), extend="max")
cb.set_label("speed (mm/s)", fontsize=8.5); cb.outline.set_linewidth(.5); cb.ax.tick_params(labelsize=8, width=.5)
fig.savefig(out, dpi=300, facecolor="white")
