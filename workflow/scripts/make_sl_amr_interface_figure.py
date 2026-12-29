#!/usr/bin/env python3
"""Interfaces of the shear flow and of the deformation flow (pre-print, fig:interfaces).

    make_sl_amr_interface_figure.py <dir with {shear,deformation}_N{32,64,128}.npz> <out.png>
Columns: the exact interface and the computed interface for three meshes. Two rows per flow: T/2, where the exact interface is the sphere moved
along the characteristics (eq:exact-characteristics, no solver), and T, where it is the initial sphere, coloured by the distance from it,
(|x - x0| - R)/R. The computed level sets come from extract_interface_block.py, key H for the output time nearest to T/2 and key T for T (studies
fgShear, fgDeformation, bit-identical metrics to qvShear, qvDeformation). H lies up to 0.016 from T/2, where the flow stands still: the
length s(t) of the characteristics differs by a factor of at most 1.5e-4. Needs pyvista and matplotlib."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.colors import LinearSegmentedColormap, Normalize

src, out = sys.argv[1:3]
T, R = 3.0, 0.15
DIV = LinearSegmentedColormap.from_list("div", ["#0e3d7e", "#4c98ee", "#9dc8f7", "#efefef", "#f7b5a5", "#dc3c3d", "#7e1717"])


def shear(x):
    X, Y = x[:, 0], x[:, 1]
    r = np.hypot(X - .5, Y - .5)
    return np.c_[np.sin(2*np.pi*Y)*np.sin(np.pi*X)**2, -np.sin(2*np.pi*X)*np.sin(np.pi*Y)**2, (1 - r/.5)**2]


def deformation(x):
    s2, sq = np.sin(2*np.pi*x), np.sin(np.pi*x)**2
    return np.c_[2*sq[:, 0]*s2[:, 1]*s2[:, 2], -s2[:, 0]*sq[:, 1]*s2[:, 2], -s2[:, 0]*s2[:, 1]*sq[:, 2]]


FLOWS = {"shear": (shear, (.35, .75, .25), "shear", .06, (2.2, -2.4, 1.3), (.44, .42, .52), .41), "deformation": (deformation, (.35, .35, .35), "deformation", .30, (2.0, -2.6, 1.2), (.52, .46, .45), .38)}


def shot(mesh, focus, half, view, scalars=None, lim=None, size=(900, 900)):
    p = pv.Plotter(off_screen=True, window_size=size, lighting="three lights")
    kw = dict(smooth_shading=True, specular=.35, specular_power=25, ambient=.18, diffuse=.85)
    if scalars is None:
        p.add_mesh(mesh, color="#4c98ee", **kw)
    else:
        p.add_mesh(mesh, scalars=scalars, cmap=DIV, clim=(-lim, lim), show_scalar_bar=False, **kw)
    d = np.array(view)/np.linalg.norm(view)
    p.camera.position = tuple(np.array(focus) + 6*d)
    p.camera.focal_point = tuple(focus)
    p.camera.up = (0, 0, 1)
    p.enable_parallel_projection()
    p.camera.parallel_scale = half
    p.enable_anti_aliasing("ssaa")
    p.set_background("white")
    im = p.screenshot(return_img=True)
    p.close()
    return im


WIDE = (1200, 960)          # pixels of a panel
fig = plt.figure(figsize=(7.1, 5.4))
gs = fig.add_gridspec(4, 4, left=.04, right=.915, top=.965, bottom=.005, wspace=.02, hspace=.04)
ax = np.array([[fig.add_subplot(gs[i, j]) for j in range(4)] for i in range(4)])


def surface(z, key, N):
    b, lo = z[key], z[key + "_lo"]
    g = pv.ImageData(dimensions=b.shape[::-1], spacing=(1/N,)*3, origin=tuple((lo + .5)/N))
    g["psi"] = b.ravel()
    return g.contour([0.0], scalars="psi").compute_normals(consistent_normals=True, split_vertices=False)


for row, (flow, (v0, x0, label, lim, view, focus, size)) in enumerate(FLOWS.items()):
    sph = pv.Icosphere(radius=R, center=x0, nsub=7)
    x, ds = sph.points.astype(float), (T/np.pi)/200
    for _ in range(200):
        k1 = v0(x); k2 = v0(x + ds/2*k1); k3 = v0(x + ds/2*k2); k4 = v0(x + ds*k3)
        x += ds/6*(k1 + 2*k2 + 2*k3 + k4)
    half = pv.PolyData(x, sph.faces)
    print(flow, "volume of the exact interface at T/2 relative to the sphere: %.5f" % (half.volume/sph.volume), "bounds", np.round(half.bounds, 3))
    sph["d"] = np.zeros(sph.n_points)
    top, low = [shot(half, focus, size, view, size=WIDE)], [shot(sph, x0, 1.42*R, view, scalars="d", lim=lim, size=WIDE)]
    for N in (32, 64, 128):
        z = np.load(os.path.join(src, "%s_N%d.npz" % (flow, N)))
        h, s = surface(z, "H", N), surface(z, "T", N)
        s["d"] = (np.linalg.norm(s.points - np.array(x0), axis=1) - R)/R
        print(flow, N, "T/2: bounds", np.round(h.bounds, 3), "parts", h.connectivity()["RegionId"].max() + 1, "| T: distance from the sphere / R: min %.4f max %.4f, L1 %.4f"
              % (s["d"].min(), s["d"].max(), np.abs(s["d"]).mean()))
        top.append(shot(h, focus, size, view, size=WIDE)); low.append(shot(s, x0, 1.42*R, view, scalars="d", lim=lim, size=WIDE))
    for r, imgs, t in ((2*row, top, "$t = T/2$"), (2*row + 1, low, "$t = T$")):
        for a, im in zip(ax[r], imgs):
            a.imshow(im); a.axis("off")
        b = ax[r, 0].get_position()
        fig.text(.028, .5*(b.y0 + b.y1), label + ", " + t, rotation=90, va="center", ha="center", fontsize=8)
    b = ax[2*row + 1, 3].get_position()
    c = fig.colorbar(matplotlib.cm.ScalarMappable(Normalize(-lim, lim), DIV), cax=fig.add_axes((.922, b.y0 + .1*b.height, .010, .8*b.height)), ticks=(-lim, 0, lim))
    c.ax.tick_params(labelsize=7, length=2, width=.5); c.outline.set_linewidth(.4)
    c.set_label(r"$(\|\mathbf{x} - \mathbf{x}_0\| - R)/R$", fontsize=7, labelpad=1)
for a, t in zip(ax[0], ("exact", "$N = 32$", "$N = 64$", "$N = 128$")):
    a.set_title(t, fontsize=8, pad=3)
fig.savefig(out, dpi=300)
