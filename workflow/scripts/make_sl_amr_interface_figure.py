#!/usr/bin/env python3
"""Interfaces of the shear flow and of the deformation flow (pre-print, fig:interfaces).

    make_sl_amr_interface_figure.py <dir with {shear,deformation}_N{32,64,128}.npz> <out.png>
Columns: the initial sphere, the EXACT interface at T/2 (the sphere moved along the characteristics, eq:exact-characteristics, no solver), and
the computed interface at T for three meshes, coloured by its distance from the initial sphere, (|x - x0| - R)/R. The computed level set at T
comes from extract_interface_block.py (studies qvShear, qvDeformation). The computed fields at T/2 were not kept. Needs pyvista and matplotlib."""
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
DIV = LinearSegmentedColormap.from_list("div", ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f7b5a5", "#dc3c3d", "#7e1717"])


def shear(x):
    X, Y = x[:, 0], x[:, 1]
    r = np.hypot(X - .5, Y - .5)
    return np.c_[np.sin(2*np.pi*Y)*np.sin(np.pi*X)**2, -np.sin(2*np.pi*X)*np.sin(np.pi*Y)**2, (1 - r/.5)**2]


def deformation(x):
    s2, sq = np.sin(2*np.pi*x), np.sin(np.pi*x)**2
    return np.c_[2*sq[:, 0]*s2[:, 1]*s2[:, 2], -s2[:, 0]*sq[:, 1]*s2[:, 2], -s2[:, 0]*s2[:, 1]*sq[:, 2]]


FLOWS = {"shear": (shear, (.35, .75, .25), "shear flow", .06, (2.2, -2.4, 1.3)), "deformation": (deformation, (.35, .35, .35), "deformation flow", .30, (2.0, -2.6, 1.2))}


def shot(mesh, focus, half, view, box=False, scalars=None, lim=None):
    p = pv.Plotter(off_screen=True, window_size=(900, 900), lighting="three lights")
    kw = dict(smooth_shading=True, specular=.35, specular_power=25, ambient=.18, diffuse=.85)
    if scalars is None:
        p.add_mesh(mesh, color="#6aabf1", **kw)
    else:
        p.add_mesh(mesh, scalars=scalars, cmap=DIV, clim=(-lim, lim), show_scalar_bar=False, **kw)
    if box:
        p.add_mesh(pv.Box((0, 1, 0, 1, 0, 1)).extract_all_edges(), color="#8a8a8a", line_width=2.5)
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


fig, ax = plt.subplots(2, 5, figsize=(7.1, 3.15))
for row, (flow, (v0, x0, label, lim, view)) in enumerate(FLOWS.items()):
    sph = pv.Icosphere(radius=R, center=x0, nsub=7)
    x, ds = sph.points.astype(float), (T/np.pi)/200
    imgs = [shot(sph, (.5, .5, .5), .86, view, box=True)]
    for _ in range(200):
        k1 = v0(x); k2 = v0(x + ds/2*k1); k3 = v0(x + ds/2*k2); k4 = v0(x + ds*k3)
        x += ds/6*(k1 + 2*k2 + 2*k3 + k4)
    half = pv.PolyData(x, sph.faces)
    print(flow, "volume of the exact interface at T/2 relative to the sphere: %.5f" % (half.volume/sph.volume), "bounds", np.round(half.bounds, 3))
    imgs.append(shot(half, (.5, .5, .5), .86, view, box=True))
    for N in (32, 64, 128):
        z = np.load(os.path.join(src, "%s_N%d.npz" % (flow, N)))
        b, lo = z["T"], z["T_lo"]
        g = pv.ImageData(dimensions=b.shape[::-1], spacing=(1/N,)*3, origin=tuple((lo + .5)/N))
        g["psi"] = b.ravel()
        s = g.contour([0.0], scalars="psi")
        s["d"] = (np.linalg.norm(s.points - np.array(x0), axis=1) - R)/R
        s = s.compute_normals(consistent_normals=True, split_vertices=False)
        print(flow, N, "distance from the sphere / R: min %.4f max %.4f, L1 %.4f" % (s["d"].min(), s["d"].max(), np.abs(s["d"]).mean()))
        imgs.append(shot(s, x0, 1.45*R, view, scalars="d", lim=lim))
    for a, im in zip(ax[row], imgs):
        a.imshow(im); a.axis("off")
    ax[row, 0].text(-.06, .5, label, rotation=90, transform=ax[row, 0].transAxes, va="center", ha="center", fontsize=8)
for a, t in zip(ax[0], ("$t = 0$", "$t = T/2$, exact", "$t = T$, $N = 32$", "$t = T$, $N = 64$", "$t = T$, $N = 128$")):
    a.set_title(t, fontsize=8, pad=2)
fig.subplots_adjust(left=.035, right=.905, top=.94, bottom=.01, wspace=.02, hspace=.03)
for row, (_, _, _, lim, _) in enumerate(FLOWS.values()):
    b = ax[row, 4].get_position()
    c = fig.colorbar(matplotlib.cm.ScalarMappable(Normalize(-lim, lim), DIV), cax=fig.add_axes((.915, b.y0 + .1*b.height, .010, .8*b.height)), ticks=(-lim, 0, lim))
    c.ax.tick_params(labelsize=7, length=2, width=.5); c.outline.set_linewidth(.4)
    c.set_label(r"$(\|\mathbf{x} - \mathbf{x}_0\| - R)/R$", fontsize=7, labelpad=1)
fig.savefig(out, dpi=300)
