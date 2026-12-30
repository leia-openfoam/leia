#!/usr/bin/env python3
"""sheet_slices.py CASE TIME OUT.png: where the computed level set of a reversed prescribed flow has the wrong sign.

Reads CASE/TIME/psi (uniform cubes, serial field) and the exact field of sl_exact_field.py on the same cell centres.
Prints: the cells with psi < 0 that the exact field does not have (spurious) and the reverse (lost); the spurious
cells by their distance to the exact liquid in cells (1, 2, 3, more; face, edge and corner neighbours count as 1) and
by whether they touch the computed liquid that overlaps the exact liquid; the share of the spurious cells that are a
local minimum of psi along one mesh direction with a positive value on both sides further out (a separate layer).
Draws three slices y = const through the thin sheet: the zero contour of the computed psi, of the exact psi on the
same cells and of the exact psi on 4 times the cells, on the map of psi_computed - psi_exact. Diagnostic only."""
import sys, os, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E
case, t, out = sys.argv[1].rstrip("/"), sys.argv[2], sys.argv[3]
fs = open(f"{case}/system/fvSolution").read(); c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float); R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
T = float(re.search(r"^endTime\s+([0-9.eE+-]+)\s*;", open(f"{case}/system/controlDict").read(), re.M).group(1))
psi = G.read_scalar(f"{case}/{t}/psi"); N = round(psi.size**(1/3)); psi = psi.reshape(N, N, N); tf = float(t)
pe = E.exact_field(N, tf, T, E.v0_deformation, "quadraticSphere", c, R, 0.005); pf = E.exact_field(4*N, tf, T, E.v0_deformation, "quadraticSphere", c, R, 0.005)
liq, le = psi < 0, pe < 0; spur, lost = liq & ~le, ~liq & le
def dil(m):
    o = m.copy()
    for ax in range(3):
        o = o | np.roll(o, 1, ax) | np.roll(o, -1, ax)
    return o
print(f"N {N}, t {tf}: exact liquid cells {le.sum()}, computed {liq.sum()} (ratio {liq.sum()/le.sum():.3f}); spurious {spur.sum()}, lost {lost.sum()}")
d = le.copy(); left = spur.copy(); hist = []
for k in range(1, 4): d = dil(d); hist.append((left & d).sum()); left &= ~d
print(f"spurious cells at the distance 1, 2, 3, more cells from the exact liquid: {hist[0]}, {hist[1]}, {hist[2]}, {left.sum()}")
core = liq & le; grow = core.copy()
for _ in range(64):
    g = dil(grow) & liq
    if (g == grow).all(): break
    grow = g
print(f"spurious cells connected to computed liquid that overlaps the exact liquid: {(spur & grow).sum()}, not connected: {(spur & ~grow).sum()}")
sep = np.zeros_like(spur)
for ax in range(3):
    for sgn in (1, -1):                                     # a positive cell between this cell and the exact liquid within 3 cells along the axis
        gap = np.zeros_like(spur); seen_pos = np.zeros_like(spur)
        for k in range(1, 4):
            nb = np.roll(psi, -sgn*k, ax); nbe = np.roll(le, -sgn*k, ax); gap |= seen_pos & nbe & (np.roll(liq, -sgn*k, ax)); seen_pos |= nb > 0
        sep |= gap & spur
print(f"spurious cells with a positive cell between them and computed liquid on the exact liquid, along a mesh direction, within 3 cells: {sep.sum()}")
gx = np.gradient(psi); gm = np.sqrt(sum(g*g for g in gx)); r = (-psi/np.maximum(gm, 1e-300))[spur]
print("depth of the spurious cells, -psi / (|grad psi| h): quartiles " + " ".join(f"{q:.2f}" for q in np.percentile(r, (25, 50, 75, 95))) + f"; the exact psi in these cells, quartiles: " + " ".join(f"{q:.3g}" for q in np.percentile(pe[spur], (25, 50, 75, 95))) + f"; the computed psi: " + " ".join(f"{q:.3g}" for q in np.percentile(psi[spur], (5, 25, 50, 75))))
js = np.argsort(-(spur.sum(axis=(0, 2))))[:3]; x = (np.arange(N) + .5)/N; xf = (np.arange(4*N) + .5)/(4*N)
fig, axs = plt.subplots(1, 3, figsize=(16.5, 5.8), dpi=95)
for a, j in zip(axs, sorted(js)):
    dd = psi[:, j, :] - pe[:, j, :]; v = np.percentile(abs(dd), 98)
    im = a.pcolormesh(x, x, dd, cmap="RdBu_r", vmin=-v, vmax=v, shading="nearest")
    a.contour(xf, xf, pf[:, min(4*j + 2, 4*N - 1), :], [0], colors="k", linewidths=1.6); a.contour(x, x, pe[:, j, :], [0], colors="k", linewidths=1.0, linestyles="dotted")
    a.contour(x, x, psi[:, j, :], [0], colors="#f47230", linewidths=1.8)
    ii = np.argwhere(spur[:, j, :] | lost[:, j, :]); lo = np.maximum(ii.min(0) - 6, 0); hi = np.minimum(ii.max(0) + 6, N - 1)
    a.set_xlim(x[lo[1]], x[hi[1]]); a.set_ylim(x[lo[0]], x[hi[0]]); a.set_aspect("equal"); a.set_xticks(np.arange(0, 1.0001, 1/N), minor=True); a.set_yticks(np.arange(0, 1.0001, 1/N), minor=True); a.grid(which="minor", color="0.75", linewidth=0.3)
    a.set_xlabel("x"); a.set_ylabel("z"); a.set_title(f"y = {x[j]:.3f}", fontsize=13); fig.colorbar(im, ax=a, shrink=0.75, label="psi computed - psi exact")
fig.suptitle(f"N = {N}, t = {tf:.2f}: zero set of the computed psi (orange), of the exact psi on {4*N} cells (black) and on {N} cells (dotted); the fine lines are the cells", fontsize=13)
fig.tight_layout(); fig.savefig(out); print("written", out)
