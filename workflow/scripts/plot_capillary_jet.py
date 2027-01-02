#!/usr/bin/env python3
"""Figures of the capillary breakup of a liquid jet, from the output of capillary_jet_table.py in the case directories.

    plot_capillary_jet.py --out DIR [--name NAME] [--surface CASE] LABEL=CASE [LABEL=CASE ...]

<NAME>_deformation.png   the two panels of Popinet, J. Comput. Phys. 228 (2009), Figure 22: (r_max - r0)/(r0 eps) and
                         (r0 - r_min)/(r0 eps) over t/T, with exp(c t) for the growth rates of Rayleigh and of Weber
<NAME>_volume.png        liquid volume and largest velocity over time (every step, from the solver CSV)
<NAME>_surface.png       the interface psi = 0 at t/T = 0, 11.3, 12.1, 12.3, 13.0, 15.4 for the case of --surface (default: the
                         last one), mirrored to the full jet of one wavelength; linear interpolation in tetrahedra
Runs are drawn in the order given, light to dark blue (coarse to fine): at most 4.
"""
import argparse
import csv
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

BLUES = ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781",
                     "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True})


def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def column(rows, key):
    return np.array([float(r[key]) if r[key] not in ("", None) else np.nan for r in rows])


def deformation(runs, out):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.9))
    for x, key, top, title in ((ax[0], "A_MAX", 100, r"maximum radius, $(r_{max}-r_0)/(r_0\varepsilon)$"),
                               (ax[1], "A_MIN", 60, r"minimum radius, $(r_0-r_{min})/(r_0\varepsilon)$")):
        rows = table(os.path.join(runs[0][1], "jetHistory.csv"))
        s = table(os.path.join(runs[0][1], "jetSummary.csv"))[0]
        t = np.linspace(0, 16, 200)
        for name, style in (("RAYLEIGH", ":"), ("WEBER", "--")):
            x.plot(t, np.exp(float(s[name])*t), style, color=MUTED, lw=1.6, label=name.capitalize())
        x.axvline(12.1, color="#898781", lw=1)
        x.text(12.25, 0.86, "breakup in the paper", fontsize=9, color=MUTED, bbox=dict(facecolor="white", edgecolor="none", pad=1))
        for (label, case), col in zip(runs, BLUES[-len(runs):]):
            rows = table(os.path.join(case, "jetHistory.csv"))
            y = column(rows, key)
            x.plot(column(rows, "T_STAR"), np.where(y > 0, y, np.nan), color=col, lw=2, label=label)
        x.set_yscale("log"); x.set_ylim(0.8, top); x.set_xlim(0, 16)
        x.set_xlabel(r"$t/T_\sigma$"); x.set_title(title, loc="left", fontsize=11.5)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(l), frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(out, dpi=200, facecolor="white"); plt.close(fig)


def volume(runs, out):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.9))
    for (label, case), col in zip(runs, BLUES[-len(runs):]):
        with open(os.path.join(case, "case_params.json")) as fh:
            tok = json.load(fh)["tokens"]
        T = math.sqrt(float(tok["RHO1"])*float(tok["JET_RADIUS"])**3/float(tok["SIGMA"]))
        rows = table(os.path.join(case, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"))
        t, v, u = column(rows, "TIME")/T, column(rows, "phaseVolume"), column(rows, "maxMagU")
        ax[0].plot(t, 100*(v/v[0] - 1), color=col, lw=2, label=label)
        ax[1].plot(t, u*T/float(tok["JET_RADIUS"]), color=col, lw=1.2, label=label)
    ax[0].set_title("change of the liquid volume, %", loc="left", fontsize=11.5)
    ax[1].set_title(r"largest velocity, $u_{max}T_\sigma/r_0$ (both fluids)", loc="left", fontsize=11.5)
    ax[1].set_yscale("log")
    for x in ax:
        x.set_xlabel(r"$t/T_\sigma$"); x.set_xlim(0, 16)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(l), frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(out, dpi=200, facecolor="white"); plt.close(fig)


def zero_surface(f, x, y, z):
    """Triangles of f = 0, f on the nodes [z, y, x] of a regular lattice, by marching tetrahedra (6 per cube)."""
    n = np.signbit(f)
    c = [n[a:n.shape[0] - 1 + a, b:n.shape[1] - 1 + b, d:n.shape[2] - 1 + d] for a in (0, 1) for b in (0, 1) for d in (0, 1)]
    k, j, i = np.nonzero(np.any(c, axis=0) & ~np.all(c, axis=0))
    corner = [(a, b, d) for a in (0, 1) for b in (0, 1) for d in (0, 1)]
    P = np.stack([np.stack([x[i + d], y[j + b], z[k + a]], -1) for a, b, d in corner], 1)
    V = np.stack([f[k + a, j + b, i + d] for a, b, d in corner], 1)
    tris = []
    for tet in ((0, 1, 3, 7), (0, 3, 2, 7), (0, 2, 6, 7), (0, 6, 4, 7), (0, 4, 5, 7), (0, 5, 1, 7)):
        p, v = P[:, tet], V[:, tet]
        order = np.argsort(v, axis=1)
        v = np.take_along_axis(v, order, 1); p = np.take_along_axis(p, order[..., None], 1)
        neg = (v < 0).sum(1)

        def cut(sel, a, b):
            w = (v[sel, a]/(v[sel, a] - v[sel, b]))[:, None]
            return p[sel, a] + w*(p[sel, b] - p[sel, a])
        s = neg == 1
        tris.append(np.stack([cut(s, 0, 1), cut(s, 0, 2), cut(s, 0, 3)], 1))
        s = neg == 3
        tris.append(np.stack([cut(s, 0, 3), cut(s, 1, 3), cut(s, 2, 3)], 1))
        s = neg == 2
        q = [cut(s, 0, 2), cut(s, 0, 3), cut(s, 1, 3), cut(s, 1, 2)]
        tris.append(np.stack([q[0], q[1], q[2]], 1)); tris.append(np.stack([q[0], q[2], q[3]], 1))
    return np.concatenate(tris)


def surface(case, out):
    d = np.load(os.path.join(case, "jetProfiles.npz"))
    fig = plt.figure(figsize=(11, 6.4))
    count = sum(1 for k in d.files if k.endswith("_t"))
    for m in range(count):
        ax = fig.add_subplot(2, 3, m + 1, projection="3d")
        psi, y, x = d[f"snap{m}_psi"], d[f"snap{m}_y"], d["x"]
        if bool(d["quarter"]):
            psi = np.concatenate([psi[::-1], psi]); psi = np.concatenate([psi[:, ::-1], psi], axis=1)
            y = np.concatenate([-y[::-1], y])
        psi = np.concatenate([psi, psi[:, :, ::-1]], axis=2)            # mirrored at x = 1/2, the thick end
        x = np.concatenate([x, 1.0 - x[::-1]])
        tri = zero_surface(psi.astype(float), x, y, y)
        nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
        light = np.array([-0.35, -0.75, 0.56])
        # the two sides of a triangle are not ordered: the side that looks away from the axis
        mid = tri.mean(1); outward = np.sign((nrm[:, 1]*mid[:, 1] + nrm[:, 2]*mid[:, 2]) + 1e-12)
        shade = 0.35 + 0.65*np.clip((nrm*outward[:, None]) @ light, 0, 1)
        col = np.clip(shade[:, None]*np.array([0.45, 0.68, 0.95]) + 0.12*shade[:, None]**6, 0, 1)
        ax.add_collection3d(Poly3DCollection(tri, facecolors=col, edgecolors=col, linewidths=0.15))
        ax.set_xlim(-0.5, 1.5); ax.set_ylim(-0.5, 0.5); ax.set_zlim(-0.5, 0.5)
        ax.set_box_aspect((2, 1, 1), zoom=1.2); ax.view_init(22, -62); ax.set_axis_off()
        ax.set_title(r"$t/T_\sigma$ = %.2f" % float(d[f"snap{m}_t"]), fontsize=11.5, y=0.86)
    fig.subplots_adjust(0, 0, 1, 1, 0, 0); fig.savefig(out, dpi=200, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True); p.add_argument("--name", default="capillaryJet"); p.add_argument("--surface")
    p.add_argument("runs", nargs="+"); a = p.parse_args()
    runs = [tuple(r.split("=", 1)) for r in a.runs]
    if len(runs) > 4:
        raise SystemExit("at most 4 runs in one figure")
    base = os.path.join(a.out, a.name)
    deformation(runs, base + "_deformation.png")
    volume(runs, base + "_volume.png")
    surface(a.surface or runs[-1][1], base + "_surface.png")
