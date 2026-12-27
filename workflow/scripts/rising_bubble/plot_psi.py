#!/usr/bin/env python3
"""Where the level set of the rising bubble breaks (STATUS.md 11.49 item 90, hypothesis H4, test c).

  plot_psi.py <out.png> <t>[,<t>...] <run dir>        a run with WRITE_INTERVAL small enough to have psi at the instants

Upper row: |grad psi| (central differences) in the plane z = 0 (mean of the two layers next to it), isolines of psi every 0.05, thick:
psi = 0. Lower row: the vertical velocity relative to the bubble (mean over the gas). Prints for each instant the L2 deviation
of |grad psi| from its start value in shells of |psi| (both sides), to see from which side a defect reaches the interface.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun, foam_values  # noqa: E402


def grad_mag(p, h):
    g = np.gradient(p, h)
    return np.sqrt(sum(a*a for a in g))


def main(out, times, d):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    cm = LinearSegmentedColormap.from_list("div", ["#1757ac", "#6aabf1", "#efefef", "#f79a6a", "#b03a10"])
    info = json.load(open(os.path.join(d, "run.json")))
    N = int(info["N"])
    h = 1.0/N
    run = FoamRun(d, N, 3, "psi")
    times = [float(t) for t in times.split(",")]
    fig, ax = plt.subplots(2, len(times), figsize=(3.0*len(times) + 0.8, 8.2), squeeze=False, layout="constrained")
    x, y = (np.arange(N) + 0.5)*h - 0.5, (np.arange(2*N) + 0.5)*h
    mid = lambda a: 0.5*(a[N//2 - 1] + a[N//2])  # noqa: E731
    p0 = run.load(int(np.argmin(np.abs(np.array(run.times)))))[0]
    print("mean of | |grad psi| - expected | in shells of psi/h (expected: the start value sqrt(1 + 2 psi/R) of the quadratic profile)")
    edges = [-8, -5, -3, -1.5, 0, 1.5, 3, 5, 8]
    print("  t   " + "".join("%12s" % f"{a}..{b}" for a, b in zip(edges, edges[1:])))
    q0 = grad_mag(p0, h)
    order = np.argsort(p0, axis=None)
    ref_p, ref_q = p0.ravel()[order], q0.ravel()[order]
    for j, t in enumerate(times):
        k = int(np.argmin(np.abs(np.array(run.times) - t)))
        psi, U, _ = run.load(k)
        q = grad_mag(psi, h)
        qe = np.interp(psi, ref_p[::7], ref_q[::7])
        print("%5.2f " % run.times[k] + "".join("%12.3f" % np.abs(q - qe)[(psi/h >= a) & (psi/h < b)].mean()
                                                if ((psi/h >= a) & (psi/h < b)).any() else "%12s" % "-" for a, b in zip(edges, edges[1:])))
        al = np.zeros(psi.size)
        for p, a in zip(run.procs, run.addr):
            al[a] = foam_values(os.path.join(p, run.names[k], "alpha.gas"), 1)
        al = al.reshape(psi.shape)
        vb = (al*U[1]).sum()/al.sum()
        im = ax[0, j].pcolormesh(x, y, mid(q/qe), cmap=cm, norm=TwoSlopeNorm(1, 0, 2), rasterized=True)
        ax[0, j].contour(x, y, mid(psi), np.arange(-0.3, 1.0, 0.05), colors="#666666", linewidths=0.6)
        w = mid(U[1]) - vb
        iv = ax[1, j].pcolormesh(x, y, w, cmap=cm, norm=TwoSlopeNorm(0, -0.6, 0.6), rasterized=True)
        for r in (0, 1):
            ax[r, j].contour(x, y, mid(psi), [0], colors="#191919", linewidths=2)
            ax[r, j].set_aspect("equal")
            ax[r, j].set_ylim(0.1, 1.3)
        ax[0, j].set_title("t = %.2f" % run.times[k], fontsize=10, loc="left")
    fig.colorbar(im, ax=ax[0, :], label="|grad psi| / its start value at the same psi")
    fig.colorbar(iv, ax=ax[1, :], label="vertical velocity minus that of the bubble")
    fig.suptitle(f"case {info['case']}, N = {N}, plane z = 0", x=0.01, ha="left")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main(*sys.argv[1:4])
