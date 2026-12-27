#!/usr/bin/env python3
"""Look at the fields of the rising bubble (STATUS.md 11.49 item 90): the plane z = 0 of several runs at given instants.

  plot_slices.py <out.png> <t>[,<t>...] <run dir> [...]

One row per instant, one column per run. Colour: the magnitude of the velocity (one scale per row); thin arrows: the velocity relative to
the mean of the gas; thick line: gas fraction 0.5. The plane is the mean of the two cell layers next to z = 0.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import BasiliskRun, FoamRun  # noqa: E402


def main(out, times, dirs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
    times = [float(t) for t in times.split(",")]
    fig, ax = plt.subplots(len(times), len(dirs), figsize=(3.1*len(dirs) + 0.8, 4.6*len(times)), squeeze=False, layout="constrained")
    data = {}
    for j, d in enumerate(dirs):
        info = json.load(open(os.path.join(d, "run.json")))
        N, dims = int(info["N"]), int(info["dims"])
        run = BasiliskRun(d, N, dims) if info["solver"] == "basilisk" else FoamRun(d, N, dims, info.get("alpha", "alpha.gas"))
        for i, t in enumerate(times):
            k = int(np.argmin(np.abs(np.array(run.times) - t)))
            g, U, _ = run.load(k)
            m = (lambda a: 0.5*(a[N//2 - 1] + a[N//2])) if dims == 3 else (lambda a: a[0])
            w = g.sum()
            data[i, j] = (N, run.times[k], m(g), m(U[0]), m(U[1]), (g*U[1]).sum()/w, info)
    for i in range(len(times)):
        vmax = max(np.hypot(data[i, j][3], data[i, j][4]).max() for j in range(len(dirs)))
        for j in range(len(dirs)):
            N, t, g, u, v, vb, info = data[i, j]
            x, y = (np.arange(N) + 0.5)/N - 0.5, (np.arange(2*N) + 0.5)/N
            p = ax[i, j]
            im = p.pcolormesh(x, y, np.hypot(u, v), cmap=cm, vmin=0, vmax=vmax, rasterized=True)
            s = max(1, N//16)
            p.quiver(x[s//2::s], y[s//2::s], u[s//2::s, s//2::s], (v - vb)[s//2::s, s//2::s], color="#666666", width=0.004, scale=6)
            p.contour(x, y, g, [0.5], colors="#f47230", linewidths=2)
            p.set_aspect("equal")
            p.set_xticks([-0.5, 0, 0.5])
            p.set_title(f"{info['arm']}, N = {N}, t = {t:.2f}", fontsize=10, loc="left")
        fig.colorbar(im, ax=ax[i, :], label="|u|", shrink=0.8)
    fig.savefig(out, dpi=110)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
