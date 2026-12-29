#!/usr/bin/env python3
"""Reduce the fields of the 3D rising bubble to the data of the figure of the pre-print (fig:bubble, make_sl_amr_bubble_figure.py).

    extract_bubble_slices.py <out.npz> <N> <foam|basilisk> <run dir> [--psi]
For the snapshots nearest to t = 0, 1, 2, 3 (index q): t<q> the time, g<q> the volume fraction of the gas, u<q> and v<q> the horizontal and the
vertical velocity in the middle plane z = 0, the mean of the two cell layers next to it, as [y, x]. With --psi also psi<q>, the level set in the block
of cells around the interface [z, y, x], and lo<q>, the first cell (x, y, z) of the block. Single precision. The runs are only read."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import BasiliskRun, FoamRun, foam_values  # noqa: E402

out, N, kind, d = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
run = FoamRun(d, N, 3) if kind == "foam" else BasiliskRun(d, N, 3)
data = {"N": N}
for q in range(4):
    i = int(np.argmin(np.abs(np.array(run.times) - q)))
    if abs(run.times[i] - q) > .06:
        print("no snapshot near t =", q, "(last %.4f)" % run.times[-1]); continue
    g, U, _ = run.load(i)
    mid = lambda a: a[N//2 - 1:N//2 + 1].mean(0).astype(np.float32)
    data.update({"t%d" % q: run.times[i], "g%d" % q: mid(g), "u%d" % q: mid(U[0]), "v%d" % q: mid(U[1])})
    print("t %.6f gas volume %.6f rise %.5f center %.5f" % (run.times[i], g.sum()/N**3, (g*U[1]).sum()/g.sum(),
          (g*((np.arange(2*N) + .5)/N)[None, :, None]).sum()/g.sum()))
    if "--psi" in sys.argv:
        p = np.zeros(g.size)
        for r, a in zip(run.procs, run.addr):
            p[a] = foam_values(os.path.join(r, run.names[i], "psi"), 1)
        p = p.reshape(g.shape)
        ix = np.nonzero((g > 1e-6) & (g < 1 - 1e-6))
        lo = [max(0, int(j.min()) - 3) for j in ix]; hi = [min(n, int(j.max()) + 4) for j, n in zip(ix, g.shape)]
        data["psi%d" % q], data["lo%d" % q] = p[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]].astype(np.float32), np.array(lo[::-1])
np.savez_compressed(out, **data)
