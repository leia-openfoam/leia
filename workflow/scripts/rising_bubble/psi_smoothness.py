#!/usr/bin/env python3
"""Smoothness of |grad psi| at the interface of the rising bubble (STATUS.md 11.49 item 97, amendment of 2026-12-27).

  psi_smoothness.py <t>[,<t>...] <run dir>...

Prints per run and instant: the rms over the pairs of face neighbours that are both interface cells (sign change of psi to a face
neighbour) of ln(|grad psi|_c/|grad psi|_n), |grad psi| from central differences; the number of pieces of the gas (face-connected cells
with psi < 0) and the cells in the pieces other than the largest; the smallest and largest |grad psi| in the interface cells.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun  # noqa: E402


def pieces(m):
    """sizes of the face-connected pieces of a mask (union by smallest label, no scipy in the image)"""
    lab = np.where(m, np.arange(1, m.size + 1).reshape(m.shape), 0)
    while True:
        old = lab.copy()
        for ax in range(3):
            for s in (1, -1):
                a, b = [slice(None)]*3, [slice(None)]*3
                a[ax], b[ax] = (slice(1, None), slice(0, -1)) if s == 1 else (slice(0, -1), slice(1, None))
                x, y = lab[tuple(a)], lab[tuple(b)]
                both = (x > 0) & (y > 0)
                x[both] = np.minimum(x[both], y[both])
        if (old == lab).all():
            return np.sort(np.unique(lab[lab > 0], return_counts=True)[1])[::-1]


def main(times, dirs):
    for d in dirs:
        N = int(json.load(open(os.path.join(d, "run.json")))["N"])
        run = FoamRun(d, N, 3, "psi")
        for t in times:
            k = int(np.argmin(np.abs(np.array(run.times) - t)))
            if abs(run.times[k] - t) > 0.06:
                continue
            psi = run.load(k)[0]
            g = np.sqrt(sum(a*a for a in np.gradient(psi, 1.0/N)))
            cut = np.zeros(psi.shape, bool)
            for ax in range(3):
                a, b = [slice(None)]*3, [slice(None)]*3
                a[ax], b[ax] = slice(0, -1), slice(1, None)
                s = np.sign(psi[tuple(a)]) != np.sign(psi[tuple(b)])
                cut[tuple(a)] |= s
                cut[tuple(b)] |= s
            r = []
            for ax in range(3):
                a, b = [slice(None)]*3, [slice(None)]*3
                a[ax], b[ax] = slice(0, -1), slice(1, None)
                p = cut[tuple(a)] & cut[tuple(b)]
                r.append(np.log(g[tuple(a)][p]/g[tuple(b)][p]))
            n = pieces(psi < 0)
            print("%-14s t %.3f  rms ln ratio %.4f  |grad psi| %.3f to %.3f  pieces of gas %d, cells outside the largest %d"
                  % (os.path.basename(d.rstrip("/")), run.times[k], np.sqrt(np.mean(np.concatenate(r)**2)), g[cut].min(), g[cut].max(), n.size, n[1:].sum()))


if __name__ == "__main__":
    main([float(x) for x in sys.argv[1].split(",")], sys.argv[2:])
