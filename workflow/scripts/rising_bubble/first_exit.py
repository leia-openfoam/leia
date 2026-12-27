#!/usr/bin/env python3
"""Where |grad psi| at the interface of the rising bubble leaves [lo, hi] first (STATUS.md 11.49 items 90 and 95).

  first_exit.py <lo> <hi> <run dir>...       runs with psi written often (WRITE_INTERVAL)

For every written time: the cells with a sign change of psi to a face neighbour, and one more layer of face neighbours,
whose |grad psi| (central differences) is outside [lo, hi], split by side (gas psi < 0, liquid) and by place: top (polar angle about the
bubble centroid below 60 degrees from the vertical), rim (60 to 130), bottom (above 130). Also the smallest and largest value.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun  # noqa: E402


def main(lo, hi, dirs):
    for d in dirs:
        N = int(json.load(open(os.path.join(d, "run.json")))["N"])
        h = 1.0/N
        run = FoamRun(d, N, 3, "psi")
        c = np.meshgrid(*[(np.arange(n) + 0.5)*h for n in (N, 2*N, N)], indexing="ij")
        print("==", os.path.basename(d.rstrip("/")))
        for k, t in enumerate(run.times):
            psi = run.load(k)[0]            # axes (z, y, x)
            g = np.sqrt(sum(a*a for a in np.gradient(psi, h)))
            near = np.zeros(psi.shape, bool)
            for ax in range(3):
                s = np.diff(np.sign(psi), axis=ax) != 0
                a, b = [slice(None)]*3, [slice(None)]*3
                a[ax], b[ax] = slice(0, -1), slice(1, None)
                near[tuple(a)] |= s
                near[tuple(b)] |= s
            grown = near.copy()             # and one layer of face neighbours (not a |psi| criterion: a ring of large |grad psi|
            for ax in range(3):             # far from the interface would pass it)
                a, b = [slice(None)]*3, [slice(None)]*3
                a[ax], b[ax] = slice(0, -1), slice(1, None)
                grown[tuple(a)] |= near[tuple(b)]
                grown[tuple(b)] |= near[tuple(a)]
            near = grown
            z, y, x = c
            gas = psi < 0
            m = [q[gas].mean() for q in (x, y, z)]
            r = np.sqrt((x - m[0])**2 + (y - m[1])**2 + (z - m[2])**2)
            ang = np.degrees(np.arccos(np.clip((y - m[1])/np.maximum(r, 1e-12), -1, 1)))
            bad = near & ((g < lo) | (g > hi))
            out = []
            for name, w in (("top", ang < 60), ("rim", (ang >= 60) & (ang < 130)), ("bottom", ang >= 130)):
                out.append("%s gas %d liq %d" % (name, (bad & w & gas).sum(), (bad & w & ~gas).sum()))
            print("t %.3f  min %.3f max %.3f  outside %d of %d:  %s" % (t, g[near].min(), g[near].max(), bad.sum(), near.sum(), ";  ".join(out)))


if __name__ == "__main__":
    main(float(sys.argv[1]), float(sys.argv[2]), sys.argv[3:])
