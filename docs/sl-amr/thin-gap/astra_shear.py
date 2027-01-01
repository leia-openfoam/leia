#!/usr/bin/env python3
"""Locate false liquid in the projection prototype for shear.

Read the raw output of astra.cpp N shear project PREFIX. Compute
the indicator with constant extension on the outer face layer.
"""
import sys

import numpy as np
from astra_graph import indicator


def shape(a):
    return indicator(np.pad(a, 1, mode="edge"), padded=True)[1:-1,1:-1,1:-1]


def inspect(n, prefix):
    for suffix in ("half", "end"):
        exact, projected, mapped, diff = np.fromfile(
            prefix+"-"+suffix+".bin").reshape((4,n,n,n))
        direct = projected+diff
        pair = .5*(direct+mapped)
        truth = shape(exact)
        for tag, a in (("project", projected), ("direct", direct), ("pair", pair), ("mapped", mapped)):
            assert np.isfinite(a).all()
            wrong = (a < 0) & (exact >= 0)
            lost = (a >= 0) & (exact < 0)
            idx = np.array(np.nonzero(wrong))
            wall_distance = np.minimum(idx, n-1-idx)
            w = (wall_distance.min(axis=0) < 2).sum()
            far = (wrong & (exact > 1/n)).sum()
            error = (shape(a)-truth)/(n**3*(4*np.pi/3)*.15**3)
            print(n, suffix, tag, "G/L", wrong.sum(), lost.sum(),
                  "nearWall", w, "outsideBand", far, "shape", round(np.abs(error).sum(),7),
                  "signed", round(error.sum(),7))
        wrong = (projected < 0) & (exact > 1/n)
        print("Outside-band generation by z quartile", np.sum(wrong.reshape(n,n,4,-1),axis=(0,1,3)),
              "negative direct", (wrong & (direct < 0)).sum(),
              "negative mapped", (wrong & (mapped < 0)).sum())


if __name__ == "__main__":
    inspect(int(sys.argv[1]), sys.argv[2])
