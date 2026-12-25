#!/usr/bin/env python3
"""The difference of psi of two runs in the 3 x 3 x 3 block around one cell (STATUS 11.49 item 68, 2026-12-25).
Uniform mesh of n^3 cells in a box of side L, serial fields at the same time name in both cases.

  python3 sl_psi_compare_block.py <case A> <case B> <time> <x,y,z in units of R> [--n 80] [--L 0.006] [--R 1e-3]

Printed per cell of the block: the lattice offset, the distance d of the cell from the interface in cells (case A,
production fit, liquid negative), (psi_A - psi_B)/(|g| h) x 1e3 (the difference of the level-set position in 1e-3
cells), and the same difference of every lattice layer of the block summed in the three directions."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

a = sys.argv[1:]
opt = {"n": 80, "L": 0.006, "R": 1e-3}
pos = []
i = 0
while i < len(a):
    if a[i].startswith("--"):
        opt[a[i][2:]] = float(a[i + 1]); i += 2
    else:
        pos.append(a[i]); i += 1
A, B, tn, xs = pos
n, L, R = int(opt["n"]), opt["L"], opt["R"]
h = L/n

def rd(case):
    txt = open(os.path.join(case, tn, "psi")).read(); i = txt.index("internalField"); j = txt.index("(", i)
    k = txt.index("\n)\n", j)
    p = np.array(txt[j + 1:k].split(), float).reshape(n, n, n).transpose(2, 1, 0)
    return p if p[n//2, n//2, n//2] < 0 else -p

pa, pb = rd(A), rd(B)
c = np.array([int(np.floor((float(v)*R + L/2)/h)) for v in xs.split(",")])
off = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
idx = c[None] + off
pc, g, H = clr.fit(pa, idx, h)
gm = np.linalg.norm(g, axis=1)
d = pc/gm/h
dp = (pa[tuple(idx.T)] - pb[tuple(idx.T)])/gm/h*1e3
print("cell %s, t = %s; columns: offset, d (cells), difference (1e-3 cells)" % (c, tn))
for k in np.argsort(d):
    print("  %+d %+d %+d   d %+.2f   %+8.3f" % (*off[k], d[k], dp[k]))
print("mean difference of the liquid cells (d < 0): %+.3f, of the gas cells: %+.3f; the centre cell: %+.3f" %
      (dp[d < 0].mean(), dp[d >= 0].mean(), dp[13]))
