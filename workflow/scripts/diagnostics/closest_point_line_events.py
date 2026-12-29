#!/usr/bin/env python3
"""Where two runs with the closest-point trace separate (STATUS 11.49 item 144).

Reads the binary rows that diagnostics/closest_point_line_decisions.patch writes
(<case>/diag/<name>.{cells,ends,vel}.<rank>) for two runs on the same n x n mesh and
matches the cells by their lattice index.

    closest_point_line_events.py <caseA> <caseB> --n 68 --out <prefix>

Writes <prefix>_steps.csv (one row per step: differences of psi, gradient, Hessian, point,
velocity; counts of events) and <prefix>_events.csv (every cell with another state, or a
point more than --jump h away, up to --last steps after the first event). No L_inf error norm:
the largest DIFFERENCE between two runs is a locator here, not an error.
"""
import argparse
import csv
import glob
import os

import numpy as np

STATE = ["on way", "found", "beyond", "patch", "critical", "no fit", "too long", "trapped"]
WHY = {0: "", 1: "gradient vanishes at a step", 2: "box of a minimum", 3: "gradient vanishes inside a step",
       4: "turn back, |psi| did not fall", 5: "found by change of sign", 6: "found by the last step",
       7: "gradient vanishes at the end", 8: "last correction too large", 9: "patch"}
C = dict(step=0, rank=1, cell=2, time=3, x=4, y=5, psi=6, gx=7, gy=8, hxx=9, hxy=10, hyy=11, order=12, sink=13,
         state=14, px=15, py=16, nx=17, ny=18, proc=19)


def load(case, kind, w):
    fs = sorted(glob.glob(os.path.join(case, "diag", f"*.{kind}.*")))
    return np.concatenate([np.fromfile(f).reshape(-1, w) for f in fs])


def lattice(x, y, n):
    return np.rint(x*n - 0.5).astype(int) + n*np.rint(y*n - 0.5).astype(int)


def read(case, n):
    """Arrays [step, lattice cell, column]; the end row gets the columns of its line."""
    c, e, v = load(case, "cells", 20), load(case, "ends", 14), load(case, "vel", 13)
    ns = int(c[:, 0].max())
    key = lattice(c[:, 4], c[:, 5], n)
    st = c[:, 0].astype(int) - 1
    A = np.full((ns, n*n, 20), np.nan)
    A[st, key] = c
    nr, nc = int(c[:, 1].max()) + 1, int(c[:, 2].max()) + 1
    m = np.full((nr, nc), -1)
    one = c[c[:, 0] == 1]
    m[one[:, 1].astype(int), one[:, 2].astype(int)] = lattice(one[:, 4], one[:, 5], n)
    E = np.full((ns, n*n, 14), np.nan)
    E[e[:, 0].astype(int) - 1, m[e[:, 1].astype(int), e[:, 2].astype(int)]] = e
    V = np.full((ns, n*n, 13), np.nan)
    V[v[:, 0].astype(int) - 1, lattice(v[:, 1], v[:, 2], n)] = v
    assert not np.isnan(A).any() and not np.isnan(E).any() and not np.isnan(V).any()
    return A, E, V


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--jump", type=float, default=1e-6)
    ap.add_argument("--last", type=int, default=20)
    ap.add_argument("--out", required=True)
    o = ap.parse_args()
    n, h = o.n, 1/o.n
    A, EA, VA = read(o.a, n)
    B, EB, VB = read(o.b, n)
    dt = np.abs(A[:, 0, 3] - B[:, 0, 3]).max()
    order_same = np.array_equal(A[0, :, 1:3], B[0, :, 1:3])
    print(f"largest difference of the times {dt:.1e}; same cell numbers in both runs: {order_same}")
    fa, fb = A[..., 14] == 1, B[..., 14] == 1
    dpsi = np.abs(A[..., 6] - B[..., 6])/h
    dg = np.hypot(A[..., 7] - B[..., 7], A[..., 8] - B[..., 8])
    dH = np.abs(A[..., 9:12] - B[..., 9:12]).max(-1)*h
    dx = np.where(fa & fb, np.hypot(A[..., 15] - B[..., 15], A[..., 16] - B[..., 16]), 0)/h
    du = np.hypot(VA[..., 3] - VB[..., 3], VA[..., 4] - VB[..., 4])
    dist = np.where(fa, np.hypot(A[..., 15] - A[..., 4], A[..., 16] - A[..., 5])/h, np.inf)
    # distance of every cell to the zero level: the nearest cell with a sign change, in cells
    other = A[..., 14] != B[..., 14]
    jump = fa & fb & (dx > o.jump)
    ev = other | jump
    iface = np.zeros_like(fa)
    P = A[..., 6].reshape(-1, n, n)
    I = iface.reshape(-1, n, n)
    sx, sy = P[:, :, 1:]*P[:, :, :-1] <= 0, P[:, 1:, :]*P[:, :-1, :] <= 0
    I[:, :, 1:] |= sx; I[:, :, :-1] |= sx; I[:, 1:, :] |= sy; I[:, :-1, :] |= sy
    iface = I.reshape(iface.shape)
    X = np.stack([A[0, :, 4], A[0, :, 5]], -1)/h
    first = np.argmax(ev.any(1)) if ev.any() else None
    with open(o.out + "_steps.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("step time dpsi_h dgrad dhess_h dpoint_h_continuous du other_state jumps cells_dpsi_1e-10 min_dist_h_dpsi_1e-10 dpsi_h_interface".split())
        for s in range(A.shape[0]):
            big = dpsi[s] > 1e-10
            xi = X[iface[s]]
            md = min((np.hypot(*(xi - p).T).min() for p in X[big]), default=np.inf)
            w.writerow([s + 1, f"{A[s, 0, 3]:.6f}"] + [f"{q:.2e}" for q in (dpsi[s].max(), dg[s].max(), dH[s].max(),
                       np.where(jump[s], 0, dx[s]).max(), du[s].max())] + [int(other[s].sum()), int(jump[s].sum()), int(big.sum()),
                       f"{md:.1f}", f"{dpsi[s][iface[s]].max():.2e}"])
    if first is None:
        print("no event")
        return
    print("first event: step", first + 1)
    with open(o.out + "_events.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("step i j psi_h dist_interface_cells at_proc_B state_A why_A state_B why_B steps_A steps_B length_h_A length_h_B "
                   "endcell_A endcell_B dpoint_h du_new u dpsi_h dgrad_rel dhess_h grad".split())
        for s in range(first, min(first + o.last, A.shape[0])):
            xi = X[iface[s]]
            for k in np.nonzero(ev[s])[0]:
                a, b, ea, eb = A[s, k], B[s, k], EA[s, k], EB[s, k]
                ij = lambda e: "%d;%d" % (round(e[5]*n - .5), round(e[6]*n - .5))
                w.writerow([s + 1, k % n, k//n, f"{a[6]/h:.3f}", f"{np.hypot(*(xi - X[k]).T).min():.1f}", int(b[19]), STATE[int(a[14])],
                            WHY[int(ea[4])], STATE[int(b[14])], WHY[int(eb[4])], int(ea[9]), int(eb[9]), f"{ea[10]/h:.3f}",
                            f"{eb[10]/h:.3f}", ij(ea), ij(eb), f"{dx[s, k]:.2e}", f"{du[s, k]:.2e}",
                            f"{np.hypot(VA[s, k, 3], VA[s, k, 4]):.2e}", f"{dpsi[s, k]:.1e}",
                            f"{dg[s, k]/np.hypot(a[7], a[8]):.1e}", f"{dH[s, k]:.1e}", f"{np.hypot(a[7], a[8]):.2e}"])


if __name__ == "__main__":
    main()
