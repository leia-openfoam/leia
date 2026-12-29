#!/usr/bin/env python3
"""The segments of the lines of two runs, and where they part (STATUS 11.49 item 144).

    closest_point_line_paths.py <caseA> <caseB> --n 68 --steps 94,140 [--show 94:1,28] --out <prefix>

For every cell whose point or state differs: the first segment at which the two lines are in
another cell or take another decision, and the largest difference of the inputs (psi, gradient,
Hessian) of the cells visited up to there. A ROOT event has inputs that agree to --tol and a
start of the diverging segment that agrees to --tol h. Writes <prefix>_roots.csv.
"""
import argparse
import csv

import numpy as np

import closest_point_line_events as ev


def segments(case, n, steps):
    s = ev.load(case, "segs", 16)
    s = s[(s[:, 0] >= steps[0]) & (s[:, 0] <= steps[1])]
    c = ev.load(case, "cells", 20)
    one = c[c[:, 0] == 1]
    m = np.full((int(one[:, 1].max()) + 1, int(one[:, 2].max()) + 1), -1)
    m[one[:, 1].astype(int), one[:, 2].astype(int)] = ev.lattice(one[:, 4], one[:, 5], n)
    key = m[s[:, 1].astype(int), s[:, 2].astype(int)]
    order = np.lexsort((s[:, 3], key, s[:, 0]))
    s, key = s[order], key[order]
    out = {}
    idx = np.flatnonzero(np.r_[True, (np.diff(key) != 0) | (np.diff(s[:, 0]) != 0), True])
    for a, b in zip(idx[:-1], idx[1:]):
        out[int(s[a, 0]), int(key[a])] = s[a:b]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--steps", required=True)
    ap.add_argument("--show", default="")
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--out", required=True)
    o = ap.parse_args()
    n, h = o.n, 1/o.n
    steps = [int(q) for q in o.steps.split(",")]
    A, EA, VA = ev.read(o.a, n)
    B, EB, VB = ev.read(o.b, n)
    SA, SB = segments(o.a, n, steps), segments(o.b, n, steps)
    inp = np.maximum(np.abs(A[..., 6] - B[..., 6])/h, np.abs(A[..., 7:9] - B[..., 7:9]).max(-1))
    inp = np.maximum(inp, np.abs(A[..., 9:12] - B[..., 9:12]).max(-1)*h)
    cell = lambda q: ev.lattice(q[4], q[5], n)
    name = lambda k: f"{k % n};{k//n}"
    for sh in filter(None, o.show.split("/")):
        s, ij = sh.split(":")
        i, j = map(int, ij.split(","))
        k = i + n*j
        a, b = SA[int(s), k], SB[int(s), k]
        print(f"step {s} cell ({i},{j}): {len(a)} and {len(b)} segments; end {ev.WHY[int(EA[int(s)-1, k, 4])]} | {ev.WHY[int(EB[int(s)-1, k, 4])]}")
        print(" k  cell A   cell B   (x/h, y/h) A          |xA-xB|/h  offset to the nearest cell face, h   P_A/h     P_B/h     |grad|A  |grad|B  way.way_old  inputs")
        for m in range(max(len(a), len(b))):
            if m >= min(len(a), len(b)):
                q, w = (a, "A") if m < len(a) else (b, "B")
                print(f"{m:3d} only {w} {name(cell(q[m])):7s} ({q[m, 6]/h:.6f},{q[m, 7]/h:.6f}) P/h {q[m, 8]/h:.5f} |grad| {q[m, 9]:.4f} way.way_old {q[m, 12]:.3f}")
                continue
            p, q = a[m], b[m]
            f = [abs(v/h - round(v/h)) for v in p[6:8]]
            print(f"{m:3d} {name(cell(p)):7s} {name(cell(q)):7s} ({p[6]/h:.6f},{p[7]/h:.6f}) {np.hypot(*(p[6:8]-q[6:8]))/h:9.2e}  "
                  f"{f[0]:9.2e} {f[1]:9.2e}  {p[8]/h:11.6f} {q[8]/h:11.6f} {p[9]:8.4f} {q[9]:8.4f} {p[12]:7.3f} {q[12]:7.3f} {inp[int(s)-1, cell(p)]:.0e}")
    rows = []
    for (s, k), a in sorted(SA.items()):
        b = SB[s, k]
        st = A[s-1, k, 14], B[s-1, k, 14]
        d = np.hypot(*(A[s-1, k, 15:17] - B[s-1, k, 15:17]))/h if st == (1, 1) else np.inf if st[0] != st[1] else 0
        if not d > 1e-6:
            continue
        m = 0
        L = min(len(a), len(b))
        while m < L and cell(a[m]) == cell(b[m]):
            m += 1
        worst = max(inp[s-1, cell(q)] for q in a[:m]) if m else 0
        if m == L and len(a) == len(b):
            kind = "same cells"
            gap = np.nan
            off = np.nan
        else:
            kind = "other cell" if m < L else "one line goes on"
            gap = np.hypot(*(a[min(m, L-1), 6:8] - b[min(m, L-1), 6:8]))/h
            off = min(abs(v/h - round(v/h)) for v in a[min(m, L-1), 6:8])
        root = worst <= o.tol and (np.isnan(gap) or gap <= o.tol)
        rows.append([s, k % n, k//n, int(root), kind, m, f"{worst:.1e}", f"{gap:.1e}", f"{off:.1e}", ev.STATE[int(st[0])], ev.STATE[int(st[1])],
                     f"{d:.2e}", f"{np.hypot(VA[s-1, k, 3]-VB[s-1, k, 3], VA[s-1, k, 4]-VB[s-1, k, 4]):.2e}", f"{A[s-1, k, 6]/h:.2f}"])
    with open(o.out + "_roots.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("step i j root kind segment inputs_max gap_h face_offset_h state_A state_B dpoint_h du psi_h".split())
        w.writerows(rows)
    print(len(rows), "events;", sum(r[3] for r in rows), "roots")


if __name__ == "__main__":
    main()
