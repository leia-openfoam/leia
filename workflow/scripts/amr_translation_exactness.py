#!/usr/bin/env python3
"""Where and when does an adapted run lose the exact psi of a translated quadratic sphere?

    amr_translation_exactness.py <case> [--T 1.9] [--top 6]

The case is `3Dtranslation` with the quadratic sphere (centre 0.5 0.5 0.5, radius 0.15) and the
velocity (1 0 0) cos(pi t/T), with psi, C and V written at every step by function objects (the
processor directories are read, nothing is reconstructed). The exact field is
psi(x, t) = psi_0(x - s(t) e_x), s(t) = (T/pi) sin(pi t/T). The quadratic fit, the merge map and the
prolongation of `quadraticFit` are exact for a quadratic; the remaining error of a run without
coarsening is the time error of the foot (the velocity varies in time). STATUS 11.47 U15.

Per written time: the largest |psi_h - psi_e| over all cells and per refinement level, the cell
where it sits (level, centre, distance to the exact interface, whether the cell is NEW at this
write: its centre and level were not present at the previous write), and the number of cells
above 10 times the largest error of the finest cells.
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformation_event_fields import read_list  # noqa: E402

C0 = np.array([0.5, 0.5, 0.5])
R0 = 0.15


def read_scalar(path, n):
    txt = open(path, errors="replace").read(4096)
    m = re.search(r"internalField\s+uniform\s+([^;\s]+)\s*;", txt)
    if m:
        return np.full(n, float(m.group(1)))
    return read_list(path)


def proc_dirs(case):
    return sorted((os.path.join(case, d) for d in os.listdir(case) if d.startswith("processor")),
                  key=lambda p: int(p.rsplit("processor", 1)[1]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--T", type=float, default=1.9)
    ap.add_argument("--top", type=int, default=6)
    ap.add_argument("--every", type=int, default=1, help="print every n-th write (all are scanned)")
    ap.add_argument("--near", type=float, default=0.05, help="|r - R| below this: near the interface")
    ap.add_argument("--wall", type=float, default=0.2, help="distance to the box walls above this: interior")
    ap.add_argument("--near-only", action="store_true", help="print only the near / interior lines")
    a = ap.parse_args()
    procs = proc_dirs(a.case)
    times = []
    for d in os.listdir(procs[0]):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and all(os.path.exists(os.path.join(procs[0], d, f)) for f in ("psi", "C", "V")):
            times.append((t, d))
    times.sort()
    n0 = int(re.search(r'"N_CELLS": "(\d+)"', open(os.path.join(a.case, "case_params.json")).read()).group(1))
    h0 = 1.0/n0
    prev = None
    worst = (0, None)
    for k, (t, d) in enumerate(times):
        psi, C, V = [], [], []
        for p in procs:
            psi.append(read_list(os.path.join(p, d, "psi")))
            C.append(read_list(os.path.join(p, d, "C"), vector=True))
            V.append(read_scalar(os.path.join(p, d, "V"), len(psi[-1])))
        psi = np.concatenate(psi); C = np.concatenate(C); V = np.concatenate(V)
        h = np.cbrt(V)
        lev = np.rint(np.log2(h0/h)).astype(int)
        s = (a.T/np.pi)*np.sin(np.pi*t/a.T)
        X = C - np.array([s, 0, 0]) - C0
        r = np.linalg.norm(X, axis=1)
        pe = (r*r - R0*R0)/(2*R0)
        e = psi - pe
        key = np.round(C/h[:, None]*2).astype(np.int64)
        keys = set(map(tuple, np.c_[key, lev]))
        new = np.zeros(len(psi), bool)
        if prev is not None:
            new = np.array([kk not in prev for kk in map(tuple, np.c_[key, lev])])
        prev = keys
        L = lev.max()
        efine = np.abs(e[lev == L]).max() if (lev == L).any() else 0.0
        big = np.abs(e) > 10*efine
        i = int(np.argmax(np.abs(e)))
        if np.abs(e[i]) > worst[0]:
            worst = (np.abs(e[i]), t)
        # the domain is the box [0, 2] x [0, 1] x [0, 1]
        dwall = np.minimum.reduce([C[:, 0], 2 - C[:, 0], C[:, 1], 1 - C[:, 1], C[:, 2], 1 - C[:, 2]])
        near = np.abs(r - R0) < a.near
        inner = dwall > a.wall
        if k % a.every == 0 or k == len(times) - 1:
            jn = np.where(near)[0]
            jn = jn[np.argmax(np.abs(e[jn]))] if len(jn) else -1
            ji = np.where(inner)[0]
            ji = ji[np.argmax(np.abs(e[ji]))]
            print("t %.5f s %.4f: near the interface (|r - R| < %.2f) max |e| %.3e at (%.3f %.3f %.3f) level %d wall distance %.3f; "
                  "away from the walls (> %.2f) max |e| %.3e at (%.3f %.3f %.3f) level %d r - R %.3f; overall max %.3e at wall distance %.3f"
                  % (t, s, a.near, np.abs(e[jn]), C[jn, 0], C[jn, 1], C[jn, 2], lev[jn], dwall[jn], a.wall,
                     np.abs(e[ji]), C[ji, 0], C[ji, 1], C[ji, 2], lev[ji], r[ji] - R0, np.abs(e[i]), dwall[i]))
        if a.near_only:
            continue
        if k % a.every == 0 or k == len(times) - 1 or big.sum() > 0 and k % max(1, a.every//4) == 0:
            per = " ".join("L%d %.2e" % (l, np.abs(e[lev == l]).max()) for l in range(L + 1) if (lev == l).any())
            print("t %.5f s %.4f: max |e| %.3e (%s); cells > 10x finest max: %d (new %d); argmax level %d at (%.3f %.3f %.3f), r - R %.4f, new %s, psi %.4e"
                  % (t, s, np.abs(e[i]), per, big.sum(), (big & new).sum(), lev[i], C[i, 0], C[i, 1], C[i, 2], r[i] - R0, bool(new[i]), psi[i]))
    print("largest |e| over the run %.3e at t %.5f" % worst)


if __name__ == "__main__":
    main()
