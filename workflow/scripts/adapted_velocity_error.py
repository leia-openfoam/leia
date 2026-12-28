#!/usr/bin/env python3
"""Where the velocity error and the error of psi of a translating droplet are, on an adapted mesh, at several times.
usage: adapted_velocity_error.py CASE N L U X0 TIME ...   (module adapted_psi_error.py in the same folder; processor folders, ascii)"""
import sys, os, glob, numpy as np
from multiprocessing import Pool
A = sys.argv[:]; import adapted_psi_error as a
case, N, L, U, X0 = a.case, a.N, a.L, a.U, a.X0; h, R = a.h, a.R
def vec(f):
    b = open(f).read(); i = b.index("internalField"); t = b[i:b.index("boundaryField", i)]
    return np.array(t[t.index("(\n") + 2:t.rindex("\n)")].replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
def one(q): root, t = q; C, s = a.mesh(root, t); return C, s, a.field(f"{root}/{t}/psi"), vec(f"{root}/{t}/U")
if __name__ == "__main__":
    procs = sorted(glob.glob(case + "/processor[0-9]*")); roots = procs if len(procs) > 1 else [case]
    times = [x for x in a.num(roots[0]) if float(x) > 0]
    with Pool(8) as p:
        for T in A[6:]:
            t = min(times, key=lambda x: abs(float(x) - float(T))); q = p.map(one, [(r, t) for r in roots])
            C, s, v, u = [np.concatenate([x[k] for x in q]) for k in range(4)]
            r = C - [X0 + U * float(t), L / 2, L / 2]; e = (v - ((r**2).sum(1) - R * R) / (2 * R)) / h; d = np.abs(np.sqrt((r**2).sum(1)) - R) / h; m = np.linalg.norm(u - [U, 0, 0], axis=1); k = m.argmax()
            col = lambda lo, hi, f: "%.1e" % (np.sqrt((f[(C[:, 0] > L - hi * h) & (C[:, 0] <= L - lo * h)]**2).mean()))
            print("t=%.1f ms cells %d (size>1: %d, at x-max: %d) max|U'| %.2e at %s h, size %.0f, %.1f h from the interface | rms psi error/h: band 3h %.1e, distance to outflow 0-2|2-4|4-8|8-12|12-20 h: %s %s %s %s %s | rms U': 0-4 h %s, band 3h %.1e" % (1e3 * float(t), len(v), (s > 1.5 * h).sum(), ((s > 1.5 * h) & (C[:, 0] > L - 2 * h)).sum(), m[k], np.round(C[k] / h, 1), s[k] / h, d[k], np.sqrt((e[d < 3]**2).mean()), col(0, 2, e), col(2, 4, e), col(4, 8, e), col(8, 12, e), col(12, 20, e), col(0, 4, m), np.sqrt((m[d < 3]**2).mean())), flush=True)
