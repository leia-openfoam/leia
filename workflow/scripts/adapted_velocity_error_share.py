#!/usr/bin/env python3
"""Which cells hold the L2 velocity error of a translating droplet on an adapted mesh: shares of the volume-weighted sum of |U'|^2.
usage: where_u.py CASE N L U X0 TIME ...   (module adapted_velocity_error.py in the same folder)"""
import glob, sys, numpy as np
from multiprocessing import Pool
import adapted_velocity_error as v
a = v.a; h, R = a.h, a.R
if __name__ == "__main__":
    pr = sorted(glob.glob(v.case + "/processor[0-9]*")); roots = pr if len(pr) > 1 else [v.case]; times = [x for x in a.num(roots[0]) if float(x) > 0]
    with Pool(6) as p:
        for T in v.A[6:]:
            t = min(times, key=lambda x: abs(float(x) - float(T))); q = p.map(v.one, [(r, t) for r in roots]); C, s, psi, u = [np.concatenate([x[k] for x in q]) for k in range(4)]
            d = u - [v.U, 0, 0]; V = s**3; e = V * (d**2).sum(1); E = e.sum(); r = C - [v.X0 + v.U * float(t), v.L / 2, v.L / 2]; rr = np.sqrt((r**2).sum(1)); dist = (rr - R) / h; mean = (V[:, None] * d)[dist > 0].sum(0) / V[dist > 0].sum(); mi = (V[:, None] * d)[dist < 0].sum(0) / V[dist < 0].sum()
            sh = lambda m: "%.0f" % (100 * e[m].sum() / E); far = dist > 8; lay = lambda lo, hi: (C[:, 0] / h > lo) & (C[:, 0] / h <= hi) & far
            print("t %.1f L2 %.2e | liquid %s, gas 0-4 h %s, 4-8 h %s, beyond 8 h %s %% | beyond: coarse cells %s, fine %s; x 0-8 h %s, last 8 h %s %% | mean U' gas %s, liquid %s | gas rms fine %.1e coarse %.1e"
                  % (1e3 * float(t), np.sqrt(E / V.sum()), sh(dist < 0), sh((dist >= 0) & (dist < 4)), sh((dist >= 4) & (dist < 8)), sh(far), sh(far & (s > 1.5 * h)), sh(far & (s < 1.5 * h)), sh(lay(0, 8)), sh(lay(a.N - 8, a.N)),
                     np.array2string(mean, precision=1), np.array2string(mi, precision=1), np.sqrt((d[(dist > 0) & (s < 1.5 * h)]**2).sum(1).mean()), np.sqrt((d[(dist > 0) & (s > 1.5 * h)]**2).sum(1).mean() if (s > 1.5 * h).any() else 0)), flush=True)
