#!/usr/bin/env python3
"""STATUS 11.49 item 64: the power of the curvature error on the recorded face flux, integrated between two zero
crossings of the shape amplitude. Input: the POWER lines of `side_scaled_fit_test.py --phi`, the budget CSV of the
run (TIME, Ek) and its kappaError.csv (TIME, PerrFace, the post-processor's value for the solver's own curvature).
rate = -int P dt/(4 int E_k dt) in 1/s; positive = a sink.
Usage: curvature_error_power_eval.py power.txt keBudget.csv kappaError.csv t0 t1"""
import sys, csv, numpy as np
pw, bud, ker, t0, t1 = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
rows = {}
for l in open(pw):
    if l.startswith("POWER"):
        f = l.split(); rows.setdefault(f[2], []).append((float(f[1]), float(f[4]), float(f[6]), float(f[8]), float(f[10]), float(f[14])))
b = list(csv.DictReader(open(bud))); tb = np.array([float(r["TIME"]) for r in b]); ek = np.array([float(r["Ek"]) for r in b])
k = list(csv.DictReader(open(ker))); tk = np.array([float(r["TIME"]) for r in k]); pk = np.array([float(r["PerrFace"]) for r in k])
tr = lambda t, y: np.sum(.5*(y[1:] + y[:-1])*np.diff(t))
m = (tb >= t0 - 1e-9) & (tb <= t1 + 1e-9); E = tr(tb[m], ek[m])
mk = (tk >= t0 - 1e-9) & (tk <= t1 + 1e-9); Wk = tr(tk[mk], pk[mk])
print("window %.4f to %.4f ms, %d budget rows, int E_k dt = %.4e J s" % (t0*1e3, t1*1e3, m.sum(), E))
print("post-processor (solver's face curvature): int PerrFace dt = %+.4e J, rate %+.2f 1/s" % (Wk, -Wk/(4*E)))
ac = np.array(sorted(rows["cell"])); mc = (ac[:, 0] >= t0 - 1e-9) & (ac[:, 0] <= t1 + 1e-9)
sgn = np.sign(tr(ac[mc, 0], ac[mc, 1])*Wk)
print("sign of the python sum against the post-processor: %+d; python per cell over post-processor: %.3f" % (sgn, sgn*tr(ac[mc, 0], ac[mc, 1])/Wk))
print("%-6s %5s %12s %10s %12s %10s %10s %10s" % ("kind", "rows", "int Perr dt", "rate 1/s", "smooth part", "rate 1/s", "rest rate", "rough rms"))
for kind, a in rows.items():
    a = np.array(sorted(a)); mm = (a[:, 0] >= t0 - 1e-9) & (a[:, 0] <= t1 + 1e-9)
    W = sgn*tr(a[mm, 0], a[mm, 1]); Ws = sgn*tr(a[mm, 0], a[mm, 3])
    print("%-6s %5d %+12.4e %+10.2f %+12.4e %+10.2f %+10.2f %10.4f" % (kind, mm.sum(), W, -W/(4*E), Ws, -Ws/(4*E), -(W - Ws)/(4*E), a[mm, 4].mean()))
print("exact curvature (fitted ellipsoid) on the recorded flux: int Pex dt = %+.4e J, rate %+.2f 1/s" % (sgn*tr(ac[mc, 0], ac[mc, 2]), -sgn*tr(ac[mc, 0], ac[mc, 2])/(4*E)))
