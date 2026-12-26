#!/usr/bin/env python3
"""Read-out of the seed runs on the sphere at rest (STATUS 11.49 item 78, 2026-12-26; pre-registered there: R1, R2).
  python3 sphere_seed_eval.py <name>=<case dir> ...     decomposed uniform 80^3 cases with psi every 20 steps
Per state, over the cells that hold their own closest point (per-cell quadric): X = rms of the radius about its mean (cells),
K = rms of kappa R about its mean, both also as the part that keeps the pattern of the first state (corr with state 1, on
1500 directions). lambda = slope of ln(rms) from 5 ms to the end (1/s). E = kinetic energy from the solver CSV (J)."""
import csv, os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr
from interface_flux_mismatch import labels, body, to_dirs
n = int(os.environ.get("SEED_N", 80)); h = 7.5e-5; L = n*h; R = 1e-3; ax = (np.arange(n) + .5)*h - L/2; DT = 20*7.05443e-6

def one(a):
    case, t, procs = a; p = np.zeros(n**3)
    for q in procs:
        v, _ = body(f"{case}/{q}/{t}/psi"); p[labels(f"{case}/{q}/constant/polyMesh/cellProcAddressing")] = v
    p = p.reshape(n, n, n).transpose(2, 1, 0); g = np.sqrt(sum(x*x for x in np.gradient(p, h)))
    idx = np.argwhere(np.abs(p) < h*g); idx = idx[((idx > 2) & (idx < n - 3)).all(1)]
    pc, G, H = clr.fit(p, idx, h); s = clr.foot(pc, G, H); own = np.abs(s).max(1) <= .5*h*(1 + 1e-9)
    x = np.stack([ax[idx[:, d]] for d in range(3)], 1)[own] + s[own]
    k = clr.kappa_of(G + np.einsum("nij,nj->ni", H, s), H)[own]*R; r = np.linalg.norm(x, axis=1)/h
    D = to_dirs(x, np.stack([r, k], 1), h); return float(t), r.std(), k.std(), D - D.mean(0)

for arg in sys.argv[1:]:
    nm, case = arg.split("=", 1); procs = sorted([d for d in os.listdir(case) if d.startswith("processor")], key=lambda s: int(s[9:]))
    ts = [t for t in os.listdir(f"{case}/{procs[0]}") if t[0].isdigit() and float(t) > 0 and all(os.path.exists(f"{case}/{q}/{t}/psi") for q in procs)]
    ts = sorted([t for t in ts if abs(float(t)/DT - round(float(t)/DT)) < 1e-2], key=float)[:-1]
    with Pool(8) as pool: res = pool.map(one, [(case, t, procs) for t in ts])
    rows = [r for r in csv.reader(open(f"{case}/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"))]; hd = rows[0]; it, ie, iu = hd.index("TIME"), hd.index("kineticEnergy"), hd.index("maxMagU")
    rows = [r for r in rows[1:] if len(r) == len(hd) and r[ie]]; T = np.array([float(r[it]) for r in rows]); E = np.array([float(r[ie]) for r in rows]); U = np.array([float(r[iu]) for r in rows])
    t = np.array([r[0] for r in res]); X = np.array([r[1] for r in res]); K = np.array([r[2] for r in res]); D = np.stack([r[3] for r in res])
    co = lambda a, b: (a*b).sum()/max(np.sqrt((a*a).sum()*(b*b).sum()), 1e-300)
    print(f"== {nm}: {len(T)} steps, largest E {E.max():.3e} J at {T[E.argmax()]*1e3:.3f} ms, largest max|U| {U.max():.3e} m/s")
    print("t(ms)  X(1e-3 cells)  K(1e-3)  corr(X,X1) corr(K,K1)  E(J)  max|U|(m/s)")
    step = max(len(t)//14, 1)
    for i in sorted(set(list(range(0, min(3, len(t)))) + list(range(0, len(t), step)) + [len(t) - 1])):
        j = np.argmin(np.abs(T - t[i])); print("%6.3f %.4f %.4f %+.2f %+.2f %.3e %.3e" % (t[i]*1e3, 1e3*X[i], 1e3*K[i], co(D[i, :, 0], D[0, :, 0]), co(D[i, :, 1], D[0, :, 1]), E[j], U[j]))
    w = (t > .5e-3) & (t < 4.3e-3)        # item 79: the short window of the small box
    if w.sum() > 5: print("SHORT %-8s lambda 0.5 to %.2f ms: X %+.0f, K %+.0f, E/2 %+.0f 1/s; last/first K %.2f" % (nm, t[w][-1]*1e3, np.polyfit(t[w], np.log(X[w]), 1)[0], np.polyfit(t[w], np.log(K[w]), 1)[0],
        np.polyfit(T[(T > .5e-3) & (T < 4.3e-3)], np.log(E[(T > .5e-3) & (T < 4.3e-3)]), 1)[0]/2, K[w][-1]/K[w][0]))
    m = t > 5e-3
    if m.sum() > 5: print("lambda from 5 ms: X %+.0f, K %+.0f, E/2 %+.0f 1/s" % (np.polyfit(t[m], np.log(X[m]), 1)[0], np.polyfit(t[m], np.log(K[m]), 1)[0], np.polyfit(T[T > 5e-3], np.log(E[T > 5e-3]), 1)[0]/2))
