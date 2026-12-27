#!/usr/bin/env python3
"""Residual of the delivered face curvature by polar bin, and the pole columns (STATUS 11.49 item 82): pole_curvature_residual.py <case> <t ms>,..."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from interface_flux_mismatch import labels, body, patches, patch_values, basis
from multiprocessing import Pool
case = sys.argv[1]; T = [float(x)*1e-3 for x in sys.argv[2].split(",")]; n = 80; h = 7.5e-5; R = 1e-3
pr = [d for d in os.listdir(case) if d.startswith("processor")]; own = labels(case + "/constant/polyMesh/owner"); nei = labels(case + "/constant/polyMesh/neighbour"); nI = len(nei); o = own[:nI]; dd = nei - o
def vec(p):
    t = open(p).read(); i = t.index("internalField"); s = t.index("(", t.index("\n", i)) + 1; return np.array(t[s:t.index("\n)\n", s)].replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
def one(tw):
    ts = [t for t in os.listdir(f"{case}/{pr[0]}") if t[0].isdigit() and float(t) > 0 and os.path.exists(f"{case}/{pr[0]}/{t}/kappaStableFootFace")]; t = min(ts, key=lambda x: abs(float(x) - tw))
    al = np.zeros(n**3); ps = np.zeros(n**3); U = np.zeros((n**3, 3)); K = np.zeros(nI); F = np.zeros(nI)
    for p in pr:
        b = f"{case}/{p}/constant/polyMesh/"; c = labels(b + "cellProcAddressing"); fa = labels(b + "faceProcAddressing"); pat = patches(b + "boundary"); v, _ = body(f"{case}/{p}/{t}/alpha.water"); al[c] = v; v, _ = body(f"{case}/{p}/{t}/psi"); ps[c] = v; U[c] = vec(f"{case}/{p}/{t}/U")
        for nm, A in (("kappaStableFootFace", K), ("phi", F)):
            v, tx = body(f"{case}/{p}/{t}/{nm}"); q = np.zeros(len(fa)); q[:pat[0][2]] = v
            for a, nf, sf in pat: q[sf:sf + nf] = patch_values(tx, a, nf)
            m = np.abs(fa) - 1 < nI; K[np.abs(fa[m]) - 1] = q[m] if A is K else K[np.abs(fa[m]) - 1]
            if A is F: F[np.abs(fa[m]) - 1] = q[m]*np.sign(fa[m])
    X = lambda c: np.stack([c % n, c//n % n, c//n**2], 1); xf = (X(o) + .5 + .5*np.stack([dd == 1, dd == n, dd == n*n], 1))*h - n*h/2
    da = al[nei] - al[o]; s = np.abs(da) > 1e-9; r = np.linalg.norm(xf, axis=1); B = basis(xf[s]/r[s][:, None])[:, :3]; w = np.sqrt(np.abs(da[s])); k = -K[s]*R if np.median(K[s]) < 0 else K[s]*R
    res = k - B @ np.linalg.lstsq(B*w[:, None], k*w, rcond=None)[0]; P = np.abs(xf[s][:, 0])/r[s]; W = np.abs(da[s]); L = [f"t={float(t)*1e3:.3f} ms: residual of kappa_f R (force weight) by |x|/r: " + " ".join("%.1f-%.1f:%.4f" % (a, b, np.sqrt((W*res**2)[(P >= a) & (P < b)].sum()/W[(P >= a) & (P < b)].sum())) for a, b in ((0, .3), (.3, .6), (.6, .9), (.9, .97), (.97, 1.01)))]
    i0 = n//2 + 14; f = lambda a: a.reshape(n, n, n)          # z, y, x
    for (y, z) in ((40, 40), (41, 41), (41, 42), (42, 42)):
        row = ["y,z=%d,%d" % (y - 40, z - 40)]
        for i in range(i0 - 2, i0 + 3):
            c = i + n*y + n*n*z; fx = np.where((o == c) & (dd == 1))[0][0]; row.append("[i%d a %.3f d %+.2f ux %+.4f kx %.3f]" % (i - 40, al[c], ps[c]/np.linalg.norm([ps[c + 1] - ps[c - 1], ps[c + n] - ps[c - n], ps[c + n*n] - ps[c - n*n]])*2, U[c, 0], abs(K[fx])*R))
        L.append("   " + " ".join(row))
    return "\n".join(L)
with Pool(len(T)) as p: print("\n".join(p.map(one, T)))
