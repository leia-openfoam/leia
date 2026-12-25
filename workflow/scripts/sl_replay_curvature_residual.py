#!/usr/bin/env python3
"""The grid-scale residual of the two-sided per-cell curvature on stored states of psi (STATUS 11.49 item 67, arms
H4, K0, K1; 2026-12-25). Uniform cubic mesh of n^3 cells in a box of side L, drop centre in the box centre, mode
axis x.

  python3 sl_replay_curvature_residual.py <case> <time> [<time> ...] [--n 80] [--L 0.006] [--R 1e-3] [--elements]

Per time: the cells whose psi changes sign against one of their 26 neighbours; of them the cells that hold their
own closest point (the 27-point anchored quadric of the production fit, python replica curvature_linear_response).
Their curvature at the closest point, kappa R, is fitted with 1, P2(cos), P4(cos); printed are the coefficients,
the rms and the largest size of the residual, and the four worst cells (x/R, distance in cells). --elements adds
the two-sided element quadric (5 x 5 x 5 block) of the same cells. Serial fields (reconstructPar) are read."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

a = sys.argv[1:]
opt = {"n": 80, "L": 0.006, "R": 1e-3}
elements = "--elements" in a
a = [x for x in a if x != "--elements"]
pos = []
i = 0
while i < len(a):
    if a[i].startswith("--"):
        opt[a[i][2:]] = float(a[i + 1]); i += 2
    else:
        pos.append(a[i]); i += 1
case, times = pos[0], pos[1:]
n, L, R = int(opt["n"]), opt["L"], opt["R"]
h = L/n
ax = (np.arange(n) + .5)*h - L/2
X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")

def rd(tn, name):
    txt = open(os.path.join(case, tn, name)).read(); i = txt.index("internalField"); j = txt.index("(", i)
    k = txt.index(")", j)
    return np.array(txt[j + 1:k].split(), float).reshape(n, n, n).transpose(2, 1, 0)

np.seterr(all="ignore")
for tn in times:
    psi = rd(tn, "psi")
    sgn = 1.0 if psi[n//2, n//2, n//2] < 0 else -1.0
    p = sgn*psi
    cut = np.zeros(p.shape, bool)
    c = (slice(3, n - 3),)*3
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            for dk in (-1, 0, 1):
                if di == dj == dk == 0:
                    continue
                q = p[3 + di:n - 3 + di, 3 + dj:n - 3 + dj, 3 + dk:n - 3 + dk]
                cut[c] |= (p[c]*q < 0)
    idx = np.argwhere(cut)
    pc, g, H = clr.fit(p, idx, h); s = clr.foot(pc, g, H)
    k0 = clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)*R
    gm = np.linalg.norm(g, axis=1); dist = pc/np.maximum(gm, 1e-30)/h
    own = np.max(np.abs(s), axis=1) <= 0.5*h*(1 + 1e-9)
    xc = np.stack([X[tuple(idx.T)], Y[tuple(idx.T)], Z[tuple(idx.T)]], 1)
    co = xc[:, 0]/np.linalg.norm(xc, axis=1)
    P2 = 0.5*(3*co*co - 1); P4 = (35*co**4 - 30*co*co + 3)/8
    print("t = %.4f ms: %d cells with a sign change, %d hold their closest point" % (float(tn)*1e3, len(idx), own.sum()))
    kinds = [("per cell", k0)]
    if elements:
        pe, ge, He = clr.fit_elemq(p, idx, h, None, 2, 1.0, 1.0, False); se = clr.foot(pe, ge, He)
        kinds.append(("element quadric", clr.kappa_of(ge + np.einsum("nij,nj->ni", He, se), He)*R))
    for nm, kk in kinds:
        m = own & np.isfinite(kk)
        A = np.stack([np.ones(m.sum()), P2[m], P4[m]], 1)
        cf, *_ = np.linalg.lstsq(A, kk[m], rcond=None)
        res = kk[m] - A @ cf
        print("   %-16s fit %.4f %+.4f P2 %+.4f P4; residual rms %.4f, max %.3f" % (nm, *cf, np.sqrt(np.mean(res**2)), np.abs(res).max()))
        for w in np.argsort(np.abs(res))[::-1][:4]:
            print("      residual %+.3f at x/R (%+.3f %+.3f %+.3f), d/h %+.2f" % (res[w], *(xc[m][w]/R), dist[m][w]))
