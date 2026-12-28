#!/usr/bin/env python3
"""Where the fitted gradient makes volume, and which other gradient does not (STATUS 11.49 item 122, exploratory, no solver run).
  volume_fit_error.py <run dir> <time> [<time> ...]
Rates of the volume of the trilinear psi in % of the initial volume per unit of time, under the written Uext:
  true     the body moves with Uext: psi at x - e Uext(x) for every sub-point (trilinear psi and Uext)
  others   psi_t = -Uext.g at the cell centres, with g from: central (6 neighbours); fit (26 neighbours, weights 1/|d|^2); fit4 (weights 1/|d|^4);
           sheet (the fit over the neighbours on the same side of a kink: neighbour n is left out if its own central gradient points against that of the cell, g_n.g_c < 0);
           best7, best27 (the polynomial with the smallest misfit among the cell and its 6 face or 26 point neighbours, its gradient at the cell centre g_n + H_n (x_c - x_n):
           exact for a quadratic, no parameter); upw7 (the same among the cell and the face neighbours on the upstream side, Uext.o < 0);
           comp (component-wise: per axis the one-sided second-order difference with the smaller second difference, ENO-2)
fit - true split by the misfit r of the quadratic polynomial (weighted rms over the 26 neighbours, in cells, divided by |g|): r < 0.003, 0.003-0.03, > 0.03, with the shares of the area."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun
from volume_source import read
from volume_flux_split import subs
from volume_step_replay import O, A, SUB, M, fit
D = sys.argv[1]; N = int(D.split("N")[-1].split("/")[0][:2]); run = FoamRun(D, N, 3); f = 100. / (.0654498 * N**3)
print("==", D.split("/")[-2])
for t in map(float, sys.argv[2:]):
    K = [k for k in range(len(run.times)) if os.path.exists(os.path.join(run.procs[0], run.names[k], "Uext"))]; k = min(K, key=lambda k: abs(run.times[k] - t))
    psi = read(run, k, "psi", 1)[..., 0] * N; u = read(run, k, "Uext", 3)[..., ::-1] * N; gc = np.stack(np.gradient(psi), -1); gn = np.maximum(np.linalg.norm(gc, axis=-1), .2)
    near = np.argwhere(np.abs(psi) < 2.5 * gn); e = .1 / np.abs(u).max(); w = 1. / M; base = [(subs(psi[..., None], near, d)[:, 0], subs(gn[..., None], near, d)[:, 0] * w) for d in SUB]
    H = lambda p, q: np.clip(.5 - p / q, 0, 1)
    def rate(g):
        a = -(u * g).sum(-1)[..., None]; r = 0
        for d, (p, q) in zip(SUB, base): v = subs(a, near, d)[:, 0]; r = r + H(p + e * v, q) - H(p - e * v, q)
        return r / (2 * e * M**3)
    tr = 0
    for d, (p, q) in zip(SUB, base): v = subs(u, near, d); tr = tr + H(subs(psi[..., None], near, d - e * v)[:, 0], q) - H(subs(psi[..., None], near, d + e * v)[:, 0], q)
    tr = tr / (2 * e * M**3)
    c = fit(psi); q = np.pad(psi, 1, mode="edge"); qg = np.pad(gc, ((1, 1),) * 3 + ((0, 0),), mode="edge"); nb = lambda F, o: F[tuple(slice(1 + o[a], F.shape[a] - 1 + o[a]) for a in range(3))]; W = 1. / (O**2).sum(1)
    res = sum(W[i] * (nb(q, o) - psi - np.tensordot(A[i], c, 1))**2 for i, o in enumerate(O)); res = np.sqrt(res / W.sum()) / gn
    I = tuple(near.T); dp = np.stack([nb(q, o)[I] - psi[I] for o in O], 1); same = np.stack([(nb(qg, o)[I] * gc[I]).sum(1) > 0 for o in O], 1)
    def lsq(w):
        X = np.einsum("ni,ij,ik->njk", w, A, A); b = np.einsum("ni,ij,ni->nj", w, A, dp); ok = np.linalg.cond(X) < 1e8; s = np.zeros((len(near), 9)); s[ok] = np.linalg.solve(X[ok], b[ok][..., None])[..., 0]; g = gc.copy(); G = g[I]; G[ok] = s[ok, :3]; g[I] = G; return g, (~ok).sum()
    g4 = lsq(np.tile(W**2, (len(near), 1)))[0]; gs, bad = lsq(W * same)
    eno = np.zeros_like(gc); P = np.pad(psi, 2, mode="edge")
    for a in range(3):
        z = [P[tuple(slice(2 + (j if b == a else 0), P.shape[b] - 2 + (j if b == a else 0)) for b in range(3))] for j in (-2, -1, 0, 1, 2)]; dm, d0, dq = z[0] - 2*z[1] + z[2], z[1] - 2*z[2] + z[3], z[2] - 2*z[3] + z[4]
        mm = lambda x, y: np.where(np.abs(x) < np.abs(y), x, y); left = z[2] - z[1] + .5 * mm(dm, d0); right = z[3] - z[2] - .5 * mm(d0, dq); eno[..., a] = np.where(u[..., a] > 0, left, right)
    G0 = np.stack(c[:3], -1); Hs = np.stack([np.stack([c[3], c[6], c[7]], -1), np.stack([c[6], c[4], c[8]], -1), np.stack([c[7], c[8], c[5]], -1)], -2)
    pd = lambda F: np.pad(F, ((1, 1),) * 3 + ((0, 0),) * (F.ndim - 3), mode="edge"); rp, Gp, Hp = pd(res), pd(G0), pd(Hs)
    def best(cand, up=False):
        b, g = res.copy(), G0.copy()
        for o in cand:
            m = nb(rp, o) < b
            if up: m &= (u * o).sum(-1) < 0
            g[m] = (nb(Gp, o) - np.einsum("...ij,j->...i", nb(Hp, o), o.astype(float)))[m]; b[m] = nb(rp, o)[m]
        return g
    face = O[(O**2).sum(1) == 1]
    R = {"best7": rate(best(face)), "best27": rate(best(O)), "upw7": rate(best(face, True)), "central": rate(gc), "fit": rate(np.stack(c[:3], -1)), "fit4": rate(g4), "sheet": rate(gs), "eno": rate(eno)}
    ar = np.abs(sum(H(p - .1, q) - H(p + .1, q) for p, q in base)); r = res[I]; cl = [r < .003, (r >= .003) & (r < .03), r >= .03]; ex = R["fit"] - tr
    print("t %.2f true %+.2f | %s | fit - true by misfit: %s (area %s) | cells without a sheet fit %d" % (run.times[k], f * tr.sum(), "  ".join("%s %+.2f" % (n, f * v.sum()) for n, v in R.items()),
          " ".join("%+.2f" % (f * ex[m].sum()) for m in cl), " ".join("%.0f%%" % (100 * ar[m].sum() / ar.sum()) for m in cl), bad), flush=True)
