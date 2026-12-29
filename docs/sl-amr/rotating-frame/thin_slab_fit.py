#!/usr/bin/env python3
"""thin_slab_fit.py: the quadratic least-squares fit on a sheet between two planes (STATUS 11.49 item 170). Cell size 1, cell centres on integers."""
import numpy as np, itertools
from scipy.ndimage import correlate
O = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)                       # 26 neighbours (x, y, z)
B = lambda z: np.stack([z[..., 0], z[..., 1], z[..., 2], z[..., 0]**2, z[..., 1]**2, z[..., 2]**2, z[..., 0]*z[..., 1], z[..., 1]*z[..., 2], z[..., 0]*z[..., 2]], -1)
def fitmatrix(p):
    w = (O**2).sum(1)**(-p/2); b = B(O); return np.linalg.solve(b.T@(w[:, None]*b), b.T*w)                 # 9 x 26, from the differences to the centre value
M = 16; ax = np.arange(-M, M + 1); X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).astype(float)
m = 10; sub = (np.arange(m) + .5)/m - .5; Z = np.stack(np.meshgrid(sub, sub, sub, indexing="ij"), -1).reshape(-1, 3); BZ = B(Z)
def tangent(n):
    e = np.array([0., 1, 0]) if abs(n[1]) < .9 else np.array([0., 0, 1]); t = e - (e@n)*n; return t/np.linalg.norm(t)
def profile(kind, w, gamma):
    a = w/2
    return {"parabola": lambda s, t: s*s - a*a, "distance": lambda s, t: abs(s) - a, "compressed": lambda s, t: s*s*np.exp(-2*gamma*t)/(a*a) - 1}[kind]
def cut(q, a, b, c):                                                                                       # share of the unit cube with q + a x + b y + c z < 0
    mm = np.stack([abs(a), abs(b), abs(c)]) + 1e-14; L = mm.sum(0); e = L/2 - q; mm = np.maximum(mm, 1e-6*L); L = mm.sum(0); ee = np.clip(e, 0, L); s = 0
    for k in range(8):
        g = ee.copy(); n = 0
        for j in range(3):
            if k >> j & 1: g = g - mm[j]; n += 1
        s = s + (-1)**n*np.where(g > 0, g, 0)**3
    return np.clip(s/(6*mm[0]*mm[1]*mm[2]), 0, 1)
def measure(F, exact, centre, C, n, a):                                                                    # errors in the cells within a + 2 of the mid-plane and within 4 of its normal through centre
    # CORRECTED 2026-12-30 (STATUS 11.49 item 173): the region was the ball of radius 2.5 about centre, which does not hold the cells at the two planes for w >= 3
    dd = X - centre; sn = dd@n; idx = np.argwhere((abs(sn) <= a + 2) & ((dd**2).sum(-1) - sn**2 <= 16)); idx = idx[(idx.min(1) >= 2) & (idx.max(1) <= 2*M - 2)]
    i, j, k = idx.T; d = np.stack([F[i + int(o[0]), j + int(o[1]), k + int(o[2])] for o in O], 1) - F[i, j, k][:, None]
    ph = F[i, j, k][:, None] + (d@C.T)@BZ.T; pe = exact(X[i, j, k][:, None, :] + Z[None]); ih, ie = ph < 0, pe < 0; V = ie.mean()
    q = F[i, j, k]; nb = [F[i - 1, j, k], F[i + 1, j, k], F[i, j - 1, k], F[i, j + 1, k], F[i, j, k - 1], F[i, j, k + 1]]
    mixed = np.any([q*v <= 0 for v in nb], 0); al = np.where(mixed, cut((q + sum(nb))/7, (nb[1] - nb[0])/2, (nb[3] - nb[2])/2, (nb[5] - nb[4])/2), q < 0); ae = ie.mean(1)
    return (ih != ie).mean()/V, (ih.mean() - V)/V, abs(al - ae).sum()/ae.sum()
NS = [np.array(n, float)/np.linalg.norm(n) for n in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3))]
def run(kind, w, gamma=0., p=2, travel=0, nb=8, co=.3):
    C = fitmatrix(p); out = []
    for n in NS:
        t = tangent(n); f = profile(kind, w, gamma)
        for b in (np.arange(nb) + .5)/nb:
            K = int(round(travel/co)); v = co*n; p0 = b*n - K*v/2
            ex = lambda x, pp: f((x - pp)@n, (x - pp)@t); F = ex(X, p0)
            if K:
                z = -v; kn = BZ[:0]; kk = B(z[None])[0]@C; ker = np.zeros((3, 3, 3)); ker[1, 1, 1] = 1 - kk.sum()
                for o, g in zip(O, kk): ker[int(o[0]) + 1, int(o[1]) + 1, int(o[2]) + 1] = g
                edge = np.ones(F.shape, bool); edge[2:-2, 2:-2, 2:-2] = False
                for q in range(1, K + 1): F = correlate(F, ker, mode="nearest"); F[edge] = ex(X, p0 + q*v)[edge]
            pe = p0 + K*v; out.append(measure(F, lambda x: ex(x, pe), pe, C, n, w/2))
    return np.mean(out, 0), np.array(out)
W = (.5, 1, 1.5, 2, 3, 4, 6); pr = lambda v: " ".join(f"{x:9.4f}" for x in v)
print("thickness w (cells)            " + pr(W))
print("STATIC, weights 1/d^2: shape error of the zero set of the fit | signed volume error | error of the volume fractions from one plane for each cell")
for kind, g in (("parabola", 0), ("distance", 0), ("compressed", .05), ("compressed", .1), ("compressed", .2)):
    r = [run(kind, w, g)[0] for w in W]; lab = f"{kind} {g if g else ''}"
    print(f"{lab:18s} shape      {pr([x[0] for x in r])}\n{'':18s} volume     {pr([x[1] for x in r])}\n{'':18s} fractions  {pr([x[2] for x in r])}")
r = [run("parabola", w)[1][:, 0].max() for w in W]; print("parabola, largest shape error of all directions and positions: %.2e" % max(r))
r = [run("distance", w)[1][:8] for w in W]; print(f"{'distance, n along x':18s} volume     {pr([x[:, 1].mean() for x in r])}")
print("STATIC, compressed, gamma 0.1: shape error for the fit weights 1/d^p")
for p in (2, 4, 8): print(f"  p = {p}                        {pr([run('compressed', w, .1, p)[0][0] for w in W])}")
print("STATIC, distance: shape error for the fit weights 1/d^p")
for p in (2, 4, 8): print(f"  p = {p}                        {pr([run('distance', w, 0, p)[0][0] for w in W])}")
for travel in (4, 16):
    print(f"TRANSPORT along n, Courant number 0.3, {travel} cells, weights 1/d^2: shape error | signed volume error")
    for kind, g, p in (("parabola", 0, 2), ("distance", 0, 2), ("compressed", .05, 2), ("compressed", .1, 2), ("compressed", .1, 8)):
        r = [run(kind, w, g, p, travel, nb=2)[0] for w in W]; lab = f"{kind} {g if g else ''}" + (f" p={p}" if p != 2 else "")
        print(f"{lab:18s} shape      {pr([x[0] for x in r])}\n{'':18s} volume     {pr([x[1] for x in r])}")
# the transported parabola as a field: the sub-points of the measure can lie exactly on the zero set, where round-off decides the sign
C = fitmatrix(2); n = NS[0]; v = .3*n; z = -v; kk = B(z[None])[0]@C; ker = np.zeros((3, 3, 3)); ker[1, 1, 1] = 1 - kk.sum()
for o, g in zip(O, kk): ker[int(o[0]) + 1, int(o[1]) + 1, int(o[2]) + 1] = g
f = profile("parabola", .5, 0); ex = lambda x, pp: f((x - pp)@n, 0); F = ex(X, .25*n); edge = np.ones(F.shape, bool); edge[2:-2, 2:-2, 2:-2] = False
for q in range(1, 54): F = correlate(F, ker, mode="nearest"); F[edge] = ex(X, .25*n + q*v)[edge]
print("parabola, w = 0.5, 53 steps: largest error of the cell values %.1e (values up to %.0f)" % (abs(F - ex(X, .25*n + 53*v)).max(), abs(F).max()))
