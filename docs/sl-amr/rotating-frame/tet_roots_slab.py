#!/usr/bin/env python3
"""tet_roots_slab.py: volume fractions of a parabola sheet between two planes from the roots of the quadric (STATUS 11.49 item 175).

Question of the supervisor, 2026-12-30: do the roots of the level-set function, computed by Newton from the linearly
interpolated roots, remove the volume loss of item 174? numpy, cell size 1, no solver. psi = s^2 - a^2 (the quadratic fit
reproduces it, item 171 S1, so the quadric of every cell is the exact psi). The ensemble and the measures E, dV of item 173.
Arms, one volume fraction for each cell:
  mean      the solver: one plane, offset = mean of the cell and its 6 face neighbours, band signChange (item 174)
  tetLinear the 24 tetrahedra of the cube (cell centre, face centre, two corners), psi of the quadric at the 4 vertices,
            the roots on the edges by linear interpolation (the Detrixhe-Aslam formula with the vertex values of the quadric)
  tetRoots  the same tetrahedra, the root on every edge with a sign change is the root of the quadric on that edge
            (closed form of the 1D quadratic = the limit of the Newton iteration from the linear root)
  footPlane one plane for each cell: the tangent plane of the zero set at the closest point to the cell centre
Volume of a cut tetrahedron from the root parameters t (share of the edge from the first vertex): one vertex inside:
t1 t2 t3; three inside: 1 - t1 t2 t3; two inside: the wedge between the two vertices and the 4 roots, as 3 tetrahedra,
the mean of the two diagonals of the root quadrilateral."""
import numpy as np, itertools
def cut(q, a, b, c):                                    # share of the unit cube with q + a x + b y + c z < 0 (thin_slab_fit.py)
    mm = np.stack([abs(a), abs(b), abs(c)]) + 1e-14; L = mm.sum(0); e = L/2 - q; mm = np.maximum(mm, 1e-6*L); L = mm.sum(0); ee = np.clip(e, 0, L); s = 0
    for k in range(8):
        g = ee.copy(); n = 0
        for j in range(3):
            if k >> j & 1: g = g - mm[j]; n += 1
        s = s + (-1)**n*np.where(g > 0, g, 0)**3
    return np.clip(s/(6*mm[0]*mm[1]*mm[2]), 0, 1)
TETS = []                                               # the 24 tetrahedra of the unit cube: vertex offsets from the cell centre
for ax in range(3):
    for sg in (-.5, .5):
        f = np.zeros(3); f[ax] = sg; o = [i for i in range(3) if i != ax]; cs = []
        for u, v in ((-.5, -.5), (.5, -.5), (.5, .5), (-.5, .5)): c = f.copy(); c[o[0]] = u; c[o[1]] = v; cs.append(c)
        for i in range(4): TETS.append(np.array([np.zeros(3), f, cs[i], cs[(i + 1) % 4]]))
def bary(i, j, t, M):                                   # the point on the edge i -> j at the share t, barycentric
    p = np.zeros((M, 4)); p[:, j] = t; p[:, i] += 1 - t; return p
def vol(*pts): return abs(np.linalg.det(np.stack(pts, 1)))
def tetfrac(sv, a, exact):                              # sv (M, 4): s at the vertices; share of each tetrahedron with psi < 0
    psi = sv*sv - a*a; M = len(sv); neg = psi < 0; out = np.where(neg.all(1), 1., 0.)
    def t(i, j):                                        # root share on the edge i -> j (used where the signs differ)
        if not exact: return psi[:, i]/(psi[:, i] - psi[:, j] + 1e-300)
        tg = np.where((sv[:, i] - a)*(sv[:, j] - a) < 0, a, -a); return (tg - sv[:, i])/(sv[:, j] - sv[:, i] + 1e-300)
    for i in range(4):
        o = [j for j in range(4) if j != i]; p = t(i, o[0])*t(i, o[1])*t(i, o[2])
        m1 = neg[:, i] & ~neg[:, o].any(1); out[m1] = p[m1]; m3 = ~neg[:, i] & neg[:, o].all(1); out[m3] = 1 - p[m3]
    for i1, i2 in itertools.combinations(range(4), 2):
        j1, j2 = [j for j in range(4) if j not in (i1, i2)]; m2 = neg[:, i1] & neg[:, i2] & ~neg[:, j1] & ~neg[:, j2]
        if not m2.any(): continue
        A = bary(i1, i1, 0*psi[:, 0], M); D = bary(i2, i2, 0*psi[:, 0], M); B = bary(i1, j1, t(i1, j1), M); C = bary(i1, j2, t(i1, j2), M); E = bary(i2, j1, t(i2, j1), M); F = bary(i2, j2, t(i2, j2), M)
        v = vol(A, B, C, D) + .5*(vol(B, C, D, E) + vol(C, D, E, F)) + .5*(vol(B, C, D, F) + vol(B, D, E, F)); out[m2] = v[m2]
    return out
# self-check: for a linear function the tetrahedra with linear roots give the exact cut of the cube
rng = np.random.default_rng(2)
for _ in range(20):
    n = rng.normal(size=3); n /= np.linalg.norm(n); q0 = rng.uniform(-.8, .8); s = 0
    for T in TETS:                                      # a linear psi = q0 + n.z through the 'parabola' code path: s^2 - a^2 with a large a is linear to 1e-9
        big = 1e9; sv = (big + q0 + T@n)[None]; s = s + tetfrac(sv, big, False)[0]/24
    assert abs(s - float(cut(np.array([q0]), *[np.array([v]) for v in n])[0])) < 1e-6, (s, q0, n)
N = 16; DIRS = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3)]; W = (.5, 1, 1.5, 2, 3, 4, 6); ARMS = ("mean", "tetLinear", "tetRoots", "footPlane"); res = {}
K, J, I = np.meshgrid(*[np.arange(N) + .5]*3, indexing="ij"); c = (slice(3, N - 3),)*3
for k, d in enumerate(DIRS):
    n = np.array(d, float); n /= np.linalg.norm(n)
    for w in W:
        for b in range(8):
            a = w/2; s = (I - N/2)*n[0] + (J - N/2)*n[1] + (K - N/2)*n[2] - (b + .5)/8; psi = s*s - a*a
            A = (lambda v: np.clip(.5 - v, 0, 1)) if k == 0 else (lambda v: cut(v, n[0] + 0*v, n[1] + 0*v, n[2] + 0*v)); ae = A(s - a) - A(s + a)
            P = np.pad(psi, 1, mode="edge"); nb = [P[1:-1, 1:-1, :-2], P[1:-1, 1:-1, 2:], P[1:-1, :-2, 1:-1], P[1:-1, 2:, 1:-1], P[:-2, 1:-1, 1:-1], P[2:, 1:-1, 1:-1]]
            band = np.any([psi*v <= 0 for v in nb], 0); al = {"mean": np.where(band, cut((psi + sum(nb))/7, (nb[1] - nb[0])/2, (nb[3] - nb[2])/2, (nb[5] - nb[4])/2), psi < 0)}
            sc = s[c].ravel(); near = abs(sc) <= a + 1.5
            for arm, ex in (("tetLinear", False), ("tetRoots", True)):
                f = np.where(sc*sc < a*a, 1., 0.); f[near] = sum(tetfrac(sc[near, None] + (T@n)[None], a, ex) for T in TETS)/24; g = np.zeros_like(s); g[c] = f.reshape(s[c].shape); al[arm] = g
            al["footPlane"] = A(abs(s) - a) if k == 0 else np.where(s >= 0, A(s - a), cut(-s - a, -n[0] + 0*s, -n[1] + 0*s, -n[2] + 0*s))
            e = ae[c].sum()
            for arm in ARMS: res.setdefault((arm, w), []).append((abs(al[arm][c] - ae[c]).sum()/e, (al[arm][c].sum() - e)/e))
            res.setdefault(("dir", k, w), []).append(abs(al["tetRoots"][c] - ae[c]).sum()/e)
print("thickness w (cells)   " + " ".join(f"{w:9.1f}" for w in W))
for arm in ARMS:
    r = {w: np.array(res[(arm, w)]).mean(0) for w in W}
    print(f"{arm:10s} E          " + " ".join(f"{r[w][0]:9.2e}" for w in W)); print(f"{'':10s} dV         " + " ".join(f"{r[w][1]:+9.2e}" for w in W)); print(f"{'':10s} dV w^2     " + " ".join(f"{r[w][1]*w*w:+9.3f}" for w in W))
print("tetRoots, E for each direction of the normal (the exact fractions of a normal with zero components carry the 1e-6 of the plane cut):")
for k, d in enumerate(DIRS): print(f"  n = {str(d):10s}        " + " ".join(f"{np.mean(res[('dir', k, w)]):9.2e}" for w in W))
