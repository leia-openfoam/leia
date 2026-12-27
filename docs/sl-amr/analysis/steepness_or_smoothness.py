#!/usr/bin/env python3
"""Does the steepness of psi matter, or its smoothness? (STATUS 11.49 item 97; question of the supervisor, 2026-12-27.)
psi = f(x) (r^2 - R^2)/(2R): the zero set is the same sphere for every positive factor f. Per interface cell: the anchored quadratic
least-squares fit on 26 neighbours, weights 1/d^2 (the form of the method). Printed: the range of |grad psi| on the interface cells, the relative L2
error of the curvature of the fit at its zero point on the radius, and the L2 distance of that point to the sphere in cells. DERIVED (exact input, no solver)."""
import itertools
import numpy as np
O = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)
W = 1/(O**2).sum(1)
A = np.c_[O, .5*O**2, O[:, 0]*O[:, 1], O[:, 0]*O[:, 2], O[:, 1]*O[:, 2]]
P = np.linalg.solve(A.T @ (W[:, None]*A), A.T*W)
c0 = np.array([.13, .27, .41])
rng = np.random.default_rng(3)


def run(f, R):
    n = int(R) + 5
    X = np.stack(np.meshgrid(*[np.arange(-n, n+1.)]*3, indexing="ij"), -1) - c0
    psi = f(X, R)*((X**2).sum(-1) - R*R)/(2*R)
    I = np.argwhere(np.abs(np.linalg.norm(X, axis=-1) - R) < .6)
    nb = psi[tuple((I[:, None, :] + O.astype(int)).transpose(2, 0, 1))]
    p0 = psi[tuple(I.T)]
    q = (nb - p0[:, None]) @ P.T
    g = q[:, :3]
    H = np.zeros((len(q), 3, 3))
    for a, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))): H[:, i, j] = H[:, j, i] = q[:, 3+a]
    x = X[tuple(I.T)]; r = np.linalg.norm(x, axis=1); e = x/r[:, None]
    s = R - r
    for _ in range(30):
        d = s[:, None]*e; Hd = np.einsum("nij,nj->ni", H, d); G = g + Hd
        s = s - (p0 + (g*d).sum(1) + .5*(d*Hd).sum(1))/(G*e).sum(1)
    G = g + np.einsum("nij,nj->ni", H, s[:, None]*e); m = np.linalg.norm(G, axis=1)
    k = (np.trace(H, axis1=1, axis2=2)*m**2 - np.einsum("ni,nij,nj->n", G, H, G))/m**3
    return m.min(), m.max(), np.sqrt(np.mean((k*R/2 - 1)**2)), np.sqrt(np.mean((r + s - R)**2))


cases = (("f = 1", lambda X, R: 1.), ("f = 10, ten times steeper", lambda X, R: 10.),
         ("smooth, factor 4 over the drop", lambda X, R: np.exp(.5*np.log(4)*X[..., 0]/R)),
         ("smooth, factor 16 over the drop", lambda X, R: np.exp(.5*np.log(16)*X[..., 0]/R)),
         ("kink at the interface, 1 inside, 1.4 outside", lambda X, R: np.where((X**2).sum(-1) < R*R, 1., 1.4)),
         ("cell to cell +-5 %", lambda X, R: 1 + .05*rng.uniform(-1, 1, X.shape[:3])),
         ("cell to cell +-20 %", lambda X, R: 1 + .2*rng.uniform(-1, 1, X.shape[:3])))
for name, f in cases:
    print("%-46s" % name + " | ".join("R/h %2d: |grad psi| %5.2f-%5.2f curvature %.1e interface %.1e h" % ((R,) + run(f, R)) for R in (8, 16, 32)))
