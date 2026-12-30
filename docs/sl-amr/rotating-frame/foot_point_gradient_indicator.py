#!/usr/bin/env python3
"""Does the gradient magnitude show the cells with a non-unique foot point? (laptop, numpy; the ellipsoid of foot_point_ellipsoid.py)

    python3 docs/sl-amr/rotating-frame/foot_point_gradient_indicator.py

Question of the supervisor (2026-12-31): "we can see when to randomize based on the gradient magnitude?"
A cell is NEAR THE MIDDLE SURFACE here if the exact closest points of p + 0.25 cells and p - 0.25 cells along one axis are more
than one cell apart (the foot point jumps inside the cell). Indicators at the cell centre p with its exact foot point x:
  r   = |grad psi(p)| / |grad psi(x)|                  (small where psi has a critical point)
  cos = grad psi(p) . grad psi(x) / (|.| |.|)           (1 if the gradient at the cell points along the normal at the foot point)
EXPECTED (DERIVED, before the run): for this psi (ONE quadratic with one critical point, the centre) r is small only near the
centre, and the middle surface is a region of the plane z = 0.5: r does NOT find most of its cells. For a sheet whose psi has
a ridge along the middle surface (psi about quadratic across the sheet) r would find them. cos separates better here."""
import numpy as np
from foot_point_ellipsoid import S, C, f, g, closest

for N in (32, 64):
    h = 1.0 / N; c = (np.arange(N) + 0.5) * h
    P = np.stack(np.meshgrid(c, c, c, indexing="ij"), -1).reshape(-1, 3); P = P[f(P) < 0]
    CP = np.array([closest(p) for p in P]); D = np.linalg.norm(P - CP, axis=1) / h
    m = D <= 6.0; P, CP, D = P[m], CP[m], D[m]
    near = np.zeros(len(P), bool)
    for e in np.eye(3):
        near |= np.array([np.linalg.norm(closest(p + 0.25 * h * e) - closest(p - 0.25 * h * e)) > h for p in P])
    gp, gx = g(P), g(CP); ngp, ngx = np.linalg.norm(gp, axis=1), np.linalg.norm(gx, axis=1)
    r = ngp / ngx; cs = (gp * gx).sum(1) / (ngp * ngx)
    print(f"N = {N}: {len(P)} cells inside within 6 cells, {near.sum()} of them near the middle surface")
    for name, v in (("r = |grad psi(p)| / |grad psi(x)|", r), ("cos of the angle of the two gradients", cs)):
        q = lambda a: " ".join(f"{x:.2f}" for x in np.quantile(a, [0.0, 0.1, 0.5, 0.9, 1.0]))
        print(f"   {name}: near (min, 10 %, median, 90 %, max) {q(v[near])} | other cells {q(v[~near])}")
        for thr in (0.3, 0.5, 0.7):
            flag = v < thr
            print(f"      flag if below {thr}: finds {int((flag & near).sum())} of {near.sum()} near cells, flags {int((flag & ~near).sum())} of {(~near).sum()} other cells")
