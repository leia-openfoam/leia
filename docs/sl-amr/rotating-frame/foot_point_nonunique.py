#!/usr/bin/env python3
"""Cells near the middle surface of the ellipsoid of foot_point_ellipsoid.py: what a perturbation of the point does (laptop, numpy).

    python3 docs/sl-amr/rotating-frame/foot_point_nonunique.py

Question of the supervisor (2026-12-31): for non-unique points, perturb the point a little and start the search from there;
is the difference of the foot points proportional to the perturbation?
(a) SENSITIVITY, with the exact closest point: |cp(p + delta) - cp(p)| / |delta| for a random direction (fixed seed) and
    |delta| = 1e-3, 1e-2, 1e-1 cells, over the cells INSIDE the ellipsoid within 6 cells of the interface.
    EXPECTED (DERIVED): away from the middle surface the ratio is at most 1 / (1 - d kappa) (d the distance of the cell,
    kappa the larger principal curvature at the foot point), so the difference is proportional. For a cell closer to the middle
    surface than |delta| the foot point jumps to the other side: the difference is the thickness, not |delta|. The share of
    such cells is proportional to |delta|.
(b) SEVERAL STARTS for the first-order iteration (FP1): the surface points of p and of p +- 0.5 cells along each axis
    (a stand-in for the points of the face neighbours); the candidate with the smallest |x - p| is taken. Count of wrong
    foot points (> 1e-3 cells from the exact one) with one start and with seven."""
import numpy as np
from foot_point_ellipsoid import S, C, f, g, closest, surfacepoint

def fp1(p, pi, tol, amax=20.0):
    for _ in range(200):
        gp = g(pi); qi = p - ((p - pi) @ gp) / (gp @ gp) * gp
        pn = surfacepoint(qi, tol); f1 = qi - pi; f2 = pn - qi
        if np.linalg.norm(qi - pi) > tol:
            a0 = (p - pi) @ f1; a1 = 2.0 * f2 @ (p - pi) - f1 @ f1; a2 = -3.0 * f1 @ f2; a3 = -2.0 * f2 @ f2
            den = a1 + 2.0 * a2 + 3.0 * a3
            if den != 0.0:
                al = 1.0 - (a0 + a1 + a2 + a3) / den
                if 0.0 < al < amax: pn = surfacepoint(pi + al * f1 + al * al * f2, tol)
        done = np.linalg.norm(pi - pn) < tol; pi = pn
        if done: break
    return pi

if __name__ == "__main__":
    rng = np.random.default_rng(20261231)
    for N in (32, 64):
        h = 1.0 / N; tol = 1e-10 * h; c = (np.arange(N) + 0.5) * h
        P = np.stack(np.meshgrid(c, c, c, indexing="ij"), -1).reshape(-1, 3); P = P[f(P) < 0]
        CP = np.array([closest(p) for p in P]); D = np.linalg.norm(P - CP, axis=1) / h
        m = D <= 6.0; P, CP, D = P[m], CP[m], D[m]
        print(f"N = {N}: {len(P)} cells inside the ellipsoid within 6 cells of the interface (smallest semi-axis {S.min()/h:.1f} cells)")
        print("  (a) |cp(p + delta) - cp(p)| / |delta|, exact closest points")
        for eps in (1e-3, 1e-2, 1e-1):
            U = rng.normal(size=P.shape); U /= np.linalg.norm(U, axis=1)[:, None]
            R = np.array([np.linalg.norm(closest(p + eps * h * u) - cp) for p, u, cp in zip(P, U, CP)]) / (eps * h)
            jump = R > 20.0
            print(f"      |delta| = {eps:g} cells: median ratio {np.median(R):.2f}, 99 % below {np.quantile(R[~jump], 0.99):.2f} (without the jumps); "
                  f"jumps: {jump.sum()} cells = {jump.mean():.2%}, their mean difference {np.mean(R[jump]) * eps if jump.any() else 0:.1f} cells")
        print("  (b) first-order iteration, wrong foot points (> 1e-3 cells), by the distance of the cell from the interface")
        E = np.eye(3); one = np.zeros(len(P)); seven = np.zeros(len(P))
        for k, (p, cp) in enumerate(zip(P, CP)):
            if D[k] < 2.0: continue
            x1 = fp1(p, surfacepoint(p, tol), tol); one[k] = np.linalg.norm(x1 - cp) / h
            cand = [x1] + [fp1(p, surfacepoint(p + s * 0.5 * h * e, tol), tol) for e in E for s in (1.0, -1.0)]
            xb = min(cand, key=lambda x: np.linalg.norm(x - p)); seven[k] = np.linalg.norm(xb - cp) / h
        for lo in range(2, 6):
            mm = (D >= lo) & (D < lo + 1)
            print(f"      {lo} to {lo+1} cells: {mm.sum():5d} cells, wrong with one start {int((one[mm] > 1e-3).sum())}, with seven starts {int((seven[mm] > 1e-3).sum())}")
