#!/usr/bin/env python3
"""Small exact test of the foot point algorithm of Hartmann on an ellipsoid with a QUADRATIC level set (laptop, numpy).

    python3 docs/sl-amr/rotating-frame/foot_point_ellipsoid.py

Source: E. Hartmann, Geometry and Algorithms for Computer Aided Design, lecture notes, Department of Mathematics,
Darmstadt University of Technology, 2003, https://www2.mathematik.tu-darmstadt.de/~ehartmann/cdgen.pdf
  surfacepoint, step (SP2) of Section 5.8.2:   q <- q - f(q) grad f(q) / |grad f(q)|^2
  foot point, steps (FP0), (FP1) of Sections 4.5.3.2 and 5.8.2, with the tangent parabola (a0..a3, alpha), eps, alpha_max = 20
  the full system, step (2) of Section 4.5.2 ("second derivatives are needed"), here in 3D:  x - p + lam grad f(x) = 0, f(x) = 0
Differences from the source: f is ONE quadratic (the level set of the ellipsoid, which the quadratic fit reproduces), so the
change of the polynomial from cell to cell is not in this test; the tolerance is 1e-10 of the cell size; the step (2) system is
written with a multiplier lam for a surface (the notes give it for a planar curve with the tangent vector).

psi(x) = sum_i ((x_i - c_i) / s_i)^2 - 1, semi-axes s = (0.35, 0.25, 0.15), centre (0.5, 0.5, 0.5), cubic cells h = 1/N.
Points p: the cell centres within 6 cells of the interface. Reference: the closest point from the scalar equation of the
multiplier (bisection, independent of the tested iterations).
Compared, as the distance to the reference in cells, by the distance of the cell from the interface:
  G    the end of the gradient line of psi through p (what the present locators deliver; exact for this psi: x_i(tau) = c_i + (p_i - c_i) exp(-2 tau / s_i^2))
  SP   surfacepoint(p), the start (FP0)
  FP   the first-order foot point algorithm (FP1) with the tangent parabola
  N2   FP0, then the Newton iteration on the full system with the Hessian
EXPECTED, written before the run: G and SP are not the closest point; their error grows with the distance of the cell (first
order in the distance, about the same in cells at N = 32 and 64). FP and N2 reach the tolerance; N2 in fewer iterations.
FALSIFIED if the error of G is below 0.01 cells in the outer layers (then the end of the gradient line would be good enough)."""
import numpy as np

S = np.array([0.35, 0.25, 0.15]); C = np.array([0.5, 0.5, 0.5]); A = 1.0 / S**2

def f(x): return ((x - C)**2 * A).sum(-1) - 1.0
def g(x): return 2.0 * (x - C) * A
H = np.diag(2.0 * A)

def closest(p):
    """Reference: x_i = c_i + s_i^2 d_i / (t + s_i^2), F(t) = sum (s_i d_i / (t + s_i^2))^2 - 1 = 0, the largest root."""
    d = p - C; lo, hi = -S.min()**2 + 1e-14, 10.0
    F = lambda t: ((S * d / (t + S**2))**2).sum() - 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) > 0: lo = mid
        else: hi = mid
    t = 0.5 * (lo + hi); return C + S**2 * d / (t + S**2)

def gradient_line_end(p):
    d = p - C; sgn = 1.0 if f(p) > 0 else -1.0
    F = lambda tau: ((d * np.exp(-2.0 * sgn * tau * A))**2 * A).sum() - 1.0
    lo, hi = 0.0, 1.0
    while F(hi) * F(0.0) > 0: hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) * F(0.0) > 0: lo = mid
        else: hi = mid
    return C + d * np.exp(-2.0 * sgn * 0.5 * (lo + hi) * A)

def surfacepoint(q, tol):                                    # (SP2)
    for _ in range(100):
        gq = g(q); dq = f(q) / (gq @ gq) * gq; q = q - dq
        if np.linalg.norm(dq) < tol: break
    return q

def foot_first_order(p, tol, amax=20.0):                     # (FP0), (FP1)
    pi = surfacepoint(p, tol); n = 0; npar = 0
    for n in range(1, 200):
        gp = g(pi); qi = p - ((p - pi) @ gp) / (gp @ gp) * gp           # foot point on the tangent plane
        pn = surfacepoint(qi, tol); f1 = qi - pi; f2 = pn - qi
        if np.linalg.norm(qi - pi) > tol:                               # one Newton step on the tangent parabola
            a0 = (p - pi) @ f1; a1 = 2.0 * f2 @ (p - pi) - f1 @ f1; a2 = -3.0 * f1 @ f2; a3 = -2.0 * f2 @ f2
            den = a1 + 2.0 * a2 + 3.0 * a3
            if den != 0.0:
                al = 1.0 - (a0 + a1 + a2 + a3) / den
                if 0.0 < al < amax:
                    pn = surfacepoint(pi + al * f1 + al * al * f2, tol); npar += 1
        done = np.linalg.norm(pi - pn) < tol; pi = pn
        if done: break
    return pi, n, npar

def foot_newton(p, tol):                                     # step (2) of 4.5.2 in 3D
    x = surfacepoint(p, tol); gx = g(x); lam = -((x - p) @ gx) / (gx @ gx); n = 0
    for n in range(1, 100):
        gx = g(x); r = np.concatenate([x - p + lam * gx, [f(x)]])
        J = np.zeros((4, 4)); J[:3, :3] = np.eye(3) + lam * H; J[:3, 3] = gx; J[3, :3] = gx
        d = np.linalg.solve(J, -r); x = x + d[:3]; lam += d[3]
        if np.linalg.norm(d[:3]) < tol: break
    return x, n

if __name__ == "__main__":
    for N in (32, 64):
        h = 1.0 / N; tol = 1e-10 * h
        c = (np.arange(N) + 0.5) * h
        P = np.stack(np.meshgrid(c, c, c, indexing="ij"), -1).reshape(-1, 3)
        P = P[f(P) < ((S.min() + 7.0 * h) / S.min())**2 - 1.0]     # a coarse first cut that keeps 6 cells outside
        rows = []
        for p in P:
            cp = closest(p); dist = np.linalg.norm(p - cp) / h
            if dist > 6.0: continue
            G = gradient_line_end(p); SP = surfacepoint(p, tol); FP, nfp, npar = foot_first_order(p, tol); N2, nn = foot_newton(p, tol)
            # the guard: a foot point is not farther from p than the start on the surface
            far = [np.linalg.norm(x - p) > np.linalg.norm(SP - p) * (1.0 + 1e-9) for x in (FP, N2)]
            rows.append([dist, f(p) > 0] + [np.linalg.norm(x - cp) / h for x in (G, SP, FP, N2)] + [nfp, npar, nn] + far)
        R = np.array(rows, dtype=float)
        print(f"N = {N} (smallest semi-axis {S.min()/h:.1f} cells): {len(R)} cell centres within 6 cells of the interface; errors in cells: mean, largest")
        for side, name in ((1.0, "OUTSIDE the ellipsoid"), (0.0, "INSIDE the ellipsoid (the middle surface is at most the smallest semi-axis away)")):
            print("  " + name)
            print("  distance  cells   G: end of gradient line   SP: surfacepoint      FP: first order       N2: Newton with H   | iterations FP (parabola), N2 | wrong (> 1e-3 cells) FP, N2; of these found by the guard")
            for lo in range(6):
                m = (R[:, 0] >= lo) & (R[:, 0] < lo + 1) & (R[:, 1] == side); r = R[m]
                if not len(r): continue
                wf = r[:, 4] > 1e-3; wn = r[:, 5] > 1e-3
                print(f"  {lo} to {lo+1}  {m.sum():6d}   " + "   ".join(f"{r[:, k].mean():8.1e} {r[:, k].max():8.1e}" for k in (2, 3, 4, 5))
                      + f"  | {r[:, 6].mean():5.1f} ({r[:, 7].mean():4.1f}), {r[:, 8].mean():4.1f} | {wf.sum()}, {wn.sum()}; {int(r[wf, 9].sum())}, {int(r[wn, 10].sum())}")
