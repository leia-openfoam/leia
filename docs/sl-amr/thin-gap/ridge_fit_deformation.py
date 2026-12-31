#!/usr/bin/env python3
"""Does ridge regression in the quadratic weighted least-squares fit reduce the generated liquid? (laptop, numpy)

    python3 ridge_fit_deformation.py N form lambda [profile]      one run; prints one row
Question of the supervisor (2026-12-31): "Are we not doing weighted quadratic least squares approximation? If we are, would
ridge regression help?"
MODEL: the step of the pre-print on a cube mesh: P(d) = psi_c + g.d + d.H.d/2 fitted to the 26 point neighbours with the weights
1/|d|^2, evaluated at the exact departure point (RK4), reversed deformation flow, quadratic initial psi, CFL 0.3 (sum norm).
RIDGE: minimise sum w (P - psi_k)^2 + lambda sum_j D_j a_j^2, with D_j the diagonal of the normal matrix (so lambda has no unit).
  form H: only the six second derivatives are penalised (lambda to infinity = a linear fit); form A: all nine coefficients.
READ-OUT: SPUR (psi < 0, exact psi >= 0) and LOST (psi >= 0, exact psi < 0) cells at T/2 and T, the smallest psi over the exact
minimum -R/2, cells below it; the condition number of the normal matrix; the largest growth |G| of a Fourier mode for one step.
CONTROL: lambda = 0 against the solver at T/2: 1069 / 190 (N = 32), 3733 / 742 (N = 64).
EXPECTED (HYPOTHESIS, before the run): the normal matrix of a cube is well conditioned, so ridge has nothing to repair there. Ridge
breaks the exactness for a quadratic, so it acts as a damping of psi; form H goes towards the linear fit, which is worse in the
thin sheet. I expect no lambda that halves SPUR at T/2 without a larger loss. FALSIFIED if one does.
FORM T (written before its runs, after bent_sheet_strain.py): the tensor-product quadratic on the same 27 points. It holds the mixed terms
x y^2 and x^2 y that the least-squares quadratic drops. If these terms cause the generated liquid, SPUR at T/2 falls by more than
half; falsified as the main cause below 25 %. (lambda is not read; the columns cond and growth belong to the least-squares fit.)
SECOND QUESTION (written after the ridge rows and before its runs): the computed minimum of psi is 7 to 9 times the exact one. The
quadratic psi reaches about 55 R/2 far from the drop, against R/2 inside it. HYPOTHESIS: the flow presses these large values against the
sheet, and the quadratic step undershoots there. Test, a DIAGNOSTIC and not a method: other initial profiles with the same zero set.
  quad: the method; cap: quad up to R/2, then a smooth rise to R at most; dist: the signed distance |x - x0| - R.
Supported if cap halves SPUR at T/2; falsified as the main cause if SPUR falls by less than 25 %."""
import sys
import numpy as np

XI = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)], float)
W = 1.0 / (XI**2).sum(1)
A = np.column_stack([XI, 0.5 * XI**2, XI[:, 0] * XI[:, 1], XI[:, 0] * XI[:, 2], XI[:, 1] * XI[:, 2]])
M = A.T @ (W[:, None] * A)

def operator(form, lam):
    D = np.diag(M).copy()
    if form == "H": D[:3] = 0.0
    return np.linalg.solve(M + lam * np.diag(D), A.T * W)            # 9 x 26

def basis(d): return np.stack([d[0], d[1], d[2], .5*d[0]**2, .5*d[1]**2, .5*d[2]**2, d[0]*d[1], d[0]*d[2], d[1]*d[2]])

def tensor(d):
    """The 27-point tensor-product quadratic interpolant at d (form T): the weights of the 26 neighbours, last axis."""
    L = lambda x: {-1: .5*x*(x - 1), 0: 1 - x*x, 1: .5*x*(x + 1)}
    a, b, c = L(d[0]), L(d[1]), L(d[2]); return np.stack([a[int(i)]*b[int(j)]*c[int(k)] for i, j, k in XI], -1)

def growth(B):
    k = np.linspace(-np.pi, np.pi, 25); K = np.stack(np.meshgrid(k, k, k, indexing="ij")).reshape(3, -1); g = 0.0
    ph = np.exp(1j * XI @ K) - 1.0
    for d in ((.3, 0, 0), (.15, .15, 0), (.1, .1, .1)): g = max(g, np.abs(1.0 + (basis(np.array(d)) @ B) @ ph).max())
    return g

def vel(x):
    s, c = np.sin(np.pi * x)**2, np.sin(2 * np.pi * x)
    return np.stack([2 * s[0] * c[1] * c[2], -c[0] * s[1] * c[2], -c[0] * c[1] * s[2]])

def rk4(x, ds):
    a = vel(x); b = vel(x + .5*ds*a); c = vel(x + .5*ds*b); e = vel(x + ds*c); return x + ds / 6 * (a + 2*b + 2*c + e)

def run(N, form, lam, profile="quad"):
    R = 0.15; h = 1.0 / N; c = (np.arange(N) + .5) * h; X = np.stack(np.meshgrid(c, c, c, indexing="ij"))
    q0 = lambda x: (((x - 0.35)**2).sum(0) - R * R) / (2 * R); qc = R / 2
    f0 = {"quad": q0, "cap": lambda x: np.where(q0(x) < qc, q0(x), qc + qc * (1 - np.exp(-(np.maximum(q0(x), qc) - qc) / qc))),
          "dist": lambda x: np.sqrt(((x - 0.35)**2).sum(0)) - R}[profile]
    low = -R if profile == "dist" else -R / 2
    S = 3.0 / np.pi; vmax = np.abs(vel(X)).sum(0).max(); n = int(np.ceil(S / (0.3 * h / vmax))); ds = S / n
    B = operator(form, lam); psi = f0(X); out = []
    for sgn in (1.0, -1.0):
        d = (rk4(X, -sgn * ds) - X) / h; C = tensor(d) if form == "T" else np.tensordot(basis(d), B, axes=(0, 0))    # N,N,N,26: the coefficients of the step
        C = np.moveaxis(C, -1, 0).copy(); sl = lambda a: slice(1 + int(a), N + 1 + int(a))
        for _ in range(n):
            p = np.pad(psi, 1)                                                        # quadratic extrapolation over the walls
            for ax in range(3):
                q = np.moveaxis(p, ax, 0); q[0] = 3*q[1] - 3*q[2] + q[3]; q[-1] = 3*q[-2] - 3*q[-3] + q[-4]
            new = psi.copy()
            for m in range(26): new += C[m] * (p[sl(XI[m, 0]), sl(XI[m, 1]), sl(XI[m, 2])] - psi)
            psi = new
        if sgn > 0:
            x = X.copy()
            for _ in range(200): x = rk4(x, -S / 200)
            ex = f0(x)
        else: ex = f0(X)
        out += [((psi < 0) & (ex >= 0)).sum(), ((psi >= 0) & (ex < 0)).sum(), (ex < 0).sum(), psi.min() / low, (psi < low * 1.0001).sum()]
    cond = np.linalg.cond(M + lam * np.diag(np.diag(M) * ([0]*3 + [1]*6 if form == "H" else [1]*9)))
    print(f"| {N} | {form}{'' if profile == 'quad' else ' ' + profile} | {lam:g} | {out[0]} | {out[1]} | {out[2]} | {out[3]:.2f} | {out[4]} | {out[5]} | {out[6]} | {out[7]} | {cond:.1f} | {growth(B):.5f} |", flush=True)

if __name__ == "__main__": run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), *sys.argv[4:5])
