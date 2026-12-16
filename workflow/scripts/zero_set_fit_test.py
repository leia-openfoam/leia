#!/usr/bin/env python3
"""Curvature from the ZERO SET only: static test on the transported states (2026-12-17; STATUS 11.49 item 28).

CONTEXT (items 25 to 27). After transport, every curvature that uses the structure of psi AWAY from its zero
set (the tangential variation of |grad psi|, Delta_s V, from the quadratic fit or from a transported V) has a
larger L2 error than the parallel surface, which ignores that structure (1.6e-2 against 1.13e-2 at 2 ms),
although the parallel surface is three times worse on the static quadric (3.5e-3 against 1.2e-3). The
curvature of the interface is a property of the zero set alone. HYPOTHESIS: an estimator that reads only the
position of the zero set avoids the error that the off-interface structure of the transported psi carries.

ESTIMATOR (per support cell c; a diagnostic choice in mesh units, the same for every cell):
  1. origin and frame: the foot point x_f of the cell's production fit (closest point by Newton on the fitted
     quadric) and the fit normal n there; tangents t1, t2.
  2. zero crossings: on every segment between face-neighbour cells (p, p + e_a) inside the 5 x 5 x 5 block
     around c where psi changes sign, the root of the quadratic through three collinear cell values (the
     segment and the neighbour beyond the end with the smaller |psi|); linear root if the quadratic has no
     root in the segment. Only the values next to the zero set enter, along mesh lines; no Hessian.
  3. keep the crossings within 2.5 h of x_f; fit the height zeta(xi, eta) = a + b xi + c eta + d xi^2/2 + e xi eta
     + f eta^2/2 along n, (xi, eta, zeta) the coordinates in the frame in units of h, weights 1/(xi^2 + eta^2 + 1);
     at least 10 crossings, else the cell keeps the per-cell value (counted).
  4. kappa = -[(1 + c^2) d - 2 b c e + (1 + b^2) f]/((1 + b^2 + c^2)^(3/2) h)   (kappa = div n, n outward).
The face value is the mean of the two cells. The reference curvature of axisym_reference_curvature.py uses
LINEAR crossings and a global Legendre fit; this arm uses QUADRATIC crossings and a local fit, so the two do
not share the crossing error.

PRE-REGISTERED READ-OUT (2026-12-17, before the run), on the five states 0, 0.5, 1, 2, 3 ms:
  Z0 at t = 0 (an exact quadric): relative L2 below 1e-2 (DERIVED: crossing error O(h^3) gives O(h) in the
     curvature; per cell 1.2e-3, parallel surface 3.5e-3). Above 1e-2 the estimator is not accurate enough
     at N = 80 to be read.
  Z1 SUPPORTED if the L2 at 2 and 3 ms is below the parallel surface's (1.13e-2, 1.34e-2) AND the power error
     stays within 2.5 % of the initial power at every state. FALSIFIED if the L2 at 2 and 3 ms is at or above
     the per-cell delivery's (1.73e-2, 2.42e-2): then the zero set of the transported psi itself carries the
     error, not the structure away from it. Anything between is reported as it is.

ITEM 29 (2026-12-17, --model quadric, PRE-REGISTERED before the run): the same crossings, an implicit quadric
fitted algebraically (exact for a quadratic psi, whose restriction to a mesh line is quadratic, so the 3-point
crossings are exact). ZQ0: on the static sphere and ellipsoid ladders relative L2 below 1e-6 at every N, and on
the droplet at t = 0 equal to the per-cell delivery within 5 % (both at the floor of the reference). ZQ1: after
transport the L2 about the force-weighted mean at 0.5 to 3 ms at most 1.2 times the paraboloid's (3.51e-3,
5.29e-3, 9.00e-3, 1.05e-2) and the power error within 2.5 %: then a candidate for a coupled screen. FALSIFIED if
the L2 about the mean at 2 and 3 ms is at or above the per-cell delivery's (1.72e-2, 2.37e-2): the extra freedom
of the quadric brings the noise back.

Usage: zero_set_fit_test.py --n 80 --length 0.006 --cs <dir> --times t1 ... --dump-in dumpHyb.csv --dump-out dumpZS.csv
"""
import argparse
import csv
import os

import numpy as np


def read_internal(path, ncells):
    with open(path) as fh:
        txt = fh.read()
    i = txt.index("internalField")
    start = txt.index("(", txt.index("List<", i)) + 1
    end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--cs", required=True)
    ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--dump-in", default="dumpHyb.csv")
    ap.add_argument("--dump-out", default="dumpZS.csv")
    ap.add_argument("--radius", type=float, default=2.5)
    ap.add_argument("--minpts", type=int, default=10)
    ap.add_argument("--model", default="paraboloid", choices=["paraboloid", "quadric"],
                    help="paraboloid: height fit in the normal frame (item 28); quadric: implicit quadric, item 29")
    a = ap.parse_args()
    n, L = a.n, a.length
    h = L/n
    nb26 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)
                     if (dk, dj, di) != (0, 0, 0)])
    D26 = nb26[:, ::-1].astype(float)
    xx, yy, zz = D26[:, 0], D26[:, 1], D26[:, 2]
    M9 = np.stack([xx, yy, zz, xx*xx, yy*yy, zz*zz, xx*yy, xx*zz, yy*zz], axis=-1)
    sw = 1.0/np.linalg.norm(D26, axis=1)
    P9 = np.linalg.pinv(M9*sw[:, None])
    off5 = np.array([(dk, dj, di) for dk in range(-2, 3) for dj in range(-2, 3) for di in range(-2, 3)])
    axes = [np.array([0, 0, 1]), np.array([0, 1, 0]), np.array([1, 0, 0])]   # (k, j, i) steps of x, y, z
    for t in a.times:
        cdir = os.path.join(a.cs, "cell_" + t)
        psi = read_internal(os.path.join(cdir, "0", "psi"), n**3).reshape(n, n, n)
        rows = list(csv.DictReader(open(os.path.join(cdir, a.dump_in))))

        def centre(c):
            return (np.array(c[::-1], dtype=float) + 0.5)*h

        cache = {}
        nfb = [0]

        def kappa_zs(c):
            if c in cache:
                return cache[c]
            pc = psi[c]
            f26 = np.array([psi[tuple(np.array(c) + o)] for o in nb26])
            cf = P9 @ (sw*(f26 - pc))
            g = cf[:3]/h
            H = np.array([[2*cf[3], cf[6], cf[7]], [cf[6], 2*cf[4], cf[8]], [cf[7], cf[8], 2*cf[5]]])/h**2
            d = np.zeros(3)
            for _ in range(8):                       # Newton along the gradient onto the fitted zero set
                G = g + H @ d
                d = d - (pc + g @ d + 0.5*d @ H @ d)*G/(G @ G)
            xf = centre(c) + d
            G = g + H @ d
            nrm = G/np.linalg.norm(G)
            t1 = np.cross(nrm, [1.0, 0, 0] if abs(nrm[0]) < 0.9 else [0, 1.0, 0]); t1 /= np.linalg.norm(t1)
            t2 = np.cross(nrm, t1)
            kc = (np.trace(H)*(G @ G) - G @ H @ G)/np.linalg.norm(G)**3     # per-cell value (fallback)
            pts = []
            for o in off5:
                p = tuple(np.array(c) + o)
                for e in axes:
                    q = tuple(np.array(p) + e)
                    if max(abs(np.array(q) - np.array(c))) > 2:
                        continue
                    f0, f1 = psi[p], psi[q]
                    if f0*f1 >= 0:
                        continue
                    # quadratic through the segment and the neighbour beyond the end with the smaller |psi|
                    if abs(f0) < abs(f1):
                        r = tuple(np.array(p) - e); fm = psi[r]           # nodes s = -1, 0, 1 -> (r, p, q)
                        A_, B_, C_ = 0.5*(fm - 2*f0 + f1), 0.5*(f1 - fm), f0
                        base = 0.0
                    else:
                        r = tuple(np.array(q) + e); fp = psi[r]           # nodes s = 0, 1, 2 -> (p, q, r)
                        A_, B_, C_ = 0.5*(f0 - 2*f1 + fp), 0.5*(fp - f0) - 0.0, f1
                        # about q (s' = s - 1): f = A s'^2 + B s' + C with B = (fp - f0)/2
                        base = 1.0
                    s = None
                    if abs(A_) > 1e-14*max(abs(B_), 1e-300):
                        disc = B_*B_ - 4*A_*C_
                        if disc >= 0:
                            for root in ((-B_ + np.sqrt(disc))/(2*A_), (-B_ - np.sqrt(disc))/(2*A_)):
                                sr = base + root
                                if 0.0 <= sr <= 1.0:
                                    s = sr
                    if s is None:
                        s = f0/(f0 - f1)
                    X = centre(p) + s*h*np.array(e[::-1], dtype=float)
                    pts.append(X)
            pts = np.array(pts)
            if a.model == "quadric":
                # ITEM 29: algebraic fit of an implicit quadric Q(y) = c . (1, y, y y) to the crossings within
                # 2.5 h of x_f (y = (X - x_f)/h), c the right singular vector of the smallest singular value
                # (exact when the crossings lie on a quadric); kappa of {Q = 0} at the point reached from x_f by
                # Newton along grad Q, the sign of c chosen so that grad Q points along the fit normal.
                if len(pts):
                    y = (pts - xf)/h
                    y = y[np.sum(y*y, axis=1) <= a.radius**2]
                if not len(pts) or len(y) < a.minpts:
                    nfb[0] += 1
                    cache[c] = kc
                    return kc
                X_, Y_, Z_ = y[:, 0], y[:, 1], y[:, 2]
                B = np.stack([np.ones_like(X_), X_, Y_, Z_, X_*X_, Y_*Y_, Z_*Z_, X_*Y_, X_*Z_, Y_*Z_], axis=1)
                _, sv, vt = np.linalg.svd(B, full_matrices=False)
                cq = vt[-1]
                Hq = np.array([[2*cq[4], cq[7], cq[8]], [cq[7], 2*cq[5], cq[9]], [cq[8], cq[9], 2*cq[6]]])
                gq0 = cq[1:4]
                if gq0 @ nrm < 0:
                    cq, Hq, gq0 = -cq, -Hq, -gq0
                yy = np.zeros(3)
                for _ in range(6):
                    Gq = gq0 + Hq @ yy
                    qv = cq[0] + gq0 @ yy + 0.5*yy @ Hq @ yy
                    yy = yy - qv*Gq/(Gq @ Gq)
                Gq = gq0 + Hq @ yy
                k = (np.trace(Hq)*(Gq @ Gq) - Gq @ Hq @ Gq)/np.linalg.norm(Gq)**3/h
                cache[c] = k
                return k
            if len(pts):
                rel = (pts - xf)/h
                xi, eta, zeta = rel @ t1, rel @ t2, rel @ nrm
                keep = xi*xi + eta*eta <= a.radius**2
                xi, eta, zeta = xi[keep], eta[keep], zeta[keep]
            if not len(pts) or len(xi) < a.minpts:
                nfb[0] += 1
                cache[c] = kc
                return kc
            M = np.stack([np.ones_like(xi), xi, eta, 0.5*xi*xi, xi*eta, 0.5*eta*eta], axis=1)
            w = np.sqrt(1.0/(xi*xi + eta*eta + 1.0))
            co, *_ = np.linalg.lstsq(M*w[:, None], zeta*w, rcond=None)
            _, b, cc, dd, ee, ff = co
            k = -((1 + cc*cc)*dd - 2*b*cc*ee + (1 + b*b)*ff)/((1 + b*b + cc*cc)**1.5*h)
            cache[c] = k
            return k

        for q in rows:
            X = np.array([float(q["x"]), float(q["y"]), float(q["z"])])
            frac = np.abs(X/h - np.round(X/h))
            ax = int(np.argmin(frac))
            cl = X.copy(); cl[ax] -= 0.5*h
            cr = X.copy(); cr[ax] += 0.5*h
            il = tuple(np.floor(cl/h).astype(int)[::-1]); ir = tuple(np.floor(cr/h).astype(int)[::-1])
            q["pyZeroSetFit_fp0" if a.model == "paraboloid" else "pyZeroSetQuadric_fp0"] = 0.5*(kappa_zs(il) + kappa_zs(ir))
        print(f"t = {t}: {len(cache)} support cells, {nfb[0]} kept the per-cell value (fewer than {a.minpts} crossings)")
        with open(os.path.join(cdir, a.dump_out), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
