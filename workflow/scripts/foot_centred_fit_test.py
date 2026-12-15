#!/usr/bin/env python3
"""Foot-centred fit test of the over-damping (2026-12-15, STATUS 11.49 item 20).

HYPOTHESIS under test: the per-cell foot-point curvature loses capillary power on the transported
psi because it evaluates a quadratic fit CENTRED AT THE CELL CENTRE at the foot point, up to 1.5 h
away, where the fit carries an error of order (grad H) . s once the flow has made psi non-quadratic.

Two arms on the same written state, differing ONLY in the centre of the fit:
  A (control)  fit centred at the cell centre x_c, the foot point found by Newton on that fit,
               the curvature of that fit evaluated at the foot point (what the per-cell delivery does);
  B (test)     the fit centred at the current estimate of the foot point and re-fitted there:
               x_0 = x_c; repeat 4 times: fit at x_0, project x_0 to the zero set of that fit;
               the curvature of the fit centred at the final foot point, at its centre.
Both arms use the same fit: a full quadratic (10 coefficients) in (x - x_0), least squares over the
cells with |x_i - x_0| <= 1.8 h, weights 1/(|x_i - x_0|^2 + h^2) (a diagnostic choice in mesh units,
the same in both arms). Cells: the owner and the neighbour of every face of the per-face dump.
The face value is the arithmetic mean of the two cells (the delivery of the per-cell model).

Writes the dump with two more columns, pyCentreFitAtFoot_fp0 (A) and pyFootCentredFit_fp0 (B), for
axisym_reference_curvature.py, which scores them against the fit-independent reference curvature.

Usage: foot_centred_fit_test.py --n 80 --length 0.006 psi_file dump_in dump_out
"""
import argparse
import csv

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
    ap.add_argument("--radius", type=float, default=1.8, help="stencil radius in cells")
    ap.add_argument("psi")
    ap.add_argument("dump_in")
    ap.add_argument("dump_out")
    a = ap.parse_args()
    n, L = a.n, a.length
    h = L/n
    psi = read_internal(a.psi, n**3).reshape(n, n, n)   # [k, j, i]

    def centre(idx):
        return (np.array(idx[::-1], dtype=float) + 0.5)*h     # (x, y, z) from (k, j, i)

    r = int(np.ceil(a.radius)) + 1
    off = np.array([(dk, dj, di) for dk in range(-r, r + 1) for dj in range(-r, r + 1)
                    for di in range(-r, r + 1)])

    def fit(x0):
        """Weighted quadratic fit centred at x0: returns value, gradient, Hessian at x0."""
        base = np.floor(x0/h - 0.5).astype(int)[::-1]       # (k, j, i) of a nearby cell
        idx = base + off
        ok = np.all((idx >= 0) & (idx < n), axis=1)
        idx = idx[ok]
        X = (idx[:, ::-1] + 0.5)*h - x0
        d2 = np.sum(X*X, axis=1)
        sel = d2 <= (a.radius*h)**2
        X, idx, d2 = X[sel], idx[sel], d2[sel]
        f = psi[idx[:, 0], idx[:, 1], idx[:, 2]]
        x, y, z = X[:, 0]/h, X[:, 1]/h, X[:, 2]/h            # scaled for conditioning
        M = np.stack([np.ones_like(x), x, y, z, x*x, y*y, z*z, x*y, x*z, y*z], axis=1)
        w = 1.0/(d2/h**2 + 1.0)
        sw = np.sqrt(w)
        c, *_ = np.linalg.lstsq(M*sw[:, None], f*sw, rcond=None)
        val = c[0]
        g = np.array([c[1], c[2], c[3]])/h
        H = np.array([[2*c[4], c[7], c[8]], [c[7], 2*c[5], c[9]], [c[8], c[9], 2*c[6]]])/h**2
        return val, g, H

    def kappa(g, H):
        gg = g @ g
        return (np.trace(H)*gg - g @ H @ g)/gg**1.5

    def eval_poly(x, x0, val, g, H):
        d = x - x0
        return val + g @ d + 0.5*d @ H @ d, g + H @ d, H

    # ---- the production fit, replicated (cubicLatticeQuadraticWeightedLeastSquares) ----
    # anchored at psi_c, constant-free 9-term basis in units of h, the 26 neighbours,
    # squared weights 1/|d|^2 (row weights 1/|d|), fitted on psi_i - psi_c
    nb26 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)
                     if (dk, dj, di) != (0, 0, 0)])

    def basis9(x, y, z):
        return np.stack([x, y, z, x*x, y*y, z*z, x*y, x*z, y*z], axis=-1)

    def prod_fit(cell):
        idx = np.array(cell) + nb26
        D = idx[:, ::-1] - np.array(cell)[::-1]          # (dx, dy, dz) in units of h
        f = psi[idx[:, 0], idx[:, 1], idx[:, 2]] - psi[cell]
        M = basis9(D[:, 0].astype(float), D[:, 1].astype(float), D[:, 2].astype(float))
        sw = 1.0/np.linalg.norm(D, axis=1)
        c, *_ = np.linalg.lstsq(M*sw[:, None], f*sw, rcond=None)
        g = c[:3]/h
        H = np.array([[2*c[3], c[6], c[7]], [c[6], 2*c[4], c[8]], [c[7], c[8], 2*c[5]]])/h**2
        return psi[cell], g, H

    def closest_point(x0, val, g, H, xstart):
        """Closest point of {P = 0} to x0, P the quadratic about x0: alternate a Newton step onto
        the zero set with a projection of the displacement onto the local normal."""
        x = xstart.copy()
        for _ in range(30):
            for _ in range(4):
                v, gg, _ = eval_poly(x, x0, val, g, H)
                x = x - v*gg/(gg @ gg)
            v, gg, _ = eval_poly(x, x0, val, g, H)
            nh = gg/np.linalg.norm(gg)
            d = x - x0
            xn = x0 + (d @ nh)*nh
            if np.linalg.norm(xn - x) < 1e-12*h:
                break
            x = xn
        for _ in range(4):
            v, gg, _ = eval_poly(x, x0, val, g, H)
            x = x - v*gg/(gg @ gg)
        return x

    blk27 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)])

    def foot_fit(xf):
        """The same basis plus the constant, centred at xf, over the 27 cells around the cell that
        contains xf, squared weights 1/|x_i - xf|^2 (floor 1e-6 h)."""
        cell = np.floor(xf/h).astype(int)[::-1]
        idx = cell + blk27
        X = (idx[:, ::-1] + 0.5)*h - xf
        x, y, z = X[:, 0]/h, X[:, 1]/h, X[:, 2]/h
        M = np.concatenate([np.ones((len(x), 1)), basis9(x, y, z)], axis=1)
        sw = 1.0/np.maximum(np.sqrt(x*x + y*y + z*z), 1e-6)
        f = psi[idx[:, 0], idx[:, 1], idx[:, 2]]
        c, *_ = np.linalg.lstsq(M*sw[:, None], f*sw, rcond=None)
        g = c[1:4]/h
        H = np.array([[2*c[4], c[7], c[8]], [c[7], 2*c[5], c[9]], [c[8], c[9], 2*c[6]]])/h**2
        return c[0], g, H

    def closest_to(target, xe, val, g, H, xstart):
        """Closest point of {P = 0} to target, P the quadratic expanded about xe."""
        x = xstart.copy()
        for _ in range(30):
            for _ in range(4):
                v, gg, _ = eval_poly(x, xe, val, g, H)
                x = x - v*gg/(gg @ gg)
            v, gg, _ = eval_poly(x, xe, val, g, H)
            nh = gg/np.linalg.norm(gg)
            xn = target + ((x - target) @ nh)*nh
            if np.linalg.norm(xn - x) < 1e-12*h:
                break
            x = xn
        for _ in range(4):
            v, gg, _ = eval_poly(x, xe, val, g, H)
            x = x - v*gg/(gg @ gg)
        return x

    def arms3(cell, xf):
        """C: the production fit of the stencil neighbour nearest to the foot point;
        D: the cell's own 27 data, unanchored, weights 1/|x_i - x_f|, centred at the foot."""
        xc = centre(cell)
        cand = [tuple(np.array(cell) + o) for o in blk27]
        dist = [np.linalg.norm(centre(cc) - xf) for cc in cand]
        cn = cand[int(np.argmin(dist))]
        v1, g1, H1 = prod_fit(cn)
        xe = centre(cn)
        x1 = closest_to(xc, xe, v1, g1, H1, xf)
        _, gC, HC = eval_poly(x1, xe, v1, g1, H1)
        kC = kappa(gC, HC)
        idx = np.array(cell) + blk27
        x0 = xf.copy()
        for _ in range(4):
            X = (idx[:, ::-1] + 0.5)*h - x0
            x, y, z = X[:, 0]/h, X[:, 1]/h, X[:, 2]/h
            M = np.concatenate([np.ones((len(x), 1)), basis9(x, y, z)], axis=1)
            sw = 1.0/np.maximum(np.sqrt(x*x + y*y + z*z), 1e-6)
            f = psi[idx[:, 0], idx[:, 1], idx[:, 2]]
            c, *_ = np.linalg.lstsq(M*sw[:, None], f*sw, rcond=None)
            gD = c[1:4]/h
            HD = np.array([[2*c[4], c[7], c[8]], [c[7], 2*c[5], c[9]], [c[8], c[9], 2*c[6]]])/h**2
            x0 = x0 - c[0]*gD/(gD @ gD)
        kD = kappa(gD, HD)
        return kC, kD, int(np.argmin(dist)) != 13

    cache2 = {}

    def arms2(cell):
        if cell in cache2:
            return cache2[cell]
        xc = centre(cell)
        v0, g0, H0 = prod_fit(cell)
        xf = closest_point(xc, v0, g0, H0, xc)
        _, g, H = eval_poly(xf, xc, v0, g0, H0)
        kA2 = kappa(g, H)
        # B2: re-centre at the closest point; re-project once on the new fit
        x0 = xf.copy()
        for _ in range(3):
            vb, gb, Hb = foot_fit(x0)
            x0 = x0 - vb*gb/(gb @ gb)
        vb, gb, Hb = foot_fit(x0)
        kB2 = kappa(gb, Hb)
        kC, kD, moved = arms3(cell, xf)
        cache2[cell] = (kA2, kB2, kC, kD, moved)
        return cache2[cell]

    cache = {}

    def arms(cell):
        if cell in cache:
            return cache[cell]
        xc = centre(cell)
        # A: fit at the cell centre, Newton foot point on that fit, curvature there
        v0, g0, H0 = fit(xc)
        xf = xc.copy()
        for _ in range(6):
            v, g, H = eval_poly(xf, xc, v0, g0, H0)
            xf = xf - v*g/(g @ g)
        v, g, H = eval_poly(xf, xc, v0, g0, H0)
        kA = kappa(g, H)
        sA = np.linalg.norm(xf - xc)/h
        # B: re-centre the fit at the foot point estimate
        x0 = xc.copy()
        for _ in range(4):
            vb, gb, Hb = fit(x0)
            x0 = x0 - vb*gb/(gb @ gb)
        vb, gb, Hb = fit(x0)
        kB = kappa(gb, Hb)
        cache[cell] = (kA, kB, sA)
        return cache[cell]

    rows = list(csv.DictReader(open(a.dump_in)))
    out = []
    sAs = []
    for q in rows:
        X = np.array([float(q["x"]), float(q["y"]), float(q["z"])])
        frac = np.abs(X/h - np.round(X/h))
        ax = int(np.argmin(frac))
        cl = X.copy(); cl[ax] -= 0.5*h
        cr = X.copy(); cr[ax] += 0.5*h
        il = tuple(np.floor(cl/h).astype(int)[::-1])
        ir = tuple(np.floor(cr/h).astype(int)[::-1])
        a1, a2 = arms(il), arms(ir)
        q["pyCentreFitAtFoot_fp0"] = 0.5*(a1[0] + a2[0])
        q["pyFootCentredFit_fp0"] = 0.5*(a1[1] + a2[1])
        b1, b2 = arms2(il), arms2(ir)
        q["pyProdCellFoot_fp0"] = 0.5*(b1[0] + b2[0])
        q["pyProdFootCentred_fp0"] = 0.5*(b1[1] + b2[1])
        q["pyNearestFitC_fp0"] = 0.5*(b1[2] + b2[2])
        q["pyOwnReweightedD_fp0"] = 0.5*(b1[3] + b2[3])
        sAs += [a1[2], a2[2]]
        out.append(q)
    with open(a.dump_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    # control of the replica: arm A against the solver's per-cell delivery on the same faces
    kA = np.array([q["pyCentreFitAtFoot_fp0"] for q in out], dtype=float)
    kB = np.array([q["pyFootCentredFit_fp0"] for q in out], dtype=float)
    kS = np.array([float(q["solverCellFootEvalFace_fp0"]) for q in out])
    print(f"{a.psi}: faces {len(out)}, cells {len(cache)}, foot distance mean {np.mean(sAs):.3f} h, "
          f"max {np.max(sAs):.3f} h")
    kA2 = np.array([q["pyProdCellFoot_fp0"] for q in out], dtype=float)
    print(f"   F0': replica A2 vs solver per cell: rms {np.sqrt(np.mean((kA2 - kS)**2)):.4f} 1/m, "
          f"max {np.max(np.abs(kA2 - kS)):.4f} 1/m")
    print(f"   arm C: the foot point is nearer to a neighbour centre in "
          f"{sum(v[4] for v in cache2.values())} of {len(cache2)} cells")
    print(f"   arm A vs solver per cell: mean |dk| {np.mean(np.abs(kA - kS)):.3f} 1/m, "
          f"rms {np.sqrt(np.mean((kA - kS)**2)):.3f}; arm B vs solver: rms {np.sqrt(np.mean((kB - kS)**2)):.3f}")


if __name__ == "__main__":
    main()
