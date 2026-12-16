#!/usr/bin/env python3
"""Reference curvature of a TRANSPORTED axisymmetric drop, independent of the fit (2026-12-15).

The oscillating droplet stays axisymmetric about x (the fitted mode tensor of the field runs has
equal y and z entries to four digits). Its zero set is r(theta), theta the polar angle about x.
This script
  1. finds the zero crossings of psi along the mesh edges between neighbouring cells of the
     uniform single-block mesh (linear interpolation of the cell values: position error O(h^2)),
  2. fits r(mu) = sum_{l <= L} a_l P_l(mu), mu = cos(theta), by least squares about the centroid of
     the crossings (a smooth global fit averages the O(h^2) scatter of the crossings),
  3. evaluates the exact mean curvature (sum of the principal curvatures) of that surface of
     revolution (DERIVED, meridian (x, rho) = r (cos theta, sin theta)):
        kappa_m = (r^2 + 2 r'^2 - r r'') / (r^2 + r'^2)^(3/2),
        kappa_a = (r sin(theta) - r' cos(theta)) / (r sin(theta) sqrt(r^2 + r'^2)),
     (r' = dr/dtheta), so kappa = 2/R for a sphere of radius R,
  4. scores every delivery of the per-face dump leiaTestFaceCurvatureField.csv against
     kappa_ref(theta of the face centre): the signed bias and the rms error per bin of cos(theta),
     and the capillary power under the prescribed flow u = diag(g) (x - c) with kappa_ref in place
     of the delivered curvature (the reference power of the CURRENT shape).

Usage: axisym_reference_curvature.py --n 80 --length 0.006 --lmax 10 --gradient -2 1 1
       psi_file dump_file [psi_file dump_file ...]
"""
import argparse
import csv
import math

import numpy as np

MODELS = ["solverCellFootEvalFace_fp0", "solverFootEvalFace_fp0",
          "solverCellCentreInverse_fp1", "solverStabFootFace_fp1",
          # the Python arms of foot_centred_fit_test.py, when the dump carries them
          "pyCentreFitAtFoot_fp0", "pyFootCentredFit_fp0",
          "pyProdCellFoot_fp0", "pyProdFootCentred_fp0",
          "pyNearestFitC_fp0", "pyOwnReweightedD_fp0",
          # the arms of level_set_family_map_test.py (2026-12-16)
          "pyCentreNoExt_fp0", "pyPs1_fp0", "pyLsf1_fp0", "pyPsExact_fp1", "pyLsfTraj_fp0",
          # the arms of trajectory_vtan_test.py (2026-12-16)
          "pyLsf1Traj_fp0", "pyLsf1TrajV_fp0",
          # the arms of sl_transported_v_test.py (2026-12-17)
          "pyLsf1SLV_fp0", "pyLsf1EmuPsi_fp0",
          # zero_set_fit_test.py (2026-12-17)
          "pyZeroSetFit_fp0", "pyZeroSetQuadric_fp0"]


def read_internal(path, ncells):
    with open(path) as fh:
        txt = fh.read()
    i = txt.index("internalField")
    start = txt.index("(", txt.index("List<", i)) + 1
    end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]


def zero_crossings(psi, xc):
    pts = []
    for ax in range(3):
        a = np.take(psi, range(psi.shape[ax] - 1), axis=ax)
        b = np.take(psi, range(1, psi.shape[ax]), axis=ax)
        m = (a*b < 0)
        idx = np.nonzero(m)
        w = a[m]/(a[m] - b[m])
        coords = [xc[idx[k]] for k in range(3)]   # k: array axis 0 = z, 1 = y, 2 = x
        h = xc[1] - xc[0]
        coords[ax] = coords[ax] + w*h
        pts.append(np.stack([coords[2], coords[1], coords[0]], axis=1))   # (x, y, z)
    return np.concatenate(pts)


def legendre(l, mu):
    return np.polynomial.legendre.legval(mu, [0]*l + [1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--lmax", type=int, default=10)
    ap.add_argument("--gradient", nargs=3, type=float, default=[-2.0, 1.0, 1.0])
    ap.add_argument("pairs", nargs="+")
    a = ap.parse_args()
    n, L = a.n, a.length
    h = L/n
    xc = (np.arange(n) + 0.5)*h
    g = a.gradient
    nb = 6
    for k in range(0, len(a.pairs), 2):
        psi = read_internal(a.pairs[k], n**3).reshape(n, n, n)
        P = zero_crossings(psi, xc)
        c = P.mean(axis=0)
        d = P - c
        r = np.linalg.norm(d, axis=1)
        mu = d[:, 0]/r
        M = np.stack([legendre(l, mu) for l in range(a.lmax + 1)], axis=1)
        coef, *_ = np.linalg.lstsq(M, r, rcond=None)
        fitres = r - M @ coef
        leg = np.polynomial.legendre.Legendre(coef)

        def kappa_ref(theta):
            mu_ = np.cos(theta)
            rr = leg(mu_)
            dr_dmu = leg.deriv(1)(mu_)
            d2r_dmu2 = leg.deriv(2)(mu_)
            st = np.sin(theta)
            r1 = -st*dr_dmu
            r2 = st*st*d2r_dmu2 - mu_*dr_dmu
            km = (rr**2 + 2*r1**2 - rr*r2)/(rr**2 + r1**2)**1.5
            ka = (rr*st - r1*mu_)/(rr*st*np.sqrt(rr**2 + r1**2))
            return km + ka

        rows = list(csv.DictReader(open(a.pairs[k + 1])))
        X = np.array([[float(q["x"]), float(q["y"]), float(q["z"])] for q in rows])
        D = X - c
        th = np.arccos(np.clip(D[:, 0]/np.linalg.norm(D, axis=1), -1, 1))
        th = np.clip(th, 1e-6, math.pi - 1e-6)
        kr = kappa_ref(th)
        magSf = np.array([float(q["magSf"]) for q in rows])
        sng = np.array([float(q["snGradAlpha"]) for q in rows])
        # power under the prescribed flow (uniform hex mesh: the face normal is the grid axis)
        frac = np.abs((X/h) - np.round(X/h))
        axis = np.argmin(frac, axis=1)
        u = np.array([g[axis[i]]*(X[i, axis[i]] - c[axis[i]]) for i in range(len(X))])
        w = sng*h*u*magSf
        Pref = np.sum(kr*w)
        mub = np.cos(th)
        bins = np.minimum(((mub + 1)/2*nb).astype(int), nb - 1)
        wt = np.abs(sng)*magSf
        print(f"{a.pairs[k]}")
        print(f"   crossings {len(P)}, centre offset {np.linalg.norm(c - L/2)/h:.3f} h, "
              f"Legendre a_0..a_4 = " + " ".join("%+.4e" % v for v in coef[:5])
              + f", rms fit residual {np.sqrt(np.mean(fitres**2))/h:.4f} h")
        print(f"   kappa_ref at the pole {kappa_ref(np.array([1e-6]))[0]:.2f}, at the equator "
              f"{kappa_ref(np.array([math.pi/2]))[0]:.2f} 1/m; P_ref = {Pref:.6e}")
        print("   bins cos(theta)                " + " ".join("%+9.2f" % ((i + 0.5)/nb*2 - 1) for i in range(nb)))
        for m in MODELS:
            if m not in rows[0]:
                continue
            km = np.array([float(q[m]) for q in rows])
            e = km - kr
            bias = [np.sum((wt*e)[bins == i])/max(np.sum(wt[bins == i]), 1e-300) for i in range(nb)]
            rms = math.sqrt(np.sum(wt*e*e)/np.sum(wt))
            emean = np.sum(wt*e)/np.sum(wt)
            rmsc = math.sqrt(np.sum(wt*(e - emean)**2)/np.sum(wt))
            Pm = np.sum(km*w)
            # the projection removes a uniform curvature error; the L2 about the force-weighted mean is the
            # part of the error that can reach the velocity (2026-12-17)
            print(f"   {m:28s} rel L2 (force weights) {rms/np.mean(kr):.3e}  about the mean {rmsc/np.mean(kr):.3e}  P/P_ref-1 {Pm/Pref - 1:+.3e}  bias:"
                  + " ".join("%+9.2f" % v for v in bias))


if __name__ == "__main__":
    main()
