#!/usr/bin/env python3
"""The side-scaled fit on the transported level set of the coupled oscillating droplet, against the exact curvature
of the fitted ellipsoid (2026-12-20, STATUS 11.49 item 53). A STATIC test on stored fields; no solver.

IDEA. The zero set of psi does not change under psi -> F(psi), F monotone, F(0) = 0. The transported level set has a
jump of |grad psi| AT its zero set (item 36: 40 % at 3 ms), psi = F(q) with q smooth and F piecewise smooth. The
per-cell fit puts a quadric through values on both sides of the kink. The side-scaled fit writes the inverse map with
the data, q = psi + gamma1 psi+ + gamma2 (psi+)^2/|g| (psi+ = max(psi, 0)), linear in the gammas, and fits the
anchored quadric of q and the gammas in ONE weighted least-squares problem on the same 26 neighbours (9 + 1 or
9 + 2 unknowns). The curvature is that of the zero set of q at the foot point of the cell centre. No free
parameter; exact for a quadric (gamma = 0) and for a quadric with a different scale on each side.

Input: a reconstructed case on the uniform N^3 box (blockMesh cell order), psi and alpha.water at the given times.
Reference: the ellipsoid with the second moments of alpha, its mean curvature at the closest point of the face centre
(validated on interFlow heightFunction: l = 2 stiffness error -0.000, item 52).
Per time and fit (cell = production data model, sp1, sp2; face value = mean of the two cells; weights
|alpha_o - alpha_n|): the weighted mean of dk R, the stiffness error (P2 moment of dk over the P2 moment of the exact
curvature), the rms of dk R about its P0, P2, P4 fit (rough part), the rms of gamma1.

PRE-REGISTERED (2026-12-20, before the first run on transported data; the laptop linear response on a sharp kink
gave S = 1.23 -> 0.92 and rest 0.83 -> 0.12 at R/h = 13.3):
  T0 at t = 0 (signed distance, no kink): sp1 and sp2 equal the per-cell fit within 10 % in the rough rms.
  T1 SUPPORTED if, at every time from 2.5 ms on, sp2 lowers BOTH the rough rms and the absolute stiffness error of
     the per-cell fit by at least 2 times. FALSIFIED if the rough rms falls by less than 1.3 times at the times after
     10 ms: the error is then not a piecewise scaling of psi at the zero set (the kink is spread, or the zero set
     itself carries the error), and the side scaling is no fix.
  T2 (wrong-reason check) the mean bias |dkMean R| does not rise above the per-cell one.
Usage: side_scaled_fit_test.py --case DIR --times t1 t2 ... [--n 80] [--length 0.006] [--kinds cell,sp1,sp2]"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

def read_internal(path, ncells):
    with open(path) as fh:
        txt = fh.read()
    i = txt.index("internalField")
    j = txt.index("(", i)
    k = txt.index(")", j)
    a = np.array(txt[j+1:k].split(), float)
    assert a.size == ncells, (a.size, ncells)
    return a

def ellipsoid_curvature(y, a2):
    """mean curvature (sum of principal curvatures) at the closest point of y (n,3) on sum x_j^2/a2_j = 1."""
    t = np.zeros(len(y))
    for _ in range(40):
        q = a2[None, :] + t[:, None]
        g = np.sum(a2[None, :]*y**2/q**2, axis=1) - 1
        dg = -2*np.sum(a2[None, :]*y**2/q**3, axis=1)
        t -= g/dg
    x = a2[None, :]*y/(a2[None, :] + t[:, None])
    gF = 2*x/a2[None, :]
    HgF = 2*gF/a2[None, :]
    mg = np.linalg.norm(gF, axis=1)
    return (mg**2*np.sum(2/a2) - np.sum(gF*HgF, axis=1))/mg**3, np.sum((y - x)*gF, axis=1)/mg

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True); ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--n", type=int, default=80); ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--kinds", default="cell,sp1,sp2")
    ap.add_argument("--alpha", default="alpha.water")
    ap.add_argument("--phi", action="store_true", help="item 64: power of the curvature error on the stored face flux, "
                    "P_err = sigma sum_f dk_f phi_f (alpha_N - alpha_P) (needs <time>/phi and constant/polyMesh)")
    ap.add_argument("--sigma", type=float, default=0.07274)
    ap.add_argument("--shape", action="store_true", help="item 67: the l = 2 amplitude of the zero set of each fit (the "
                    "closest points of the cells that hold them), next to the amplitude from the moments of alpha")
    a = ap.parse_args()
    if a.phi:
        def read_labels(path):
            txt = open(path).read(); j = txt.index("(", txt.index("}")); k = txt.index(")", j)
            return np.array(txt[j+1:k].split(), np.int64)
        own = read_labels(os.path.join(a.case, "constant/polyMesh/owner")); nei = read_labels(os.path.join(a.case, "constant/polyMesh/neighbour"))
        fkey = own[:len(nei)]*(a.n**3) + nei          # internal faces: sorted by owner, then neighbour
        forder = np.argsort(fkey); fkey = fkey[forder]
    n, L = a.n, a.length; h = L/n
    ax = (np.arange(n) + .5)*h
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    kinds = a.kinds.split(",")
    fits = {"eql": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2, 1.0, 1.0, True), "eq5p2": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2, 1.0, 2.0), "eq5p3": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2, 1.0, 3.0),
            "eq5p4": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2, 1.0, 4.0), "eq5n3": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2, 3.0, 1.0),
            "eq2": clr.fit_elemq2, "eq": clr.fit_elemq, "eq5": lambda p, i, hh: clr.fit_elemq(p, i, hh, None, 2),
            "liq": clr.fit_liquid, "liqd": clr.fit_deep, "liqn": lambda p, i, hh: clr.fit_deep(p, i, hh, True, False),
            "alld": lambda p, i, hh: clr.fit_deep(p, i, hh, False, True), "cell": clr.fit, "sp1": lambda p, i, hh: clr.fit_side(p, i, hh, 1), "sp2": lambda p, i, hh: clr.fit_side(p, i, hh, 2),
            "jump": clr.fit_jump, "os": clr.fit_own_side,
            "w5": lambda p, i, hh: clr.fit_wide(p, i, hh, 2, 2), "w5s": lambda p, i, hh: clr.fit_wide(p, i, hh, 2, 2, True),
            "w5u": lambda p, i, hh: clr.fit_wide(p, i, hh, 2, 0), "w5us": lambda p, i, hh: clr.fit_wide(p, i, hh, 2, 0, True),
            "w3s": lambda p, i, hh: clr.fit_wide(p, i, hh, 1, 2, True)}
    print("time(ms)  kind   nSup  eps     dkMean R  stiffErr   roughRms R  gradAcross R/h  |gamma1| rms  nScaled")
    for tn in a.times:
        psi = read_internal(os.path.join(a.case, tn, "psi"), n**3).reshape(n, n, n).transpose(2, 1, 0)
        if a.alpha == "fromPsi":
            # no stored alpha (a replay writes psi only): the fraction of a cube cut by the plane of the cell's
            # central-difference gradient, 0.5 - d/(h sum |n_i|) clipped; used for the moments and the face weights
            gx = np.gradient(psi, h)
            gs = np.abs(gx[0]) + np.abs(gx[1]) + np.abs(gx[2])
            sg0 = 1.0 if psi[n//2, n//2, n//2] < 0 else -1.0
            al = 0.5 - sg0*psi/np.maximum(gs*h, 1e-300)
        else:
            al = read_internal(os.path.join(a.case, tn, a.alpha), n**3).reshape(n, n, n).transpose(2, 1, 0)
        al = np.clip(al, 0, 1)
        if a.phi:
            phi = read_internal(os.path.join(a.case, tn, "phi"), len(nei))
        Vw = al.sum()*h**3
        xc = np.array([(al*X).sum(), (al*Y).sum(), (al*Z).sum()])*h**3/Vw
        a2 = 5*np.array([(al*(X-xc[0])**2).sum(), (al*(Y-xc[1])**2).sum(), (al*(Z-xc[2])**2).sum()])*h**3/Vw
        R = (3*Vw/(4*np.pi))**(1/3.0)
        eps = (a2[0] - .5*(a2[1] + a2[2]))/(3*R**2)
        faces = []; sup = np.zeros(al.shape, bool)
        for d in range(3):
            s0 = [slice(3, n-4)]*3; s1 = [slice(3, n-4)]*3; s1[d] = slice(4, n-3)
            w = np.abs(al[tuple(s0)] - al[tuple(s1)])
            ii = np.argwhere(w > 1e-6) + 3; jj = ii.copy(); jj[:, d] += 1
            faces.append((ii, jj, w[w > 1e-6], d))
            sup[tuple(ii.T)] = True; sup[tuple(jj.T)] = True
        idx = np.argwhere(sup)
        supmap = -np.ones(al.shape, int); supmap[sup] = np.arange(len(idx))
        sgn = 1.0 if psi[n//2, n//2, n//2] < 0 else -1.0     # psi increases outwards -> kappa = div n > 0
        clr.EXCL = sup                                        # the deep fits do not read the support cells (item 67)
        for kind in kinds:
            pc0, g0, H0 = clr.fit(sgn*psi, idx, h)
            # item 66: "<kind>@<mode>" chooses which of the two cells of a face gives the face value:
            #   cut  the cell that holds its own closest point (both or none: the mean);  near  the cell whose centre is
            #   nearer to the zero set of its own quadric;  in / out  the cell with psi < 0 / psi > 0 (same side: the mean)
            kind, _, fmode = kind.partition("@")
            s0 = clr.foot(pc0, g0, H0); dist0 = np.linalg.norm(s0, axis=1); cut0 = np.max(np.abs(s0), axis=1) <= 0.5*h*(1 + 1e-9)
            if kind.startswith("rd"):                    # curvature from a reconstructed distance (item 64)
                kc = clr.rd_kappa(sgn*psi, idx, h, kind); pc, g, H = pc0, g0, H0
            else:
                pc, g, H = fits[kind](sgn*psi, idx, h)
                s = clr.foot(pc, g, H)
                kc = clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)
            gam = np.zeros(len(idx)); scaled = np.abs(pc - pc0) + np.linalg.norm(g - g0, axis=1) > 0
            if a.shape:
                sk = clr.foot(pc, g, H) if not kind.startswith("rd") else s0
                hold = np.max(np.abs(sk), axis=1) <= 0.5*h*(1 + 1e-9)
                xs = np.stack([X[tuple(idx.T)], Y[tuple(idx.T)], Z[tuple(idx.T)]], 1)[hold] + sk[hold] - xc[None, :]
                rr = np.linalg.norm(xs, axis=1); mu_ = xs[:, 0]/rr
                Bs = np.c_[np.ones_like(mu_), .5*(3*mu_**2 - 1), .125*(35*mu_**4 - 30*mu_**2 + 3)]
                cs, *_ = np.linalg.lstsq(Bs, rr, rcond=None)
                print(f"SHAPE {float(tn):.9g} {kind} epsAlpha {eps:+.6f} R0 {cs[0]:.6e} e2 {cs[1]/cs[0]:+.6f} e4 {cs[2]/cs[0]:+.6f} "
                      f"n {int(hold.sum())} rms {np.sqrt(np.mean((rr - Bs @ cs)**2))/h:.4f}", flush=True)
                continue
            kf, wf, xf, pw = [], [], [], []
            for ii, jj, w, d in faces:
                ia = supmap[tuple(ii.T)]; ib = supmap[tuple(jj.T)]
                wa = np.full(len(ia), .5)
                if fmode == "cut":
                    wa = np.where(cut0[ia] == cut0[ib], .5, cut0[ia].astype(float))
                elif fmode == "near":
                    wa = (dist0[ia] <= dist0[ib]).astype(float)
                elif fmode in ("in", "out"):
                    ina = pc0[ia] < 0; inb = pc0[ib] < 0
                    wa = np.where(ina == inb, .5, (ina if fmode == "in" else ~ina).astype(float))
                kf.append(wa*kc[ia] + (1 - wa)*kc[ib]); wf.append(w)
                if a.phi:                                # lattice cell (i, j, k) is cell i + n (j + n k) of blockMesh
                    ci = ii[:, 0] + n*(ii[:, 1] + n*ii[:, 2]); cj = jj[:, 0] + n*(jj[:, 1] + n*jj[:, 2])
                    f = forder[np.searchsorted(fkey, ci*(n**3) + cj)]
                    pw.append(a.sigma*phi[f]*(al[tuple(jj.T)] - al[tuple(ii.T)]))
                x = np.stack([X[tuple(ii.T)], Y[tuple(ii.T)], Z[tuple(ii.T)]], 1); x[:, d] += .5*h
                xf.append(x)
            kf = np.concatenate(kf); wf = np.concatenate(wf); xf = np.concatenate(xf) - xc[None, :]
            kex, dist = ellipsoid_curvature(xf, a2)
            dk = kf - kex
            mu = xf[:, 0]/np.linalg.norm(xf, axis=1)
            B = np.c_[np.ones_like(mu), .5*(3*mu**2 - 1), .125*(35*mu**4 - 30*mu**2 + 3)]
            sw = np.sqrt(wf)
            cd, *_ = np.linalg.lstsq(B*sw[:, None], dk*sw, rcond=None)
            ce, *_ = np.linalg.lstsq(B*sw[:, None], kex*sw, rcond=None)
            rough = dk - B @ cd
            # the gradient of the rough part across the interface (per cell of distance)
            cg = np.sum(wf*rough*dist)/np.sum(wf*dist**2)*h
            g1 = np.sqrt(np.mean((np.linalg.norm(g, axis=1)/np.linalg.norm(g0, axis=1) - 1)[scaled]**2)) if scaled.any() else 0.0
            if a.phi:
                pw_ = np.concatenate(pw)
                print(f"POWER {float(tn):.9g} {kind + ('@' + fmode if fmode else '')} Perr {np.sum(pw_*dk):+.6e} Pex {np.sum(pw_*kex):+.6e} PerrSmooth {np.sum(pw_*(B @ cd)):+.6e} "
                      f"rough {np.sqrt(np.sum(wf*rough**2)/np.sum(wf))*R:.4f} mean {np.sum(wf*dk)/np.sum(wf)*R:+.4f} across {cg*R:+.4f}", flush=True)
                continue
            print(f"{float(tn)*1e3:7.2f}  {kind:5s} {len(idx):5d} {eps:+.4f}  {np.sum(wf*dk)/np.sum(wf)*R:+.4f}   "
                  f"{(cd[1]/ce[1] if abs(ce[1])*R > 0.02 else float('nan')):+.3f}     {np.sqrt(np.sum(wf*rough**2)/np.sum(wf))*R:.4f}     "
                  f"{cg*R:+.4f}        {g1:.3f}       {int(scaled.sum())}", flush=True)

if __name__ == "__main__":
    main()
