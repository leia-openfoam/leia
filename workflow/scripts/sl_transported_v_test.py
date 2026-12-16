#!/usr/bin/env python3
"""Delta_s V from V = 1/|grad psi| TRANSPORTED WITH THE PRODUCTION SL OPERATOR: static test on the transported
states (2026-12-17; STATUS 11.49 item 27).

CONTEXT. Item 26: V from the EXACT backward characteristics carries the grid-scale strain of the coupled
velocity, which the discrete psi does not carry (correlation of the surface Laplacians 0.14 to 0.41). The
consistent estimate is V transported with the same discrete operator as psi, plus its source:
    D ln V/Dt = n.(grad u).n      (DERIVED from D grad psi/Dt = -(grad u)^T grad psi).
An in-solver implementation would do exactly this: one more transported cell field.

EMULATOR (offline, uniform N = 80, the field run qvDropOscN80CellFields):
  per step, fixed dt of the run (7.05443e-6 s), on a box around the droplet:
    x_d = x_c - dt u + dt^2/2 (grad u) u     (taylorCellGradient; u and grad u at the cell centre, at
                                              t^{n+1/2}, linear in time between the writes of U every
                                              0.25 ms; grad u by central differences; the solver traces
                                              with reconstruct(phi), here U: an approximation)
    psi^{n+1}_c = q_c[psi^n](x_d)            the anchored 9-term weighted least-squares fit over the 26
    V^{n+1}_c   = q_c[V^n](x_d) exp(dt n.(grad u).n)   neighbours, squared weights 1/|d|^2 (the production
                                              fit); n from the fit of psi^{n+1}
  initial psi: the written t = 0 field; initial V = 1/|grad psi0| of its exact global quadric.
At each state time: the map kappa_c + psi_c (Delta_s V + |A|^2 V) with kappa_c, psi_c, n, |A|^2 V from the
production fit of the WRITTEN psi and Delta_s V from the fit of the transported V (one variable against
pyLsf1, item 25).
ARMS: pyLsf1SLV (the test); pyLsf1EmuPsi (the fit-based map on the EMULATED psi: emulator control).

PRE-REGISTERED READ-OUT (2026-12-17, before the run), power error in % of the initial power
(axisym_reference_curvature.py) at 0, 0.5, 1, 2, 3 ms:
  E1 emulator: rms(psi_emulated - psi_written)/(|g| h) on the support cells below the departure of the
     written psi from the exact characteristic solution (0.0072, 0.0136, 0.0196, 0.0210 h, item 26), and
     pyLsf1EmuPsi within 1 %-point of pyLsf1 at every state. Else the emulator does not represent the
     solver's transport and the test arm is not read.
  H2 SUPPORTED (a candidate for an in-solver test) if |pyLsf1SLV| stays within 2.5 % at every state with a
     relative L2 at 2 and 3 ms not above pyLsf1's (1.65e-2, 2.30e-2). FALSIFIED if pyLsf1SLV stays within
     1.5 %-points of pyLsf1 at 2 and 3 ms (-4.26, -5.34): then V transported as its own field gives the same
     Delta_s V as the fit of psi. Anything between is reported as it is.

Usage: sl_transported_v_test.py --case <field-run case> --cs <dir with cell_<t>/> --times t1 ... --dump-in dumpTraj.csv --dump-out dumpSLV.csv
"""
import argparse
import csv
import os
import re

import numpy as np

import importlib.util
_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("lsf", os.path.join(_here, "level_set_family_map_test.py"))
lsf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lsf)
_spec2 = importlib.util.spec_from_file_location("tvt", os.path.join(_here, "trajectory_vtan_test.py"))
tvt = importlib.util.module_from_spec(_spec2)
_spec2.loader.exec_module(tvt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--dt", type=float, default=7.05443e-6)
    ap.add_argument("--case", required=True)
    ap.add_argument("--cs", required=True)
    ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--dump-in", default="dumpTraj.csv")
    ap.add_argument("--dump-out", default="dumpSLV.csv")
    ap.add_argument("--margin", type=float, default=0.6e-3, help="box half-width beyond the largest semi-axis")
    ap.add_argument("--velocity", default="U", choices=["U", "phi"], help="U, or reconstruct(phi) as the solver's trace")
    ap.add_argument("--save", default="", help="write Delta_s V per support cell to <cs>/cell_<t>/<save>.npz")
    a = ap.parse_args()
    n, L, dt = a.n, a.length, a.dt
    h = L/n
    nc = n**3
    wtimes = sorted([d for d in os.listdir(a.case) if re.fullmatch(r"[0-9.e+-]+", d)], key=float)
    tw = np.array([float(t) for t in wtimes])
    # box of cells around the droplet
    half = 1.1e-3 + a.margin
    lo = int(np.floor((L/2 - half)/h)); hi = int(np.ceil((L/2 + half)/h))
    sl = slice(lo, hi)
    m = hi - lo
    print(f"box: cells {lo}..{hi - 1} ({m}^3 = {m**3})")
    U, GU = [], []
    for t in wtimes:
        u = tvt.read_velocity(a.case, t, n, h, a.velocity)
        gr = np.zeros((n, n, n, 3, 3))
        for comp in range(3):
            dz, dy, dx = np.gradient(u[..., comp], h)
            gr[..., comp, 0], gr[..., comp, 1], gr[..., comp, 2] = dx, dy, dz
        U.append(u[sl, sl, sl]); GU.append(gr[sl, sl, sl])
    U, GU = np.array(U), np.array(GU)

    def vel(s):
        k = int(np.clip(np.searchsorted(tw, s) - 1, 0, len(tw) - 2))
        th = (s - tw[k])/(tw[k + 1] - tw[k])
        return (1 - th)*U[k] + th*U[k + 1], (1 - th)*GU[k] + th*GU[k + 1]

    psi = tvt.read_field(os.path.join(a.case, wtimes[0], "psi"), nc, 1).reshape(n, n, n)[sl, sl, sl].copy()
    kk, jj, ii = np.meshgrid(np.arange(m), np.arange(m), np.arange(m), indexing="ij")
    Xb = np.stack([(lo + ii + 0.5)*h, (lo + jj + 0.5)*h, (lo + kk + 0.5)*h], axis=-1) - L/2
    bandq = (np.abs(psi) < 0.05*np.max(np.abs(psi))).reshape(-1)
    x, y, z = Xb.reshape(-1, 3)[bandq].T
    M = np.stack([np.ones_like(x), x, y, z, x*x, y*y, z*z, x*y, x*z, y*z], axis=1)
    cq, *_ = np.linalg.lstsq(M, psi.reshape(-1)[bandq], rcond=None)
    A0 = np.array([[2*cq[4], cq[7], cq[8]], [cq[7], 2*cq[5], cq[9]], [cq[8], cq[9], 2*cq[6]]])
    V = 1.0/np.linalg.norm(cq[1:4] + Xb @ A0, axis=-1)
    print(f"initial quadric residual rms {np.sqrt(np.mean((M @ cq - psi.reshape(-1)[bandq])**2)):.3e} on {bandq.sum()} cells")
    nb26 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)
                     if (dk, dj, di) != (0, 0, 0)])
    D26 = nb26[:, ::-1].astype(float)
    xx, yy, zz = D26[:, 0], D26[:, 1], D26[:, 2]
    M9 = np.stack([xx, yy, zz, xx*xx, yy*yy, zz*zz, xx*yy, xx*zz, yy*zz], axis=-1)
    sw = 1.0/np.linalg.norm(D26, axis=1)
    P9 = np.linalg.pinv(M9*sw[:, None])

    def coeffs(F):
        """9 fit coefficients (units of h) for every interior cell of the box: shape (9, m-2, m-2, m-2)."""
        Fc = F[1:-1, 1:-1, 1:-1]
        st = np.stack([F[1 + o[0]:m - 1 + o[0], 1 + o[1]:m - 1 + o[1], 1 + o[2]:m - 1 + o[2]] - Fc for o in nb26])
        return np.tensordot(P9, st*sw[:, None, None, None], axes=(1, 0))

    def evaluate(F, c, d):
        """q_c(d), d displacement in units of h, shape (m-2, m-2, m-2, 3) as (dx, dy, dz)."""
        dx, dy, dz = d[..., 0], d[..., 1], d[..., 2]
        return F[1:-1, 1:-1, 1:-1] + c[0]*dx + c[1]*dy + c[2]*dz + c[3]*dx*dx + c[4]*dy*dy + c[5]*dz*dz \
            + c[6]*dx*dy + c[7]*dx*dz + c[8]*dy*dz

    states = {}
    targets = sorted(float(t) for t in a.times)
    tcur, step = 0.0, 0
    if targets and targets[0] == 0.0:
        states[0.0] = (psi.copy(), V.copy())
    while targets and tcur < targets[-1] - 0.5*dt:
        u, gu = vel(tcur + 0.5*dt)
        ui, gi = u[1:-1, 1:-1, 1:-1], gu[1:-1, 1:-1, 1:-1]
        disp = -dt*ui + 0.5*dt*dt*np.einsum("...ij,...j->...i", gi, ui)
        d = disp/h
        cp = coeffs(psi); cv = coeffs(V)
        pn = evaluate(psi, cp, d)
        vn = evaluate(V, cv, d)
        psi2 = psi.copy(); psi2[1:-1, 1:-1, 1:-1] = pn
        c2 = coeffs(psi2)
        g = np.stack([c2[0], c2[1], c2[2]], axis=-1)/h
        nn = g/np.maximum(np.linalg.norm(g, axis=-1, keepdims=True), 1e-300)
        enn = np.einsum("...i,...ij,...j->...", nn, gi, nn)
        V2 = V.copy(); V2[1:-1, 1:-1, 1:-1] = vn*np.exp(dt*enn)
        psi, V = psi2, V2
        tcur += dt; step += 1
        for tt in targets:
            if abs(tcur - tt) < 0.5*dt and tt not in states:
                states[tt] = (psi.copy(), V.copy())
                print(f"state t = {tt:.6g} reached at step {step}")
    nbfull = nb26

    def fit9(fc, fn):
        c = P9 @ (sw*(fn - fc))
        g = c[:3]/h
        H = np.array([[2*c[3], c[6], c[7]], [c[6], 2*c[4], c[8]], [c[7], c[8], 2*c[5]]])/h**2
        return g, H

    for t in a.times:
        tt = float(t)
        pe, Ve = states[min(states, key=lambda s: abs(s - tt))]
        cdir = os.path.join(a.cs, "cell_" + t)
        psiw = tvt.read_field(os.path.join(cdir, "0", "psi"), nc, 1).reshape(n, n, n)
        rows = list(csv.DictReader(open(os.path.join(cdir, a.dump_in))))
        faces, cells = [], set()
        for q in rows:
            X = np.array([float(q["x"]), float(q["y"]), float(q["z"])])
            frac = np.abs(X/h - np.round(X/h))
            ax = int(np.argmin(frac))
            cl = X.copy(); cl[ax] -= 0.5*h
            cr = X.copy(); cr[ax] += 0.5*h
            il = tuple(np.floor(cl/h).astype(int)[::-1]); ir = tuple(np.floor(cr/h).astype(int)[::-1])
            faces.append((il, ir)); cells.update([il, ir])
        k_slv, k_emu, dpsi, lapW, lapE, lapV, Vrel = {}, {}, [], [], [], [], []
        for c in sorted(cells):
            b = tuple(np.array(c) - lo)
            nbw = np.array([psiw[tuple(np.array(c) + o)] for o in nbfull])
            nbe = np.array([pe[tuple(np.array(b) + o)] for o in nbfull])
            nbv = np.array([Ve[tuple(np.array(b) + o)] for o in nbfull])
            pc = psiw[c]
            g, H = fit9(pc, nbw)
            lapsV, A2V, kc = lsf.map_terms(g, H)
            gm = np.linalg.norm(g); nn = g/gm
            gV, HV = fit9(Ve[b], nbv)
            lapS = np.trace(HV) - nn @ HV @ nn - kc*(nn @ gV)
            k_slv[c] = kc + pc*(lapS + A2V)
            ge, He = fit9(pe[b], nbe)
            lE, A2E, kE = lsf.map_terms(ge, He)
            k_emu[c] = kE + pe[b]*(lE + A2E)
            dpsi.append((pe[b] - pc)/gm/h); lapW.append(lapsV); lapE.append(lE); lapV.append(lapS)
            Vrel.append(Ve[b]*gm - 1)
        dpsi, lapW, lapE, lapV, Vrel = map(np.array, (dpsi, lapW, lapE, lapV, Vrel))
        print(f"t = {t}: {len(cells)} support cells")
        print(f"   E1: psi_emulated - psi_written rms {np.sqrt(np.mean(dpsi**2)):.4f} h, max {np.max(np.abs(dpsi)):.4f} h")
        print(f"   V_SL vs 1/|g_written|: relative rms {np.sqrt(np.mean(Vrel**2)):.3e}")
        print(f"   Delta_s V rms: fit of written psi {np.sqrt(np.mean(lapW**2)):.3e}, fit of emulated psi "
              f"{np.sqrt(np.mean(lapE**2)):.3e} (corr with written {np.corrcoef(lapW, lapE)[0, 1]:+.3f}), "
              f"transported V {np.sqrt(np.mean(lapV**2)):.3e} (corr with written fit {np.corrcoef(lapW, lapV)[0, 1]:+.3f})")
        if a.save:
            np.savez(os.path.join(cdir, a.save + ".npz"), cells=np.array(sorted(cells)), lap_fit=lapW, lap_slv=lapV)
        for q, (il, ir) in zip(rows, faces):
            q["pyLsf1SLV_fp0"] = 0.5*(k_slv[il] + k_slv[ir])
            q["pyLsf1EmuPsi_fp0"] = 0.5*(k_emu[il] + k_emu[ir])
        with open(os.path.join(cdir, a.dump_out), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
