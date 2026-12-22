#!/usr/bin/env python3
"""One semi-Lagrangian step across the jump of |grad psi|: the plain quadric against the side-scaled quadric, on the
stored psi and U of the coupled per-cell run (2026-12-22, STATUS 11.49 item 56). A STATIC test, no solver.

HYPOTHESIS H-TRANSPORT-KINK (item 54): the transport interpolates psi with a smooth quadric across the jump of
|grad psi| at the zero set, so the zero set moves with a speed error that is locked to the mesh, and this makes the
grid-scale corrugation whose curvature the capillary force then works against.

MEASUREMENT. For every cell within one cell of the zero set, at a stored time: the departure point x_d = x_c - U_c dt
(first order; the same for both fits) and the new value from (a) the production data model, the anchored 27-point
quadric of psi, and (b) the one-term side-scaled quadric (q = psi + gamma psi+, mapped back), which is exact for a
quadric with a different scale on each side. D = psi_a - psi_b is the part of one step that the smooth quadric gets
wrong if the field is such a scaled quadric. e = D/(|g| |u_n| dt) is this part as a fraction of the normal
displacement of the step, i.e. a relative error of the speed of the level set at that cell.

PRE-REGISTERED (2026-12-22, before the run). DERIVED need: the measured grid-scale curvature (2 to 3.3 % of kappa) is a
position error of the zero set of about 1e-3 h at a wavelength of 4 h; a mesh-locked speed error e changes sign as the
zero set crosses a cell, so it leaves a position error of the order of 0.3 e h per cell crossed.
  D1 SUPPORTED if the rms of e over the cells with |d| < 0.5 h is 1 % or more at the times after 2.5 ms.
  D1 FALSIFIED if it is below 0.3 %: the smooth quadric then moves the zero set with the speed of the scaled quadric to
     within what the corrugation needs, and the kink in the transport is not the source.
  D2 (reported) the mean of e per bin of the signed distance d/h: a dependence on d/h is the mesh-locked part.
  Wrong-reason check: where |u_n| dt is below 1e-3 of its largest value in the band the cell is left out (e is a
  ratio); the number of cells left out is printed.
Usage: sl_step_kink_defect.py --case DIR --times t1 t2 ... --dt 7.05443e-6 [--n 80] [--length 0.006]"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

def read_field(path, ncells, ncomp):
    txt = open(path).read()
    i = txt.index("internalField"); j = txt.index("(", i)
    if ncomp == 1:
        k = txt.index(")", j)
        a = np.array(txt[j+1:k].split(), float)
    else:
        k = txt.index("boundaryField", j)
        a = np.array(txt[j+1:k].replace("(", " ").replace(")", " ").replace(";", " ").split(), float)[:ncells*3].reshape(ncells, 3)
    assert a.shape[0] == ncells, (a.shape, ncells)
    return a

ap = argparse.ArgumentParser()
ap.add_argument("--case", required=True); ap.add_argument("--times", nargs="+", required=True)
ap.add_argument("--dt", type=float, required=True)
ap.add_argument("--n", type=int, default=80); ap.add_argument("--length", type=float, default=0.006)
a = ap.parse_args()
n = a.n; h = a.length/n
print("time(ms)  cells(|d|<h)  left out  rms gamma  rms |u_n|dt/h   rms D/(|g| h)   rms e (|d|<0.5h)  rms e (|d|<h)   mean e by d/h: -1..-.5  -.5..0   0...5   .5..1")
for tn in a.times:
    psi = read_field(os.path.join(a.case, tn, "psi"), n**3, 1).reshape(n, n, n).transpose(2, 1, 0)
    U = read_field(os.path.join(a.case, tn, "U"), n**3, 3).reshape(n, n, n, 3).transpose(2, 1, 0, 3)
    sgn = 1.0 if psi[n//2, n//2, n//2] < 0 else -1.0
    psi = sgn*psi
    gx = np.gradient(psi, h)
    gm = np.sqrt(gx[0]**2 + gx[1]**2 + gx[2]**2)
    band = np.abs(psi) < gm*h
    band[:3] = band[-3:] = False; band[:, :3] = band[:, -3:] = False; band[:, :, :3] = band[:, :, -3:] = False
    idx = np.argwhere(band)
    pc, g, H = clr.fit(psi, idx, h)
    qc, gq, Hq = clr.fit_side(psi, idx, h, 1)
    gam = clr.side_gamma(psi, idx, h)
    u = U[idx[:, 0], idx[:, 1], idx[:, 2]]
    d = -u*a.dt
    pa = pc + np.einsum("ni,ni->n", g, d) + .5*np.einsum("ni,nij,nj->n", d, H, d)
    qd = qc + np.einsum("ni,ni->n", gq, d) + .5*np.einsum("ni,nij,nj->n", d, Hq, d)
    pb = np.where(qd > 0, qd/(1 + gam), qd)
    gmc = np.linalg.norm(g, axis=1)
    un = np.einsum("ni,ni->n", u, g)/gmc
    D = pa - pb
    dist = pc/gmc/h
    disp = np.abs(un)*a.dt
    keep = disp > 1e-3*disp.max()
    e = D[keep]/(gmc[keep]*disp[keep]); dk = dist[keep]
    rms = lambda x: np.sqrt(np.mean(x**2)) if len(x) else float("nan")
    bins = [(-1, -.5), (-.5, 0), (0, .5), (.5, 1)]
    print(f"{float(tn)*1e3:7.2f}   {len(idx):7d}    {int((~keep).sum()):5d}     {rms(gam[gam != 0]):.3f}     {rms(disp)/h:.2e}      {rms(D/gmc)/h:.2e}       "
          f"{rms(e[np.abs(dk) < .5]):.4f}           {rms(e):.4f}        "
          + "   ".join(f"{np.mean(e[(dk >= lo) & (dk < hi)]):+.4f}" for lo, hi in bins), flush=True)
