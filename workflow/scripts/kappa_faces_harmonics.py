#!/usr/bin/env python3
"""Is the error of the delivered face curvature against the fitted ellipsoid smooth on the sphere or grid-scale?
(STATUS 11.49 item 52, 2026-12-20.) Input: the folder kappaFaces/ of leiaKineticEnergyBudget -dumpEvery
(faces_<time>_p<rank>.csv: x,y,z relative to the centroid, face normal, interface normal, kf, kEll, dAlpha, phi, un,
dist, w). Per time: dk = kf - kEll; least-squares fit (weights w) with all monomials of the direction x/|x| up to
degree L (they span the spherical harmonics up to l = L, non-axisymmetric included), L = 2, 4, 8, 12; the weighted rms
of the rest (times R), and the capillary power sigma sum dk phi dAlpha of the fitted part and of the rest, as a rate
-P/(4 E_k) with E_k of keBudget.csv at that time.
Usage: kappa_faces_harmonics.py <case folder> [R=1e-3]"""
import csv, glob, os, sys
import numpy as np

case = sys.argv[1]; R = float(sys.argv[2]) if len(sys.argv) > 2 else 0.9987e-3
sigma = 0.07274
kb = list(csv.DictReader(open(os.path.join(case, "keBudget.csv"))))
tk = np.array([float(r["TIME"]) for r in kb]); Ek = np.array([float(r["Ek"]) for r in kb])
times = sorted({os.path.basename(f).split("_")[1] for f in glob.glob(os.path.join(case, "kappaFaces", "faces_*_p0.csv"))}, key=float)
def basis(d, L):
    cols = []
    for a in range(L+1):
        for b in range(L+1-a):
            for c in range(L+1-a-b):
                cols.append(d[:, 0]**a*d[:, 1]**b*d[:, 2]**c)
    return np.stack(cols, 1)
Ls = [2, 4, 8, 12]
print("t(ms)   nFaces  rms(dk)R  " + "  ".join(f"rest L={L:<2d}" for L in Ls) + "   rate: all  " + "  ".join(f"rest L={L:<2d}" for L in Ls)
      + "   corr(rest8, un)  corr(rest8, nn)  corr(rest8, dist)")
acc = []
for tn in times:
    rows = []
    for f in sorted(glob.glob(os.path.join(case, "kappaFaces", f"faces_{tn}_p*.csv"))):
        with open(f) as fh:
            for line in fh:
                if line[0] == "x":
                    continue
                rows.append(line.split(","))
    A = np.array(rows, float)
    x = A[:, 0:3]; nf = A[:, 3:6]; n = A[:, 6:9]; kf = A[:, 9]; ke = A[:, 10]; dA = A[:, 11]; phi = A[:, 12]
    un = A[:, 13]; dist = A[:, 14]; w = A[:, 15]
    # a coupled face is written by both ranks with half weight; the power weight is w/(|dAlpha| |S_f|) = 1 or 1/2
    h2 = np.median(w/np.abs(dA))*1.0
    pw = np.where(w/np.abs(dA) < 0.75*np.max(w/np.abs(dA)), 0.5, 1.0)
    d = x/np.linalg.norm(x, axis=1)[:, None]
    dk = kf - ke
    sw = np.sqrt(w)
    i = int(np.argmin(abs(tk - float(tn))))
    rate = lambda q: -np.sum(pw*sigma*phi*dA*q)/(4*Ek[i])
    out = [float(tn)*1e3, len(dk), np.sqrt(np.sum(w*(dk - np.sum(w*dk)/np.sum(w))**2)/np.sum(w))*R]
    rests = []
    for L in Ls:
        B = basis(d, L)
        c, *_ = np.linalg.lstsq(B*sw[:, None], dk*sw, rcond=1e-10)
        rest = dk - B @ c
        rests.append(rest)
        out.append(np.sqrt(np.sum(w*rest**2)/np.sum(w))*R)
    out.append(rate(dk))
    out += [rate(r) for r in rests]
    r8 = rests[2]
    nn = np.abs(np.sum(n*nf, axis=1))
    cw = lambda a, b: np.sum(w*(a - np.sum(w*a)/np.sum(w))*(b - np.sum(w*b)/np.sum(w)))/np.sqrt(
        np.sum(w*(a - np.sum(w*a)/np.sum(w))**2)*np.sum(w*(b - np.sum(w*b)/np.sum(w))**2))
    out += [cw(r8, un), cw(r8, nn), cw(r8, dist)]
    acc.append(out)
    print(f"{out[0]:6.2f} {out[1]:7d}   {out[2]:.4f}   " + "  ".join(f"{v:.4f}   " for v in out[3:7]) + f"  {out[7]:+7.2f}  "
          + "  ".join(f"{v:+7.2f}  " for v in out[8:12]) + f"   {out[12]:+.3f}           {out[13]:+.3f}           {out[14]:+.3f}", flush=True)
a = np.array(acc)
print("mean over the times after 2 ms: " + " ".join(f"{v:.4f}" for v in a[a[:, 0] > 2][:, 2:7].mean(0)) + "   rates " +
      " ".join(f"{v:+.2f}" for v in a[a[:, 0] > 2][:, 7:12].mean(0)))
