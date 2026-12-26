#!/usr/bin/env python3
"""Numbers behind the factor animations (STATUS 11.49 items 72 and 73, 2026-12-26): the y-z plane i = 42 of the
arms, per chosen frame, from the slice files of field_slices_extract_factors.py.
  python3 field_force_factors_analyse.py <name>=<slices npz> [<name>=<slices npz> ...]
The first arm gives the times and the reference range. Per frame and arm: kappa_f R on the force faces, the
face-to-face range of kappa_f R in the corner cells, the residual r_f = sigma kappa_f (alpha_N - alpha_P) -
(p_N - p_P), and the line
  G <name> t=<ms> max|p_N - p_P| on the pure-gas faces (both cells alpha < 1e-6) = <Pa>
which is the read-out G of item 73 (on a pure-gas face r_f = -(p_N - p_P))."""
import sys
import numpy as np
SIG, RW, RA = 0.07274, 998.2, 1.19
D = {}
for spec in sys.argv[1:]:
    nm, path = spec.split("=", 1); D[nm] = np.load(path)
FIRST = list(D)[0]
t = D[FIRST]["t"]*1e3; h = float(D[FIRST]["h"])*1e3; lo, hi = int(D[FIRST]["lo"]), int(D[FIRST]["hi"])
c = (np.arange(lo, hi) + 0.5)*h - 3.0
def fields(d, k):
    al, p = d["alphaB"][k].astype(float), d["pB"][k].astype(float)
    kY, kZ = d["kYB"][k].astype(float)*1e-3, d["kZB"][k].astype(float)*1e-3
    daY = al[:, 1:] - al[:, :-1]; daZ = al[1:, :] - al[:-1, :]
    rY = SIG*1e3*kY[:, :-1]*daY - (p[:, 1:] - p[:, :-1]); rZ = SIG*1e3*kZ[:-1, :]*daZ - (p[1:, :] - p[:-1, :])
    rhoY = 0.5*(RW*(al[:, 1:] + al[:, :-1]) + RA*(2 - al[:, 1:] - al[:, :-1])); rhoZ = 0.5*(RW*(al[1:, :] + al[:-1, :]) + RA*(2 - al[1:, :] - al[:-1, :]))
    return al, kY[:, :-1], kZ[:-1, :], daY, daZ, rY, rZ, rhoY, rhoZ
allmax = max(max(np.abs(fields(D[FIRST], k)[5]).max(), np.abs(fields(D[FIRST], k)[6]).max()) for k in range(len(t)))
print("largest |r_f| of %s in the plane over all %d frames: %.3f Pa" % (FIRST, len(t), allmax))
for k in [kk for kk in (1, 8, 14, 16, 18, 24, 28, 32, 36, 44) if kk < len(t)]:
    print("---- t = %.2f ms" % t[k])
    for nm, d in D.items():
        if k >= len(d["t"]): continue
        al, kY, kZ, daY, daZ, rY, rZ, rhoY, rhoZ = fields(d, k)
        nz, ny = al.shape
        # corner cells: an active y-face and an active z-face (|d alpha| > 0.05)
        aY = np.abs(daY) > 0.05; aZ = np.abs(daZ) > 0.05
        res = []
        for kk in range(1, nz - 1):
            for j in range(1, ny - 1):
                ks = []; ny_, nz_ = 0, 0
                for (a, kv) in ((aY[kk, j - 1], kY[kk, j - 1]), (aY[kk, j], kY[kk, j])):
                    if a: ks.append(kv); ny_ += 1
                for (a, kv) in ((aZ[kk - 1, j], kZ[kk - 1, j]), (aZ[kk, j], kZ[kk, j])):
                    if a: ks.append(kv); nz_ += 1
                if ny_ and nz_:
                    y, z = c[j], c[kk]; r = np.hypot(y, z)
                    diag = abs(abs(y) - abs(z))/r < 0.5          # within about 20 degrees of a diagonal
                    res.append((max(ks) - min(ks), diag, y, z, al[kk, j]))
        res = np.array(res)
        dg = res[res[:, 1] > 0.5]; ax = res[res[:, 1] < 0.5]
        w = res[res[:, 0].argmax()]
        force = np.concatenate([np.abs(daY).ravel() > 1e-6, np.abs(daZ).ravel() > 1e-6])
        kall = np.concatenate([kY.ravel(), kZ.ravel()])[force]
        rall = np.concatenate([rY.ravel(), rZ.ravel()])
        gasY = (al[:, 1:] < 1e-6) & (al[:, :-1] < 1e-6); gasZ = (al[1:, :] < 1e-6) & (al[:-1, :] < 1e-6)
        gas = np.concatenate([gasY.ravel(), gasZ.ravel()])
        acc = rall/(np.concatenate([rhoY.ravel(), rhoZ.ravel()])*h*1e-3)
        yy = np.concatenate([np.repeat((c[:-1] + h/2)[None, :], nz, 0).ravel(), np.repeat(c[None, :], nz - 1, 0).ravel()])
        zz = np.concatenate([np.repeat(c[:, None], ny - 1, 1).ravel(), np.repeat((c[:-1] + h/2)[:, None], ny, 1).ravel()])
        gi = np.where(gas)[0]; top = gi[np.argsort(-np.abs(acc[gi]))[:3]]
        print("%-4s kappa_f R on force faces: mean %.3f std %.3f min %.2f max %.2f | corner cells %d: face-to-face range of kappa_f R: diagonal rms %.3f max %.3f, axes rms %.3f max %.3f; worst cell (y,z)/R = (%+.2f, %+.2f) alpha %.2f"
              % (nm, kall.mean(), kall.std(), kall.min(), kall.max(), len(res), np.sqrt((dg[:, 0]**2).mean()), dg[:, 0].max(),
                 np.sqrt((ax[:, 0]**2).mean()), ax[:, 0].max(), w[2], w[3], w[4]))
        print("     sum |d alpha| %.2f on %d force faces | r_f rms: force faces %.3f Pa (max %.2f), gas faces %.4f Pa (max %.3f) | gas-face acceleration rms %.0f max %.0f m/s^2 at (y,z)/R = %s"
              % (np.abs(np.concatenate([daY.ravel(), daZ.ravel()])).sum(), force.sum(), np.sqrt((rall[force]**2).mean()), np.abs(rall[force]).max(),
                 np.sqrt((rall[gas]**2).mean()), np.abs(rall[gas]).max(), np.sqrt((acc[gas]**2).mean()), np.abs(acc[gas]).max(),
                 " ".join("(%+.2f,%+.2f)" % (yy[i], zz[i]) for i in top)))
        print("G %s t=%.2f max|p_N - p_P| on the pure-gas faces = %.4f Pa" % (nm, t[k], np.abs(rall[gas]).max()))
