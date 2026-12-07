#!/usr/bin/env python3
"""Where is the late excess of the adapted R1 run (STATUS 11.47 U8)? Reads the cases of amr_reversibility_r1.py.
amr_reversibility_late.py <adapted> <uniform> [tmin [levels]]
For the writes with t >= tmin: the NEAR parcels by their Chebyshev distance (finest cells) to the
nearest cell below the finest level; the excess psi_a - psi_u (the same lattice cell on both
meshes when the adapted cell is finest); its lag-1 correlation along x; its signed mean."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import amr_reversibility_r1 as R
from deformation_event_fields import read_list

ad, un = sys.argv[1], sys.argv[2]
tmin = float(sys.argv[3]) if len(sys.argv) > 3 else 2.3
L = int(sys.argv[4]) if len(sys.argv) > 4 else 2      # refinement levels of the adapted case
nf, T = 128, 3.0
hf = 1.0/nf
x = (np.arange(nf) + 0.5)*hf
Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
lat = np.stack([X.reshape(-1), Y.reshape(-1), Z.reshape(-1)], axis=1)
p0 = R.psi0(lat.T)
sel = np.abs(p0) < 6*hf
near = lat[sel].T.copy()
far = lat[:10].T.copy()
uprocs = R.proc_dirs(un)
uaddr = [read_list(os.path.join(p, "constant", "polyMesh", "cellProcAddressing"), dtype=np.int64) for p in uprocs]
R.init_worker({"nf": nf, "L": L, "T": T, "near": near, "far": far, "aprocs": R.proc_dirs(ad),
               "uprocs": uprocs, "uaddr": uaddr, "uC": lat})
at = [x for x in R.times_of(ad, ("psi", "C", "V")) if x[0] >= tmin]
ut = dict((round(t, 6), d) for t, d in R.times_of(un, ("psi",)))
at = at[::2] if len(at) > 12 else at
if at[-1][0] < T - 1e-9:
    at.append([x for x in R.times_of(ad, ("psi", "C", "V"))][-1])
for t, d in at:
    A = R.adapted_time((t, d))
    U = R.uniform_time((t, ut[round(t, 6)]))
    coarse = (A["lev"] < L).reshape(nf, nf, nf).astype(np.uint8)
    dist = np.full(nf**3, 99, int)
    m = coarse.copy()
    dist[m.reshape(-1) > 0] = 0
    for r in range(1, 31):
        m = R.max_filter(m, 1)
        new = (m.reshape(-1) > 0) & (dist == 99)
        dist[new] = r
    lp = R.lattice_index(R.forward(near, t, T), nf)
    dn = dist[lp]
    ea, eu = A["near"]["e"], U["near"]["e"]
    fine = A["near"]["lev"] == L
    dl = (A["near"]["psi"] - U["near"]["psi"])
    print("t = %.5f: near ratio %.4f; parcels in a finest cell %.4f; signed mean e_a %.3e e_u %.3e; mean (psi_a - psi_u) %.3e, rms %.3e" %
          (t, np.abs(ea).mean()/np.abs(eu).mean(), fine.mean(), ea.mean(), eu.mean(), dl[fine].mean(), np.sqrt((dl[fine]**2).mean())))
    for lo, hi in ((1, 4), (4, 7), (7, 10), (10, 13), (13, 17), (17, 31), (31, 100)):
        s = (dn >= lo) & (dn < hi)
        if s.sum() > 20:
            print("    distance to a coarse cell [%2d, %2d): %6d parcels, ratio %.4f, mean |psi_a - psi_u| %.3e, mean|e_u| %.3e" %
                  (lo, hi, s.sum(), np.abs(ea[s]).mean()/np.abs(eu[s]).mean(), np.abs(dl[s]).mean(), np.abs(eu[s]).mean()))
    if abs(t - T) < 1e-9:
        # at T the parcels are at their lattice points: the excess as a lattice field
        fld = np.full(nf**3, np.nan); fld[np.where(sel)[0]] = dl
        f3 = fld.reshape(nf, nf, nf)
        for ax, nm in ((2, "x"), (1, "y"), (0, "z")):
            a = f3; b = np.roll(f3, -1, axis=ax)
            ok = ~np.isnan(a) & ~np.isnan(b)
            print("    lag-1 correlation of psi_a - psi_u along %s: %.4f (%d pairs)" % (nm, np.corrcoef(a[ok], b[ok])[0, 1], ok.sum()))
        # the excess against the direction from the sphere centre
        P = lat[sel] - R.C0
        n = P/np.linalg.norm(P, axis=1)[:, None]
        for nm, v in (("x", n[:, 0]), ("y", n[:, 1]), ("z", n[:, 2])):
            print("    correlation of psi_a - psi_u with n_%s: %.3f; of |psi_a - psi_u| with |n_%s|: %.3f" %
                  (nm, np.corrcoef(dl, v)[0, 1], nm, np.corrcoef(np.abs(dl), np.abs(v))[0, 1]))
        # octants of the largest excess
        big = np.abs(dl) > np.quantile(np.abs(dl), 0.9)
        print("    centroid of the 10 %% largest |psi_a - psi_u| relative to the sphere centre (in R): %s" %
              np.round(P[big].mean(axis=0)/R.R0, 3))
        print("    10 %% largest: mean |n_x| %.3f |n_y| %.3f |n_z| %.3f (isotropic: 0.5)" % tuple(np.abs(n[big]).mean(axis=0)))
