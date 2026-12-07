#!/usr/bin/env python3
"""Where do cells of an adapted run of the 3D deformation flow get the wrong sign of psi, and what is
the error per refinement level (STATUS 11.47 U10)?  amr_wrong_sign_cells.py <case> <t0> <t1>
The case has psi, C and V in the processor directories at the written times (see
amr_reversibility_r1.py)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import amr_reversibility_r1 as R
from deformation_event_fields import read_list
case, t0, t1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
nf, L, T = 128, 2, 3.0
hf = 1.0/nf
procs = R.proc_dirs(case)
for t, d in R.times_of(case, ("psi", "C", "V")):
    if t < t0 or t > t1: continue
    psi, C, V = [], [], []
    for p in procs:
        psi.append(read_list(os.path.join(p, d, "psi")))
        C.append(read_list(os.path.join(p, d, "C"), vector=True))
        V.append(R.read_scalar(os.path.join(p, d, "V"), len(psi[-1])))
    psi = np.concatenate(psi); C = np.concatenate(C); V = np.concatenate(V)
    lev = np.clip(np.rint(L - np.log2(np.cbrt(V)/hf)).astype(int), 0, L)
    pe = R.exact(C.T.copy(), t, T)
    wrong = np.sign(psi) != np.sign(pe)
    far = wrong & (np.abs(pe) > 4*hf)
    print("t = %.5f: %d cells (levels %s); wrong sign %d, of them |psi_e| > 4 h_f: %d (levels %s)" %
          (t, len(psi), np.bincount(lev, minlength=3), wrong.sum(), far.sum(), np.bincount(lev[far], minlength=3)))
    for Lv in range(3):
        s = lev == Lv
        if s.any():
            e = psi[s] - pe[s]
            print("    level %d: mean |e| %.3e, mean |psi_e| %.3e, mean e %.3e, psi_h range %.3g to %.3g, psi_e range %.3g to %.3g" %
                  (Lv, np.abs(e).mean(), np.abs(pe[s]).mean(), e.mean(), psi[s].min(), psi[s].max(), pe[s].min(), pe[s].max()))
    if far.any():
        i = np.where(far)[0]
        o = i[np.argsort(-np.abs(pe[i]))][:6]
        for k in o:
            print("    wrong: x = (%.3f %.3f %.3f) level %d psi_h %.4g psi_e %.4g" % (C[k,0], C[k,1], C[k,2], lev[k], psi[k], pe[k]))
        print("    centroid of the wrong-sign far cells: %s; psi_e there: positive %d, negative %d" %
              (np.round(C[far].mean(axis=0), 3), (pe[far] > 0).sum(), (pe[far] < 0).sum()))
