#!/usr/bin/env python3
"""false_sheets.py DIR: liquid cells at T/2 that lie more than 2 cells away from the exact phase (false sheets), and exact liquid cells
that the solution misses, in units of the volume V0. Fields: deform_proto run ... save; exact fractions: deform_proto truth."""
import sys, os, numpy as np
from scipy.ndimage import distance_transform_edt as edt, label
d=sys.argv[1]; V0=4/3*np.pi*.15**3
for N in (32,64,128,256):
    for a in ("lsq","w4","tensor","lag5"):
        f=f"{d}/psi_{a}_{N}_half.f64"
        if not os.path.exists(f): continue
        p=np.fromfile(f).reshape(N,N,N)<0; e=np.fromfile(f"{d}/alphaT_{N}.f64").reshape(N,N,N); far=edt(e<=0)>2
        print(f"N={N} {a:7s} false liquid beyond 2 cells {(p&far).sum()/N**3/V0:.4f} V0, pieces of liquid {label(p,np.ones((3,3,3)))[1]}, full exact cells lost {((~p)&(e>.999)).sum()/N**3/V0:.4f} V0, volume(psi<0) {p.sum()/N**3/V0:.3f}")
