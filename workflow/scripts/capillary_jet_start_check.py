#!/usr/bin/env python3
"""Static gate of the capillary jet (cases/capillaryJet3D): start volume, patches and curvature of the fit against the exact ones.

    capillary_jet_start_check.py <case directory> [<time> ...]

Volume: sum(alpha V) against the exact volume of the quarter, pi/4 r0^2 (1 + eps^2/2) L (the whole jet: 4 times that).
Curvature: the field kappa of the written times in the cells of the interface (0 < alpha < 1) against the exact sum of the two
principal curvatures of r = R(x) at the x of the cell, 1/(R s) - R''/s^3, s = sqrt(1 + R'^2). L1 and L2 norms, relative to
1/r0, for the interior cells, for the cells at the planes x = +-1/2 and for the cells at the two planes through the axis.
The time should be early: the curvature of the exact start shape is the reference.
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from capillary_jet_table import Case, layer_radii

case = Case(os.path.abspath(sys.argv[1]))
with open(os.path.join(case.path, "constant/polyMesh/boundary") if not case.parts
          else os.path.join(case.parts[0][0], "constant/polyMesh/boundary")) as fh:
    text = fh.read()
print("patches in polyMesh/boundary:", re.findall(r"^\s{4}(\w+)\s*\n\s*\{\s*\n\s*type\s+(\w+)", text, re.M))
k, r0, eps = case.k, case.r0, case.eps
exact = np.pi*r0**2*(1 + 0.5*eps**2)*case.n*case.h*(0.25 if case.quarter else 1)
R = r0*(1 + eps*np.sin(k*case.x)); R1 = r0*eps*k*np.cos(k*case.x); R2 = -r0*eps*k*k*np.sin(k*case.x)
s = np.sqrt(1 + R1**2)
kappa_exact = np.broadcast_to(1/(R*s) - R2/s**3, case.shape)
low = np.zeros(case.shape, bool)
if case.quarter:
    low[0, :, :] = low[:, 0, :] = True
ends = np.zeros(case.shape, bool); ends[:, :, 0] = ends[:, :, -1] = True
for time in sys.argv[2:] or case.times:
    alpha, psi = case.field("alpha.water", time), case.field("psi", time)
    print("t = %s  volume error %.3e" % (time, alpha.sum()*case.h**3/exact - 1))
    radius, spread, _ = layer_radii(case, psi)
    print("   radius of the layers against r(x): L2 %.3e r0 eps, spread over the angle %.3e r0 eps"
          % (np.sqrt(np.nanmean((radius - R)**2))/(r0*eps), np.nanmax(spread)/(r0*eps)))
    try:
        kappa = case.field("kappa", time)
    except (OSError, ValueError):
        continue
    band = (alpha > 1e-6) & (alpha < 1 - 1e-6)
    sign = np.sign(np.median(kappa[band]))
    for name, where in (("interior", band & ~low & ~ends), ("x ends", band & ends & ~low), ("axis planes", band & low)):
        if where.any():
            e = (sign*kappa - kappa_exact)[where]*r0
            print("   kappa %-12s %6d cells  mean error %+.4f  L1 %.4f  L2 %.4f  (of 1/r0)"
                  % (name, where.sum(), e.mean(), np.abs(e).mean(), np.sqrt((e**2).mean())))
