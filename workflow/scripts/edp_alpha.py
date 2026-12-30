#!/usr/bin/env python3
"""edp_alpha.py CASE TIME...: the part of the pressure-jump error that the thresholds of the diagnostic give.
For p = sigma kappa alpha + const the diagnostic of writeDropletMetrics.H (volume-weighted means of p over alpha > 0.99
and over alpha < 0.01) returns sigma kappa (mean alpha over alpha > 0.99 - mean alpha over alpha < 0.01). Prints
1 - that difference. Binary serial fields, hexahedra of a refined cubic base mesh: V = V_base / 8^cellLevel (the factor
V_base cancels)."""
import sys, re, numpy as np
def payload(path, dtype):
    b = open(path, "rb").read(); m = re.search(rb"\n(\d+)\s*\n?\(", b[b.index(b"}"):]); n = int(m.group(1)); s = b.index(b"}") + m.end()
    return np.frombuffer(b, dtype=dtype, count=n, offset=s)
case = sys.argv[1]
for t in sys.argv[2:]:
    al = payload(f"{case}/{t}/alpha.water", "<f8"); lev = payload(f"{case}/{t}/polyMesh/cellLevel", "<i4"); assert al.size == lev.size, (al.size, lev.size)
    V = 8.0**(-lev.astype(float)); i, o = al > 0.99, al < 0.01
    mi, mo = (al[i]*V[i]).sum()/V[i].sum(), (al[o]*V[o]).sum()/V[o].sum()
    print(f"t = {t}: cells {al.size}, levels {np.unique(lev)}, alpha range {al.min():.3g} to {al.max():.12g}; cells with 0.99 < alpha < 1: {((al > .99) & (al < 1)).sum()}, with 0 < alpha < 0.01: {((al > 0) & (al < .01)).sum()}; "
          f"1 - mean(alpha | alpha > 0.99) = {1 - mi:.4e}, mean(alpha | alpha < 0.01) = {mo:.4e}, 1 - difference = {1 - (mi - mo):.4e}")
