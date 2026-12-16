#!/usr/bin/env python3
"""Spatial pattern of the curvature error of a stationary sphere (R = 1 mm, kappa = 2000 1/m, 6 mm box,
fine spacing h = 6 mm / 80) on an adapted or uniform hex mesh.
Usage: curvature_error_pattern.py <time dir with alpha.water, kappa, U, C, V>
(C and V from postProcess -func writeCellCentres / writeCellVolumes in a scratch copy of the case).
Interface cells: 0.01 < alpha < 0.99. Fine spacing h = 6 mm / 80. e = kappa - 2000 1/m.
Reports the correlation of e (and |U|) with the cell-to-cell sign (-1)^(i+j+k) of the fine lattice,
the opposite-sign fraction over close pairs (distance h), and the correlation with low spherical modes."""
import sys, re
import numpy as np
def rd(p):
    t = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", t)
    n = int(m.group(2)); body = t[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split(None, n)[:n], float)
    v = re.findall(r"\(([^()]*)\)", body[: n * 90])[:n]
    return np.array([list(map(float, s.split())) for s in v])
d = sys.argv[1]
a = rd(d + "/alpha.water"); k = rd(d + "/kappa"); U = rd(d + "/U"); C = rd(d + "/C"); V = rd(d + "/V")
L = 6e-3; h = L / 80
band = (a > 0.01) & (a < 0.99)
hc = np.cbrt(V[band])
print("interface cells", band.sum(), " cell size / h: min %.3f max %.3f" % (hc.min() / h, hc.max() / h))
x = C[band]; c0 = np.array([L / 2] * 3)
ijk = np.floor(x / h).astype(int)
s = (-1.0) ** ijk.sum(axis=1)
e = k[band] - 2000.0; Um = np.linalg.norm(U[band], axis=1)
print("kappa error: mean %.3e  rms %.3e 1/m  (relative rms %.3e)" % (e.mean(), e.std(), e.std() / 2000))
for nm, f in [("kappa-2000", e), ("|U|", Um), ("Ux", U[band][:, 0])]:
    g = f - f.mean()
    print("  %-11s corr with (-1)^(i+j+k) = %+.3f" % (nm, np.dot(g, s) / (np.linalg.norm(g) * np.linalg.norm(s))))
# close pairs at distance h
from itertools import product
key = {tuple(v): n for n, v in enumerate(ijk)}
opp = tot = 0
for n, v in enumerate(ijk):
    for dv in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        m = key.get((v[0] + dv[0], v[1] + dv[1], v[2] + dv[2]))
        if m is not None:
            tot += 1; opp += e[n] * e[m] < 0
print("  face-neighbour pairs in the interface layer with opposite kappa error: %d of %d (%.2f; 0.5 = no spatial order, 1 = cell-to-cell)" % (opp, tot, opp / tot))
r = x - c0; rr = np.linalg.norm(r, axis=1); nx, ny, nz = (r / rr[:, None]).T
for nm, Y in [("l=1 (z)", nz), ("l=2 (3z^2-1)", 3 * nz**2 - 1), ("l=4 (x^4+y^4+z^4)", nx**4 + ny**4 + nz**4)]:
    g = e - e.mean(); hh = Y - Y.mean()
    print("  kappa err corr with %-20s %+.3f" % (nm, np.dot(g, hh) / (np.linalg.norm(g) * np.linalg.norm(hh))))
print("  interface radius: mean %.4e  rms dev %.3e (h = %.3e)" % (rr.mean(), rr.std(), h))
