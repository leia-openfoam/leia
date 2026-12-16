#!/usr/bin/env python3
"""Spatial pattern of the curvature error of a stationary sphere (R = 1 mm, kappa = 2000 1/m, centre of a
6 mm box, fine spacing h = 6 mm / 80) on an adapted or uniform hex mesh, at one or more written times.

Usage: curvature_error_pattern.py <time dir> [<time dir> ...]
Every time dir holds alpha.water, kappa, U, C and V (C and V from postProcess -func writeCellCentres and
-func writeCellVolumes in a scratch copy of the case; never in a study folder).

Interface cells: 0.01 < alpha < 0.99. e = kappa - 2000 1/m. The tests of read-out W3 of
config/slAmr/qvDiagStatFootC*.yaml:
  cell-to-cell: fraction of face-neighbour pairs (distance h) with opposite signs of e, and the
                correlation of e with (-1)^(i+j+k) of the fine lattice;
  low mode:     correlation of e with spherical modes of degree l <= 4;
  localized:    share of sum e^2 carried by the largest 1 % of |e|;
  foot point:   for the sphere the foot point is x_f = c + R (x - c)/|x - c|; its offset from the cell centre
                in units of h, max norm m. The class cubicLatticeFootCentred takes the 27 data of ANOTHER
                cell when m > 0.5. Reports the share of sum e^2 and the rms of e for m <= 0.5 and m > 0.5,
                and for the cells near the switch (0.4 < m < 0.6)."""
import os, re, sys
import numpy as np

L = 6e-3
H = L / 80
R0 = 1e-3
K0 = 2.0 / R0


def rd(p):
    t = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", t)
    n = int(m.group(2))
    body = t[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split(None, n)[:n], float)
    v = re.findall(r"\(([^()]*)\)", body[: n * 90])[:n]
    return np.array([list(map(float, s.split())) for s in v])


def corr(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300))


def analyse(d):
    a = rd(d + "/alpha.water"); k = rd(d + "/kappa"); U = rd(d + "/U"); C = rd(d + "/C"); V = rd(d + "/V")
    band = (a > 0.01) & (a < 0.99)
    hc = np.cbrt(V[band])
    x = C[band]
    c0 = np.full(3, L / 2)
    e = k[band] - K0
    Um = np.linalg.norm(U[band], axis=1)
    print("== %s: %d cells, %d interface cells (size/h %.3f to %.3f)"
          % (os.path.basename(d.rstrip("/")), len(a), band.sum(), hc.min() / H, hc.max() / H))
    print("   e: mean %+.3e rms %.3e 1/m (relative rms %.3e); |U| in the interface cells rms %.3e m/s"
          % (e.mean(), e.std(), e.std() / K0, np.sqrt(np.mean(Um**2))))
    if e.std() == 0:
        return
    ijk = np.floor(x / H).astype(int)
    s = (-1.0) ** ijk.sum(axis=1)
    key = {tuple(v): n for n, v in enumerate(ijk)}
    opp = tot = 0
    for n, v in enumerate(ijk):
        for dv in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            m = key.get((v[0] + dv[0], v[1] + dv[1], v[2] + dv[2]))
            if m is not None:
                tot += 1
                opp += e[n] * e[m] < 0
    print("   cell-to-cell: opposite-sign neighbour pairs %.2f (%d pairs), corr with (-1)^(i+j+k) %+.3f"
          % (opp / max(tot, 1), tot, corr(e, s)))
    r = x - c0
    rr = np.linalg.norm(r, axis=1)
    nx, ny, nz = (r / rr[:, None]).T
    modes = [("l=1 x", nx), ("l=1 y", ny), ("l=1 z", nz), ("l=2 3z2-1", 3 * nz**2 - 1),
             ("l=2 x2-y2", nx**2 - ny**2), ("l=2 xy", nx * ny), ("l=3 z(5z2-3)", nz * (5 * nz**2 - 3)),
             ("l=4 cubic", nx**4 + ny**4 + nz**4)]
    print("   low modes:", ", ".join("%s %+.2f" % (nm, corr(e, Y)) for nm, Y in modes))
    e2 = e**2
    top = np.argsort(-np.abs(e))[: max(1, len(e) // 100)]
    print("   localized: largest 1 %% of |e| carries %.2f of sum e^2" % (e2[top].sum() / e2.sum()))
    xf = c0 + R0 * r / rr[:, None]
    m = np.max(np.abs(xf - x), axis=1) / H
    for nm, sel in (("foot in own cell  (m <= 0.5)", m <= 0.5), ("foot in another   (m >  0.5)", m > 0.5),
                    ("near the switch (0.4<m<0.6)", (m > 0.4) & (m < 0.6))):
        if sel.sum():
            print("   %s: %5d cells (%.2f), share of sum e^2 %.2f, rms e %.3e"
                  % (nm, sel.sum(), sel.mean(), e2[sel].sum() / e2.sum(), np.sqrt(e2[sel].mean())))
    print("   corr(|e|, m) %+.3f; top-1%% cells: m mean %.2f (all %.2f), polar |nz| mean %.2f (all %.2f)"
          % (corr(np.abs(e), m), m[top].mean(), m.mean(), np.abs(nz[top]).mean(), np.abs(nz).mean()))


for d in sys.argv[1:]:
    analyse(d)
