#!/usr/bin/env python3
"""Pattern of the DELIVERED face curvature error of a stationary sphere (R = 1 mm, kappa = 2000 1/m, centre of
a 6 mm box) on a UNIFORM hex mesh (h = 6 mm / 80), at written times. Read-out W3 of qvDiagStatFootC*.

Usage: face_curvature_pattern.py <case dir> <dir with C (cell centres of the uniform mesh)> <time> [<time> ...]
Active faces: alpha differs between owner and neighbour by more than 1e-8. e_f = kappaStableFootFace - 2000.
On a uniform hex mesh the face centre is the midpoint of the two cell centres.
Tests: (1) cell-to-cell: faces of one orientation displaced by h tangentially, fraction with opposite signs of
the GROWING part e_f(t) - e_f(t_ref); corr with the sign (-1)^(i+j+k) of the face lattice index;
(2) low spherical modes; (3) localization (largest 1 % share of sum e^2); (4) foot point: the number of the two
cells of the face whose closest point on the sphere lies outside the cell (max-norm offset m > 0.5), where
cubicLatticeFootCentred takes another cell's data."""
import re, sys
import numpy as np
L = 6e-3; H = L / 80; R0 = 1e-3; K0 = 2000.0
def rdlist(p, kind=float):
    t = open(p).read()
    m = re.search(r"\n(\d+)\s*\n\(", t)
    n = int(m.group(1)); return np.array(t[m.end():].split(None, n)[:n], kind)
def rdfield(p):
    t = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", t)
    n = int(m.group(2)); body = t[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split(None, n)[:n], float)
    v = re.findall(r"\(([^()]*)\)", body[: n * 90])[:n]
    return np.array([list(map(float, s.split())) for s in v])
def corr(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300))
case, cdir, times = sys.argv[1], sys.argv[2], sys.argv[3:]
own = rdlist(case + "/constant/polyMesh/owner", int); nei = rdlist(case + "/constant/polyMesh/neighbour", int)
nI = len(nei); own = own[:nI]
C = rdfield(cdir + "/C")
c0 = np.full(3, L / 2)
r = C - c0; rr = np.linalg.norm(r, axis=1)
m_cell = np.max(np.abs(c0 + R0 * r / rr[:, None] - C), axis=1) / H
xf = 0.5 * (C[own] + C[nei])
ref = None
for t in times:
    a = rdfield(case + "/" + t + "/alpha.water")
    kf = rdfield(case + "/" + t + "/kappaStableFootFace")
    act = np.abs(a[own] - a[nei]) > 1e-8
    if ref is None:
        ref = (act.copy(), kf.copy())
    e = kf[act] - K0
    g = e - (ref[1][act] - K0) if (act == ref[0]).all() else e
    x = xf[act]; rx = x - c0; rn = rx / np.linalg.norm(rx, axis=1)[:, None]
    nx, ny, nz = rn.T
    print("== t = %s: %d active faces; e rms %.3e 1/m (relative %.3e); growing part rms %.3e"
          % (t, act.sum(), e.std(), e.std() / K0, g.std()))
    if g.std() == 0:
        continue
    q = np.rint(2 * x / H).astype(int)          # doubled lattice index: odd in the face-normal direction
    key = {tuple(v): n for n, v in enumerate(q)}
    opp = tot = 0
    for n, v in enumerate(q):
        for ax in range(3):
            if v[ax] % 2:                      # the face normal: no tangential step along it
                continue
            w = v.copy(); w[ax] += 2
            mm = key.get(tuple(w))
            if mm is not None:
                tot += 1; opp += g[n] * g[mm] < 0
    s = (-1.0) ** (np.floor(q / 2).sum(axis=1))
    print("   cell-to-cell: opposite-sign tangential neighbours %.2f (%d pairs), corr with (-1)^(i+j+k) %+.3f"
          % (opp / max(tot, 1), tot, corr(g, s)))
    modes = [("l1x", nx), ("l1y", ny), ("l1z", nz), ("l2 3z2-1", 3 * nz**2 - 1), ("l2 x2-y2", nx**2 - ny**2),
             ("l2 xy", nx * ny), ("l3", nz * (5 * nz**2 - 3)), ("l4 cubic", nx**4 + ny**4 + nz**4)]
    print("   low modes:", ", ".join("%s %+.2f" % (k, corr(g, Y)) for k, Y in modes))
    g2 = g**2; top = np.argsort(-np.abs(g))[: max(1, len(g) // 100)]
    print("   localized: largest 1 %% carries %.2f of sum e^2" % (g2[top].sum() / g2.sum()))
    nout = (m_cell[own[act]] > 0.5).astype(int) + (m_cell[nei[act]] > 0.5).astype(int)
    for k in (0, 1, 2):
        sel = nout == k
        if sel.sum():
            print("   faces with %d of 2 cells whose foot point lies in another cell: %5d (%.2f), share of sum e^2 %.2f, rms %.3e"
                  % (k, sel.sum(), sel.mean(), g2[sel].sum() / g2.sum(), np.sqrt(g2[sel].mean())))
    mf = np.maximum(m_cell[own[act]], m_cell[nei[act]])
    print("   corr(|e|, max m) %+.3f; top-1%%: max m mean %.2f (all %.2f), |nz| mean %.2f (all %.2f)"
          % (corr(np.abs(g), mf), mf[top].mean(), mf.mean(), np.abs(nz[top]).mean(), np.abs(nz).mean()))
