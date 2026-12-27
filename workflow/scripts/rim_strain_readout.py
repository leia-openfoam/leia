#!/usr/bin/env python3
"""Read-out of config/slAmr/rimStrain*.yaml (STATUS 11.49 item 97) at the last written time.

usage: rim_strain_readout.py <case dir> [...]   (reconstructed, ascii, uniform N^3 unit cube)

Interface points: the zero crossings of psi on the cell-centre lattice (linear in psi along a lattice line, then one correction
with the second difference). There: ln|grad psi| (central differences, interpolated along the line; the initial value on
the interface is 1), and the distance to the exact ellipsoid (|F|/|grad F| of its quadratic F). Rim: points
within 0.07 a of the largest radius a. The volume is that of psi < 0 on a 4^3 subdivision of the cells near the interface with trilinear
psi, relative to the same measure of the exact psi, so the error of the measure cancels to a large part.
"""
import glob, json, os, sys
import numpy as np

R, S = 1/6., -0.4
AX = np.array([R*np.exp(2*S), R*np.exp(-S), R*np.exp(-S)])


def field(path, n):
    t = open(path).read(); i = t.index("internalField")
    a = t.index("(", t.index("List<", i)) + 1; b = t.index("\n)\n", a)
    v = np.array(t[a:b].split(), float)
    assert v.size == n**3
    return v.reshape(n, n, n).transpose(2, 1, 0)      # index order x, y, z


def volume(psi, h):
    n = psi.shape[0]; tot = 0.
    p = np.zeros((n - 1,)*3 + (8,))
    for k in range(8):
        i, j, l = k & 1, k >> 1 & 1, k >> 2
        p[..., k] = psi[i:n-1+i, j:n-1+j, l:n-1+l]
    lo, hi = p.min(-1), p.max(-1)
    tot += (hi <= 0).sum()*h**3
    q = p[(lo < 0) & (hi > 0)]
    s = (np.arange(4) + .5)/4
    for x in s:
        for y in s:
            for z in s:
                w = [((x if k & 1 else 1-x)*(y if k >> 1 & 1 else 1-y)*(z if k >> 2 else 1-z)) for k in range(8)]
                tot += ((q @ np.array(w)) < 0).sum()*h**3/64
    return tot


for case in sys.argv[1:]:
    par = json.load(open(glob.glob(os.path.join(case, "case_params.json"))[0])); par = par.get("tokens", par.get("params", par))
    n = int(par["N_CELLS"]); h = 1./n
    T = max((d for d in os.listdir(case) if d.replace(".", "", 1).isdigit()), key=float)
    psi = field(os.path.join(case, T, "psi"), n)
    c = (np.arange(n) + .5)*h - .5
    X = np.stack(np.meshgrid(c, c, c, indexing="ij"))
    ex = .5*AX.min()*((X**2/AX[:, None, None, None]**2).sum(0) - 1)
    g = np.stack(np.gradient(psi, h))
    lng, dist, rim = [], [], []
    for a in range(3):
        m = np.moveaxis(psi, a, 0); G = np.moveaxis(g, a + 1, 1); Y = np.moveaxis(X, a + 1, 1)
        i, j, k = np.nonzero(m[1:-2]*m[2:-1] < 0); i = i + 1
        p0, p1 = m[i, j, k], m[i+1, j, k]
        c2 = .25*(m[i-1, j, k] - p0 - p1 + m[i+2, j, k])       # half of the mean second difference
        t = p0/(p0 - p1)
        for _ in range(3):
            t = t - (p0 + t*(p1 - p0) + c2*t*(t - 1))/((p1 - p0) + c2*(2*t - 1))
        y = Y[:, i, j, k]*(1 - t) + Y[:, i+1, j, k]*t
        q = G[:, i, j, k]*(1 - t) + G[:, i+1, j, k]*t
        F = .5*((y**2/AX[:, None]**2).sum(0) - 1); dF = np.sqrt((y**2/AX[:, None]**4).sum(0))
        lng.append(np.log(np.sqrt((q**2).sum(0)))); dist.append(F/dF)
        rim.append(np.hypot(y[1], y[2]) > .93*AX[1])
    lng, dist, rim = map(np.concatenate, (lng, dist, rim))
    rms = lambda v: np.sqrt(np.mean(v**2)) if v.size else np.nan
    V0 = volume(ex, h)
    arm = par.get("VE_TRACE_LOCATOR") if par.get("VELOCITY_EXTENSION") != "none" else "no extension"
    print("N %3d %-26s t %s | rms ln|grad psi| rim %.3e elsewhere %.3e | |grad psi| %.2f to %.2f | shape L2/R rim %.3e all %.3e | volume %+.3e | points %d, rim %d" % (
        n, arm, T, rms(lng[rim]), rms(lng[~rim]), np.exp(lng.min()), np.exp(lng.max()), rms(dist[rim])/R, rms(dist)/R,
        (volume(psi, h) - V0)/V0, lng.size, rim.sum()))
