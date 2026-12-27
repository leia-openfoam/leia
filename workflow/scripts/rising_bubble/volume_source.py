#!/usr/bin/env python3
"""WHERE does the volume error of the rising bubble arise? (STATUS.md 11.49 item 90; pre-registered in config/risingBubble/caseB3D.yaml)

  volume_source.py <t from> <t to> <run dir> [<out prefix>]

For every pair of written instants t1, t2 (about 0.1 apart):
  1. psi at t1 is carried to t2: from every cell centre near the interface at t2 a path goes back to t1 in the written velocity
     (Runge-Kutta 4, 8 steps; cubic interpolation in space; linear in time in the frame that moves with the centroid of the gas). The map of the
     paths is trilinear between the centres, and the carried psi at a sub-point is the trilinear psi(t1) at the start of its path. (First version: psi(t1)
     interpolated to the cell centres at t2; it lost 1.3 % of the volume per pair at the thin rim in the test, so it was replaced before the evaluation.)
  2. The gas volume of every cell from psi: 4^3 sub-points, trilinear psi, for the written psi(t2) and for the carried psi.
  3. source = volume(written, t2) - volume(carried): what the solver made (+) or lost (-) in that cell between t1 and t2.
  4. The thickness of the gas and of the liquid at the interface of the cell: the distance along the normal to the next change of sign
     of psi (march with 0.25 h, up to 8 h). Class THIN: the smaller of the two is below 3 h.
Printed in % of the initial volume: the change of the solver from the volume fraction, the change of the written psi, the change of the carried psi (0 for an exact method: the
error of this evaluation), the source, and its parts in the classes of thickness. <out prefix>.csv has the same table.
EXPLORATORY, not part of the pre-registration: the parts of the source by the direction of the interface, n_y of the unit normal into the liquid: top
(n_y > 0.5), side (|n_y| <= 0.5), bottom (n_y < -0.5), and the cells of each class at the interface.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun, foam_values  # noqa: E402

EDGES = [0, 1, 2, 3, 4, 6, np.inf]     # classes of the thickness in cells


def read(run, k, name, nc):
    a = np.zeros((int(np.prod(run.shape)), nc))
    for p, i in zip(run.procs, run.addr):
        a[i] = foam_values(os.path.join(p, run.names[k], name), nc).reshape(-1, nc)
    return a.reshape(run.shape + (nc,))


def interp(F, x, cubic=True):
    """F at x (cells: the centre of cell i is i), constant beyond the last centre; F has a last axis of components"""
    sh = np.array(F.shape[:3])
    x = np.clip(x, 0, sh - 1)
    i0 = np.minimum(np.floor(x).astype(int), sh - 2)
    s = x - i0
    if cubic:
        w = [-s*(s - 1)*(s - 2)/6, (s + 1)*(s - 1)*(s - 2)/2, -(s + 1)*s*(s - 2)/2, (s + 1)*s*(s - 1)/6]
        off = (-1, 0, 1, 2)
    else:
        w, off = [1 - s, s], (0, 1)
    out = np.zeros((len(x), F.shape[3]))
    G = F.reshape(-1, F.shape[3])
    ix = [[np.clip(i0[:, a] + o, 0, sh[a] - 1) for o in off] for a in range(3)]
    for a, wa in zip(ix[0], range(len(off))):
        for b, wb in zip(ix[1], range(len(off))):
            wab = w[wa][:, 0]*w[wb][:, 1]
            q = (a*sh[1] + b)*sh[2]
            for c, wc in zip(ix[2], range(len(off))):
                out += (wab*w[wc][:, 2])[:, None]*G[q + c]
    return out


def near(psi, layers):
    """cells within `layers` layers of a change of sign between face neighbours, and the cells at the change"""
    m = np.zeros(psi.shape, bool)
    for ax in range(3):
        a, b = [slice(None)]*3, [slice(None)]*3
        a[ax], b[ax] = slice(0, -1), slice(1, None)
        s = (psi[tuple(a)] < 0) != (psi[tuple(b)] < 0)
        m[tuple(a)] |= s
        m[tuple(b)] |= s
    cut = m.copy()
    for _ in range(layers):
        d = m.copy()
        for ax in range(3):
            a, b = [slice(None)]*3, [slice(None)]*3
            a[ax], b[ax] = slice(0, -1), slice(1, None)
            d[tuple(a)] |= m[tuple(b)]
            d[tuple(b)] |= m[tuple(a)]
        m = d
    return m, cut


def fractions(psi, cells, shift=None):
    """gas fraction of the cells: 4^3 sub-points, trilinear psi, a linear ramp over one sub-cell. shift (a field of vectors): psi is read at the
    point plus the trilinear shift, the start of its path; so the carried gas region has the volume of the region at t1 up to the error of the map"""
    f = np.zeros(len(cells))
    sub = (np.arange(4) + 0.5)/4 - 0.5
    P = np.stack([psi, np.sqrt(sum(a*a for a in np.gradient(psi)))], -1)
    for o in np.ndindex(4, 4, 4):
        x = cells + sub[list(o)]
        if shift is not None:
            x = x + interp(shift, x, cubic=False)
        v = interp(P, x, cubic=False)
        f += np.clip(0.5 - v[:, 0]/np.maximum(0.25*v[:, 1], 1e-12), 0, 1)
    return f/64


def thickness(psi, cells, reach=8.0):
    """gas and liquid thickness at the interface next to the cells (cells at a change of sign), in cells"""
    g = np.stack(np.gradient(psi), -1)[tuple(cells.astype(int).T)]
    n = g/np.maximum(np.sqrt((g**2).sum(1)), 1e-12)[:, None]
    P = psi[..., None]
    at = lambda x: interp(P, x, cubic=False)[:, 0]
    ds, out = 0.25, []
    for sgn in (-1, 1):                       # -1: into the gas (psi < 0), +1: into the liquid
        # signed march from 1.5 h behind the centre: first entry into the phase, then its end
        t = -1.5*np.ones(len(cells))
        enter, leave = np.full(len(cells), np.nan), np.full(len(cells), np.nan)
        old = at(cells + (sgn*t)[:, None]*n)*sgn
        while t[0] < reach + 1.5:
            t = t + ds
            new = at(cells + (sgn*t)[:, None]*n)*sgn
            z = t - ds*new/np.where(new != old, new - old, 1)
            e = np.isnan(enter) & (old <= 0) & (new > 0)
            enter[e] = z[e]
            q = ~np.isnan(enter) & np.isnan(leave) & (old > 0) & (new <= 0)
            leave[q] = z[q]
            old = new
        out.append(np.where(np.isnan(enter), np.nan, np.where(np.isnan(leave), np.inf, leave - enter)))
    return out


def main(t0, t1, d, out=None):
    N = int(json.load(open(os.path.join(d, "run.json")))["N"])
    run = FoamRun(d, N, 3, "psi")
    ks = [k for k, t in enumerate(run.times) if t0 - 0.02 <= t <= t1 + 0.02]
    V0 = foam_sum0 = None
    rows, tot = [], None
    lab = ["%g-%g" % (a, b) if np.isfinite(b) else ">%g" % a for a, b in zip(EDGES, EDGES[1:])]
    print("%s N = %d, parts of the source by the smaller thickness in h" % (os.path.basename(d.rstrip("/")), N))
    print("%5s %5s %8s %8s %8s %8s |" % ("t1", "t2", "alpha", "psi", "carried", "source") + "".join("%8s" % x for x in lab) + " | thin: S gas/liq, share of cells")
    load = lambda k: dict(t=run.times[k], psi=read(run, k, "psi", 1)[..., 0], U=read(run, k, "U", 3)[..., ::-1]*N, g=read(run, k, "alpha.gas", 1)[..., 0])
    y = np.arange(2*N)
    A = load(ks[0])
    V0 = np.pi/6*0.5**3*N**3
    for k in ks[1:]:
        B = load(k)
        cA, cB = ((X["g"].sum((0, 2))*y).sum()/X["g"].sum() for X in (A, B))
        m = near(B["psi"], 4)[0]
        cells = np.argwhere(m).astype(float)
        dt = B["t"] - A["t"]

        def vel(x, s):                         # s = 0 at t1, 1 at t2; the frame of the centroid
            a, b = x.copy(), x.copy()
            a[:, 1] -= s*(cB - cA)
            b[:, 1] += (1 - s)*(cB - cA)
            return (1 - s)*interp(A["U"], a) + s*interp(B["U"], b)
        x, n = cells.copy(), 8
        for q in range(n):
            s, h = 1 - q/n, -1/n
            k1 = dt*vel(x, s)
            k2 = dt*vel(x + 0.5*h*k1, s + 0.5*h)
            k3 = dt*vel(x + 0.5*h*k2, s + 0.5*h)
            k4 = dt*vel(x + h*k3, s + h)
            x = x + h*(k1 + 2*k2 + 2*k3 + k4)/6
        car = B["psi"].copy()                   # far cells keep the sign of the written psi
        ci = cells.astype(int)
        car[tuple(ci.T)] = interp(A["psi"][..., None], x)[:, 0]
        shift = np.zeros(B["U"].shape)
        shift[tuple(ci.T)] = x - cells
        inner = np.argwhere(near(B["psi"], 3)[0])
        fB, fC = fractions(B["psi"], inner), fractions(A["psi"], inner, shift)
        ia = np.argwhere(near(A["psi"], 2)[0])
        fA = fractions(A["psi"], ia).sum() + (A["psi"] < 0).sum() - (A["psi"][tuple(ia.T)] < 0).sum()
        full = (B["psi"] < 0).sum() - (B["psi"][tuple(inner.T)] < 0).sum()
        src = np.zeros(car.shape)
        src[tuple(inner.T)] = fB - fC
        # the thickness of a cell: of the nearest cell at the interface of the written or of the carried psi
        T = np.full(car.shape, np.inf)
        side = np.zeros(car.shape, int)
        have = np.zeros(car.shape, bool)
        for f in (car, B["psi"]):
            c = np.argwhere(near(f, 0)[1] & m)
            tg, tl = thickness(f, c.astype(float))
            tg, tl = np.where(np.isnan(tg), np.inf, tg), np.where(np.isnan(tl), np.inf, tl)
            T[tuple(c.T)], side[tuple(c.T)] = np.minimum(tg, tl), np.where(tg <= tl, 1, 2)
            have[tuple(c.T)] = True
        cut = have.copy()
        for _ in range(4):
            H, Tn, Sn = have.copy(), T.copy(), side.copy()
            for ax in range(3):
                for sh in (1, -1):
                    r = np.roll(have, sh, ax) & ~H
                    Tn[r], Sn[r] = np.roll(T, sh, ax)[r], np.roll(side, sh, ax)[r]
                    H |= r
            have, T, side = H, Tn, Sn
        c = tuple(inner.T)
        v = 100/V0
        part = [v*src[c][(T[c] >= a) & ((T[c] < b) | np.isinf(b))].sum() for a, b in zip(EDGES, EDGES[1:])]
        thin = T[c] < 3
        gr = np.gradient(B["psi"])
        ny = (gr[1]/np.maximum(np.sqrt(sum(a*a for a in gr)), 1e-12))
        face = [ny > 0.5, np.abs(ny) <= 0.5, ny < -0.5]
        way = [v*src[c][f[c]].sum() for f in face] + [float((f & cut).sum())/cut.sum() for f in face]
        row = [A["t"], B["t"], v*(B["g"].sum() - A["g"].sum()), v*(fB.sum() + full - fA), v*(fC.sum() + full - fA), v*src.sum()] + part \
            + way + [v*src[c][thin & (side[c] == 1)].sum(), v*src[c][thin & (side[c] == 2)].sum(), ((T < 3) & cut).sum()/cut.sum()]
        rows.append(row)
        print("%5.2f %5.2f %+8.3f %+8.3f %+8.3f %+8.3f |" % tuple(row[:6]) + "".join("%+8.3f" % q for q in part) + " | %+.3f %+.3f  %.3f" % tuple(row[-3:])
              + " | top %+.3f side %+.3f bottom %+.3f" % tuple(way[:3]), flush=True)
        A = B
    R = np.array(rows)
    for nm, w in (("t < 2", R[:, 1] < 2.05), ("t > 2", R[:, 0] > 1.95)):
        if w.any():
            z = R[w].sum(0)
            print(("SUM %s: alpha %+.3f psi %+.3f carried %+.3f source %+.3f | thin (< 3 h) %+.3f = %.0f %% of the source (gas %+.3f, liquid %+.3f), mean share of the interface cells %.0f %%; carried/alpha %.0f %%"
                  + "; EXPLORATORY top %+.3f side %+.3f bottom %+.3f, share of the interface cells %.0f %.0f %.0f %%")
                  % (nm, z[2], z[3], z[4], z[5], z[6:9].sum(), 100*z[6:9].sum()/z[5], z[-3], z[-2], 100*R[w][:, -1].mean(), 100*z[4]/z[2], *z[12:15], *(100*R[w][:, 15:18].mean(0))))
    if out:
        np.savetxt(out + ".csv", R, delimiter=",", fmt="%.6g", comments="", header="t1,t2,alpha,psi,carried,source," + ",".join("T" + x for x in lab) + ",top,side,bottom,topCells,sideCells,bottomCells,thinGas,thinLiquid,thinCellShare")


if __name__ == "__main__":
    main(float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], *sys.argv[4:5])
