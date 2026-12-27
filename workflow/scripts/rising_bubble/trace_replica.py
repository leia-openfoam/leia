#!/usr/bin/env python3
"""WHERE are the cells without a point of the locator `gradientLine`? (STATUS.md 11.49 item 90)

  trace_replica.py <t>[,<t>...] <run dir>...

The solver log has only the totals of the cells without a point. This script repeats the search of gradientLineLocator.C on the psi
that the run wrote: the quadratic fit of cubicLatticeQuadraticWeightedLeastSquares (26 lattice neighbours, weights 1/distance; next to a
wall the centres of the boundary faces, zero gradient), Runge-Kutta steps of at most half a cell along grad(P)/|grad(P)|^2, the
rule of the line that turns back, and the last step onto P = 0. Uniform cubic mesh, 3D, box [N, 2N, N] cells.
It prints the totals next to those of the last search of the log at that time (a check of the replica: the log is from
the last outer iteration, the written psi is the end of the step), and the cells without a point per distance from the
interface in cells. Distance: the smallest distance of the cell centre to a zero of psi on the line between two face neighbours with
a sign change (linear interpolation), searched within 6 cells.
"""
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun  # noqa: E402

FOUND, AT_PATCH, CRITICAL, TOO_LONG, TRAPPED = 1, 3, 4, 6, 7


def fit(psi):
    """gradient and Hessian (lattice units, axes 0, 1, 2 of the array) at every cell centre"""
    sh = psi.shape
    G, H = np.zeros(sh + (3,)), np.zeros(sh + (3, 3))
    off = [o for o in np.ndindex(3, 3, 3) if o != (1, 1, 1)]
    for wall in np.ndindex(3, 3, 3):                       # per axis: 0 the first layer, 1 inside, 2 the last layer
        idx = [np.array([0]) if w == 0 else np.array([n - 1]) if w == 2 else np.arange(1, n - 1) for w, n in zip(wall, sh)]
        rows, vals = [], []
        c = psi[np.ix_(*idx)]
        for o in off:
            d = np.array(o, float) - 1
            out = [a for a in range(3) if (wall[a] == 0 and d[a] < 0) or (wall[a] == 2 and d[a] > 0)]
            if len(out) > 1:
                continue
            q = d.astype(int)
            if out:                                        # the centre of a boundary face, value of its cell
                q[out[0]] = 0
                d[out[0]] *= 0.5
            rows.append(d)
            vals.append(psi[np.ix_(*[i + k for i, k in zip(idx, q)])] - c)
        X = np.array(rows)
        B = np.column_stack([X, 0.5*X**2, X[:, 0]*X[:, 1], X[:, 0]*X[:, 2], X[:, 1]*X[:, 2]])
        w = 1/np.sqrt((X**2).sum(1))
        P = np.linalg.pinv(B*w[:, None])*w
        t = np.tensordot(np.stack(vals, -1), P, axes=(3, 1))
        ix = np.ix_(*idx)
        G[ix] = t[..., :3]
        for a, b, k in ((0, 0, 3), (1, 1, 4), (2, 2, 5), (0, 1, 6), (0, 2, 7), (1, 2, 8)):
            H[ix + (a, b)] = t[..., k]
            H[ix + (b, a)] = t[..., k]
    return G, H


def trace(psi, limit=100000):
    """state of every cell (lengths in cells: x = index of the cell + 0.5)"""
    sh = np.array(psi.shape)
    G, H = fit(psi)
    n = psi.size
    G, H, V = G.reshape(n, 3), H.reshape(n, 3, 3), psi.ravel()
    mH = np.sqrt((H**2).sum((1, 2)))
    ref2 = 1e-20*(np.sqrt((G**2).sum(1)) + mH)**2
    centre = np.stack(np.unravel_index(np.arange(n), psi.shape), 1) + 0.5
    state = np.zeros(n, int)
    ids = np.arange(n)
    x, way, P0 = centre.copy(), np.zeros((n, 3)), np.zeros(n)
    turn = np.full(n, np.inf)

    def slope(k, y):
        g = G[k] + np.einsum("nij,nj->ni", H[k], y - centre[k])
        g2 = (g**2).sum(1)
        ok = (g2 > ref2[k]) & (g2 > 1e-300)
        return g/np.where(ok, g2, 1)[:, None], ok

    def value(k, y):
        d = y - centre[k]
        return V[k] + (G[k]*d).sum(1) + 0.5*np.einsum("ni,nij,nj->n", d, H[k], d)

    def finish(k, y):
        """onto P = 0 of the cell that holds the point"""
        z, good = y.copy(), np.ones(len(k), bool)
        for _ in range(4):
            s, ok = slope(k, z)
            good &= ok
            z = np.where(good[:, None], z - value(k, z)[:, None]*s, z)
        good &= (((z - y)**2).sum(1) < 1) & slope(k, z)[1]
        return np.where(good, FOUND, CRITICAL)

    for step in range(limit):
        if not len(ids):
            break
        k = np.ravel_multi_index(np.clip(np.floor(x), 0, sh - 1).astype(int).T, psi.shape)
        k1, ok = slope(k, x)
        P = value(k, x)
        m1 = np.sqrt((k1**2).sum(1))
        new = -np.sign(P)[:, None]*k1/np.where(m1 > 0, m1, 1)[:, None]
        back = ok & ((new*way).sum(1) < 0)
        hit = back & (P*P0 <= 0)
        trap = back & ~hit & (np.abs(P) >= turn)
        turn = np.where(back, np.abs(P), turn)
        way, P0 = new, P
        longest = np.minimum(0.5, 0.25/np.maximum(m1*mH[k], 1e-300))
        last = np.abs(P)*m1 <= longest
        ds = np.where(last, -P, -np.sign(P)*longest/np.where(m1 > 0, m1, 1))[:, None]
        k2, o2 = slope(k, x + 0.5*ds*k1)
        k3, o3 = slope(k, x + 0.5*ds*k2)
        k4, o4 = slope(k, x + ds*k3)
        crit = ~ok | (~hit & ~trap & ~(o2 & o3 & o4))
        to = x + ds*(k1 + 2*k2 + 2*k3 + k4)/6
        st = np.where(crit, CRITICAL, np.where(trap, TRAPPED, 0))
        h = hit & ~crit
        if h.any():
            st[h] = finish(k[h], x[h])
        go = st == 0
        out = go & ((to < 0) | (to > sh)).any(1)
        st[out] = AT_PATCH
        end = go & ~out & last
        if end.any():
            ke = np.ravel_multi_index(np.clip(np.floor(to[end]), 0, sh - 1).astype(int).T, psi.shape)
            st[end] = finish(ke, to[end])
        state[ids[st != 0]] = st[st != 0]
        q = st == 0
        ids, x, way, P0, turn = ids[q], to[q], way[q], P0[q], turn[q]
    state[ids] = TOO_LONG
    return state.reshape(psi.shape)


def distance(psi, reach=6):
    """distance of the centres to the crossings of the lines between face neighbours, in cells (inf beyond the reach)"""
    sh = np.array(psi.shape)
    pts = []
    for ax in range(3):
        a, b = [slice(None)]*3, [slice(None)]*3
        a[ax], b[ax] = slice(0, -1), slice(1, None)
        p, q = psi[tuple(a)], psi[tuple(b)]
        i = np.argwhere(p*q < 0)
        z = i.astype(float)
        p, q = p[tuple(i.T)], q[tuple(i.T)]
        z[:, ax] += p/(p - q)
        pts.append(z)
    z = np.concatenate(pts)
    d2 = np.full(psi.shape, np.inf)
    base = np.rint(z).astype(int)
    r = range(-reach, reach + 1)
    for o in ((i, j, k) for i in r for j in r for k in r):
        c = base + np.array(o)
        ok = ((c >= 0) & (c < sh)).all(1)
        np.minimum.at(d2, tuple(c[ok].T), ((c[ok] - z[ok])**2).sum(1))
    d = np.sqrt(d2)
    d[d > reach] = np.inf
    return d


def log_line(run, t):
    """the last report of the locator up to the time t"""
    log = [f for f in os.listdir(run) if f.startswith("log.leia") and "TwoPhase" in f]
    if not log:
        return "no log"
    now, line = 0.0, ""
    for s in open(os.path.join(run, log[0]), errors="replace"):
        if s.startswith("Time = "):
            now = float(s.split()[2].rstrip("s"))
            if now > t*(1 + 1e-6) + 1e-9:
                break
        elif "gradient lines:" in s or "cells without a point" in s:
            line = s.strip()
    num = lambda w: (re.search(r"(\d+)" + w, line) or [0, "0"])[1]
    return "patch %s critical %s trapped %s" % (num(" at a patch"), num(" at a critical"), num(" trapped"))


def main(times, dirs):
    for d in dirs:
        N = int(json.load(open(os.path.join(d, "run.json")))["N"])
        run = FoamRun(d, N, 3, "psi")
        for t in times:
            k = int(np.argmin(np.abs(np.array(run.times) - t)))
            if abs(run.times[k] - t) > 0.06:
                continue
            psi = run.load(k)[0]
            st, dist = trace(psi), distance(psi)
            bad = st != FOUND
            print("%s t %.3f\n  replica: patch %d critical %d trapped %d limit %d | log: %s" % (
                os.path.basename(d.rstrip("/")), run.times[k], (st == AT_PATCH).sum(), (st == CRITICAL).sum(), (st == TRAPPED).sum(),
                (st == TOO_LONG).sum(), log_line(d, run.times[k])))
            edges = [0, 1, 2, 3, 4, 5, 6]
            print("  distance in cells: " + "; ".join("%d-%d: %d of %d (gas %d)" % (
                a, b, (bad & s).sum(), s.sum(), (bad & s & (psi < 0)).sum())
                for a, b in zip(edges, edges[1:]) for s in [(dist >= a) & (dist < b)]))
            print("  WITHIN 3 CELLS: %d of %d without a point; nearest one at %.2f cells" % (
                (bad & (dist < 3)).sum(), (dist < 3).sum(), dist[bad].min() if bad.any() else np.inf), flush=True)


if __name__ == "__main__":
    main([float(x) for x in sys.argv[1].split(",")], sys.argv[2:])
