#!/usr/bin/env python3
"""The metrics of the rising bubble (STATUS.md 11.49 item 90), ONE definition for every solver.

Input: the cell values of the gas fraction g, the velocity U and the pressure on the uniform mesh of the box
[-1/2, 1/2] x [0, 2] (x [-1/2, 1/2]) with N cubic cells per unit length, about every 0.1 time units: the snapshots of
cases/basilisk/risingBubble/risingBubble.c, or the decomposed fields of an OpenFOAM run (cases/risingBubble*,
cases/interFlowRisingBubble*). y is the rise direction, D = 0.5, V the cell volume (2D: the cell area). No metric is taken
from a solver's log, except the per-step history (history.csv), which has the same formulas in every solver.

Per snapshot (series.csv):
  volume        sum g V;   volErr = volume/volume(0) - 1
  cx, cy, cz    sum g x V/sum g V
  rise          sum g U_y V/sum g V, the rise velocity of the benchmark
  drift         the horizontal velocity of the gas, |(sum g U_x V, sum g U_z V)|/sum g V (0 by symmetry)
  area          the surface area (2D: the perimeter) of the planes that cut the cells: normal from height functions of g
                (7-cell columns; Youngs' gradient where they fail), the plane constant from the volume V(a) = g of the unit cube, the area
                |m| dV/da; accuracy of the sphericity 1e-3 for N >= 64 (--self-test). NOT the iso-surface g = 0.5, whose area does not converge on a volume fraction.
  sphericity    pi^(1/3) (6 volume)^(2/3)/area (3D), 2 sqrt(pi volume)/area (2D, the circularity)
  dx, dy, dz    the largest extent of the bubble along each axis: along every line of cells the two ends are found by
                adding g over the interface cells next to a full cell; the extent is the largest end minus the smallest
  uMax          largest |U| of all cells;   gMin, gMax the bounds of g
  pJump         mean pressure of the pure gas cells minus the one of the pure liquid cells (without the hydrostatic part): the
                pressure jump of the bubble at rest, 4 sigma/D in 3D; not a metric of a run with gravity
Shape: contours.npz has the ends of the lines of the plane z = 0 (mean of the two cell layers next to it).

Usage: bubble_metrics.py <run dir> [...]   (run.json of run_bubble.sh gives arm, case, N, dims)
       bubble_metrics.py --self-test       spheres and spheroids with exact values; exit 1 on a failure
"""
import glob
import json
import os
import re
import sys

import numpy as np


# ---------------------------------------------------------------- input: g, ux, uy, uz as arrays [k, j, i] (z, y, x)
def foam_values(path, ncomp):
    """The internal field of an OpenFOAM file, ascii or binary float64."""
    b = open(path, "rb").read()
    binary = re.search(rb"format\s+binary", b[:1500]) is not None
    i = b.index(b"internalField")
    head = b[i:i + 200]
    m = re.match(rb"internalField\s+uniform\s+([^;]*);", head)
    if m:
        return np.array(m.group(1).replace(b"(", b" ").replace(b")", b" ").split(), float)
    m = re.match(rb"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", head)
    n, s = int(m.group(1)), i + m.end()
    if binary:
        v = np.frombuffer(b, dtype="<f8", count=n*ncomp, offset=s)
    else:
        v = np.array(b[s:b.index(b"\n)", s)].replace(b"(", b" ").replace(b")", b" ").split(), float)
    return v.reshape(n, ncomp) if ncomp > 1 else v


def foam_labels(path):
    b = open(path, "rb").read()
    binary = re.search(rb"format\s+binary", b[:1500]) is not None
    m = re.search(rb"\n(\d+)\s*\(", b)
    n = int(m.group(1))
    if binary:
        return np.frombuffer(b, dtype="<i4", count=n, offset=m.end())
    return np.array(b[m.end():b.index(b")", m.end())].split(), int)


class FoamRun:
    def __init__(self, d, N, dims, alpha="alpha.gas"):
        self.d, self.alpha = d, alpha
        self.shape = (N if dims == 3 else 1, 2*N, N)
        self.procs = sorted(glob.glob(os.path.join(d, "processor[0-9]*")), key=lambda p: int(p.rsplit("processor", 1)[1]))
        self.addr = [foam_labels(os.path.join(p, "constant/polyMesh/cellProcAddressing")) for p in self.procs]
        t = [x for x in os.listdir(self.procs[0]) if re.fullmatch(r"[0-9.eE+-]+", x)
             and os.path.exists(os.path.join(self.procs[0], x, alpha))]
        self.names = sorted(t, key=float)
        self.times = [float(x) for x in self.names]

    def load(self, i):
        n = int(np.prod(self.shape))
        g, u, pr = np.zeros(n), np.zeros((n, 3)), np.full(n, np.nan)
        for p, a in zip(self.procs, self.addr):
            g[a] = foam_values(os.path.join(p, self.names[i], self.alpha), 1)
            u[a] = foam_values(os.path.join(p, self.names[i], "U"), 3)
            f = os.path.join(p, self.names[i], "p_rgh")
            if os.path.exists(f):
                pr[a] = foam_values(f, 1)
        return g.reshape(self.shape), [u[:, c].reshape(self.shape) for c in range(3)], pr.reshape(self.shape)


class BasiliskRun:
    def __init__(self, d, N, dims):
        self.d, self.shape = d, (N if dims == 3 else 1, 2*N, N)
        r = np.atleast_2d(np.loadtxt(os.path.join(d, "snap_times.csv"), delimiter=","))
        self.ids, self.times = r[:, 0].astype(int), list(r[:, 1])

    def load(self, i):
        v = np.fromfile(os.path.join(self.d, "snap_%05d.bin" % self.ids[i]), "<f4").astype(float).reshape(self.shape + (5,))
        return v[..., 0], [v[..., 1], v[..., 2], v[..., 3]], v[..., 4]


# ---------------------------------------------------------------- the area of the cutting planes
def _cube_volume(m, a):
    """The volume of {x in [0,1]^3: m.x < a} for m > 0, sum m = 1, and its derivative dV/da."""
    m1, m2, m3 = m
    p = lambda x, q: np.where(x > 0, x, 0.0)**q
    v = (p(a, 3) - p(a - m1, 3) - p(a - m2, 3) - p(a - m3, 3)
         + p(a - m1 - m2, 3) + p(a - m1 - m3, 3) + p(a - m2 - m3, 3))/(6*m1*m2*m3)
    d = (p(a, 2) - p(a - m1, 2) - p(a - m2, 2) - p(a - m3, 2)
         + p(a - m1 - m2, 2) + p(a - m1 - m3, 2) + p(a - m2 - m3, 2))/(2*m1*m2*m3)
    return v, d


def plane_area(g, h, dims, eps=1e-6):
    """Sum over the cut cells of the area of the plane with Youngs' normal and the volume fraction g."""
    w = np.array([1.0, 2.0, 1.0])
    G = np.pad(g, [(0, 0) if dims == 2 else (1, 1), (1, 1), (1, 1)], mode="edge")

    def smooth(a, ax):
        s = [slice(None)]*3
        out = 0
        n = a.shape[ax]
        for q in range(3):
            s[ax] = slice(q, n - 2 + q)
            out = out + w[q]*a[tuple(s)]
        return out

    def diff(a, ax):
        n = a.shape[ax]
        s1, s0 = [slice(None)]*3, [slice(None)]*3
        s1[ax], s0[ax] = slice(2, n), slice(0, n - 2)
        return a[tuple(s1)] - a[tuple(s0)]
    axes = [2, 1] if dims == 2 else [2, 1, 0]
    normal = []
    for ax in axes:
        a = G
        for b in axes:
            a = diff(a, b) if b == ax else smooth(a, b)
        normal.append(a)
    # height-function normals along the largest component of Youngs' normal, where the columns of the cell and of its
    # neighbours go from full to empty within 3 cells (second order; Youngs' normal alone leaves 0.5 to 0.8 % of the area)
    R = 3
    mag0 = np.abs(np.array(normal))
    dom = np.argmax(mag0, axis=0)
    pad = R + 1
    P = np.pad(g, [(0, 0) if dims == 2 else (pad, pad), (pad, pad), (pad, pad)], mode="edge")
    core = [slice(None) if (dims == 2 and ax == 0) else slice(pad, -pad) for ax in range(3)]

    def at(a, **sh):                      # a shifted by sh cells, on the cells of g
        c = list(core)
        for ax, q in sh.items():
            ax = int(ax[1:])
            c[ax] = slice(pad + q, a.shape[ax] - pad + q)
        return a[tuple(c)]
    for k, ax in enumerate(axes):
        H = {}
        good = (dom == k)
        trans = [b for b in axes if b != ax]
        for key in [(None, 0)] + [(b, q) for b in trans for q in (-1, 1)]:
            sh = {} if key[0] is None else {"a%d" % key[0]: key[1]}
            col = [at(P, **{**sh, "a%d" % ax: r}) for r in range(-R, R + 1)]
            H[key] = sum(col)
            lo_, hi_ = col[0], col[-1]
            good &= ((lo_ > 1 - 1e-3) & (hi_ < 1e-3)) | ((lo_ < 1e-3) & (hi_ > 1 - 1e-3))
        for b in trans:
            j = axes.index(b)
            normal[j] = np.where(good, 0.5*(H[(b, 1)] - H[(b, -1)]), normal[j])
        normal[k] = np.where(good, 1.0, normal[k])
    cut = (g > eps) & (g < 1 - eps)
    m = np.abs(np.array([c[cut] for c in normal]))
    if dims == 2:
        m = np.vstack([m, np.zeros(m.shape[1])])
    f = g[cut]
    s = m.sum(0)
    ok = s > 0
    m, f = m[:, ok]/s[ok], f[ok]
    m = np.maximum(m, 2e-4)               # the formula needs m > 0; the area error is of the order of 1e-4
    m = m/m.sum(0)
    f = np.minimum(f, 1 - f)
    lo, hi = np.zeros_like(f), np.full_like(f, 0.5)
    for _ in range(50):
        mid = 0.5*(lo + hi)
        v, _d = _cube_volume(m, mid)
        lo, hi = np.where(v < f, mid, lo), np.where(v < f, hi, mid)
    _v, d = _cube_volume(m, 0.5*(lo + hi))
    area = (np.sqrt((m**2).sum(0))*d).sum()*h**(dims - 1)
    # a full cell next to an empty cell: the interface is the face between them
    b = g > 0.5
    pure = ~cut
    for ax in axes:
        n = g.shape[ax]
        s1, s0 = [slice(None)]*3, [slice(None)]*3
        s1[ax], s0[ax] = slice(1, n), slice(0, n - 1)
        s1, s0 = tuple(s1), tuple(s0)
        area += np.count_nonzero(pure[s1] & pure[s0] & (b[s1] != b[s0]))*h**(dims - 1)
    return area


def line_ends(g, ax, h, x0, reach=5, eps=1e-3):
    """The two ends of the gas along the lines of cells of axis ax: (low, high) arrays, nan where no full cell is found."""
    a = np.moveaxis(g, ax, 0)
    n = a.shape[0]

    def end(q):
        full = q > 1 - eps
        any_ = full.any(0)
        first = np.argmax(full, axis=0)
        s = np.zeros(q.shape[1:])
        ok = any_.copy()
        idx = np.indices(first.shape)
        for r in range(1, reach + 1):
            j = first - r
            v = np.where(j >= 0, q[(np.maximum(j, 0),) + tuple(idx)], 0.0)
            s += v
        j = first - reach
        v = np.where(j >= 0, q[(np.maximum(j, 0),) + tuple(idx)], 0.0)
        ok &= v < eps                       # the column ends inside the reach
        return np.where(ok, first - s, np.nan)
    low = x0 + h*end(a)
    high = x0 + h*(n - end(a[::-1]))
    return low, high


def metrics(g, U, N, dims, p=None):
    h = 1.0/N
    V = h**dims
    y = (np.arange(2*N) + 0.5)*h
    x = -0.5 + (np.arange(N) + 0.5)*h
    vol = g.sum()*V
    r = dict(volume=vol, cx=(g*x[None, None, :]).sum()*V/vol, cy=(g*y[None, :, None]).sum()*V/vol,
             cz=(g*x[:, None, None]).sum()*V/vol if dims == 3 else 0.0)
    if U is not None:
        m = [(g*c).sum()*V/vol for c in U]
        r["rise"], r["drift"] = m[1], float(np.hypot(m[0], m[2]))
        r["uMax"] = float(np.sqrt(sum(c**2 for c in U)).max())
    a = plane_area(g, h, dims)
    r["area"] = a
    r["sphericity"] = np.pi**(1/3)*(6*vol)**(2/3)/a if dims == 3 else 2*np.sqrt(np.pi*vol)/a
    for nm, ax, x0 in (("dx", 2, -0.5), ("dy", 1, 0.0), ("dz", 0, -0.5)):
        if dims == 2 and nm == "dz":
            continue
        lo, hi = line_ends(g, ax, h, x0)
        r[nm] = float(np.nanmax(hi) - np.nanmin(lo)) if np.isfinite(lo).any() else np.nan
    if p is not None:
        r["pJump"] = float(p[g > 0.999].mean() - p[g < 0.001].mean())
    r["gMin"], r["gMax"] = float(g.min()), float(g.max())
    return r


def self_test():
    """A sphere and a spheroid at the scale of the bubble. Volume fractions: exact in y, midpoints in the other directions,
    400 in 2D; 96 x 96 in the columns that the rim cuts and 40 x 40 in the others in 3D (few points lose the small corner
    cuts and with them area)."""
    ok = True
    for dims in (2, 3):
        for N in (32, 64, 128):
            h = 1.0/N
            x = -0.5 + (np.arange(N) + 0.5)*h
            y = (np.arange(2*N) + 0.5)*h - 0.707
            for name, (a, b) in {"sphere": (0.25, 0.25), "spheroid": (0.29, 0.185)}.items():
                g = np.zeros((N if dims == 3 else 1, 2*N, N))
                for k in range(g.shape[0]):
                    zc = x[k] + 0.007 if dims == 3 else 0.0
                    rho = np.hypot(x - 0.013, zc)
                    for i in np.nonzero(rho < a + h)[0]:
                        q = 400 if dims == 2 else 96 if rho[i] > a - 1.5*h else 40
                        o = ((np.arange(q) + 0.5)/q - 0.5)*h
                        r2 = (x[i] - 0.013 + o)[:, None]**2 + ((zc + o)[None, :]**2 if dims == 3 else 0.0)
                        H = b*np.sqrt(np.maximum(1 - r2/a**2, 0)).ravel()
                        lo_, hi_ = y[None] - h/2, y[None] + h/2
                        use = H > 0
                        g[k, :, i] = np.clip(np.minimum(hi_, H[use, None]) - np.maximum(lo_, -H[use, None]), 0, None
                                             ).sum(0)/h/H.size
                r = metrics(g, None, N, dims)
                if dims == 3:
                    e = np.sqrt(1 - (b/a)**2)
                    A = 4*np.pi*a*a if e < 1e-9 else 2*np.pi*a*a*(1 + (1 - e*e)/e*np.arctanh(e))
                    vol = 4/3*np.pi*a*a*b
                    psi = np.pi**(1/3)*(6*vol)**(2/3)/A
                else:
                    t = ((a - b)/(a + b))**2
                    A = np.pi*(a + b)*(1 + 3*t/(10 + np.sqrt(4 - 3*t)))
                    vol = np.pi*a*b
                    psi = 2*np.sqrt(np.pi*vol)/A
                err = dict(volume=r["volume"]/vol - 1, cy=r["cy"] - 0.707, sphericity=r["sphericity"] - psi,
                           dx=r["dx"] - 2*a, dy=r["dy"] - 2*b)
                print(dims, "D", name, "N", N, " ".join(f"{k} {v:+.2e}" for k, v in err.items()))
                lim = dict(volume=1e-4, cy=5e-5, sphericity=1.5e-3*max(1, (64.0/N)**2), dx=0.25*h, dy=0.25*h)
                bad = [k for k in err if abs(err[k]) > lim[k]]
                if bad:
                    ok = False
                    print("  FAIL", bad)
    print("self-test", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main(argv):
    if "--self-test" in argv:
        return self_test()
    for d in argv:
        info = json.load(open(os.path.join(d, "run.json")))
        N, dims = int(info["N"]), int(info["dims"])
        run = BasiliskRun(d, N, dims) if info["solver"] == "basilisk" else FoamRun(d, N, dims, info.get("alpha", "alpha.gas"))
        rows, cont = [], {}
        h = 1.0/N
        for i, t in enumerate(run.times):
            g, U, pr = run.load(i)
            r = dict(t=t, **metrics(g, U, N, dims, pr))
            r["volErr"] = r["volume"]/(rows[0]["volume"] if rows else r["volume"]) - 1
            rows.append(r)
            p = 0.5*(g[N//2 - 1] + g[N//2]) if dims == 3 else g[0]
            lo, hi = line_ends(p[None], 1, h, 0.0)
            sl, sh = line_ends(p[None], 2, h, -0.5)
            cont["%.4f" % t] = np.array([lo[0], hi[0]])
            cont["%.4f_x" % t] = np.array([sl[0], sh[0]])
        keys = list(rows[0])
        with open(os.path.join(d, "series.csv"), "w") as fh:
            fh.write(",".join(keys) + "\n")
            for r in rows:
                fh.write(",".join("%.10g" % r[k] for k in keys) + "\n")
        np.savez_compressed(os.path.join(d, "contours.npz"), **cont)
        r = rows[-1]
        print(f"{os.path.basename(d.rstrip('/'))}: t {r['t']:.4f} rise {r['rise']:.5f} cy {r['cy']:.5f} "
              f"sphericity {r['sphericity']:.5f} dx {r.get('dx', np.nan):.5f} dy {r['dy']:.5f} volErr {r['volErr']:+.2e}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
