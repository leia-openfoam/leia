#!/usr/bin/env python3
"""Read-out of the capillary breakup of a liquid jet (cases/capillaryJet3D; Popinet, J. Comput. Phys. 228 (2009), section 6.5).

    capillary_jet_table.py <case directory>          one case: the history, the summary and the snapshots
    capillary_jet_table.py --theory                  the growth rates

Called in the case directory after the solver (`post_solve` of config/jet/*.yaml), BEFORE the processor directories are removed:
it reads psi and alpha.water of every written time (function object jetShape, every 0.05 T) from the processor directories, or
from the reconstructed time directories if there are none. Uniform meshes only (the cell order of blockMesh).

THE RADIUS. The linear interpolation of psi along a grid line has an error of h^2/(8 R) in the position of the interface: 15 %
of the start amplitude at N = 32. So every crossing of psi = 0 with a grid line along y or z comes from the cubic through four
cell values (the values behind a symmetry plane are mirrored). The crossings of one layer of cells in x are sorted into 8
sectors of the angle; the largest radius of every sector is taken; the radius R of the layer is their mean, the spread is their
standard deviation (an axisymmetric jet has zero). r_max and r_min are the extrema of R over the layers and over the two end
planes x = +-1/2, where R = (9 R_0 - R_1)/8 (the parabola that is symmetric about the plane). A layer without liquid: r_min = 0.

PIECES. Cells with psi < 0 that share a face are one piece. A piece has the volume of its cells, sum(alpha V), plus the cells
with alpha > 0 and psi >= 0 next to it. Volumes are those of the FULL jet of one wavelength (quarter x 8, whole section x 2).
One wavelength has the mirror image: a piece that touches an end plane counts once, every other piece twice. A piece without a
cell on the axis, or a gas piece inside the liquid, is a wrong piece (nOffAxis, nGasPieces - 1). THREADS BELOW THE CELL SIZE have
no cell centre inside and are not seen: the jet breaks when its radius is about 0.7 h.

breakup = the first written time at which no piece reaches from one end plane to the other. Its resolution is 0.05 T.

GROWTH RATE: slope of ln((r_max - r0)/(r0 eps)) over the fixed window 2 <= t/T <= 6.

Output in the case directory: jetHistory.csv, jetSummary.csv, jetProfiles.npz (R(x, t), psi near the jet at the snapshot times).
"""
import csv
import json
import math
import os
import re
import sys

import numpy as np

T_SIGMA_SNAPSHOTS = (0.0, 11.3, 12.1, 12.3, 13.0, 15.4)
FIT_WINDOW = (2.0, 6.0)


# ---------------------------------------------------------------- theory
def bessel_i(n, x):
    """I_n(x), power series (x of order one)."""
    term = (x/2.0)**n/math.factorial(n)
    total, m = term, 0
    while abs(term) > 1e-17*abs(total):
        m += 1
        term *= (x/2.0)**2/(m*(m + n))
        total += term
    return total


def growth_rates(r0, k, rho, nu, sigma):
    """(Rayleigh, Weber, exact viscous) growth rates [1/time] of the axisymmetric mode k of a jet in vacuum."""
    a = k*r0
    i0, i1 = bessel_i(0, a), bessel_i(1, a)
    rayleigh = math.sqrt(sigma/(rho*r0**3)*i1/i0*a*(1 - a*a))
    b = 3*nu*k*k
    weber = -b/2 + math.sqrt(b*b/4 + sigma/(2*rho*r0**3)*(1 - a*a)*a*a)

    # Chandrasekhar, Hydrodynamic and Hydromagnetic Stability (1961), section 111: no long-wave approximation
    def residual(c):
        l = math.sqrt(k*k + c/nu)
        la = l*r0
        di1 = lambda z: bessel_i(0, z) - bessel_i(1, z)/z          # I1'
        visc = 2*nu*k*k/i0*(di1(a) - 2*k*l/(l*l + k*k)*i1/bessel_i(1, la)*di1(la))
        drive = sigma*k/(rho*r0*r0)*(1 - a*a)*i1/i0*(l*l - k*k)/(l*l + k*k)
        return c*c + visc*c - drive
    lo, hi = 1e-3*rayleigh, 1.5*rayleigh
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if residual(mid) > 0:
            hi = mid
        else:
            lo = mid
    return rayleigh, weber, 0.5*(lo + hi)


# ---------------------------------------------------------------- OpenFOAM files
def _list(data, pos, n, binary, dtype):
    if binary:
        return np.frombuffer(data, dtype=dtype, count=n, offset=pos)
    return np.array(data[pos:data.index(b")", pos)].split(), dtype=dtype)


def read_field(path, n_cells):
    with open(path, "rb") as fh:
        data = fh.read()
    binary = re.search(rb"format\s+binary", data[:1500]) is not None
    at = data.index(b"internalField")
    m = re.compile(rb"internalField\s+(?:uniform\s+([-+.\deE]+)\s*;|nonuniform\s+List<scalar>\s*(\d+)\s*\()").match(data, at)
    if m.group(1) is not None:
        return np.full(n_cells, float(m.group(1)))
    return _list(data, m.end(), int(m.group(2)), binary, "<f8")


def read_labels(path):
    with open(path, "rb") as fh:
        data = fh.read()
    binary = re.search(rb"format\s+binary", data[:1500]) is not None
    m = re.compile(rb"\n\s*(\d+)\s*\(").search(data, data.index(b"}"))
    return _list(data, m.end(), int(m.group(1)), binary, "<i4")


class Case:
    def __init__(self, path):
        self.path = path
        with open(os.path.join(path, "case_params.json")) as fh:
            self.tok = json.load(fh)["tokens"]
        t = lambda key: float(self.tok[key])
        self.r0, self.eps, self.k = t("JET_RADIUS"), t("JET_AMPLITUDE"), t("JET_WAVE_NUMBER")
        self.rho, self.nu, self.sigma = t("RHO1"), t("NU1"), t("SIGMA")
        self.t_sigma = math.sqrt(self.rho*self.r0**3/self.sigma)
        self.n = int(float(self.tok["N_CELLS"]))
        if str(self.tok.get("DYNAMIC_MESH", "staticMesh")) != "staticMesh":
            raise SystemExit("capillary_jet_table: uniform meshes only")
        self.quarter = str(self.tok["JET_SECTION"]) == "quarter"
        self.m = self.n if self.quarter else 2*self.n
        self.shape = (self.m, self.m, self.n)              # z, y, x
        length = t("DOMAIN_LENGTH")
        self.h = length/self.n
        self.x = -0.5*length + (np.arange(self.n) + 0.5)*self.h
        self.y = (0 if self.quarter else -length) + (np.arange(self.m) + 0.5)*self.h
        self.to_full = 8 if self.quarter else 2
        procs = [d for d in os.listdir(path) if re.fullmatch(r"processor\d+", d)
                 and os.path.isfile(os.path.join(path, d, "constant/polyMesh/cellProcAddressing"))]
        self.parts = [(os.path.join(path, d), read_labels(os.path.join(path, d, "constant/polyMesh/cellProcAddressing")))
                      for d in sorted(procs, key=lambda s: int(s[9:]))]
        root = self.parts[0][0] if self.parts else path
        names = [d for d in os.listdir(root) if re.fullmatch(r"[\d.]+(e-?\d+)?", d)
                 and os.path.isfile(os.path.join(root, d, "psi"))]
        self.times = sorted(names, key=float)

    def field(self, name, time):
        n_total = self.m*self.m*self.n
        if not self.parts:
            return read_field(os.path.join(self.path, time, name), n_total).reshape(self.shape)
        out = np.empty(n_total)
        for root, address in self.parts:
            out[address] = read_field(os.path.join(root, time, name), address.size)
        return out.reshape(self.shape)


# ---------------------------------------------------------------- the shape
def crossings(psi, y, quarter):
    """psi = 0 on the grid lines along the SECOND axis of psi[a, b, x]; returns (a index, coordinate along b, x index)."""
    h = y[1] - y[0]
    lo = psi[:, 1::-1, :] if quarter else np.repeat(psi[:, :1, :], 2, axis=1)   # mirrored behind the symmetry plane
    p = np.concatenate([lo, psi, np.repeat(psi[:, -1:, :], 2, axis=1)], axis=1)
    a, b, i = np.nonzero((psi[:, :-1, :] < 0) != (psi[:, 1:, :] < 0))
    f = [p[a, b + 2 + s, i] for s in (-1, 0, 1, 2)]

    def cubic(s):
        return (-f[0]*s*(s - 1)*(s - 2)/6 + f[1]*(s + 1)*(s - 1)*(s - 2)/2
                - f[2]*(s + 1)*s*(s - 2)/2 + f[3]*(s + 1)*s*(s - 1)/6)
    s0, s1 = np.zeros(a.size), np.ones(a.size)
    neg0 = f[1] < 0
    for _ in range(45):
        s = 0.5*(s0 + s1)
        same = (cubic(s) < 0) == neg0
        s0, s1 = np.where(same, s, s0), np.where(same, s1, s)
    return a, y[b] + 0.5*(s0 + s1)*h, i


def layer_radii(case, psi):
    """R and its spread over the angle for every layer of cells in x (nan: no interface in the layer)."""
    a1, c1, i1 = crossings(psi, case.y, case.quarter)
    a2, c2, i2 = crossings(np.swapaxes(psi, 0, 1), case.y, case.quarter)
    yy = np.concatenate([c1, case.y[a2]])
    zz = np.concatenate([case.y[a1], c2])
    ii = np.concatenate([i1, i2])
    r = np.hypot(yy, zz)
    angle = np.arctan2(np.abs(zz), np.abs(yy))
    sector = np.minimum((angle/(0.5*np.pi)*8).astype(int), 7)
    best = np.full((case.n, 8), -1.0)
    np.maximum.at(best, (ii, sector), r)
    best[best < 0] = np.nan
    count = np.sum(~np.isnan(best), axis=1)
    total = np.nansum(best, axis=1)
    mean = np.where(count > 0, total/np.maximum(count, 1), np.nan)
    spread = np.sqrt(np.nansum((best - mean[:, None])**2, axis=1)/np.maximum(count, 1))
    return mean, np.where(count > 0, spread, np.nan), best


def components(mask):
    """Labels (0 = not in the mask) of the face-connected components: minimum label with pointer jumping."""
    flat = np.flatnonzero(mask)
    index = np.full(mask.size, -1)
    index[flat] = np.arange(flat.size)
    ids = index.reshape(mask.shape)
    e0, e1 = [], []
    for ax in range(3):
        u = np.take(ids, range(mask.shape[ax] - 1), axis=ax).ravel()
        v = np.take(ids, range(1, mask.shape[ax]), axis=ax).ravel()
        ok = (u >= 0) & (v >= 0)
        e0.append(u[ok]); e1.append(v[ok])
    e0, e1 = np.concatenate(e0), np.concatenate(e1)
    parent = np.arange(flat.size)
    while True:
        p0, p1 = parent[e0], parent[e1]
        diff = p0 != p1
        if not diff.any():
            break
        np.minimum.at(parent, np.maximum(p0[diff], p1[diff]), np.minimum(p0[diff], p1[diff]))
        while True:
            q = parent[parent]
            if np.array_equal(q, parent):
                break
            parent = q
    roots, lab = np.unique(parent, return_inverse=True)
    out = np.zeros(mask.size, dtype=int)
    out[flat] = lab + 1
    return out.reshape(mask.shape), roots.size


def pieces(case, psi, alpha):
    lab, n = components(psi < 0)
    # the partly filled cells outside psi < 0 belong to a neighbouring piece (faces first, then edges and corners)
    full = lab.copy()
    rest = (lab == 0) & (alpha > 0)
    pad = np.pad(lab, 1)
    shifts = sorted(((i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)),
                    key=lambda s: sum(map(abs, s)))
    for s in shifts:
        nb = pad[tuple(slice(1 + d, pad.shape[q] - 1 + d) for q, d in enumerate(s))]
        take = rest & (full == 0) & (nb > 0)
        full[take] = nb[take]
    vol = np.bincount(full.ravel(), weights=alpha.ravel(), minlength=n + 1)*case.h**3*case.to_full
    mid = [0] if case.quarter else [case.m//2 - 1, case.m//2]
    axis_cells = np.zeros(case.shape, dtype=bool)
    for j in mid:
        for l in mid:
            axis_cells[j, l, :] = True
    on_axis = np.zeros(n + 1, dtype=bool)
    on_axis[np.unique(lab[axis_cells])] = True
    low = np.zeros(n + 1, dtype=bool); low[np.unique(lab[:, :, 0])] = True
    high = np.zeros(n + 1, dtype=bool); high[np.unique(lab[:, :, -1])] = True
    out = []
    for q in range(1, n + 1):
        ends = bool(low[q]) + bool(high[q])
        # the mirror image doubles the volume of a piece in to_full; a piece inside the box exists twice
        copies = 1 if ends else 2
        cells = np.flatnonzero((lab == q).any(axis=(0, 1)))
        out.append(dict(volume=vol[q]/copies, copies=copies, spans=bool(low[q] and high[q]), low=bool(low[q]),
                        high=bool(high[q]), on_axis=bool(on_axis[q]), x0=case.x[cells[0]], x1=case.x[cells[-1]]))
    _, n_gas = components(psi >= 0)
    return sorted(out, key=lambda d: -d["volume"]), vol[0], n_gas


# ---------------------------------------------------------------- one case
def read_solver_csv(path):
    name = os.path.join(path, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")
    with open(name) as fh:
        rows = list(csv.reader(fh))
    head = rows[0]
    cols = [head.index(c) for c in ("TIME", "maxMagU", "phaseVolume")]
    return np.array([[float(r[c]) for c in cols] for r in rows[1:] if len(r) >= len(head) - 1])


def evaluate(path):
    case = Case(path)
    T, r0, eps = case.t_sigma, case.r0, case.eps
    rates = growth_rates(r0, case.k, case.rho, case.nu, case.sigma)
    solver = read_solver_csv(path)
    v_exact = np.pi*r0**2*(1 + 0.5*eps**2)*2.0*case.x.size*case.h      # one wavelength, exact
    rows, profiles, kept = [], [], {}
    breakup = None
    for name in case.times:
        t = float(name)
        psi, alpha = case.field("psi", name), case.field("alpha.water", name)
        R, spread, _ = layer_radii(case, psi)
        liquid = (psi < 0).any(axis=(0, 1))
        R = np.where(liquid, R, 0.0)
        end = [(9*R[0] - R[1])/8 if R[0] > 0 and R[1] > 0 else R[0], (9*R[-1] - R[-2])/8 if R[-1] > 0 and R[-2] > 0 else R[-1]]
        ext = np.concatenate([[end[0]], R, [end[1]]])
        r_max, r_min = float(np.nanmax(ext)), float(max(0.0, np.nanmin(ext)))
        parts, v_loose, n_gas = pieces(case, psi, alpha)
        connected = any(p["spans"] for p in parts)
        if breakup is None and not connected:
            breakup = t
        near = solver[np.argmin(np.abs(solver[:, 0] - t))] if t > 0 else [0, float("nan"), float("nan")]
        rows.append({
            "TIME": t, "T_STAR": t/T, "R_MAX": r_max, "R_MIN": r_min,
            "A_MAX": (r_max - r0)/(r0*eps), "A_MIN": (r0 - r_min)/(r0*eps),
            "RAYLEIGH": math.exp(rates[0]*t), "WEBER": math.exp(rates[1]*t), "VISCOUS_EXACT": math.exp(rates[2]*t),
            "SPREAD_AT_R_MAX": float(spread[int(np.nanargmax(R))]), "SPREAD_MAX": float(np.nanmax(spread)),
            "CONNECTED": int(connected), "N_PIECES": sum(p["copies"] for p in parts),
            "N_OFF_AXIS": sum(p["copies"] for p in parts if not p["on_axis"]), "N_GAS_PIECES": n_gas,
            "VOLUME": case.to_full*alpha.sum()*case.h**3, "VOLUME_CHANGE": 0.0, "VOLUME_LOOSE": v_loose,
            "VOLUMES": " ".join("%.5g" % p["volume"] for p in parts[:12]), "MAX_U": near[1]})
        profiles.append(R)
        for s in T_SIGMA_SNAPSHOTS:
            if s not in kept or abs(t/T - s) < abs(kept[s][0] - s):
                w = np.abs(case.y) < 3*r0
                kept[s] = (t/T, psi[np.ix_(w, w, np.ones(case.n, bool))].astype(np.float32), case.y[w])
    v0 = rows[0]["VOLUME"]
    for r in rows:
        r["VOLUME_CHANGE"] = r["VOLUME"]/v0 - 1
    with open(os.path.join(path, "jetHistory.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)
    np.savez_compressed(os.path.join(path, "jetProfiles.npz"), x=case.x, t_star=[r["T_STAR"] for r in rows], R=np.array(profiles),
                        quarter=case.quarter, **{f"snap{i}_{q}": kept[s][j] for i, s in enumerate(T_SIGMA_SNAPSHOTS)
                                                 for j, q in enumerate(("t", "psi", "y"))})

    ts = np.array([r["T_STAR"] for r in rows])

    def slope(y):
        ok = (ts >= FIT_WINDOW[0]) & (ts <= FIT_WINDOW[1]) & (np.asarray(y) > 0)
        return float(np.polyfit(ts[ok], np.log(np.asarray(y)[ok]), 1)[0]) if ok.sum() > 3 else float("nan")
    a_max, a_min = [r["A_MAX"] for r in rows], [r["A_MIN"] for r in rows]
    g_max, g_min = slope(a_max), slope(a_min)
    g_mean = slope(0.5*(np.array(a_max) + np.array(a_min)))
    sv = solver[:, 2]/solver[0, 2] - 1
    before = solver[:, 0] <= (breakup if breakup is not None else np.inf)
    last = rows[-1]
    dt = float(np.median(np.diff(solver[:, 0])))
    summary = {
        "N_CELLS": case.n, "SECTION": case.tok["JET_SECTION"], "DT_FACTOR": case.tok.get("TIME_STEP_CAPILLARY_FACTOR"),
        "N_OUTER": case.tok.get("N_OUTER_CORRECTORS"), "VELOCITY_EXTENSION": case.tok.get("VELOCITY_EXTENSION"),
        "PSI_SYMMETRY_VALUE": case.tok.get("PSI_SYMMETRY_VALUE"), "DT": dt, "STEPS": len(solver), "T_END": solver[-1, 0]/T,
        "GROWTH_R_MAX": g_max, "GROWTH_R_MIN": g_min, "GROWTH_MEAN": g_mean,
        "RAYLEIGH": rates[0]*T, "WEBER": rates[1]*T, "VISCOUS_EXACT": rates[2]*T,
        "GROWTH_R_MAX_OVER_WEBER": g_max/(rates[1]*T) - 1, "GROWTH_R_MAX_OVER_EXACT": g_max/(rates[2]*T) - 1,
        "BREAKUP": breakup/T if breakup is not None else "", "BREAKUP_OVER_PAPER": breakup/T/12.1 - 1 if breakup is not None else "",
        "VOLUME_0_ERROR": rows[0]["VOLUME"]/v_exact - 1, "VOLUME_CHANGE_MAX_BEFORE_BREAKUP": float(sv[before][np.argmax(np.abs(sv[before]))]),
        "VOLUME_CHANGE_END": float(sv[-1]), "MAX_U": float(np.max(solver[:, 1])), "N_PIECES_END": last["N_PIECES"],
        "MAX_OFF_AXIS": max(r["N_OFF_AXIS"] for r in rows), "MAX_GAS_PIECES": max(r["N_GAS_PIECES"] for r in rows),
        "VOLUMES_END": last["VOLUMES"], "SPREAD_0": rows[0]["SPREAD_MAX"]}
    with open(os.path.join(path, "jetSummary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, summary.keys()); w.writeheader(); w.writerow(summary)
    for key, value in summary.items():
        print(f"{key:34s} {value}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--theory"]:
        r, T = (0.2, math.pi), math.sqrt(0.2**3)
        for la in (2000, 238.34, 23.834):
            g = growth_rates(r[0], r[1], 1.0, math.sqrt(0.2/la), 1.0)
            print("La %-8g Rayleigh %.5f  Weber %.5f  exact viscous %.5f  [1/T]" % (la, *(T*q for q in g)))
    elif len(sys.argv) == 2:
        evaluate(os.path.abspath(sys.argv[1]))
    else:
        raise SystemExit(__doc__)
