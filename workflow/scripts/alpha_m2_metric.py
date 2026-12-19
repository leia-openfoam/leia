#!/usr/bin/env python3
"""The mode-2 coefficient of an oscillating droplet from the volume fraction (2026-12-19, STATUS 11.49 item 46).

The level-set solver writes m2CosCoefficient from the zero set of psi (writeDropletMetrics.H): every face whose
two cell values change sign gives a crossing by linear interpolation between the cell centres; r - R of the
crossings is fitted by least squares to mean + a cos(2 theta) + b sin(2 theta), cos(theta) = x/|r|,
sin(theta) = y/|r|, r measured from the drop centre. This script does the same with f = 0.5 - alpha in place of
psi, on a uniform hexahedral mesh (the neighbours along x, y and z are the internal faces). The period and the
damping rate come from osc_period_damping of make_gate_summary.py, the function the level-set read-out uses.

Usage: alpha_m2_metric.py <case> --centre x y z --radius R [--csv-out file] [--solver-csv file] [--field psi]
  <case>: reconstructed case with <time>/alpha.water (ascii) and 0/C (postProcess -func writeCellCentres).
  --solver-csv: a level-set solver CSV (TIME, m2CosCoefficient) to compare at the common times (gate I0).
"""
import argparse
import csv
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_gate_summary import osc_period_damping, lamb_period   # noqa: E402


def read_internal(path, ncomp=1):
    txt = open(path).read()
    i = txt.index("internalField")
    if "nonuniform" not in txt[i:i + 80]:
        raise ValueError(f"{path}: uniform internalField")
    s = txt.index("(", txt.index("List<", i)) + 1
    e = txt.index("\n)\n", s)
    body = txt[s:e]
    if ncomp > 1:
        body = body.replace("(", " ").replace(")", " ")
    v = np.array(body.split(), dtype=float)
    return v.reshape(-1, ncomp) if ncomp > 1 else v


ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--centre", nargs=3, type=float, required=True)
ap.add_argument("--radius", type=float, required=True)
ap.add_argument("--csv-out")
ap.add_argument("--solver-csv")
ap.add_argument("--field", default="alpha.water", help="alpha.water (f = 0.5 - alpha) or psi (f = psi)")
a = ap.parse_args()
c0, R = np.array(a.centre), a.radius

C = read_internal(os.path.join(a.case, "0", "C"), 3)
lo = C.min(axis=0)
h = np.min(np.diff(np.unique(np.round(C[:, 0], 12))))
ijk = np.rint((C - lo)/h).astype(int)
n = ijk.max(axis=0) + 1
assert np.prod(n) == len(C), (n, len(C))
order = np.lexsort((ijk[:, 0], ijk[:, 1], ijk[:, 2]))     # x fastest
Cg = C[order].reshape(n[2], n[1], n[0], 3)


def m2_of(f):
    F = f[order].reshape(n[2], n[1], n[0])
    pts = []
    for ax in (0, 1, 2):                                  # array axes (z, y, x)
        f1 = np.take(F, range(F.shape[ax] - 1), axis=ax)
        f2 = np.take(F, range(1, F.shape[ax]), axis=ax)
        p1 = np.take(Cg, range(Cg.shape[ax] - 1), axis=ax)
        p2 = np.take(Cg, range(1, Cg.shape[ax]), axis=ax)
        m = (f1*f2 <= 0) & (np.abs(f1 - f2) > 1e-300)
        lam = (f1[m]/(f1[m] - f2[m]))[:, None]
        pts.append(p1[m] + lam*(p2[m] - p1[m]))
    P = np.concatenate(pts) - c0
    r = np.linalg.norm(P, axis=1)
    ok = r > 1e-300
    P, r = P[ok], r[ok]
    dr = r - R
    ct, st = P[:, 0]/r, P[:, 1]/r
    cm, sm = ct**2 - st**2, 2*ct*st
    k = len(dr)
    cc = np.sum(cm*cm) - np.sum(cm)**2/k
    ss = np.sum(sm*sm) - np.sum(sm)**2/k
    cs = np.sum(cm*sm) - np.sum(cm)*np.sum(sm)/k
    dc = np.sum(dr*cm) - np.sum(dr)*np.sum(cm)/k
    ds = np.sum(dr*sm) - np.sum(dr)*np.sum(sm)/k
    det = cc*ss - cs*cs
    return (dc*ss - ds*cs)/det, k


times = []
for d in os.listdir(a.case):
    try:
        t = float(d)
    except ValueError:
        continue
    if os.path.exists(os.path.join(a.case, d, a.field)):
        times.append((t, d))
times.sort()
rows = []
for t, d in times:
    v = read_internal(os.path.join(a.case, d, a.field))
    m2, k = m2_of(v if a.field == "psi" else 0.5 - v)
    rows.append({"TIME": t, "m2CosCoefficient": m2, "crossings": k})
if a.csv_out:
    with open(a.csv_out, "w") as fo:
        w = csv.DictWriter(fo, fieldnames=["TIME", "m2CosCoefficient", "crossings"])
        w.writeheader()
        w.writerows(rows)
period, damping, ncross = osc_period_damping(rows)
TL = lamb_period(3, R, 0.07274, 998.2, 1.19)
print(f"# {a.case}: {len(rows)} times, t = {rows[0]['TIME']:.6g} ... {rows[-1]['TIME']:.6g}")
print(f"oscDampingRate={damping} periodVsLamb={(period/TL - 1) if period else None} zeroCrossings={ncross}")
if a.solver_csv:
    srows = list(csv.DictReader(open(a.solver_csv)))
    st = np.array([float(x["TIME"]) for x in srows])
    sm = np.array([float(x["m2CosCoefficient"]) for x in srows])
    a0 = abs(sm[0])
    print("# I0: time, m2 from alpha, m2 from psi (solver), difference / |m2(0)|")
    worst = 0.0
    for r in rows:
        i = int(np.argmin(abs(st - r["TIME"])))
        if abs(st[i] - r["TIME"]) > 1e-9:
            continue
        diff = (r["m2CosCoefficient"] - sm[i])/a0
        worst = max(worst, abs(diff))
        print(f"{r['TIME']:.6g} {r['m2CosCoefficient']:+.6e} {sm[i]:+.6e} {diff:+.4f}")
    print(f"# I0 worst |difference| / |m2(0)| = {worst:.4f}")
