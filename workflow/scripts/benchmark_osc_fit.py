#!/usr/bin/env python3
"""Damping rate, mean and period of the major semi-axis of the benchmark's 3D oscillating droplet (STATUS 11.49 item 55).

  benchmark_osc_fit.py [published CSV ...] [name=height.dat ...]

Published CSVs: the files of benchmark-vof-evaluation/data/hydrodynamic/oscillatingDroplet3D of the archive
doi:10.48328/tudatalib-989 (columns solver, fluid_pairing, resolution, time, major_semi_axis_length; water-air only is
read). name=height.dat: the output of the interfaceHeight function object of a run of the archive's case; the major
semi-axis is half of the height above the boundary, as in the archive's CSV (resolution taken from the name suffix
_<res> if present). Fit, t > 0.5 ms: a/R = c + A exp(-g t) cos(w t + phi); Lamb: R = 0.5 mm, water in air.
"""
import csv, collections, re, sys
import numpy as np
from scipy.optimize import least_squares

R = 0.5e-3; nu = 1e-6; sig = 0.07274; rhoi = 998.2; rhoo = 1.19
om0 = np.sqrt(24*sig/(R**3*(3*rhoi + 2*rhoo))); g0 = 5*nu/R**2
d = collections.OrderedDict()
for f in sys.argv[1:]:
    if "=" in f:
        name, path = f.split("=", 1)
        rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
        d[(name, "water-air", 0)] = [(float(r[0]), float(r[1])/2) for r in rows]
    else:
        for r in csv.DictReader(open(f)):
            r = {k.lower(): v for k, v in r.items()}
            try:
                d.setdefault((r["solver"], r["fluid_pairing"], int(float(r["resolution"]))), []).append(
                    (float(r["time"]), float(r["major_semi_axis_length"])))
            except (TypeError, ValueError):
                pass
def model(p, t):
    c, A, g, w, ph = p
    return c + A*np.exp(-g*t)*np.cos(w*t + ph)
print(f"Lamb: omega {om0:.1f} rad/s, period {2*np.pi/om0*1e3:.3f} ms, rate {g0:.1f} 1/s")
print("curve                      res  steps  a(first)/R  c/R     A/R     rate (1/s)  rate/Lamb  period vs Lamb  rms/R")
for k, v in d.items():
    if k[1] != "water-air":
        continue
    a = np.array(sorted(v)); t = a[:, 0]; y = a[:, 1]/R
    s = t > 0.0005
    best = None
    for g_ in (0, 20, 60, 150):
        for w_ in (0.9*om0, om0, 1.1*om0):
            r = least_squares(lambda p: model(p, t[s]) - y[s], [1.0, 0.05, g_, w_, 0.0])
            if best is None or r.cost < best.cost:
                best = r
    c, A, g, w, ph = best.x
    print(f"{k[0]:26s} {k[2]:4d} {len(t):5d}   {y[0]:.4f}    {c:.4f}  {abs(A):.4f}   {g:8.1f}   {g/g0:7.2f}     {100*(om0/abs(w)-1):+6.2f} %      {np.sqrt(2*best.cost/s.sum()):.1e}")
