#!/usr/bin/env python3
"""Replay of the search for the step length in exactGradientLineLocator::advance (item 144).

    closest_point_line_replay.py <case> [<case> ...] --n 68 --step 94 --cell 1,37 --origin 1,28

Takes the quadratic of the cell and the start of the segment of the line of `origin` from the
diagnostic rows and prints every test `d <= longest && d >= 0.9*longest` of the loop.
"""
import argparse

import numpy as np

import closest_point_line_events as ev
import closest_point_line_paths as pa

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("cases", nargs="+")
ap.add_argument("--n", type=int, required=True)
ap.add_argument("--step", type=int, required=True)
ap.add_argument("--cell", required=True)
ap.add_argument("--origin", required=True)
o = ap.parse_args()
n = o.n
key = lambda s: int(s.split(",")[0]) + n*int(s.split(",")[1])
for case in o.cases:
    a = ev.read(case, n)[0][o.step-1, key(o.cell)]
    segs = pa.segments(case, n, [o.step, o.step])[o.step, key(o.origin)]
    size = 1/n
    for m, q in enumerate(segs):
        if ev.lattice(q[4], q[5], n) != key(o.cell):
            continue
        H = np.array([[a[9], a[10]], [a[10], a[11]]])
        g = a[7:9] + H @ (q[6:8] - a[4:6])
        P = q[8]
        l, E = np.linalg.eigh(H)
        l, g = np.sign(P)*l, np.sign(P)*(E.T @ g)
        normH = np.sqrt((H**2).sum())
        print(f"{case} segment {m}: 0.25 |grad|/|H| = {0.25*np.hypot(*g)/normH/size:.6f} h against 0.5 h "
              f"({'exact' if 0.25*np.hypot(*g)/normH < 0.5*size else 'Runge-Kutta'}); g in the eigenvectors / |g| = {g/np.hypot(*g)}, l h = {l*size}")
        disp = lambda t: -g*(-np.expm1(-l*t)/l)
        lon, lo, hi = size, 0.0, 1e300
        for i in range(2):
            if l[i] < 0 and abs(g[i]) > 1e-300:
                hi = min(hi, np.log1p(-lon*l[i]/abs(g[i]))/(-l[i]))
        t = min(lon/np.hypot(*g), hi)
        print(f"   first tau = {'the bound hi' if t == hi else 'longest/|g|'}")
        for it in range(60):
            d = np.hypot(*disp(t))
            ok = d <= lon and d >= 0.9*lon
            print(f"   it {it}: |y|/longest - 1 = {d/lon - 1:+.3e}  -> {'accept' if ok else 'too short' if d < lon else 'too long'}")
            if ok:
                break
            if d < lon:
                lo, t = t, min(2*t*lon/d, 0.5*(t + hi))
            else:
                hi, t = t, max(0.95*t*lon/d, 0.5*(lo + t))
