#!/usr/bin/env python3
"""Errors of the 3D rising bubble, case A, against Turek, Mierka, Baeumler 2017 (Table 2, finest level), without the other published curves.
usage: bubble_case_a_errors.py NAME=RUN_DIR ...     (RUN_DIR has series.csv of bubble_metrics.py and postProcessing/bubbleMeans)
Rise velocity and center of mass from the history of every step, sphericity from the snapshots; percent of the reference (center of mass: of the rise)."""
import glob, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_bubble import TUREK
print("%-24s %6s | %8s %8s | %8s %8s | %8s %8s | %8s %8s %6s" % ("run", "t_end", "rise 1", "rise 3", "cy 1", "cy 3", "spher 1", "spher 3", "vol max", "vol end", "steps"))
for a in sys.argv[1:]:
    n, d = a.split("=", 1); s = np.genfromtxt(d + "/series.csv", delimiter=",", names=True); s = np.atleast_1d(s)
    m = sorted(glob.glob(d + "/postProcessing/bubbleMeans/0/*.dat"))
    h = np.array([[float(x) for x in re.sub(r"[()]", " ", l).split()] for l in open(m[0]) if not l.startswith("#")]) if m else \
        np.stack([s["t"], s["t"], s["rise"], s["t"], s["t"], s["cy"]], 1)   # Basilisk: the snapshots, every 0.1
    e = []
    for q in ("rise", "cy", "sphericity"):
        for t in (1.0, 3.0):
            T, v = (s["t"], s[q]) if q == "sphericity" else (h[:, 0], h[:, 2 if q == "rise" else 5]); r = TUREK[t][q]; sc = r - 0.5 if q == "cy" else r
            e.append(100 * (np.interp(t, T, v) - r) / sc if T[-1] > t - 0.02 else np.nan)
    v = 100 * s["volErr"]
    print("%-24s %6.3f | %8.2f %8.2f | %8.2f %8.2f | %8.2f %8.2f | %8.2f %8.2f %6d" % (n, h[-1, 0], *e, v[np.argmax(np.abs(v))], v[-1], len(h)))
