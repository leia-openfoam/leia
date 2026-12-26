#!/usr/bin/env python3
"""The kinetic-energy peaks of an oscillating-droplet run and the decay rate between them (STATUS 11.49 item 72,
2026-12-25). Input: the solver CSV (columns TIME, kineticEnergy, maxMagU, phaseVolumeRelError).

A peak is a local maximum of kineticEnergy over +-W steps (W = 40) that is not at an end of the series. The drop has
two peaks per period (the zero crossings of the mode amplitude).
  rate(i, j) = ln(E_i/E_j) / (2 (t_j - t_i))      the decay rate of the amplitude between peak i and peak j, 1/s
Printed: the peaks; rate(1, 3) (two half periods); rate(1, last); the mean distance of the peaks times 2 (the period);
whether the peaks fall monotonically; the largest max|U| and the largest |phaseVolumeRelError| of the run.

Usage: ke_peaks_rate.py name=<solver csv> [name=<solver csv> ...]"""
import csv, sys
import numpy as np
W = 40
for spec in sys.argv[1:]:
    name, path = spec.split("=", 1)
    need = ("TIME", "kineticEnergy", "maxMagU", "phaseVolumeRelError")
    # a running solver leaves a last row that is not complete: skip it
    rows = [r for r in csv.DictReader(open(path)) if all(r.get(k) not in (None, "") for k in need)]
    t = np.array([float(r["TIME"]) for r in rows]); e = np.array([float(r["kineticEnergy"]) for r in rows])
    u = np.array([float(r["maxMagU"]) for r in rows]); v = np.array([abs(float(r["phaseVolumeRelError"])) for r in rows])
    pk = [i for i in range(W, len(e) - W) if e[i] == e[i - W:i + W + 1].max() and e[i] > e[i - W] and e[i] > e[i + W]]
    print("== %s: %d steps to %.4f ms" % (name, len(t), t[-1]*1e3))
    print("  peaks (ms: 1e-9 J): " + " ".join("%.3f:%.4f" % (t[i]*1e3, e[i]*1e9) for i in pk))
    rate = lambda i, j: np.log(e[pk[i]]/e[pk[j]])/(2*(t[pk[j]] - t[pk[i]]))
    if len(pk) >= 3:
        print("  rate(1,3) = %.2f 1/s" % rate(0, 2))
    if len(pk) >= 2:
        print("  rate(1,last) = %.2f 1/s over %d peaks; period = %.4f ms; peaks fall monotonically: %s"
              % (rate(0, len(pk) - 1), len(pk), 2e3*np.mean(np.diff(t[pk])), bool(np.all(np.diff(e[pk]) < 0))))
    print("  largest max|U| = %.4f m/s at %.3f ms; largest |volume error| = %.3e" % (u.max(), t[u.argmax()]*1e3, v.max()))
