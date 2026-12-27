#!/usr/bin/env python3
"""Phase of the capillary work (STATUS 11.49 item 83): capillary_phase_split.py <name>=<keBudget.csv> ..."""
import csv, sys, numpy as np
# u2 (l = 2 part of the face-flux velocity on the force faces) against the rate of the shape: u2/R = c eps' + e eps; k2 = ca eps + cv eps' (+ caa eps^2).
# work of the l = 2 part per period: source rate = -(e/c part)/2 ... reported as e/2 and omega^2 cv/(2 ca)
for a in sys.argv[1:]:
    nm, f = a.split("=", 1); r = list(csv.DictReader(open(f))); 
    if nm == "COLS": print(list(r[0].keys())); continue
    g = lambda k: np.array([float(x[k]) for x in r])
    t, eps, u2, k2 = g("t") if "t" in r[0] else g("TIME"), 5*g("Q20")/(4*np.pi*1e-15), g("u2"), g("k2"); R = 1e-3
    m = (t > 4e-4); t, eps, u2, k2 = t[m], eps[m], u2[m], k2[m]
    d = np.gradient(eps, t); d[1:-1] -= 0; dt = np.median(np.diff(t)); w = 763.0; d *= (w*dt)/np.sin(w*dt)
    s = slice(2, -2); A = np.stack([d, eps, eps*d, np.ones_like(d)], 1)[s]; c = np.linalg.lstsq(A, (u2/R)[s], rcond=None)[0]
    B = np.stack([eps, d, eps**2, np.ones_like(d)], 1)[s]; k = np.linalg.lstsq(B, (k2*R)[s], rcond=None)[0]
    print("%-8s u2/R = %.4f eps' %+.2f eps  -> rate %+.2f 1/s | k2 R = %.3f eps %+.2e eps' -> rate %+.2f 1/s | rms of fits %.1e %.1e" % (nm, c[0], c[1], c[1]/c[0]/2, k[0], k[1], w*w*k[1]/k[0]/2, np.std((u2/R)[s] - A @ c)/np.std(u2/R), np.std((k2*R)[s] - B @ k)/np.std(k2*R)))
