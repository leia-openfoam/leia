#!/usr/bin/env python3
"""The Laplacian part and the transpose part of the viscous work per region (STATUS 11.49 item 60, 2026-12-24).
Input: budget CSVs of leiaKineticEnergyBudget with the columns PviscLap*, PviscT* (name=file ...). Window between the
first and the last zero crossing of the shape amplitude; rates -W/(4 int E_k dt) in 1/s."""
import csv, sys
import numpy as np
tr = getattr(np, "trapezoid", None) or np.trapz
for spec in sys.argv[1:]:
    name, f = spec.split("=", 1)
    r = list(csv.DictReader(open(f))); d = {k: np.array([float(x[k]) for x in r]) for k in r[0]}
    t = d["TIME"]; R = (3*d["Vw"]/(4*np.pi))**(1/3.); eps = 5*d["Q20"]/(4*np.pi*R**5)
    z = np.where(eps[:-1]*eps[1:] < 0)[0]; z = [j if abs(eps[j]) < abs(eps[j+1]) else j+1 for j in z]; s = slice(z[0], z[-1]+1)
    iE = tr(d["Ek"][s], t[s]); rate = lambda k: -tr(d[k][s], t[s])/(4*iE)
    Q = ["W", "I", "A1", "A2"]
    chk = np.max(abs(sum(d["PviscLap"+q] + d["PviscT"+q] for q in Q) - d["Pvisc"]))/np.max(abs(d["Pvisc"]))
    print(f"== {name}: {len(t)} times, window {t[z[0]]*1e3:.2f} to {t[z[-1]]*1e3:.2f} ms; T0 sum of the parts against the total: {chk:.1e}")
    print("   region              total   Laplacian   transpose   transpose share")
    for q, lab in zip(Q, ["water", "interface cells", "air within 1.3 R", "air beyond"]):
        a, b, c = rate("Pvisc"+q), rate("PviscLap"+q), rate("PviscT"+q)
        print(f"   {lab:17s} {a:+7.2f}   {b:+7.2f}     {c:+7.2f}       {c/a if abs(a) > 1e-12 else float('nan'):+.2f}")
    a = rate("Pvisc"); b = sum(rate("PviscLap"+q) for q in Q); c = sum(rate("PviscT"+q) for q in Q)
    print(f"   {'all':17s} {a:+7.2f}   {b:+7.2f}     {c:+7.2f}       {c/a:+.2f}")
