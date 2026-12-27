#!/usr/bin/env python3
"""Energy budget of an oscillating droplet from the solver CSV. usage: budget.py name=csv ...
Rates are relative to the kinetic energy at its maxima (the energy of the oscillation). Per window between kinetic-energy maxima: total energy Ek + Es - Es(sphere), its loss, the work of the viscous stress, the work of the capillary force against -dEs, the rest (convection scheme, time scheme)."""
import sys, csv, math
for a in sys.argv[1:]:
    n, f = a.split("=", 1); R = list(csv.DictReader(open(f))); c = {k: [float(r[k]) for r in R] for k in ("TIME", "kineticEnergy", "surfaceEnergy", "capillaryWorkFace", "viscousWork", "phaseVolume")}
    t, K, E, Wc, Wv, V = (c[k] for k in ("TIME", "kineticEnergy", "surfaceEnergy", "capillaryWorkFace", "viscousWork", "phaseVolume")); s = E[0] * 0; E0 = [0.07274 * (36 * math.pi * v * v)**(1/3) for v in V]
    X = [e - q for e, q in zip(E, E0)]; T = [k + x for k, x in zip(K, X)]; pk = [i for i in range(5, len(K) - 5) if K[i] == max(K[i - 5:i + 6]) and K[i] > .1 * max(K)]
    print(f"{n}: E start {T[0]:.3e} J (surface {X[0]:.3e}); final work: viscous {Wv[-1]:.3e}, capillary {Wc[-1]:.3e}")
    for i, j in zip(pk[:-1], pk[1:]):
        d = T[j] - T[i]; dt = t[j] - t[i]; m = .5 * (K[i] + K[j]); r = lambda q: q / (m * dt) / 2
        print("   %5.2f-%5.2f ms: K peak %.3e  excess surface %.2e | rates 1/s: K peaks %.2f, total %.2f = viscous %.2f + [capillary work + dEs] %.2f + rest %.2f" % (1e3*t[i], 1e3*t[j], K[i], X[i], math.log(K[i]/K[j]) / 2 / dt, -r(d), abs(r(Wv[j]-Wv[i])), -r((Wc[j]-Wc[i]) + (X[j]-X[i])), -r(d) - abs(r(Wv[j]-Wv[i])) + r((Wc[j]-Wc[i]) + (X[j]-X[i]))))
