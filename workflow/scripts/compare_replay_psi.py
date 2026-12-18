#!/usr/bin/env python3
"""Compare the psi of replay cases with the recorded coupled case (2026-12-18, STATUS 11.49 item 43).
Per write time: text identity of the internal field, the RMS difference over the domain (in h), the L1
difference over the band |psi| < 4 h (in h), and for scale the L1 change of the coupled psi from t = 0 over the
same band. Uniform N = 80, L = 6 mm (h = 75 um).
Usage: compare_replay_psi.py <coupled case> <replay case> [<replay case> ...]
Output of 2026-12-18: docs/sl-amr/sl-amr-technical-report/data/tables/sl_replay_psi_difference.txt"""
import os, sys, numpy as np
def rd(p):
    t = open(p).read(); i = t.index("internalField"); s = t.index("(", t.index("List<", i)) + 1
    e = t.index("\n)\n", s); return np.array(t[s:e].split(), dtype=float)
ref, h = sys.argv[1], 6e-3/80
for c in sys.argv[2:]:
    print("==", c.split("/")[-2])
    ts = sorted([d for d in os.listdir(c) if d.replace(".","").replace("e-","").isdigit() and d != "0"], key=float)
    for t in ts:
        a, b = rd(f"{ref}/{t}/psi"), rd(f"{c}/{t}/psi")
        d = b - a; band = np.abs(a) < 4*h
        print(f"t={t} identical={np.array_equal(a,b)} L2/h={np.sqrt(np.mean(d**2))/h:.3e} L1band/h={np.mean(np.abs(d[band]))/h:.3e} "
              f"L1(psi(t)-psi0)band/h={np.mean(np.abs(a[band]-rd(f'{ref}/0/psi')[band]))/h:.3e}")
