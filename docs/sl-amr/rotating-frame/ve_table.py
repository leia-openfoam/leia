#!/usr/bin/env python3
"""ve_table.py STUDIES_DIR REFERENCE_STUDIES_DIR: the read-out of STATUS 11.49 item 189 (studies veDeformation, veTurned).
Shape error and signed volume error over V0 at T/2 and T for the two arms; K1 against the reference studies; wall clock."""
import sys, os, glob, csv, json, math
V0 = 4/3*math.pi*.15**3; D, REF = sys.argv[1], sys.argv[2]; F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")
def cases(path, key):
    out = {}
    for c in sorted(glob.glob(path + "/*_0*/")):
        if not os.path.exists(c + F): continue
        p = json.load(open(c + "case_params.json"))["tokens"]; rows = list(csv.DictReader(open(c + F)))
        if rows: out[(str(p.get(key, "none")), int(p["N_CELLS"]))] = rows
    return out
def largest(a, b):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m
for s, ref in (("veDeformation", "rfNull"), ("veTurned", "rfWall")):
    S = cases(f"{D}/{s}", "VELOCITY_EXTENSION"); Rf = cases(f"{REF}/{ref}", "VELOCITY_EXTENSION")
    if not S: continue
    print("==", s)
    for (arm, n), rows in sorted(S.items(), key=lambda kv: (kv[0][1], kv[0][0] != "none")):
        T = float(rows[-1]["TIME"]); h = min(rows, key=lambda r: abs(float(r["TIME"]) - 1.5)); e = rows[-1]; done = abs(T - 3) < 1e-9
        k1 = f" K1 {largest(rows, Rf[('none', n)]):.1e}" if arm == "none" and ("none", n) in Rf else ""
        print(f"  N {n:3d} {arm:24s} T/2: shape {float(h['E_GEOM_ALPHA'])/V0:.4f} volume {float(h['E_VOL_ALPHA_SIGNED'])/V0:+.4f} | " + (f"T: shape {float(e['E_GEOM_ALPHA'])/V0:.4f} volume {float(e['E_VOL_ALPHA_SIGNED'])/V0:+.4f}" if done else f"running, t = {T:.3f}") + f" | wall clock {float(e['ELAPSED_CLOCK_TIME']):.0f} s{k1}")
