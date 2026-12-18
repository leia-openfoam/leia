#!/usr/bin/env python3
"""Oscillating droplet, N_f = 80, amplitude series (STATUS 11.49 item 40, 2026-12-18).

Part 1: the local damping rate per half period from the |m2| peaks of each run, printed with the
geometric mean amplitude of the two peaks. Question: is the rate a function of the instantaneous
amplitude (then the runs at 10, 5 and 2.5 % fall on one curve) or of the run (history)? Successive half
periods alternate because the prolate and the oblate peaks differ at O(a0^2); average a PAIR of half
periods for the rate of one full period.
Part 2: the band error of |grad psi| (gradPsiL2ErrorBand) at 0, 4, ..., 24 ms. CAUTION: fixed instants drift
in phase against the period (8.06 ms), so they do not sample the troughs.
Part 3: the true minimum of the band error within +-T/4 of each period k T, T = 8.06 ms: the part of the
change of |grad psi| that does not return with the motion.
Run inside the image on the FE host (the paths are the /leia bind of the image).
"""
import csv, glob, math, sys
Q = "/leia/leia-amr-qv/studies/slAmr/"; Z = "/leia/leia-amr-zs/studies/slAmr/"
runs = [("cell", 10, Q+"qvDropOscN80Cell"), ("cell", 5, Z+"qvDropOscN80CellHalfAmp"),
        ("cell", 2.5, Z+"qvDropOscN80CellQuarterAmp"),
        ("quadPS", 10, Q+"qvDropOscN80QuadPS"), ("quadPS", 5, Z+"qvDropOscN80QuadPSHalfAmp"),
        ("sdPS", 10, Q+"qvDropOscN80SD"), ("sdPS", 5, Z+"qvDropOscN80SDPSHalfAmp"), ("sdPS", 2.5, Z+"qvDropOscN80SDPSQuarterAmp")]
R = 1e-3
for kind, a0, d in runs:
    fs = glob.glob(d + "/*_0*/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv") + glob.glob(d + "/*_0*/*Droplet*.csv")
    f = None
    for c in glob.glob(d + "/*_0*/*.csv"):
        h = open(c).readline()
        if "m2CosCoefficient" in h:
            f = c; break
    if f is None:
        print(kind, a0, "no csv", d); continue
    rows = list(csv.DictReader(open(f)))
    ts = [(float(r["TIME"]), float(r["m2CosCoefficient"])) for r in rows if r.get("m2CosCoefficient") not in (None, "")]
    cross = []
    for (t0, x0), (t1, x1) in zip(ts, ts[1:]):
        if x0 * x1 < 0:
            cross.append(t0 - x0 * (t1 - t0) / (x1 - x0))
    pk = []
    for c0, c1 in zip(cross, cross[1:]):
        seg = [(t, abs(x)) for t, x in ts if c0 <= t <= c1]
        if seg:
            pk.append(max(seg, key=lambda z: z[1]))
    out = []
    for (t0, p0), (t1, p1) in zip(pk, pk[1:]):
        out.append("A/R=%.4f k=%.1f" % (math.sqrt(p0 * p1) / R, -math.log(p1 / p0) / (t1 - t0)))
    print("%-7s a0=%4.1f%%  first|m2|/R=%.4f  " % (kind, a0, pk[0][1] / R if pk else float("nan")) + " | ".join(out))

print()
runs = [("cell10", Q+"qvDropOscN80Cell"), ("cell5", Z+"qvDropOscN80CellHalfAmp"), ("cell2.5", Z+"qvDropOscN80CellQuarterAmp"),
        ("quadPS10", Q+"qvDropOscN80QuadPS"), ("quadPS5", Z+"qvDropOscN80QuadPSHalfAmp"),
        ("sdPS10", Q+"qvDropOscN80SD"), ("sdPS5", Z+"qvDropOscN80SDPSHalfAmp"), ("sdPS2.5", Z+"qvDropOscN80SDPSQuarterAmp")]
for name, d in runs:
    f = [c for c in glob.glob(d + "/*_0*/*.csv") if "m2CosCoefficient" in open(c).readline()][0]
    rows = list(csv.DictReader(open(f)))
    out = []
    for tt in (0.0, 0.004, 0.008, 0.012, 0.016, 0.020, 0.024):
        r = min(rows, key=lambda r: abs(float(r["TIME"]) - tt))
        out.append("%.0fms %.3f" % (1e3 * float(r["TIME"]), float(r["gradPsiL2ErrorBand"])))
    print("%-9s" % name, " ".join(out))

print()
runs = [("cell10", Q+"qvDropOscN80Cell"), ("cell5", Z+"qvDropOscN80CellHalfAmp"), ("cell2.5", Z+"qvDropOscN80CellQuarterAmp"),
        ("quadPS10", Q+"qvDropOscN80QuadPS"), ("quadPS5", Z+"qvDropOscN80QuadPSHalfAmp"),
        ("sdPS10", Q+"qvDropOscN80SD"), ("sdPS5", Z+"qvDropOscN80SDPSHalfAmp"), ("sdPS2.5", Z+"qvDropOscN80SDPSQuarterAmp")]
for name, d in runs:
    f = [c for c in glob.glob(d + "/*_0*/*.csv") if "m2CosCoefficient" in open(c).readline()][0]
    rows = [(float(r["TIME"]), float(r["gradPsiL2ErrorBand"]), float(r["m2CosCoefficient"])) for r in csv.DictReader(open(f))]
    T = 8.06e-3
    out = []
    for k in range(4):
        seg = [r for r in rows if k * T - 0.25 * T <= r[0] < k * T + 0.25 * T] if k else [r for r in rows if r[0] < 0.25 * T]
        if not seg: continue
        mn = min(seg, key=lambda r: r[1])
        out.append("min near %d T: %.4f at %.2f ms (m2/R %.4f)" % (k, mn[1], 1e3 * mn[0], mn[2] / 1e-3))
    print("%-9s" % name, " | ".join(out))
