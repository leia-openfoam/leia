#!/usr/bin/env python3
"""Load balancing (blastAMR redistribution) against no balancing: config/slAmr/amrBalance*3D.yaml.

Usage:
  make_balance_table.py <study dir> --flow stationary|translating|oscillating|kinematic [--out <prefix>]

The study has four cases, one per (AMR_BALANCE, AMR_ALLOWABLE_IMBALANCE) in {yes, no} x {0.2, 0.02}.
Read-outs of the config header:
  B1  the redistributions in the time loop ("Distributing the mesh" after the first "Time = ").
  B2  every metric at T of (yes, 0.2) and (yes, 0.02) against (no, 0.2): relative difference.
      Two-phase: the metric vector of the 3D gate (make_gate_summary.case_vector with the arm of
      config/gates/methodGate3D.yaml). Kinematic: make_amr_kinematic_table.case_vector.
  B3  (no, 0.2) against (no, 0.02): compare_metrics_csv.py --tol 0, timing columns skipped.
  B4  the wall clock of every case, and the largest imbalance that blastAMR reported.
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def tokens(c):
    meta = json.load(open(os.path.join(c, "case_params.json")))
    return meta.get("tokens", meta)


def log_stats(log):
    on, nred, imb, clock = False, 0, [], None
    with open(log, errors="replace") as f:
        for line in f:
            if line.startswith("Time = "):
                on = True
            if on and "Distributing the mesh" in line:
                nred += 1
            m = re.search(r"Maximum imbalance found = ([\d.eE+-]+) %", line)
            if m and on:
                imb.append(float(m.group(1)))
            m = re.search(r"ClockTime = ([\d.]+) s", line)
            if m:
                clock = float(m.group(1))
    return nred, (max(imb) if imb else None), clock


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("study")
    ap.add_argument("--flow", required=True, choices=["stationary", "translating", "oscillating", "kinematic"])
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.flow == "kinematic":
        import make_amr_kinematic_table as K
        solver = "leiaSemiLagrangeLevelSetFoam"
        vec = lambda c: K.case_vector(c)
        metrics = ["shapeT", "volumeT", "shapeHalf", "volumeHalf", "gradBandHalf"]
    else:
        import make_gate_summary as G
        solver = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
        gate = yaml.safe_load(open(os.path.join(G.REPO, "config", "gates", "methodGate3D.yaml")))
        arm = dict(gate["arms"][a.flow]); arm["_name"] = a.flow
        vec = lambda c: G.case_vector(c, arm, gate, {"tokens": {}}, solver)
        metrics = ["shapeError", "gradientBandError", "volumeError", "volumeErrorHalf", "meanMagUPrime",
                   "l2MagUPrime", "pressureJumpError", "curvatureError", "travelledFractionError",
                   "oscMeanMagU", "oscL2MagU", "periodVsLamb", "oscDampingRate"]
    cases = {}
    for d in sorted(os.listdir(a.study)):
        c = os.path.join(a.study, d)
        if not os.path.isdir(c) or "VOID" in d or not os.path.exists(os.path.join(c, "case_params.json")):
            continue
        t = tokens(c)
        key = (str(t.get("AMR_BALANCE")), str(t.get("AMR_ALLOWABLE_IMBALANCE")))
        cases[key] = c
    rows = []
    print("B1/B4: case, state, redistributions in the time loop, largest imbalance in the loop [%], wall clock [s]")
    V = {}
    for key in sorted(cases):
        c = cases[key]
        log = os.path.join(c, "log." + solver)
        nred, imb, clock = log_stats(log) if os.path.exists(log) else (None, None, None)
        V[key] = vec(c)
        print("   balance %-3s imbalance %-4s  %-10s %4s  %8s  %8s   %s" % (
            key[0], key[1], V[key].get("state"), nred, "%.1f" % imb if imb is not None else "-",
            "%.0f" % clock if clock else "-", os.path.basename(c)))
        rows.append({"balance": key[0], "imbalance": key[1], "state": V[key].get("state"),
                     "redistributions": nred, "maxImbalancePercent": imb, "wallClock": clock})
    ref = V.get(("no", "0.2"))
    if ref:
        print("B2: relative difference to (no, 0.2) at T")
        for key in (("yes", "0.2"), ("yes", "0.02")):
            if key not in V:
                continue
            worst = 0.0
            for m in metrics:
                u, v = num(ref.get(m)), num(V[key].get(m))
                if u is None or v is None:
                    continue
                rel = abs(v - u) / max(abs(u), 1e-300)
                worst = max(worst, rel) if m not in ("pressureJumpError", "volumeError", "volumeErrorHalf") else worst
                print("   %-4s %-5s %-24s %.6e  %.6e  rel %.2e" % (key[0], key[1], m, u, v, rel))
                rows.append({"balance": key[0], "imbalance": key[1], "metric": m, "reference": u, "value": v, "relDiff": rel})
            print("   (yes, %s): largest relative difference over the metrics that do not cross zero: %.2e" % (key[1], worst))
    if ("no", "0.2") in cases and ("no", "0.02") in cases:
        csvA = os.path.join(cases[("no", "0.2")], solver + ".csv")
        csvB = os.path.join(cases[("no", "0.02")], solver + ".csv")
        r = subprocess.run([sys.executable, os.path.join(HERE, "compare_metrics_csv.py"), csvA, csvB, "--tol", "0",
                            "--skip", "ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME"], capture_output=True, text=True)
        print("B3: (no, 0.2) against (no, 0.02), tolerance 0:")
        print("   " + "\n   ".join(r.stdout.strip().splitlines()[-6:]))
    if a.out:
        import csv
        keys = sorted({k for r in rows for k in r})
        with open(a.out + ".csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in rows:
                w.writerow(r)


if __name__ == "__main__":
    main()
