#!/usr/bin/env python3
"""Read-out vectors of the N_f = 80 droplet screens of the geometry fit cubicLatticeFootCentred
(qvDrop{Osc,Stat,Trans}N80FootC) next to the per-cell, quadric + parallel-surface and signed-distance
arms, through make_gate_summary.case_vector (the 3D method gate's arms).

Usage: foot_centred_screen_eval.py <clone root>   (default: the working directory)
Prints one line per study. The pre-registered curvature metric kErrL2ForceFaces/kappa at T is read
from the solver CSV separately (the vector's curvatureError is the band column)."""
import os, sys
root = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
sys.path.insert(0, os.path.join(root, "workflow/scripts"))
import csv, yaml, make_gate_summary as G
gate = yaml.safe_load(open(os.path.join(root, "config/gates/methodGate3D.yaml")))
studies = os.path.join(root, "studies/slAmr")
SV = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
KEYS = ["state", "steps", "oscDampingRate", "periodVsLamb", "oscL2MagU", "curvatureError", "l2MagUPrime",
        "pressureJumpError", "shapeError", "volumeError", "gradientBandError", "travelledFractionError",
        "wallClockSolve"]
for arm, pre in [("oscillating", "qvDropOscN80"), ("stationary", "qvDropStatN80"), ("translating", "qvDropTransN80")]:
    a = dict(gate["arms"][arm]); a["_name"] = arm
    print("=====", arm)
    for suf in ["Cell", "QuadPS", "SD", "FootC"]:
        d = os.path.join(studies, pre + suf)
        if not os.path.isdir(d):
            continue
        cc = [os.path.join(d, x) for x in sorted(os.listdir(d)) if x.startswith(arm)]
        if not cc:
            continue
        v = G.case_vector(cc[0], a, gate, {"tokens": {}}, SV)
        row = list(csv.DictReader(open(os.path.join(cc[0], SV + ".csv"))))[-1]
        kf = float(row["kErrL2ForceFaces"]) / float(row["kappaMeanForceFaces"])
        print("%-22s kErrL2ForceFaces/kappa(T)=%.3e " % (pre + suf, kf)
              + " ".join("%s=%s" % (k, v[k]) for k in KEYS if k in v))
