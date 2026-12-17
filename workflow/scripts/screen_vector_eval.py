#!/usr/bin/env python3
"""Read-out vector of N_f = 80 droplet screens given as study directories (any tree), through
make_gate_summary.case_vector with the arms of config/gates/methodGate3D.yaml, plus the pre-registered
curvature metric kErrL2ForceFaces/kappa at T, the growth l2|U'|(T)/l2|U'|(T/2) and the kinetic-energy peaks
(the oscillating arm). Written for cubicLatticeHessianTrilinear (STATUS 11.49 item 32).

Usage: screen_vector_eval.py <clone root with workflow/ and config/> <studyDir> [<studyDir> ...]"""
import csv, os, sys
root = sys.argv[1]
sys.path.insert(0, os.path.join(root, "workflow/scripts"))
import yaml, make_gate_summary as G
gate = yaml.safe_load(open(os.path.join(root, "config/gates/methodGate3D.yaml")))
SV = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
KEYS = ["state", "steps", "oscDampingRate", "periodVsLamb", "curvatureError", "l2MagUPrime",
        "pressureJumpError", "shapeError", "volumeError", "gradientBandError"]
ARM = {"oscillatingDroplet3D": "oscillating", "stationaryDroplet3D": "stationary",
       "translatingDroplet3D": "translating"}
for d in sys.argv[2:]:
    cc = [os.path.join(d, x) for x in sorted(os.listdir(d)) if x.split("_")[0] in ARM]
    if not cc:
        print(os.path.basename(d), "no case"); continue
    c = cc[0]
    arm = ARM[os.path.basename(c).split("_")[0]]
    a = dict(gate["arms"][arm]); a["_name"] = arm
    try:
        v = G.case_vector(c, a, gate, {"tokens": {}}, SV)
    except Exception as e:  # an unfinished run
        v = {"state": f"vector failed: {e}"}
    rows = [r for r in csv.DictReader(open(os.path.join(c, SV + ".csv")))
            if None not in r.values() and "" not in (r.get("kErrL2ForceFaces"), r.get("l2MagUPrime"))]
    last = rows[-1]
    kf = float(last["kErrL2ForceFaces"]) / float(last["kappaMeanForceFaces"])
    tT = float(last["TIME"]) if "TIME" in last else float(last.get("time", 0))
    half = min(rows, key=lambda r: abs(float(r.get("TIME", r.get("time", 0))) - tT / 2))
    g = float(last["l2MagUPrime"]) / max(float(half["l2MagUPrime"]), 1e-300)
    extra = ""
    if "kineticEnergy" in last:
        ke = [float(r["kineticEnergy"]) for r in rows]
        pk = [ke[i] for i in range(1, len(ke) - 1) if ke[i] > ke[i - 1] and ke[i] >= ke[i + 1]]
        extra = " KEpeaks=" + ",".join("%.3e" % p for p in pk[:8])
    print("%-24s t=%.4g kErrL2FF/kappa(T)=%.3e l2U'(T)/l2U'(T/2)=%.2f " % (os.path.basename(d), tT, kf, g)
          + " ".join("%s=%s" % (k, v[k]) for k in KEYS if k in v) + extra)
