#!/usr/bin/env python3
"""The resolution ladder of the two-phase solver on the adapted mesh against its uniform control.

Usage:
  make_amr_ladder_table.py --flow stationary|translating|oscillating
                           --uniform <study dir> [<study dir> ...]
                           --amr <study dir> [<study dir> ...]
                           [--out <prefix>]

Every case gets the metric vector of the 3D method gate (make_gate_summary.case_vector, with
the arm of config/gates/methodGate3D.yaml): shape, gradient band, volume (T and T/2),
spurious current (L1, L2), pressure jump, curvature; the oscillating arm its period against
Lamb and its damping rate. Prints, per rung, the Uniform value, the Amr value and their
ratio, and per arm the least-squares order of every error over the rungs (L1 and L2 norms
only; no L_inf). With --out, writes <prefix>_cases.csv and <prefix>_compare.csv.
Several study dirs per arm are joined by N_CELLS (a ladder that ran in two studies).
"""
import argparse
import csv
import glob
import math
import os
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_gate_summary as G  # noqa: E402

SOLVER = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
METRICS = ["shapeError", "gradientBandError", "volumeError", "volumeErrorHalf",
           "meanMagUPrime", "l2MagUPrime", "pressureJumpError", "curvatureError",
           "travelledFractionError", "oscMeanMagU", "oscL2MagU", "periodVsLamb", "oscDampingRate"]
ERRORS = ["shapeError", "gradientBandError", "volumeError", "volumeErrorHalf",
          "meanMagUPrime", "l2MagUPrime", "pressureJumpError", "curvatureError",
          "travelledFractionError"]


def vectors(dirs, arm, gate):
    out = {}
    for d in dirs:
        for c in sorted(glob.glob(os.path.join(d, "*_0*"))):
            if not os.path.isdir(c) or "VOID" in os.path.basename(c):
                continue
            row = G.case_vector(c, arm, gate, {"tokens": {}}, SOLVER)
            if row.get("state") == "MISSING" and row["N"] in out:
                continue          # a case that never ran does not hide one that did
            if row["N"] in out and out[row["N"]].get("state") == "COMPLETED" and row.get("state") != "COMPLETED":
                continue
            out[row["N"]] = row
    return out


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def lsq_order(rows, m):
    pts = [(math.log(r["h"]), math.log(num(r.get(m)))) for r in rows if num(r.get(m)) and num(r.get(m)) > 0]
    if len(pts) < 2:
        return None
    xm = sum(p[0] for p in pts) / len(pts)
    ym = sum(p[1] for p in pts) / len(pts)
    den = sum((p[0] - xm) ** 2 for p in pts)
    return sum((p[0] - xm) * (p[1] - ym) for p in pts) / den if den else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flow", required=True, choices=["stationary", "translating", "oscillating"])
    ap.add_argument("--uniform", nargs="+", required=True)
    ap.add_argument("--amr", nargs="+", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    gate = yaml.safe_load(open(os.path.join(G.REPO, "config", "gates", "methodGate3D.yaml")))
    arm = dict(gate["arms"][a.flow])
    arm["_name"] = a.flow
    U, A = vectors(a.uniform, arm, gate), vectors(a.amr, arm, gate)
    cases, comp = [], []
    for N in sorted(set(U) | set(A)):
        for tag, src in (("uniform", U), ("amr", A)):
            if N in src:
                r = dict(src[N]); r["arm"] = tag; cases.append(r)
        if N in U and N in A:
            print(f"N = {N}: state uniform {U[N]['state']} ({U[N]['steps']} steps), amr {A[N]['state']} ({A[N]['steps']} steps)")
            for m in METRICS:
                u, v = num(U[N].get(m)), num(A[N].get(m))
                if u is None and v is None:
                    continue
                ratio = (v / u) if (u and v is not None) else None
                comp.append({"N": N, "metric": m, "uniform": u, "amr": v, "ratio": ratio})
                print("   %-24s uniform %-13s amr %-13s ratio %s" % (
                    m, "%.5e" % u if u is not None else "-", "%.5e" % v if v is not None else "-",
                    "%.4f" % ratio if ratio is not None else "-"))
    print("least-squares order over the rungs (h = DOMAIN_LENGTH/N_CELLS, the FINE size):")
    for m in ERRORS:
        ou = lsq_order([U[n] for n in sorted(U)], m)
        oa = lsq_order([A[n] for n in sorted(A)], m)
        if ou is None and oa is None:
            continue
        print("   %-24s uniform %s  amr %s  difference %s" % (
            m, "%.2f" % ou if ou is not None else "-", "%.2f" % oa if oa is not None else "-",
            "%.2f" % (oa - ou) if (ou is not None and oa is not None) else "-"))
        comp.append({"N": "order", "metric": m, "uniform": ou, "amr": oa,
                     "ratio": (oa - ou) if (ou is not None and oa is not None) else None})
    if a.out:
        G.write_csv(a.out + "_cases.csv", cases, first=("arm", "N"))
        G.write_csv(a.out + "_compare.csv", comp, first=("N", "metric"))


if __name__ == "__main__":
    main()
