#!/usr/bin/env python3
"""Evaluate the static gate of item 44 (2026-12-19, STATUS 11.49): the face curvature on a sphere whose psi carries
an angular variation or a jump of ln|grad psi| off the zero set (modify_psi_gradient_variation.py).

Per arm, rung and delivery, over the active faces of leiaTestFaceCurvatureField.csv with the weight
w = |snGrad(alpha)| |S_f| (the weight of the capillary force):
  L2     the weighted relative L2 of e = kappa_f - kappa_exact,
  e0, e2 the weighted least-squares fit e = e0 + e2 P2(cos t), cos t from the face centre about (1 0 0),
  C      = e2 R^2 / (b h), the P2 error in mesh units per unit of b (b = the b_out of the arm, else b_in;
           not defined for the control and the jump arms),
  rel400 = e2 / (0.4/R): e2 against the restoring curvature (l - 1)(l + 2) a/R^2 of an l = 2 mode of
           amplitude a = 0.1 R, the size of the oscillating droplet at 10 %.
The observed order of |e2| between successive rungs is printed per arm and delivery (L2 and P2 coefficient only,
no L_inf).
Usage: static_gradient_variation_eval.py <gate dir> --centre x y z --radius R --length L
       <gate dir>/<arm>/N<n>/leiaTestFaceCurvatureField.csv, arms named as in static_gradient_variation_gate.sh
"""
import argparse
import csv
import math
import os
import numpy as np

COLS = ["solverCellFootEvalFace_fp0", "solverCellCentreInverse_fp1"]
ap = argparse.ArgumentParser()
ap.add_argument("gate")
ap.add_argument("--centre", nargs=3, type=float, required=True)
ap.add_argument("--radius", type=float, required=True)
ap.add_argument("--length", type=float, required=True)
a = ap.parse_args()
R = a.radius
arms = sorted(d for d in os.listdir(a.gate) if os.path.isdir(os.path.join(a.gate, d)))


def arm_b(arm):
    # arm names: ctrl, s<bb> (both sides), o<bb> (outside), i<bb> (inside), k<cc> (jump), cpl (coupled-like)
    if arm.startswith(("s", "o")):
        return float(arm[1:])/100
    if arm.startswith("i"):
        return float(arm[1:])/100
    if arm == "cpl":
        return -0.19
    return float("nan")


res = {}
for arm in arms:
    rungs = sorted((d for d in os.listdir(os.path.join(a.gate, arm)) if d.startswith("N")), key=lambda s: int(s[1:]))
    for rung in rungs:
        f = os.path.join(a.gate, arm, rung, "leiaTestFaceCurvatureField.csv")
        if not os.path.exists(f):
            continue
        rows = list(csv.DictReader(open(f)))
        n = int(rung[1:]); h = a.length/n
        X = np.array([[float(q["x"]), float(q["y"]), float(q["z"])] for q in rows]) - np.array(a.centre)
        ct = X[:, 0]/np.linalg.norm(X, axis=1)
        P2 = 0.5*(3*ct**2 - 1)
        w = np.array([abs(float(q["snGradAlpha"]))*float(q["magSf"]) for q in rows])
        ke = np.array([float(q["kappaExact"]) for q in rows])
        A = np.c_[np.ones_like(P2), P2]*np.sqrt(w)[:, None]
        for col in COLS:
            e = np.array([float(q[col]) for q in rows]) - ke
            L2 = math.sqrt(np.sum(w*e*e)/np.sum(w))/np.mean(ke)
            (e0, e2), *_ = np.linalg.lstsq(A, e*np.sqrt(w), rcond=None)
            b = arm_b(arm)
            C = e2*R*R/(b*h) if b == b and b != 0 else float("nan")
            res[(arm, col, n)] = (h, L2, e0, e2, C, e2/(0.4/R))

print(f"# item 44 static gate, R = {R}, L = {a.length}; e0, e2 in 1/length; rel400 = e2/(0.4/R)")
for arm in arms:
    for col in COLS:
        ns = sorted(n for (aa, cc, n) in res if aa == arm and cc == col)
        prev = None
        for n in ns:
            h, L2, e0, e2, C, rel = res[(arm, col, n)]
            o2 = oL = ""
            if prev:
                hp, L2p, _, e2p, _, _ = res[(arm, col, prev)]
                r = math.log(hp/h)
                if abs(e2) > 0 and abs(e2p) > 0:
                    o2 = f"{math.log(abs(e2p)/abs(e2))/r:+.2f}"
                if L2 > 0 and L2p > 0:
                    oL = f"{math.log(L2p/L2)/r:+.2f}"
            print(f"{arm:5s} {col[:26]:26s} N={n:4d} R/h={R/h:5.1f} L2={L2:.3e} (order {oL:>6s}) "
                  f"e0={e0:+.3e} e2={e2:+.3e} (order {o2:>6s}) C={C:+.2f} rel400={rel:+.3f}")
            prev = n
