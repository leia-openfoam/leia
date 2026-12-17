#!/usr/bin/env python3
"""H1 of cubicLatticeHessianTrilinear (STATUS 11.49 item 32): the relative L1 and L2 errors of the row
solverCellFootEvalFace/0 of leiaTestFaceCurvature.csv per rung, with the observed orders, for each study
directory given. Usage: hessian_trilinear_static.py <studyDir> [<studyDir> ...]"""
import csv, glob, math, os, sys

for sd in sys.argv[1:]:
    rows = []
    for c in sorted(glob.glob(os.path.join(sd, "*_0000*"))):
        f = os.path.join(c, "leiaTestFaceCurvature.csv")
        if not os.path.exists(f):
            continue
        hit = [r for r in csv.DictReader(open(f))
               if r["MODEL"] == "solverCellFootEvalFace" and int(float(r["FOOT_POINT"])) == 0]
        if not hit:
            continue
        r = hit[-1]
        k = float(r["KAPPA_EXACT"])
        rows.append((float(r["DELTA_X"]), float(r["E_L1"]) / k, float(r["E_L2"]) / k, int(r["N_FOOT_FAIL"])))
    rows.sort(reverse=True)
    print(f"== {os.path.basename(sd.rstrip('/'))}")
    print(f"  {'h':>10} {'L1/kappa':>11} {'order':>6} {'L2/kappa':>11} {'order':>6} {'footFail':>8}")
    for i, (h, e1, e2, nf) in enumerate(rows):
        o1 = o2 = ""
        if i:
            hp, e1p, e2p, _ = rows[i - 1]
            q = math.log(hp / h)
            o1 = f"{math.log(e1p / e1) / q:6.2f}" if e1 > 0 and e1p > 0 else ""
            o2 = f"{math.log(e2p / e2) / q:6.2f}" if e2 > 0 and e2p > 0 else ""
        print(f"  {h:10.5g} {e1:11.4e} {o1:>6} {e2:11.4e} {o2:>6} {nf:8d}")
