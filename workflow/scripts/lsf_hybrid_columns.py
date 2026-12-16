#!/usr/bin/env python3
"""Derived columns of STATUS 11.49 item 27 (post hoc): the parallel-surface map plus psi_c Delta_s V, from the
columns of dumpSLVPhi.csv (power is linear in kappa_f). Written into the slots pyLsf1SLV_fp0 (transported V)
and pyLsf1EmuPsi_fp0 (fit) of dumpHyb.csv, so that axisym_reference_curvature.py scores them."""
import csv, sys
for t in sys.argv[1:]:
    p=f"/leia/tmp/cs/cell_{t}/dumpSLVPhi.csv"; rows=list(csv.DictReader(open(p)))
    for q in rows:
        f=lambda k: float(q[k])
        q["pyLsf1SLV_fp0"]=str(f("pyPsExact_fp1")+f("pyLsf1SLV_fp0")-f("pyPs1_fp0"))   # PS exact + psi_c Delta_s V_SL
        q["pyLsf1EmuPsi_fp0"]=str(f("pyPsExact_fp1")+f("pyLsf1_fp0")-f("pyPs1_fp0"))   # PS exact + psi_c Delta_s V_fit
    with open(f"/leia/tmp/cs/cell_{t}/dumpHyb.csv","w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
