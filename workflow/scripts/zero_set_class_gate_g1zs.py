import csv, numpy as np, sys
for t in sys.argv[1:]:
    A={ (round(float(q["x"]),9),round(float(q["y"]),9),round(float(q["z"]),9)): float(q["solverCellFootEvalFace_fp0"]) for q in csv.DictReader(open(f"/leia/tmp/cszs/cell_{t}/leiaTestFaceCurvatureField.csv"))}
    B={ (round(float(q["x"]),9),round(float(q["y"]),9),round(float(q["z"]),9)): float(q["pyZeroSetFit_fp0"]) for q in csv.DictReader(open(f"/leia/tmp/cs/cell_{t}/dumpZS.csv"))}
    k=[x for x in A if x in B]; d=np.array([A[x]-B[x] for x in k])
    print(f"t={t}: common faces {len(k)} of {len(A)}/{len(B)}; class - python rms {np.sqrt(np.mean(d**2)):.3f} 1/m, max {np.max(np.abs(d)):.3f} 1/m, faces above 10 1/m {np.sum(np.abs(d)>10)}")
