#!/bin/bash
# zero-set fit (zero_set_fit_test.py) on the static quadric gates qvCurvature{Ellipsoid,Sphere}, scored against
# the exact face curvature of the dump (STATUS 11.49 item 28); scratch copies only
R=/data/$(id -un)/leia; cd $R
IMG="apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia images/leia-openfoam-v2606.sif"
Q=$R/leia-amr-qv/studies/slAmr
for st in qvCurvatureEllipsoid qvCurvatureSphere; do
  for d in $Q/$st/*_0000*; do
    N=$(python3 -c "import json;print(json.load(open('$d/case_params.json'))['tokens']['N_CELLS'])")
    Lg=$(sed -n '/vertices/,/);/p' $d/system/blockMeshDict | sed -n 4p | tr -d '()' | awk '{print $1}')
    W=$R/tmp/zsq/$st/cell_N$N; mkdir -p $W/0; cp $d/0/psi $W/0/psi; cp $d/leiaTestFaceCurvatureField.csv $W/
    taskset -c 40-47 $IMG python3 /leia/tmp/zero_set_fit_test.py --n $N --length $Lg --cs /leia/tmp/zsq/$st --times N$N --dump-in leiaTestFaceCurvatureField.csv --dump-out dumpZS.csv > $W/zs.log 2>&1
    taskset -c 40-47 $IMG python3 /leia/tmp/zero_set_fit_test.py --model quadric --n $N --length $Lg --cs /leia/tmp/zsq/$st --times N$N --dump-in dumpZS.csv --dump-out dumpZQ.csv >> $W/zs.log 2>&1
    $IMG python3 - <<PY
import csv, numpy as np
rows=list(csv.DictReader(open("/leia/tmp/zsq/$st/cell_N$N/dumpZQ.csv")))
w=np.array([abs(float(q["snGradAlpha"]))*float(q["magSf"]) for q in rows]); ke=np.array([float(q["kappaExact"]) for q in rows])
out="$st N=$N L=$Lg:"
for a in ["solverCellFootEvalFace_fp0","solverCellCentreInverse_fp1","pyZeroSetFit_fp0","pyZeroSetQuadric_fp0"]:
    e=np.array([float(q[a]) for q in rows])-ke; m=np.sum(w*e)/np.sum(w)
    out+=f"  {a[:22]} L2 {np.sqrt(np.sum(w*e*e)/np.sum(w))/np.mean(ke):.3e} about-mean {np.sqrt(np.sum(w*(e-m)**2)/np.sum(w))/np.mean(ke):.3e}"
print(out)
PY
  done
done
