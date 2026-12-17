# runs inside the image: C0 (inertness) and C2 (serial against 4 and 8 ranks) of cubicLatticeHessianConvex
# (STATUS 11.49 item 33). C0 compares with the inertness runs in the tree leia-amr-zs.
cd /leia/leia-amr-hc
H=studies/slAmr; Z=/leia/leia-amr-zs/studies/slAmr
for t in Osc Trans; do
  B=$(ls -d $Z/qvGateZsInert${t}/*_0000*/ | head -1); A=$(ls -d $H/qvGateHcInert${t}/*_0000*/ | head -1)
  echo "===== C0 $t"
  for f in $(cd $B && ls *.csv); do
    echo "  $f: $(python3 workflow/scripts/compare_metrics_csv.py $B/$f $A/$f --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | tail -1)"
  done
done
S1=$(ls -d $H/qvGateHcSerialOsc/*_0000*/ | head -1)
python3 - "$S1" $(ls -d $H/qvGateHcNp4Osc/*_0000*/ | head -1) $(ls -d $H/qvGateHcNp8Osc/*_0000*/ | head -1) <<'PY'
import csv, sys
SV = "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"
cols = ["kErrL2ForceFaces", "kappaMeanForceFaces", "l2MagUPrime", "m2CosCoefficient"]
A = list(csv.DictReader(open(sys.argv[1] + "/" + SV)))
for d in sys.argv[2:]:
    B = list(csv.DictReader(open(d + "/" + SV)))
    print("===== C2 serial against", d.rstrip("/").split("/")[-2], len(A), len(B), "rows")
    for c in cols:
        m = max(abs(float(x[c]) - float(y[c])) / max(abs(float(x[c])), abs(float(y[c])), 1e-300) for x, y in zip(A, B))
        print(f"  {c:22s} max rel {m:.3e}  {'PASS' if m <= 1e-7 else 'FAIL'}")
PY
for d in $S1 $(ls -d $H/qvGateHcNp4Osc/*_0000*/ | head -1) $(ls -d $H/qvGateHcNp8Osc/*_0000*/ | head -1); do
  echo "== $d"; grep -h "cubicLatticeHessianConvex:" $d/log.leia* | tail -1; grep -h "cubicLatticeHessianTrilinear:" $d/log.leia* | tail -1
done
