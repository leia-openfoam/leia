# runs inside the image: H0 (inertness) and H2 (serial against 4 ranks) of cubicLatticeHessianTrilinear
# (STATUS 11.49 item 32). H0 compares with the inertness runs of the zero-set paraboloid in the tree
# leia-amr-zs, which equal qvGateTpl*After at tolerance 0.
cd /leia/leia-amr-ht
H=studies/slAmr; Z=/leia/leia-amr-zs/studies/slAmr
for t in Osc Trans; do
  B=$(ls -d $Z/qvGateZsInert${t}/*_0000*/ | head -1); A=$(ls -d $H/qvGateHtInert${t}/*_0000*/ | head -1)
  echo "===== H0 $t"
  for f in $(cd $B && ls *.csv); do
    echo "  $f: $(python3 workflow/scripts/compare_metrics_csv.py $B/$f $A/$f --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | tail -1)"
  done
done
S1=$(ls -d $H/qvGateHtSerialOsc/*_0000*/ | head -1); P4=$(ls -d $H/qvGateHtNp4Osc/*_0000*/ | head -1)
echo "===== H2 serial against 4 ranks"
python3 workflow/scripts/compare_metrics_csv.py $S1/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv $P4/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv --tol 1e-7 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | grep -E "kErrL2ForceFaces |kappaMeanForceFaces|l2MagUPrime|m2CosCoefficient|PASS|FAIL"
for d in $S1 $P4; do grep "cubicLatticeHessianTrilinear:" $d/log.leia* | tail -2; done
