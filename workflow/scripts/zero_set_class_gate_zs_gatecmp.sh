# runs inside the image: G0 (inertness) and G3 (serial against 4 ranks) of cubicLatticeZeroSetParaboloid
cd /leia/leia-amr-zs
Z=studies/slAmr; Q=/leia/leia-amr-qv/studies/slAmr
for t in Osc Trans; do
  B=$(ls -d $Q/qvGateTpl${t}After/*_0000*/ | head -1); A=$(ls -d $Z/qvGateZsInert${t}/*_0000*/ | head -1)
  echo "===== G0 $t"
  for f in $(cd $B && ls *.csv); do
    echo "  $f: $(python3 workflow/scripts/compare_metrics_csv.py $B/$f $A/$f --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | tail -1)"
  done
done
S1=$(ls -d $Z/qvGateZsSerialOsc/*_0000*/ | head -1); P4=$(ls -d $Z/qvGateZsNp4Osc/*_0000*/ | head -1)
echo "===== G3 serial against 4 ranks"
python3 workflow/scripts/compare_metrics_csv.py $S1/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv $P4/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv --tol 1e-7 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | grep -E "kErrL2ForceFaces |kappaMeanForceFaces|l2MagUPrime|m2CosCoefficient|PASS|FAIL"
for d in $S1 $P4; do grep "cubicLatticeZeroSetParaboloid:" $d/log.leia* | tail -2; done
