#!/bin/bash
# Post-processing of qvDiagStatFootC{Adapted,Uniform} on the FE host (read-outs W1, W2, and a first W3 on the
# cell field kappa, which is NOT the delivered curvature; the W3 of record is face_curvature_pattern.py on
# kappaStableFootFace of the uniform arm). Scratch copies only.
R=/data/$(id -un)/leia
Q=$R/leia-amr-qv/studies/slAmr
C=leiaSemiLagrangianLevelSetTwoPhaseFoam.csv
IMG="apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia images/leia-openfoam-v2606.sif"
cd $R
echo "### W1: adapted diagnostic against the first rows of the screen"
A=$Q/qvDiagStatFootCAdapted/stationaryDroplet3D_00000/$C
n=$(($(wc -l < $A)))
head -n $n $Q/qvDropStatN80FootC/stationaryDroplet3D_00000/$C > $R/tmp/screen_head.csv
echo "rows (with header): $n"
$IMG python3 /leia/leia-amr-qv/workflow/scripts/compare_metrics_csv.py /leia/tmp/screen_head.csv /leia/${A#$R/} --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME 2>&1 | tail -n 5
echo "### W2: l2|U'| and kErrL2ForceFaces history"
for s in qvDiagStatFootCAdapted qvDiagStatFootCUniform; do
  echo "== $s"
  awk -F, 'NR==1{for(i=1;i<=NF;i++){if($i=="kErrL2ForceFaces")a=i; if($i=="l2MagUPrime")u=i}; next} {n++; if(n%71==0 || n<2) printf "%5d t=%.3e l2U=%.3e kErrF=%.3e\n", n, $1, $u, $a}' $Q/$s/stationaryDroplet3D_00000/$C
done
echo "### W3: patterns at the written times"
for s in qvDiagStatFootCAdapted qvDiagStatFootCUniform; do
  W=$R/tmp/diag_$s; rm -rf $W; mkdir -p $W
  d=$Q/$s/stationaryDroplet3D_00000
  cp -r $d/constant $d/system $W/
  for t in $(ls -d $d/0.0* | xargs -n1 basename); do mkdir -p $W/$t; cp $d/$t/alpha.water $d/$t/kappa $d/$t/U $W/$t/; [ -d $d/$t/polyMesh ] && cp -r $d/$t/polyMesh $W/$t/; done
  $IMG bash -c "export HOME=/leia/home; source /usr/lib/openfoam/openfoam2606/etc/bashrc; cd /leia/tmp/diag_$s; postProcess -func writeCellCentres > log.cc 2>&1; postProcess -func writeCellVolumes > log.cv 2>&1"
  echo "== $s"
  $IMG python3 /leia/leia-amr-qv/workflow/scripts/curvature_error_pattern.py $(ls -d $W/0.0* | sed "s|$R|/leia|") 2>&1
done
