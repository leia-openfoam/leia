# unit5.sh (the final binaries, four transfers): the unit test of item 3 in a set-up that the test supports: psi zeroGradient, the lattice fit without the wall treatment,
# stencilBoundaryFaces include (no flux field in the test), sphere shift 0.015 so that the read-out region stays 0.06 from the walls;
# tree leia-kz11, cores 16-23
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}; T=tmp/kz11
inside() { taskset -c 16-23 timeout 3000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/$1 images/solver-comparison.sif bash -c "
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh; $2"; }
u=$(ls -d leia-kz11/studies/slAmr/gate196Unit/*_0*/ | head -1); : > $T/result_unit5.txt
for tr in quadraticFit quadraticFitAverageRows quadraticFitInteriorExtended quadraticFitInteriorExtendedAverageRows; do for np in 1 4; do
  d=$T/unit5_${tr}_np$np; mkdir -p $d/constant; cp -r $u/system $u/0.org $d/; find $u/constant -maxdepth 1 -type f -exec cp {} $d/constant/ \;
  sed -i "s/^\( *meshTransfer *\)[A-Za-z]*;/\1$tr;/" $d/system/fvSolution; sed -i 's/^\( *stencilBoundaryFaces\) *[A-Za-z]*;/\1 include;/' $d/system/fvSolution
  grep -q "meshTransfer *$tr;" $d/system/fvSolution && grep -q "stencilBoundaryFaces include;" $d/system/fvSolution || echo "EDIT FAILED $d" >> $T/result_unit5.txt
  sed -i 's/^\( *reconstruction *\)[A-Za-z]*;/\1cubicLatticeQuadraticWeightedLeastSquares;/' $d/system/fvSolution; sed -i 's/characteristicProfile/zeroGradient/' $d/0.org/psi
  sed -i "s/^numberOfSubdomains .*/numberOfSubdomains 4;/" $d/system/decomposeParDict
  for fld in quadratic harmonic; do
    pre="blockMesh > log.blockMesh 2>&1; rm -rf 0 processor*; cp -r 0.org 0; leiaSetFields -alphaName alpha > log.leiaSetFields 2>&1"
    if [ $np = 1 ]; then cmd="$pre; leiaTestMeshTransfer -field $fld -averages -shift 0.015 > log.test_$fld 2>&1; echo rc=\$?"
    else cmd="$pre; decomposePar -force > log.decomposePar 2>&1; mpirun --bind-to none -np 4 leiaTestMeshTransfer -parallel -field $fld -averages -shift 0.015 > log.test_$fld 2>&1; echo rc=\$?"; fi
    rc=$(inside leia-kz11 "cd /leia/$d && $cmd" 2>&1 | tail -1)
    echo "$tr np $np field $fld: $rc | $(grep 'leiaTestMeshTransfer cell averages' $d/log.test_$fld | tail -1) | $(grep 'leiaTestMeshTransfer field' $d/log.test_$fld | tail -1) | $(grep -c 'no mesh change' $d/log.test_$fld) passes without a mesh change | $(grep -E '^(PASS|FAIL|REPORT)' $d/log.test_$fld | tr '\n' ' ')" >> $T/result_unit5.txt
  done; done; done
echo "UNIT5 $(date -u +%FT%TZ)" > $T/unit5.done
