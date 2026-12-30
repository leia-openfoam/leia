# run11.sh: the gates and discriminators of STATUS 11.50, trees leia-kz11 (new binaries) and leia-kz11old (the same case files,
# the binaries of leia-kz10 through a link, read only), cores 16-23, 8 ranks
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}; T=tmp/kz11
grep -q "Allwmake rc=0" $T/log.build || { echo "BUILD FAILED" > $T/run.done; exit 1; }
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "items196 runs pid $$" "trees leia-kz11, leia-kz11old, cores 16-23" >> jobs.tsv
if [ ! -e leia-kz11old ]; then rsync -a --exclude studies --exclude platforms --exclude src --exclude applications --exclude .snakemake leia-kz11/ leia-kz11old/ && ln -s ../leia-kz10/platforms leia-kz11old/platforms; fi
inside() { # tree command
  taskset -c 16-23 timeout 20000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/$1 images/solver-comparison.sif bash -c "
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh; $2"; }
study() { inside $1 "snakemake --workflow-profile profiles/container8 --configfile config/slAmr/$2.yaml" > $T/log.$1.$2 2>&1; echo "$(date -u +%FT%TZ) $1 $2 rc=$?" >> $T/run.log; }
py() { inside leia-kz11 "python3 $*"; }
# G1
study leia-kz11 gate196Kin
c=$(ls -d leia-kz11/studies/slAmr/gate196Kin/*_0*/ | head -1); r=$(for d in leia-kz9/studies/slAmr/rfWall/*_0*/; do grep -q '"N_CELLS": "32"' $d/case_params.json && echo $d; done | head -1)
echo "G1 $(py /leia/$T/cmp_csv.py /leia/$c/leiaSemiLagrangeLevelSetFoam.csv /leia/$r/leiaSemiLagrangeLevelSetFoam.csv)" > $T/result_gates.txt
grep -h "safety cap\|wall-normal Courant" $c/log.leiaSemiLagrangeLevelSetFoam | sort | uniq -c | tail -4 >> $T/result_gates.txt
# G2, G3 and the case of the unit test: new and old binaries
for s in gate196Amr gate196TwoPhase gate196Unit; do study leia-kz11 $s; [ $s = gate196Unit ] || study leia-kz11old $s; done
for s in gate196Amr gate196TwoPhase; do
  a=$(ls -d leia-kz11/studies/slAmr/$s/*_0*/ | head -1); b=$(ls -d leia-kz11old/studies/slAmr/$s/*_0*/ | head -1)
  for f in leiaSemiLagrangeLevelSetFoam.csv leiaSemiLagrangianLevelSetTwoPhaseFoam.csv; do [ -f $a/$f ] && echo "$s $f: $(py /leia/$T/cmp_csv.py /leia/$a/$f /leia/$b/$f)" >> $T/result_gates.txt; done
  l=$(ls $a/log.leiaSemiLagrang* | head -1); echo "$s state new: $(bash leia-kz11/workflow/scripts/foam_log_state.sh $l); old: $(bash leia-kz11/workflow/scripts/foam_log_state.sh $(ls $b/log.leiaSemiLagrang* | head -1))" >> $T/result_gates.txt
  grep -h "safety cap\|wall-normal Courant" $l | tail -2 >> $T/result_gates.txt
done
echo "GATES $(date -u +%FT%TZ)" > $T/gates.done
# item 2: the unit test, two transfers, two fields, serial and 4 ranks
u=$(ls -d leia-kz11/studies/slAmr/gate196Unit/*_0*/ | head -1); : > $T/result_unit.txt
for tr in quadraticFitInteriorExtended quadraticFitInteriorExtendedAverageRows; do for np in 1 4; do
  d=$T/unit_${tr}_np$np; mkdir -p $d/constant; cp -r $u/system $u/0.org $d/; find $u/constant -maxdepth 1 -type f -exec cp {} $d/constant/ \;
  sed -i "s/^\( *meshTransfer *\)[A-Za-z]*;/\1$tr;/" $d/system/fvSolution; grep -q "meshTransfer *$tr;" $d/system/fvSolution || echo "EDIT FAILED $d" >> $T/result_unit.txt
  sed -i "s/^numberOfSubdomains .*/numberOfSubdomains 4;/" $d/system/decomposeParDict
  for fld in quadratic harmonic; do
    if [ $np = 1 ]; then cmd="blockMesh > log.blockMesh 2>&1; rm -rf 0 processor*; cp -r 0.org 0; leiaSetFields -alphaName alpha > log.leiaSetFields 2>&1; leiaTestMeshTransfer -field $fld -averages > log.test_$fld 2>&1; echo rc=\$?"
    else cmd="blockMesh > log.blockMesh 2>&1; rm -rf 0 processor*; cp -r 0.org 0; leiaSetFields -alphaName alpha > log.leiaSetFields 2>&1; decomposePar -force > log.decomposePar 2>&1; mpirun --bind-to none -np 4 leiaTestMeshTransfer -parallel -field $fld -averages > log.test_$fld 2>&1; echo rc=\$?"; fi
    rc=$(inside leia-kz11 "cd /leia/$d && $cmd" 2>&1 | tail -1)
    echo "$tr np $np field $fld: $rc | $(grep 'leiaTestMeshTransfer cell averages' $d/log.test_$fld | tail -1) | $(grep 'leiaTestMeshTransfer field' $d/log.test_$fld | tail -1) | $(grep -c 'no mesh change' $d/log.test_$fld) passes without a mesh change | $(grep -E '^(PASS|FAIL|REPORT)' $d/log.test_$fld | tr '\n' ' ')" >> $T/result_unit.txt
  done; done; done
echo "UNIT $(date -u +%FT%TZ)" > $T/unit.done
# item 1: the time-step study
: > $T/result_acc.txt
for k in 0 1 2 3 4; do study leia-kz11 acc196Dt$k
  for c in leia-kz11/studies/slAmr/acc196Dt$k/*_0*/; do
    arm=$(grep -o '"SL_RECONSTRUCTION": "[A-Za-z]*"' $c/case_params.json | head -1 | cut -d'"' -f4)
    inside leia-kz11 "cd /leia/$c && postProcess -func writeCellCentres -latestTime > log.writeCellCentres 2>&1; python3 /leia/leia-kz11/workflow/scripts/sl_psi_error.py /leia/$c 0.5 0.5 0.75 0.15 > log.psiError 2>&1"
    echo "Dt$k $arm $(bash leia-kz11/workflow/scripts/foam_log_state.sh $c/log.leiaSemiLagrangeLevelSetFoam) | $(tail -1 $c/psiError.csv 2>/dev/null) | $(grep -h 'wall-normal Courant' $c/log.leiaSemiLagrangeLevelSetFoam | tail -1 | sed 's/.*largest so far/largest wall Courant/')" >> $T/result_acc.txt
  done; done
echo "END $(date -u +%FT%TZ)" > $T/run.done
