# chain11c.sh: after build b and its gate: the final library (class quadraticFitAverageRows added), the unit test with four
# transfers, the three identity gates on the final binaries, and the effect run avg196Trans. Tree leia-kz11, cores 16-23.
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}; T=tmp/kz11
for i in $(seq 1 120); do [ -f $T/b.done ] && break; sleep 30; done
[ -f $T/b.done ] || { echo "no b.done" > $T/c.done; exit 1; }
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "items196 chain c pid $$" "tree leia-kz11, cores 16-23" >> jobs.tsv
inside() { taskset -c 16-23 timeout 9000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/$1 images/solver-comparison.sif bash -c "
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF WM_NCOMPPROCS=8
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh; $2"; }
inside leia-kz11 "./Allwmake; echo \"Allwmake rc=\$?\"" > $T/log.build_c 2>&1
grep -q "Allwmake rc=0" $T/log.build_c || { echo "BUILD FAILED" > $T/c.done; exit 1; }
echo "library: $(strings leia-kz11/platforms/*/lib/libleiaSemiLagrangian.so | grep -c 'quadraticFitAverageRows') strings quadraticFitAverageRows; $(ls -la --time-style=+%FT%T leia-kz11/platforms/*/lib/libleiaSemiLagrangian.so | awk '{print $6}')" > $T/result_c.txt
bash $T/unit5.sh
study() { sed "s/^study_name: $1\$/study_name: $1C/" leia-kz11/config/slAmr/$1.yaml > leia-kz11/config/slAmr/$1C.yaml; inside leia-kz11 "snakemake --workflow-profile profiles/container8 --configfile config/slAmr/$1C.yaml" > $T/log.leia-kz11.$1C 2>&1; echo "$(date -u +%FT%TZ) $1C rc=$?" >> $T/run.log; }
cmp() { echo "$1: $(inside leia-kz11 "python3 /leia/$T/cmp_csv.py /leia/$2 /leia/$3") | $(bash leia-kz11/workflow/scripts/foam_log_state.sh $(ls $(dirname $2)/log.leiaSemiLagrang* | head -1))" >> $T/result_c.txt; }
study gate196Kin
r=$(for d in leia-kz9/studies/slAmr/rfWall/*_0*/; do grep -q '"N_CELLS": "32"' $d/case_params.json && echo $d; done | head -1)
cmp "gate196KinC against the stored rfWall N = 32" $(ls -d leia-kz11/studies/slAmr/gate196KinC/*_0*/ | head -1)/leiaSemiLagrangeLevelSetFoam.csv $r/leiaSemiLagrangeLevelSetFoam.csv
study gate196TwoPhase
cmp "gate196TwoPhaseC against the old binaries" $(ls -d leia-kz11/studies/slAmr/gate196TwoPhaseC/*_0*/ | head -1)/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv $(ls -d leia-kz11old/studies/slAmr/gate196TwoPhase/*_0*/ | head -1)/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv
# the effect run (its own study name, no copy)
inside leia-kz11 "snakemake --workflow-profile profiles/container8 --configfile config/slAmr/avg196Trans.yaml" > $T/log.leia-kz11.avg196Trans 2>&1; echo "$(date -u +%FT%TZ) avg196Trans rc=$?" >> $T/run.log
: > $T/result_avg.txt; A=""; B=""
for c in leia-kz11/studies/slAmr/avg196Trans/*_0*/; do
  tr=$(grep -o '"SL_MESH_TRANSFER": "[A-Za-z]*"' $c/case_params.json | head -1 | cut -d'"' -f4); l=$c/log.leiaSemiLagrangianLevelSetTwoPhaseFoam
  echo "$tr: $(bash leia-kz11/workflow/scripts/foam_log_state.sh $l) | $(grep ExecutionTime $l | tail -1) | $(grep -h 'safety cap' $l | tail -1) | $(grep -c 'slMeshTransfer' $l) transfer lines" >> $T/result_avg.txt
  [ "$tr" = quadraticFit ] && A=$c || B=$c
done
inside leia-kz11 "python3 /leia/$T/last_row_diff.py /leia/$A/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv /leia/$B/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv" >> $T/result_avg.txt 2>&1
echo "AVG $(date -u +%FT%TZ)" > $T/avg.done
study gate196Amr
cmp "gate196AmrC against the old binaries" $(ls -d leia-kz11/studies/slAmr/gate196AmrC/*_0*/ | head -1)/leiaSemiLagrangeLevelSetFoam.csv $(ls -d leia-kz11old/studies/slAmr/gate196Amr/*_0*/ | head -1)/leiaSemiLagrangeLevelSetFoam.csv
echo "END $(date -u +%FT%TZ)" > $T/c.done
