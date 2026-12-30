# chain11d.sh: after chain c: the effect run acc196Rf (item 1 on the turning frame). Tree leia-kz11, cores 16-23.
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}; T=tmp/kz11
for i in $(seq 1 120); do [ -f $T/c.done ] && break; sleep 30; done
grep -q "^END" $T/c.done 2>/dev/null || { echo "no c.done" > $T/d.done; exit 1; }
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "items196 chain d pid $$" "tree leia-kz11, cores 16-23" >> jobs.tsv
inside() { taskset -c 16-23 timeout 9000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/$1 images/solver-comparison.sif bash -c "
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh; $2"; }
inside leia-kz11 "snakemake --workflow-profile profiles/container8 --configfile config/slAmr/acc196Rf.yaml" > $T/log.leia-kz11.acc196Rf 2>&1; echo "$(date -u +%FT%TZ) acc196Rf rc=$?" >> $T/run.log
: > $T/result_rf.txt
for c in leia-kz11/studies/slAmr/acc196Rf/*_0*/; do
  n=$(grep -o '"N_CELLS": "[0-9]*"' $c/case_params.json | cut -d'"' -f4)
  r=$(for d in leia-kz9/studies/slAmr/rfWall/*_0*/; do grep -q "\"N_CELLS\": \"$n\"" $d/case_params.json && echo $d; done | head -1)
  echo "N = $n: $(bash leia-kz11/workflow/scripts/foam_log_state.sh $c/log.leiaSemiLagrangeLevelSetFoam) | $(grep ExecutionTime $c/log.leiaSemiLagrangeLevelSetFoam | tail -1) | $(grep -h 'wall-normal Courant' $c/log.leiaSemiLagrangeLevelSetFoam | tail -1 | sed 's/.*largest so far/largest wall Courant/')" >> $T/result_rf.txt
  echo "  stored rfWall (first value) against the new class (second value):" >> $T/result_rf.txt
  inside leia-kz11 "python3 /leia/$T/last_row_diff.py /leia/$r/leiaSemiLagrangeLevelSetFoam.csv /leia/$c/leiaSemiLagrangeLevelSetFoam.csv" >> $T/result_rf.txt 2>&1
done
echo "END $(date -u +%FT%TZ)" > $T/d.done
