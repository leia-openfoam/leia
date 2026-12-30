# build11b.sh: tree leia-kz11, the library libleiaSemiLagrangian again (the rows of cell averages for an incomplete parent), then
# the unit test (unit4.sh) and the identity gate of the dynamic mesh with the new library (study gate196AmrB); cores 16-23. No run uses the tree.
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}; T=tmp/kz11
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "items196 build b pid $$" "tree leia-kz11, cores 16-23" >> jobs.tsv
inside() { taskset -c 16-23 timeout 9000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/$1 images/solver-comparison.sif bash -c "
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF WM_NCOMPPROCS=8
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh; $2"; }
inside leia-kz11 "./Allwmake; echo \"Allwmake rc=\$?\"" > $T/log.build_b 2>&1
grep -q "Allwmake rc=0" $T/log.build_b || { echo "BUILD FAILED" > $T/b.done; exit 1; }
rm -f $T/unit4.done; bash $T/unit4.sh
sed 's/^study_name: gate196Amr/study_name: gate196AmrB/' leia-kz11/config/slAmr/gate196Amr.yaml > leia-kz11/config/slAmr/gate196AmrB.yaml
inside leia-kz11 "snakemake --workflow-profile profiles/container8 --configfile config/slAmr/gate196AmrB.yaml" > $T/log.leia-kz11.gate196AmrB 2>&1
a=$(ls -d leia-kz11/studies/slAmr/gate196AmrB/*_0*/ | head -1); b=$(ls -d leia-kz11old/studies/slAmr/gate196Amr/*_0*/ | head -1)
echo "gate196AmrB (the rebuilt library) against the old binaries: $(inside leia-kz11 "python3 /leia/$T/cmp_csv.py /leia/$a/leiaSemiLagrangeLevelSetFoam.csv /leia/$b/leiaSemiLagrangeLevelSetFoam.csv") | $(bash leia-kz11/workflow/scripts/foam_log_state.sh $a/log.leiaSemiLagrangeLevelSetFoam)" > $T/result_gateB.txt
echo "END $(date -u +%FT%TZ)" > $T/b.done
