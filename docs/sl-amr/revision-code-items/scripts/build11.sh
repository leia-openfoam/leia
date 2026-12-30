# build11.sh: tree leia-kz11 (commit 167bb553: the code items of STATUS 11.50), cores 16-23
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "items196 build pid $$" "tree leia-kz11, cores 16-23" >> jobs.tsv
taskset -c 16-23 timeout 9000 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/leia-kz11 images/solver-comparison.sif bash -c '
export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF WM_NCOMPPROCS=8
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh
find applications src -path "*Make/linux64*" -prune -exec rm -rf {} +
./Allwmake; echo "Allwmake rc=$?"' > tmp/kz11/log.build 2>&1
echo "END $(date -u +%FT%TZ)" > tmp/kz11/build.done
