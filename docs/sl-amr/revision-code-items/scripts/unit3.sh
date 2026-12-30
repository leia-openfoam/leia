# unit3.sh: rebuild the test application alone (no library, no solver changes), then unit2.sh; tree leia-kz11, cores 16-23
R=${LEIA_FE_ROOT:?}; cd $R; export PATH=$PATH:${LEIA_FE_APPTAINER_BIN:?}
taskset -c 16-23 timeout 1500 apptainer exec --cleanenv --no-home -B $R:/leia --pwd /leia/leia-kz11 images/solver-comparison.sif bash -c '
export HOME=/leia/home; source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh
wmake applications/test/leiaTestMeshTransfer; echo "wmake rc=$?"' > tmp/kz11/log.build_test 2>&1
grep -q "wmake rc=0" tmp/kz11/log.build_test || { echo "TEST BUILD FAILED" > tmp/kz11/unit2.done; exit 1; }
rm -f tmp/kz11/unit2.done; bash tmp/kz11/unit2.sh
