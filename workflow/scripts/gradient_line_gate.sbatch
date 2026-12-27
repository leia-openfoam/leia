#!/bin/bash
# The gate of the locator gradientLine and of the trace hook in leiaSemiLagrangeLevelSetFoam (STATUS 11.49 item 97).
#   sbatch --export=ALL,OLD=<tree before the hook> workflow/scripts/gradient_line_gate.sbatch      (from the new tree)
# 1. leiaTestGradientLine, exact feet on quadratic ellipsoids, serial and on 4 ranks.
# 2. The strain case without an extension, N = 60, 8 ranks, old and new solver: CSV at tol 0, psi equal in bytes.
#SBATCH -J line-gate
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --constraint=i02
#SBATCH --mem-per-cpu=3500
#SBATCH -t 01:00:00
#SBATCH -o line-gate.%j.out
cd "${SLURM_SUBMIT_DIR:?}" || exit 1
: "${OLD:?}"
LOC=${LOC:-gradientLine}      # or gradientLineExact (item 109)
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . "$PWD/etc/leia-env.sh" || exit 1
export PATH="$HOME/.local/bin:$PATH"
NEW=$PWD; W=$NEW/studies/slAmr/lineGate; mkdir -p "$W"
srunN() { local n=$1; shift; srun --ntasks="$n" --overlap --cpu-bind=none --kill-on-bad-exit=1 "$NEW/workflow/scripts/bind_rank.sh" "$@"; }
snakemake --workflow-profile profiles/local --nolock --cores 16 --jobs 16 --resources tasks=16 --rerun-triggers mtime \
    --configfile config/slAmr/rimStrainNoneN60.yaml \
    --config "mpi_launcher=srun --ntasks={np} --overlap --cpu-bind=none --kill-on-bad-exit=1 $NEW/workflow/scripts/bind_rank.sh" > "$W/snakemake.log" 2>&1
echo "reference study rc=$?"
C=$(ls -d studies/slAmr/rimStrainNoneN60/*_00000 | head -1); echo "case $C"

for n in 60 80; do
    T=$W/exact$n; rm -rf "$T"; mkdir -p "$T"; cp -r "$C/system" "$C/constant" "$T/"; rm -rf "$T/constant/polyMesh"
    sed -i "s/\b60\b/$n/g" "$T/system/blockMeshDict"
    (cd "$T" && blockMesh > log.blockMesh 2>&1; foamDictionary -entry numberOfSubdomains -set 4 system/decomposeParDict > /dev/null
     decomposePar -force > log.decomposePar 2>&1)
    for a in "(0.0748882 0.2486375 0.2486375)" "(0.10 0.16 0.25)"; do
        echo "== exact feet, N = $n, half axes $a, serial"
        (cd "$T" && srunN 1 leiaTestGradientLine -locator $LOC ${REACH:+-reach $REACH} -axes "$a" > log.s 2>&1; echo "rc=$?"; grep "cells with a point\|^line length\|^sum\|PASS\|FAIL" log.s)
        echo "== the same on 4 ranks"
        (cd "$T" && srunN 4 leiaTestGradientLine -locator $LOC ${REACH:+-reach $REACH} -axes "$a" -parallel > log.p 2>&1; echo "rc=$?"; grep "cells with a point\|^line length\|^sum\|PASS\|FAIL" log.p)
    done
    for r in 1 4; do
        echo "== minimum of psi between cell centres, N = $n, $r rank(s)"; b=$(date +%s)
        (cd "$T" && srunN $r leiaTestGradientLine -locator $LOC ${REACH:+-reach $REACH} -minimum -axes "(0.1 0.3 0.9)" -centre "(0.503 0.506 0.501)" $([ $r = 4 ] && echo -parallel) > log.m 2>&1; echo "rc=$? $(($(date +%s) - b)) s"; grep "cells with a point\|PASS\|FAIL" log.m)
    done
    # a cell centre 1e-7 cells from the maximum of |psi|: the gradient is almost zero there (item 110)
    m=$([ $n = 60 ] && echo 0.50833333 || echo 0.50625001)
    for r in 1 4; do
        echo "== maximum of |psi| next to a cell centre, N = $n, $r rank(s)"
        (cd "$T" && srunN $r leiaTestGradientLine -locator $LOC ${REACH:+-reach $REACH} -axes "(0.0748882 0.2486375 0.2486375)" -centre "($m $m $m)" $([ $r = 4 ] && echo -parallel) > log.x 2>&1; echo "rc=$?"; grep "cells with a point\|^line length\|PASS\|FAIL\|sigFpe::sigHandler" log.x)
    done
    for v in 0.5 0.507; do for r in 1 4; do
        echo "== valley of |psi| at x = $v, N = $n, $r rank(s)"; b=$(date +%s)
        (cd "$T" && srunN $r leiaTestGradientLine -locator $LOC ${REACH:+-reach $REACH} -valley $v $([ $r = 4 ] && echo -parallel) > log.v 2>&1; echo "rc=$? $(($(date +%s) - b)) s"; grep "cells with a point\|PASS\|FAIL" log.v)
    done; done
done

S=leiaSemiLagrangeLevelSetFoam
for t in Old New; do
    D=$W/inert$t; rm -rf "$D"; cp -r "$C" "$D"
    (cd "$D" && rm -rf [1-9]* 0.[0-9]* processor*/[1-9]* processor*/0.[0-9]* log.$S $S.csv)
    ( [ $t = Old ] && { cd "$OLD" && . "$OLD/etc/leia-env.sh"; }; cd "$D" && echo "$t $(which $S)" && srunN 8 $S -parallel > log.$S 2>&1; echo "$t rc=$? $(bash "$NEW/workflow/scripts/foam_log_state.sh" log.$S)" )
done
python3 workflow/scripts/compare_metrics_csv.py "$W"/inertOld/$S.csv "$W"/inertNew/$S.csv --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME | tail -3
k=0; d=0; for f in $(cd "$W/inertOld" && ls processor*/0.4/{psi,alpha}* 2>/dev/null); do k=$((k+1)); cmp -s "$W/inertOld/$f" "$W/inertNew/$f" || d=$((d+1)); done
echo "fields: $k files, $d differ"
echo LINE_GATE_DONE
