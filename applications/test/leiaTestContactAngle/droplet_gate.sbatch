#!/bin/bash
#SBATCH -J gnbc-droplet
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 9
#SBATCH --mem-per-cpu=3500
#SBATCH -t 03:00:00
#SBATCH -o gnbc-droplet.%j.out
#SBATCH -e gnbc-droplet.%j.err
# Gate of the coupled solver before the droplet studies (STATUS 11.59 item 41). From the root of a built clone:
#   sbatch --export=ALL,OLD=<root of a built clone without the change> applications/test/leiaTestContactAngle/droplet_gate.sbatch
# 1. identity: a bubble case without a contact line on 4 ranks, binaries of OLD and of this clone, equal to the last digit.
# 2. ranks: the cap of 50 degrees at rest, 30 cells for the box, in serial and on 4 ranks.
ROOT=${SLURM_SUBMIT_DIR:?}; cd "$ROOT" || exit 1; : "${OLD:?}"
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export LEIA_BLASTAMR_DIR="${LEIA_BLASTAMR_DIR:-$HOME/OpenFOAM/blastAMR-v2606-fix}"
PY=$(sed -n '1s/^#!//p' "$HOME/.local/bin/snakemake"); SOLVER=leiaSemiLagrangianLevelSetTwoPhaseFoam
W=$ROOT/runs/gnbc-droplet-$SLURM_JOB_ID; mkdir -p "$W"
echo "new $(git rev-parse --short HEAD), old $(git -C "$OLD" rev-parse --short HEAD)"

run()   # directory, clone, study, ranks, alpha field, the rest: TOKEN=value
{
    local d=$W/$1 clone=$2 study=$3 np=$4 alpha=$5; shift 5
    local set=(); local t; for t in "$@"; do set+=(--set "$t"); done
    "$PY" workflow/scripts/render_study.py --config "config/$study.yaml" --out "$d" --np "$np" "${set[@]}" > "$d.render" 2>&1 || { tail -5 "$d.render"; return; }
    (
        source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . "$clone/etc/leia-env.sh" || exit 1
        cd "$d"/*_00000 || exit 1
        { cp -r 0.org 0; blockMesh && leiaSetFields -alphaName "$alpha" && leiaSetTimeStep; } > log.pre 2>&1 || { echo "$d: set-up failed"; tail -15 log.pre; exit 1; }
        PAR=; [ "$np" = 1 ] || { PAR=-parallel; decomposePar > log.decomposePar 2>&1 || tail -15 log.decomposePar; }
        SECONDS=0; mpirun -np "$np" --bind-to none $SOLVER $PAR > log 2>&1
        echo "$(basename "$d"): rc $?, ${SECONDS} s, $("$ROOT/workflow/scripts/foam_log_state.sh" log), $(command -v $SOLVER)"
    )
}
B="slAmr/p2BubbleEo25N48"
run identityOld "$OLD"  $B 4 alpha.gas N_CELLS=32 END_TIME=0.2
run identityNew "$ROOT" $B 4 alpha.gas N_CELLS=32 END_TIME=0.2
C="contactAngle/rest50N60"
run capSerial "$ROOT" $C 1 alpha.water N_CELLS=30 END_TIME=0.002 &
run capRanks  "$ROOT" $C 4 alpha.water N_CELLS=30 END_TIME=0.002 &
run capToday  "$ROOT" $C 4 alpha.water N_CELLS=30 END_TIME=0.002 VE_TRACE_LOCATOR=gradientLineStiffExact &
wait
# 3. ranks, moving: the half sphere that spreads to 50 degrees. At rest the velocity is round-off and its relative difference says nothing.
M="contactAngle/spread50N60"
run spreadSerial "$ROOT" $M 1 alpha.water N_CELLS=30 END_TIME=0.002 &
run spreadRanks  "$ROOT" $M 4 alpha.water N_CELLS=30 END_TIME=0.002 &
run spreadToday  "$ROOT" $M 4 alpha.water N_CELLS=30 END_TIME=0.002 VE_TRACE_LOCATOR=gradientLineStiffExact &
wait
csv() { echo "$W/$1"/*_00000/$2.csv; }
echo "--- identity"; "$PY" workflow/scripts/compare_metrics_csv.py "$(csv identityOld $SOLVER)" "$(csv identityNew $SOLVER)" --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME | tail -4
echo "--- serial against 4 ranks"
for k in cap spread; do for f in $SOLVER dropletOnWall; do echo "$k $f"; "$PY" workflow/scripts/compare_metrics_csv.py "$(csv ${k}Serial $f)" "$(csv ${k}Ranks $f)" --tol 1e-6 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME | tail -6; done; done
for c in capRanks capToday spreadRanks spreadToday; do echo "--- $c"; f=$(csv $c dropletOnWall); head -2 "$f"; tail -1 "$f"; grep -E '^closestPointTrace: [0-9]|^forceConjugate|^contactRegion' "$W/$c"/*_00000/log | tail -3; done
rm -rf "$W"/*/*_00000/processor*
