#!/bin/bash
#SBATCH -J ppv4-once
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --exclusive
#SBATCH --constraint=i02
#SBATCH --mem-per-cpu=3500
#SBATCH -t 00:30:00
#SBATCH -o ppv4-once.%x.%j.out
# STATUS 11.49 item 92: the same prepared case with the solver of two trees, one after the other on one node.
#   sbatch -J ppv4-once-<mesh> --export=ALL,OLD=<tree before>,NEW=<tree with the change>,MESH=<Uni|Amr> search_once_gate.sbatch
# CASE=<prepared case>, SOLVER=<name>, NP=<ranks>: any other solver and case (the Eulerian solver, item 102).
# NEWTON=1 adds a third run: the new tree with the locator interfaceCellQuadricNewton (item 93).
# CASES: the tree that holds the prepared cases (default OLD). STUDY_PREFIX=ppv4ProfTrans: the translating droplet,
# where some of the 16 ranks have no cell of the interface (the deadlock of item 94).
# Read-out: the metrics CSV (tolerance 0) and the fields of the last time (bytes), then the clock.
S=${SOLVER:-leiaSemiLagrangianLevelSetTwoPhaseFoam}; NP=${NP:-16}; : "${OLD:?}" "${NEW:?}" "${MESH:?}"
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2 LEIA_BLASTAMR_DIR=$HOME/OpenFOAM/blastAMR-v2606-fix
SRC=${CASE:-$(ls -d "${CASES:-$OLD}"/studies/slAmr/${STUDY_PREFIX:-ppv4ProfOsc10}"$MESH"N80/*_00000)}
[ -e "$SRC/log.$S" ] && { echo "refuse: $SRC was solved"; exit 1; }
R=$NEW/studies/slAmr/onceGate${STUDY_PREFIX:-}; mkdir -p "$R"
run() (   # tree, name: a subshell, so that the two environments stay apart
    t=$1; n=$2; set --   # the bashrc of OpenFOAM reads the positional arguments
    cd "$t" || exit 1
    source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . ./etc/leia-env.sh || exit 1
    [ -e "$R/$n" ] && { echo "refuse: $R/$n exists"; exit 1; }
    cp -r "$SRC" "$R/$n" && cd "$R/$n" || exit 1
    if [ "${n%Newton}" != "$n" ]; then
        sed -i -E 's/\binterfaceCellQuadric;/interfaceCellQuadricNewton;/' system/fvSolution
        echo "$n: $(grep -c interfaceCellQuadricNewton system/fvSolution) locator entries changed"
    fi
    echo "$n solver $(command -v $S)"
    srun --ntasks=$NP --overlap --cpu-bind=none --kill-on-bad-exit=1 $S -parallel > log.$S 2>&1
    echo "$n rc=$? $(bash "$t/workflow/scripts/foam_log_state.sh" log.$S) $(grep ClockTime log.$S | tail -1)"
    echo "$n searches: $(grep -c '^closestPointTrace: .*sweeps' log.$S), reused: $(grep -c 'points of the last search reused' log.$S)"
)
hostname; run "$OLD" "${MESH}Old"; run "$NEW" "${MESH}New"
[ "${NEWTON:-0}" = 1 ] && run "$NEW" "${MESH}Newton"
cd "$R" || exit 1
python3 "$NEW/workflow/scripts/compare_metrics_csv.py" "${MESH}Old/$S.csv" "${MESH}New/$S.csv" --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME | tail -3
T=$(ls "${MESH}Old/processor0" | grep -E '^[0-9]' | sort -g | tail -1); n=0; d=0
while read -r f; do n=$((n+1)); cmp -s "${MESH}Old/$f" "${MESH}New/$f" || { d=$((d+1)); [ $d -le 5 ] && echo "DIFFERS $f"; }
done < <(cd "${MESH}Old" && find processor*/"$T" -type f -not -path '*/uniform/*')
echo "fields at t=$T: $n files, $d differ"
[ "${NEWTON:-0}" = 1 ] && { echo "Newton against new:"
python3 "$NEW/workflow/scripts/compare_metrics_csv.py" "${MESH}New/$S.csv" "${MESH}Newton/$S.csv" --tol 1e-4 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME; }
echo "ONCE_GATE_DONE $MESH"
