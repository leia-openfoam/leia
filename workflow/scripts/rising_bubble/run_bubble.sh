#!/bin/bash
# ONE RUN OF THE RISING BUBBLE (STATUS.md 11.49 item 90). Runs INSIDE the image solver-comparison.sif, from the root of a
# built leia tree with etc/leia-env.sh sourced; launch_bubble.sh starts the image on the host.
#
#   run_bubble.sh <arm> <case> <N> <out dir> [<end time>]
#
# case  A | B        3D cases (config/risingBubble/caseA3D.yaml, caseB3D.yaml)
#       2D1 | 2D2    2D cases (case1_2D.yaml, case2_2D.yaml)
#       <case>rest   the same case without gravity: the bubble at rest (sign and size of the pressure jump, false velocity)
#       <case>flat   gravity, no surface tension, a FLAT interface at y = 1 with the liquid below: the hydrostatic state
# arm   slls         the final setup (item 87)            sllslu   DIAGNOSTIC: linearUpwind momentum convection
#       ifhf         interFlow, height function, numerics of the published runs (Crank-Nicolson 0.9, limitedLinearV)
#       ifhfm        CONTROL: ifhf with our momentum schemes (backward, upwind)
#       ifrdf        interFlow, RDF curvature, numerics of the published runs, our case files
#       bas          Basilisk: reduced gravity, TOLERANCE 1e-4, its own time step; case 2/B with FILTERED 1 as in rising.c
#       basc         bas with navier-stokes/conserving.h
#       basb         CONTROL: gravity as a body force (the default form of rising.c)
#       bast         CONTROL: TOLERANCE 1e-6       basd   CONTROL: the time step of slls as the upper limit
# BUBBLE_CORES: the core of each rank (comma list). SNAP: the interval of the field output of Basilisk (default 0.1, the
# value of system/bubbleFunctions). BUBBLE_SET: tokens of a diagnostic run, "TOKEN=value TOKEN=value" (its name says so).
set -u
ARM=$1; CASE=$2; N=$3; D=$4; TEND=${5:-}
ROOT=$(pwd); NP=$(echo "$BUBBLE_CORES" | tr ',' '\n' | wc -l)
MODE=run; C=$CASE
case $CASE in *rest) MODE=rest; C=${CASE%rest};; *flat) MODE=flat; C=${CASE%flat};; esac
case $C in A) CFG=caseA3D; DIM=3;; B) CFG=caseB3D; DIM=3;; 2D1) CFG=case1_2D; DIM=2;; 2D2) CFG=case2_2D; DIM=2;; *) echo "case?"; exit 1;; esac
[ -e "$D" ] && { echo "$D exists: rename it first"; exit 1; }
mkdir -p "$D"
timed() {  # the wall clock of the whole mpirun, one rank per core of BUBBLE_CORES
    local t0 t1 rc; uptime > load.txt
    t0=$(date +%s.%N)
    mpirun --bind-to none -np "$NP" sh -c 'exec taskset -c "$(echo "$BUBBLE_CORES" | cut -d, -f$((OMPI_COMM_WORLD_LOCAL_RANK + 1)))" "$@"' sh "$@"
    rc=$?; t1=$(date +%s.%N); uptime >> load.txt
    python3 -c "print('arm=$ARM case=$CASE N=$N ranks=$NP cores=$BUBBLE_CORES rc=$rc wall=%.3f' % ($t1-$t0))" > wall.txt
}
record() { echo "{\"arm\": \"$ARM\", \"case\": \"$CASE\", \"N\": $N, \"dims\": $DIM, \"solver\": \"$1\", \"ranks\": $NP}" > run.json; }
val() { python3 -c "
import json;print(json.load(open('$1/case_params.json'))['tokens']['$2'])"; }
SET=(--set "N_CELLS=$N")
[ $MODE = rest ] && SET+=(--set GRAVITY_Y=0)
[ $MODE = flat ] && SET+=(--set SIGMA=0)
for t in ${BUBBLE_SET:-}; do SET+=(--set "$t"); done
[ -n "$TEND" ] && SET+=(--set "END_TIME=$TEND")
case $ARM in
bas*)
    # the problem data come from the rendered level-set case, so that no number is typed twice
    python3 workflow/scripts/render_study.py --config config/risingBubble/$CFG.yaml --out "$D/data" --np $NP "${SET[@]}" > /dev/null || exit 1
    R=$(ls -d "$D"/data/*_00000)
    [ $MODE = flat ] && { echo "no flat state in the Basilisk case"; exit 1; }
    FL="-DREDUCED=1"; TOL=1e-4; DTM=0
    [ $DIM = 3 ] && FL="$FL -DTHREED=1"
    case $C in B|2D2) FL="$FL -DFILTERED=1"; NC=2;; *) NC=1;; esac
    case $ARM in basc) FL="$FL -DCONSERVING=1";; basb) FL=${FL/-DREDUCED=1/};; bast) TOL=1e-6;;
        basd) DTM=$(foamDictionary -entry deltaT -value "$R/system/controlDict");; esac
    SW=$(val "$R" SIDE_WALLS | tr 'A-Z' 'a-z'); TE=$(val "$R" END_TIME); G=$(python3 -c "print(-1*float('$(val "$R" GRAVITY_Y)'))")
    cp cases/basilisk/risingBubble/risingBubble.c "$D/"; cd "$D" || exit 1
    record basilisk
    CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -disable-dimensions -O3 $FL risingBubble.c -o risingBubble -lm > log.qcc 2>&1 || { cat log.qcc; exit 1; }
    echo "flags $FL; case $NC walls $SW TOLERANCE $TOL dt limit $DTM g $G end $TE" | tee setup.txt
    timed ./risingBubble $NC $SW $N $TE $TOL $DTM ${SNAP:-0.1} $G > log.basilisk 2>&1
    tail -1 log.basilisk; cat wall.txt; exit 0;;
sllslu) SET+=(--set "MOMENTUM_DIV_SCHEME=linearUpwind gradU");;
slls) ;;
ifhf) CFG=${CFG}_interFlow;;
ifhfm) CFG=${CFG}_interFlow; SET+=(--set IF_DDT_SCHEME=backward --set IF_DIV_SCHEME=upwind);;
ifrdf) CFG=${CFG}_interFlow; SET+=(--set STF_MODEL=RDF);;
*) echo "arm?"; exit 1;;
esac
rmdir "$D"
python3 workflow/scripts/render_study.py --config config/risingBubble/$CFG.yaml --out "$D.render" --np $NP "${SET[@]}" || exit 1
mv "$D".render/*_00000 "$D"; rmdir "$D.render"; cd "$D" || exit 1
EXE=leiaSemiLagrangianLevelSetTwoPhaseFoam; case $ARM in if*) EXE=interFlow;; esac
record openfoam
if [ $MODE = flat ]; then
    # psi < 0 (the first phase, the gas) ABOVE y = 1: the normal points into the liquid
    foamDictionary -entry levelSet.implicitSurface -set "{ type implicitPlane; position (0 1.003 0); normal (0 -1 0); center (0 1.003 0); radius 0.25; }" system/fvSolution > /dev/null
    foamDictionary -entry levelSet.profile.type -set signedDistance system/fvSolution > /dev/null
fi
blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
checkMesh > log.checkMesh 2>&1
echo "patches: $(foamDictionary -entry entry0 -keywords constant/polyMesh/boundary | tr '\n' ' ')"
cp -r 0.org 0
leiaSetFields -alphaName alpha.gas > log.leiaSetFields 2>&1 || { echo "leiaSetFields failed"; exit 1; }
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
timed $EXE -parallel > log.$EXE 2>&1
bash "$ROOT/workflow/scripts/foam_log_state.sh" log.$EXE
cat wall.txt
