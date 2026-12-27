#!/bin/bash
# ONE RUN OF THE THREE-SOLVER DROPLET COMPARISON (STATUS.md 11.49 item 88). Runs INSIDE the image
# solver-comparison.sif, from the root of a built leia tree; launch.sh next to it starts the image.
#
#   run_case.sh <arm> <case> <N> <box edge, m> <out dir> [<steps of a timing segment>]
#
# case: stat | trans | osc5 | osc10 (cases/basilisk/droplet3D/droplet3D.c describes them; 25 ms, trans 20 ms).
# arm:
#   slb  SLLS baseline: the method settings of the rendered case qvDropOscN80CellRec (CMP_SOURCE)
#   slf  SLLS final setup of items 86 and 87 (velocity extension with the flux balance and the full vector, Hessian
#        at the interface point, meanDensity, addedMassMomentum)
#   ifh  interFlow, isoAdvector with plicRDF, height function; schemes, PIMPLE loop and time step of item 49
#   slf1, slf2  slf with one and two outer iterations and the locator gradientLineExact (item 109; CMP_LOCATOR, CMP_LAYERS)
#   ifd  ifh with the RDF curvature (surfaceTensionForceModel RDF, with the fix of RDF.C at processor boundaries, launch.sh)
#   ifu  ifd without the fix
#   ifr  interFlow, the same advection and curvature, with the settings of the TwoPhaseFlow reference case as in
#        cases/interFlowDroplet3D (Euler, linear convection, one outer iteration, four pressure corrections) and
#        its own time-step control (maxCapillaryNum 1, the same capillary limit; maxCo 0.5)
#   bas  Basilisk centered.h, two-phase.h, tension.h; TOLERANCE 1e-4
#   basc bas with navier-stokes/conserving.h (momentum-conserving advection)
#   bast bas with TOLERANCE 1e-6
#   basd bas with the ladder time step as the upper limit
# CMP_CORES: the core of each rank. CMP_SNAP: the snapshot interval (default 1e-4 s); a segment writes none unless CMP_SEGSNAP sets its interval.
# The four problems differ in problem data only; every arm has one method setup for the four cases.
set -u
ARM=$1; CASE=$2; N=$3; L=$4; D=$5; SEG=${6:-0}
ROOT=$(pwd); SD=$ROOT/workflow/scripts/solver_comparison
NP=$(echo "$CMP_CORES" | tr ',' '\n' | wc -l)
TEND=0.025; [ "$CASE" = trans ] && TEND=0.02
TEND=${CMP_TEND:-$TEND}     # the long runs at rest (l*_*): 0.1 or 0.2
SNAP=${CMP_SNAP:-1e-4}; [ "$SEG" != 0 ] && SNAP=${CMP_SEGSNAP:-0}
# CMP_DT = capillary (default): the capillary limit of Basilisk's tension.h for every solver,
#   dt = sqrt(rho_m h^3/(pi sigma)), rho_m = (rho_w + rho_a)/2: 3.0373e-5 s at h = 75 um (supervisor, 2026-12-27).
# CMP_DT = ladder: the fixed step of the level-set ladder, 7.05443e-6 s at h = 75 um, dt ~ h^1.5 (the first set).
LADDER=$(python3 -c "print('%.9g' % (7.05443e-6*(($L/$N)/7.5e-5)**1.5))")
DT=$LADDER
[ "${CMP_DT:-capillary}" = capillary ] && \
    DT=$(python3 -c "print('%.9g' % (((998.2 + 1.19)/2*($L/$N)**3/(3.141592653589793*0.07274))**0.5))")
# CMP_DTFRAC multiplies the step (the scan and the x* runs of interFlow); CMP_STF replaces interFlow's curvature model (the scan only).
FRAC=${CMP_DTFRAC:-1}; [ "$FRAC" != 1 ] && DT=$(python3 -c "print('%.9g' % ($DT*$FRAC))")
rm -rf "$D"; mkdir -p "$D"
timed() {  # the wall clock of the whole mpirun, the same measure for every solver
    local t0 t1; uptime > load.txt
    t0=$(date +%s.%N); mpirun --bind-to none -np "$NP" sh "$SD/pin_rank.sh" "$@"; local rc=$?; t1=$(date +%s.%N)
    uptime >> load.txt
    python3 -c "print('arm=$ARM case=$CASE N=$N L=$L ranks=$NP cores=$CMP_CORES segment=$SEG rc=$rc dt=$DT law=${CMP_DT:-capillary} wall=%.3f' % ($t1-$t0))" | tee wall.txt
}
case $ARM in bas*)
    FL=""; TOL=1e-4; DTM=0
    [ $ARM = basc ] && FL="-DCONSERVING=1"
    [ $ARM = bast ] && TOL=1e-6
    [ $ARM = basd ] && DTM=$LADDER
    cp "$ROOT/cases/basilisk/droplet3D/droplet3D.c" "$D/"; cd "$D" || exit 1
    CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -disable-dimensions -O3 $FL droplet3D.c -o droplet3D -lm > log.qcc 2>&1 || { cat log.qcc; exit 1; }
    timed ./droplet3D $CASE $L $N $TEND $TOL $DTM $SNAP $([ "$SEG" != 0 ] && echo $SEG) > log.basilisk 2>&1
    tail -2 log.basilisk; exit 0;;
esac
SRC=${CMP_SOURCE:-/leia/leia-amr-rp/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_00000}
cp -r "$SRC/system" "$SRC/0.org" "$D/"; mkdir "$D/constant"
cp "$SRC"/constant/{g,transportProperties,turbulenceProperties} "$D/constant/"
cp "$SRC/constant/dynamicMeshDict.staticMesh" "$D/constant/dynamicMeshDict"
cd "$D" || exit 1
set_() { foamDictionary -entry "$1" -set "$2" "$3" > /dev/null || { echo "foamDictionary failed: $1"; exit 1; }; }
S=system/fvSolution
# --- problem data
AX=0.001; XC=$(python3 -c "print(repr($L/2))"); YC=$XC
case $CASE in osc5) AX=0.00105;; osc10) AX=0.0011;; trans) XC=$(python3 -c "print(repr(1.875e-3*$L/4.8e-3))");; esac
AY=$(python3 -c "print('%.12g' % (1e-9/$AX)**0.5)")
sed -i "s/^n_cells .*;/n_cells $N;/; s/^domain .*;/domain $L;/" system/blockMeshDict
set_ levelSet.implicitSurface "{ type signedDistanceEllipsoid; center ($XC $YC $YC); axes ($AX $AY $AY); radius 0.001; }" $S
sed -i 's/^\(\s*type\s*\)noSlip;/\1slip;/' 0.org/U
if [ $CASE = trans ]; then
    python3 "$SD/translating_patches.py" .
    set_ levelSet.dropletReferenceVelocity "(0.05 0 0)" $S
fi
set_ numberOfSubdomains $NP system/decomposeParDict
END=$TEND; [ "$SEG" != 0 ] && END=$(python3 -c "print('%.12g' % ($DT*$SEG))")
cat > system/controlDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     solverComparison;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         $END;
deltaT          $DT;
writeControl    runTime;
writeInterval   1;
purgeWrite      0;
writeFormat     binary;
writePrecision  12;
writeCompression off;
timeFormat      general;
timePrecision   10;
runTimeModifiable no;
adjustTimeStep  no;
maxCo           0.5;
maxAlphaCo      0.5;
maxCapillaryNum $FRAC;
maxDeltaT       1;
functions {}
EOF
[ "$SNAP" != 0 ] && set_ functions.snap "{ type writeObjects; libs (utilityFunctionObjects); objects (U p_rgh alpha.water); writeOption anyWrite; writeControl runTime; writeInterval $SNAP; }" system/controlDict
# --- method
if [ "${ARM#slf}" != "$ARM" ]; then
    set_ levelSet.velocityExtension.type closestPointTrace $S
    LOC=interfaceCellQuadric; LAY=10
    [ $ARM != slf ] && { LOC=${CMP_LOCATOR:-gradientLineExact}; LAY=${CMP_LAYERS:-1000}; set_ PIMPLE.nOuterCorrectors ${ARM#slf} $S; }
    set_ levelSet.velocityExtension.traceLocator "{ type $LOC; layers $LAY; }" $S
    set_ levelSet.velocityExtension.traceSampler "{ type fluxBalance; }" $S
    set_ levelSet.velocityExtension.traceProjection "{ type fullVector; }" $S
    set_ levelSet.geometryFit.type cubicLatticeHessianConvex $S
    set_ levelSet.pressureFaceCoefficient "{ type meanDensity; }" $S
    set_ addedMassMomentum "{ type addedMassMomentum; fields (U); rhoPhi rhoPhi; }" system/fvOptions
fi
set_ levelSet.recordAdvection false $S
blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
cp -r 0.org 0
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1 || { echo "leiaSetFields failed"; exit 1; }
EXE=leiaSemiLagrangianLevelSetTwoPhaseFoam
if [ "${ARM#if}" != "$ARM" ]; then
    EXE=interFlow
    rm -f system/fvOptions                      # the level-set fvOption is unknown to interFlow
    cp $S system/fvSolution.levelSet
    bash "$SD/interflow_dicts.sh" $ARM
    case $ARM in ifd|ifu) CMP_STF=RDF;; esac
    [ -n "${CMP_STF:-}" ] && set_ surfaceForces.surfaceTensionForceModel $CMP_STF constant/transportProperties
fi
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
timed $EXE -parallel > log.$EXE 2>&1
if [ $EXE = interFlow ]; then     # which build ran, and which curvature model it selected
    X=$(command -v interFlow); { sha256sum $X; ldd $X | awk '/libVoF|libsurfaceForces/{print $3}' | xargs sha256sum; grep -i "Selecting.*surfaceTension\|heightFunction\|RDF" log.$EXE | sort | uniq -c | head -5; } > build.txt 2>&1
fi
bash "$ROOT/workflow/scripts/foam_log_state.sh" log.$EXE
cat wall.txt
