#!/bin/bash
#SBATCH -J gnbc-transport
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem-per-cpu=3500
#SBATCH -t 02:00:00
#SBATCH -a 0-29
#SBATCH -o gnbc-transport.%A_%a.out
#SBATCH -e gnbc-transport.%A_%a.err
# Transport of a contact line by a prescribed velocity (STATUS 11.59 item 38, step 2; items 14 to 29: the velocity
# extension of the one configuration, as it is (today) and with lines that go on behind the wall (beyond), item 40). From the root of a built clone:
#   sbatch [--dependency=afterany:<gate job>] applications/test/leiaTestContactLineTransport/transport.sbatch
ROOT=${SLURM_SUBMIT_DIR:?}; cd "$ROOT" || exit 1
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export LEIA_BLASTAMR_DIR="${LEIA_BLASTAMR_DIR:-$HOME/OpenFOAM/blastAMR-v2606-fix}"
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. "$ROOT/etc/leia-env.sh" || exit 1
ls -la --time-style=full-iso "$FOAM_USER_APPBIN/leiaTestContactLineTransport" || exit 1
A=cubicLatticeWallTensorInteriorStart; B=${A}PointAcceleration; C=${B}BehindWall
CASES=("pamm 50 $A" "pamm 100 $A" "pamm 200 $A"
       "oscillating 32 $A" "oscillating 64 $A" "oscillating 128 $A" "oscillating 256 $A"
       "oscillating 32 $B" "oscillating 64 $B" "oscillating 128 $B" "oscillating 256 $B"
       "vortex 40 $A" "vortex 80 $A" "vortex 160 $A"
       "pamm 50 $A today" "pamm 100 $A today" "pamm 200 $A today"
       "vortex 40 $A today" "vortex 80 $A today" "vortex 160 $A today"
       "pamm 50 $A beyond" "pamm 100 $A beyond" "pamm 200 $A beyond"
       "vortex 40 $A beyond" "vortex 80 $A beyond" "vortex 160 $A beyond"
       "oscillating 32 $B beyond" "oscillating 64 $B beyond" "oscillating 128 $B beyond"
       "vortex 40 $A beyond 1"
       # item 42: 30 and 31 half and twice the time step, 32 to 34 wall points behind the wall, 35 to 38 an angle of 90 degrees
       "oscillating 32 $B beyond 16 0.14" "oscillating 32 $B beyond 16 0.56"
       "oscillating 32 $C beyond" "oscillating 64 $C beyond" "pamm 100 $C beyond"
       "oscillating90 32 $B none" "oscillating90 64 $B none" "oscillating90 32 $B beyond" "oscillating90 64 $B beyond")
NP=$SLURM_NTASKS; EXT=none
read -r FLOW N REC EXT1 NP1 CFL1 <<< "${CASES[$SLURM_ARRAY_TASK_ID]}"          # N cells per unit length
EXT=${EXT1:-$EXT}; NP=${NP1:-$NP}
case $EXT in
    none)   VE='type none;' ;;
    today)  LOC=gradientLineStiffExact ;;
    beyond) LOC=gradientLineStiffExactBeyondPatch ;;
esac
[ $EXT = none ] || VE="type movingClosestPointTrace; traceLocator { type $LOC; layers 1000; group machine; } traceSampler { type forceConjugate; } traceProjection { type fullVector; }"
OPEN='(0 4 7 3)(2 6 5 1)(4 5 6 7)'; WALLS=''; CFL=0.5
case $FLOW in
    pamm)        X0=-1.6; X1=0.6; Z=0.4; NX=$((N*22/10)); NZ=$((N*4/10)) ;;
    oscillating*) X0=-1; X1=1; Z=1; NX=$((2*N)); NZ=$N; CFL=0.28 ;;   # time step 0.2 h/c1, as in the paper
    vortex)      X0=0; X1=1; Z=1; NX=$N; NZ=$N; WALLS="walls { type wall; faces ($OPEN); }"; OPEN='' ;;
esac
CFL=${CFL1:-$CFL}
Y=$(python3 -c "print(repr(4/$N))")
d=runs/gnbc-transport-$SLURM_ARRAY_JOB_ID/$FLOW-$N-$(case $REC in $A) echo A;; $B) echo B;; *) echo C;; esac)-$EXT-np$NP-CFL$CFL; mkdir -p "$d/system" "$d/constant"; cd "$d" || exit 1
for f in blockMeshDict controlDict fvSchemes fvSolution decomposeParDict; do
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n' $f > system/$f; done
cat >> system/blockMeshDict <<DICT
scale 1;
vertices (($X0 0 0)($X1 0 0)($X1 $Y 0)($X0 $Y 0)($X0 0 $Z)($X1 0 $Z)($X1 $Y $Z)($X0 $Y $Z));
blocks (hex (0 1 2 3 4 5 6 7) ($NX 4 $NZ) simpleGrading (1 1 1));
boundary
(
    bottom { type wall; faces ((0 3 2 1)); }
    sides { type wall; faces ((1 5 4 0)(3 7 6 2)); }
    $([ -n "$OPEN" ] && echo "open { type patch; faces ($OPEN); }")
    $WALLS
);
DICT
echo 'application leiaTestContactLineTransport; startFrom startTime; startTime 0; stopAt endTime; endTime 10; deltaT 1e-3; writeControl timeStep; writeInterval 1000000000; runTimeModifiable no;' >> system/controlDict
echo 'ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }' >> system/fvSchemes
echo "solvers {} levelSet { semiLagrangian { scheme pointValue; reconstruction $REC; footIntegrator taylorCellGradient; stencil point; stencilBoundaryFaces inflowOnly; } narrowBand { type signChange; } phaseIndicator { type detrixheAslam; } velocityExtension { $VE } }" >> system/fvSolution
echo "numberOfSubdomains 16; method hierarchical; coeffs { n (8 1 2); }" >> system/decomposeParDict
blockMesh > log.blockMesh 2>&1 && { [ $NP = 1 ] || decomposePar > log.decomposePar 2>&1; } || { tail -20 log.blockMesh log.decomposePar; exit 1; }
SECONDS=0
PAR=-parallel; [ $NP = 1 ] && PAR=
mpirun -np $NP leiaTestContactLineTransport -flow "$FLOW" -CFL $CFL $PAR > log 2>&1; rc=$?
echo "$FLOW $N $REC $EXT rc=$rc, ${SECONDS} s on $NP ranks, commit $(git -C "$ROOT" rev-parse --short HEAD)"
grep -E '^reference|^flow|^RESULT|FAILED|FATAL' log; grep '^t ' log | awk 'NR % 5 == 0'
grep -E '^closestPointTrace: [0-9]|^forceConjugate' log | tail -2
rm -rf processor*
exit $rc
