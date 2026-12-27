#!/bin/bash
# THE EQUAL-VISCOSITY DROPLET, item 47 (2026-12-19, STATUS 11.49; supervisor: "Yes" to "pre-register and run this
# equal-mu case at N = 80 (mu = mu_air in both phases, water nu set to 1.82e-8 m^2/s), with our per-cell delivery,
# our parallel surface and interFlow side by side").
#
# A level-set arm: a copy of a rendered uniform N = 80 oscillating-droplet case (constant with the mesh, system,
# 0.org, case_params.json), the water kinematic viscosity set to NU_WATER (unchanged if NU_WATER is "-"), 0 from 0.org
# plus leiaSetFields -alphaName alpha.water (as the workflow does), decomposed on NP ranks, the coupled solver run to
# 25 ms. With NU_WATER = 1.8240e-08 the water dynamic viscosity is 998.2 x 1.8240e-8 = 1.8207e-5 Pa s, equal to the
# air (1.19 x 1.53e-5 = 1.8207e-5 Pa s): no viscosity jump at the interface, the density ratio unchanged.
#
# PRE-REGISTERED READ-OUT (2026-12-19, before the runs; the arms of item 47; the interFlow arm is
# run_interflow_oscillation.sh with the same NU_WATER):
#   Q1 (control) the parallel surface with the real viscosities on 8 ranks reproduces qvDropOscN80QuadPS (16 ranks)
#      within 1 % in the damping rate (the per-cell pair 8 and 16 ranks agrees to 1e-5).
#   Q2 the per-cell delivery with equal viscosities damps at 15 1/s or more (the over-damping does not need a
#      viscosity jump). FALSIFIED if 8 1/s or less: the discretization of the viscosity jump is then implicated.
#   Q3 interFlow with equal viscosities damps at most half of the per-cell rate with equal viscosities.
#   Reported without a prediction: the parallel surface with equal viscosities, the periods, the volume errors. The
#   physical damping is not known in closed form: the water part of Lamb's rate is 5 nu/R^2 = 0.09 1/s; the air part
#   needs the two-fluid theory (Miller and Scriven 1968; Prosperetti 1980) and is not derived here.
#
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced:
#   bash workflow/scripts/run_equal_mu_levelset.sh <source case dir> <out dir> <np> <nu water | ->
set -u
SRC=$1; D=$2; NP=$3; NUW=$4
ROOT=$(pwd)
rm -rf "$D"; mkdir -p "$D"
cp -r "$SRC/constant" "$SRC/system" "$SRC/0.org" "$SRC/case_params.json" "$D/"
cd "$D" || exit 1
foamDictionary -entry numberOfSubdomains -set "$NP" system/decomposeParDict > /dev/null
if [ "$NUW" != "-" ]; then
    foamDictionary -entry water.nu -set "$NUW" constant/transportProperties > /dev/null
fi
echo "water nu: $(foamDictionary -entry water.nu -value constant/transportProperties)"
# item 49 (2026-12-19): optional switches for a static-mesh copy of qvDropOscN80CellRec. CURV_EXT sets the curvature
# delivery, FACE_CURV_SRC the face-curvature source of the surface-tension force; the advection recorder is always off.
if [ -n "${CURV_EXT:-}" ]; then
    foamDictionary -entry levelSet.curvatureExtension.type -set "$CURV_EXT" system/fvSolution > /dev/null
fi
if [ -n "${GEOM_FIT:-}" ]; then   # item 67: the geometry fit (a second reconstruction for the curvature queries)
    foamDictionary -entry levelSet.geometryFit.type -set "$GEOM_FIT" system/fvSolution > /dev/null
    [ "${GEOM_FIT_PERCELL:-0}" = 1 ] && foamDictionary -entry levelSet.geometryFit.perCellCurvature -set true system/fvSolution > /dev/null
    echo "geometry fit: $(foamDictionary -entry levelSet.geometryFit.type -value system/fvSolution) $(foamDictionary -entry levelSet.geometryFit.perCellCurvature -value system/fvSolution 2>/dev/null | sed 's/^/perCellCurvature /')"
fi
if [ -n "${VEL_EXT:-}" ]; then    # item 72: the velocity extension of the trace, and its strategies
    foamDictionary -entry levelSet.velocityExtension.type -set "$VEL_EXT" system/fvSolution > /dev/null
    for k in LOCATOR SAMPLER PROJECTION; do
        v=$(eval echo "\${VEL_EXT_$k:-}"); key=trace$(echo ${k:0:1})$(echo ${k:1} | tr 'A-Z' 'a-z')
        [ -n "$v" ] && foamDictionary -entry levelSet.velocityExtension.$key -set "{ type $v; }" system/fvSolution > /dev/null
    done
    echo "velocity extension: $(foamDictionary -entry levelSet.velocityExtension -value system/fvSolution | tr -s ' \n' ' ')"
fi
if [ -n "${P_FACE_COEFF:-}" ]; then  # item 76: the model of the family pressureFaceCoefficient
    foamDictionary -entry levelSet.pressureFaceCoefficient -set "{ type $P_FACE_COEFF; }" system/fvSolution > /dev/null
    echo "pressureFaceCoefficient: $(foamDictionary -entry levelSet.pressureFaceCoefficient.type -value system/fvSolution)"
fi
if [ -n "${ST_TYPE:-}" ]; then      # item 84: the surface tension model (constantCurvatureSurfaceTension: the force-balance oracle)
    foamDictionary -entry levelSet.surfaceTensionForce.type -set "$ST_TYPE" system/fvSolution > /dev/null
    foamDictionary -entry levelSet.surfaceTensionForce.curvature -set 2000 system/fvSolution > /dev/null
    echo "surfaceTensionForce: $(foamDictionary -entry levelSet.surfaceTensionForce.type -value system/fvSolution)"
fi
if [ "${ADDED_MASS:-0}" = 1 ]; then  # item 85: the momentum of the mass that the density bound adds (fvOption addedMassMomentum)
    foamDictionary -entry addedMassMomentum -set "{ type addedMassMomentum; fields (U); rhoPhi rhoPhi; }" system/fvOptions > /dev/null
    echo "fvOption: $(foamDictionary -entry addedMassMomentum.type -value system/fvOptions)"
fi
for kv in ${PIMPLE_SET:-}; do      # item 84: PIMPLE entries as "nCorrectors=6 momentumPredictor=no" (a diagnostic)
    foamDictionary -entry PIMPLE.${kv%%=*} -set "${kv#*=}" system/fvSolution > /dev/null; echo "PIMPLE ${kv%%=*}: $(foamDictionary -entry PIMPLE.${kv%%=*} -value system/fvSolution)"
done
if [ -n "${BOUND_RHO:-}" ]; then    # item 84: the clip of the auxiliary density
    foamDictionary -entry levelSet.massFlux.boundRho -set "$BOUND_RHO" system/fvSolution > /dev/null; echo "boundRho: $(foamDictionary -entry levelSet.massFlux.boundRho -value system/fvSolution)"
fi
if [ -n "${RAUF_SCHEME:-}" ]; then  # item 75: the interpolation of 1/A to the faces in the pressure equation
    foamDictionary -entry interpolationSchemes -set "{ default linear; interpolate((1|A(U))) $RAUF_SCHEME; interpolate(rAU) $RAUF_SCHEME; }" system/fvSchemes > /dev/null
    echo "interpolationSchemes: $(foamDictionary -entry interpolationSchemes -value system/fvSchemes | tr -s ' \n' ' ')"
fi
if [ -n "${SL_SOURCE:-}" ]; then  # item 67: the source model of the semi-Lagrangian step
    foamDictionary -entry levelSet.semiLagrangian.source -set "{ type $SL_SOURCE; }" system/fvSolution > /dev/null
    echo "SL source: $(foamDictionary -entry levelSet.semiLagrangian.source.type -value system/fvSolution)"
fi
if [ -n "${FACE_CURV_SRC:-}" ]; then
    for e in levelSet.surfaceTensionForce.faceCurvatureSource surfaceTensionForce.faceCurvatureSource; do
        foamDictionary -entry $e -value system/fvSolution > /dev/null 2>&1 && \
            foamDictionary -entry $e -set "$FACE_CURV_SRC" system/fvSolution > /dev/null
    done
fi
# item 72 (2026-12-25): VEL_EXT sets levelSet.velocityExtension.type (closestPointTrace: the trace velocity of every
# advect call at the interface point of each band cell); VEL_EXT_LOCATOR, VEL_EXT_SAMPLER, VEL_EXT_PROJECTION set
# the types of its three strategy families (keys traceLocator, traceSampler, traceProjection; defaults
# interfaceCellQuadric, cellPoint, normalSpeed).
# item 76 (2026-12-26): P_FACE_COEFF sets levelSet.pressureFaceCoefficient.type (meanDensity: the face coefficient
# of the pressure equation from the mean of A, with the cell velocity that belongs to it; the form of Basilisk).
# item 75 (2026-12-26): RAUF_SCHEME sets the interpolation scheme of 1/A(U) to the faces (fvSchemes,
# interpolate((1|A(U)))); harmonic gives the face mobility of the arithmetic mean of A, linear is the default.
# item 68 (2026-12-25): RECORD=1 keeps the advection recorder on (the trace velocities of every step, for
# leiaReplaySLAdvection); the default switches it off.
foamDictionary -entry levelSet.recordAdvection -value system/fvSolution > /dev/null 2>&1 && \
    foamDictionary -entry levelSet.recordAdvection -set false system/fvSolution > /dev/null
[ "${RECORD:-0}" = 1 ] && foamDictionary -entry levelSet.recordAdvection -set true system/fvSolution > /dev/null
# item 51 (2026-12-20): VISC_FACE sets the face viscosity model (levelSet.massFlux.viscosityFaceModel).
if [ -n "${VISC_FACE:-}" ]; then
    foamDictionary -entry levelSet.massFlux.viscosityFaceModel -set "$VISC_FACE" system/fvSolution > /dev/null
fi
echo "face viscosity model: $(foamDictionary -entry levelSet.massFlux.viscosityFaceModel -value system/fvSolution 2>/dev/null)"
# item 58 (2026-12-22): SL_RECON sets the reconstruction of the semi-Lagrangian transport.
if [ -n "${SL_RECON:-}" ]; then
    foamDictionary -entry levelSet.semiLagrangian.reconstruction -set "$SL_RECON" system/fvSolution > /dev/null
fi
echo "SL reconstruction: $(foamDictionary -entry levelSet.semiLagrangian.reconstruction -value system/fvSolution 2>/dev/null)"
# item 54 (2026-12-21): END_TIME shortens the run (a control of a new tree against a finished run).
if [ -n "${AXES:-}" ]; then      # item 65: the semi-axes of the initial ellipsoid, "(0.001 0.001 0.001)" = the sphere at rest
    sed -i "s/^\(\s*axes\s*\).*;/\1${AXES};/" system/fvSolution
    echo "axes: $(grep -m1 -E '^\s*axes\s' system/fvSolution | tr -s ' ')"
fi
if [ -n "${END_TIME:-}" ]; then
    foamDictionary -entry endTime -set "$END_TIME" system/controlDict > /dev/null
fi
# item 68 (2026-12-25): DT_DIV = k divides the fixed time step by k; the field output stays at the same times
# (every 20 k steps).
if [ -n "${DT_DIV:-}" ]; then
    dt0=$(foamDictionary -entry deltaT -value system/controlDict)
    foamDictionary -entry deltaT -set "$(python3 -c "print(repr($dt0/$DT_DIV))")" system/controlDict > /dev/null
    echo "deltaT: $dt0 -> $(foamDictionary -entry deltaT -value system/controlDict)"
fi
echo "curvature extension: $(foamDictionary -entry levelSet.curvatureExtension.type -value system/fvSolution 2>/dev/null); face curvature source: $(foamDictionary -entry levelSet.surfaceTensionForce.faceCurvatureSource -value system/fvSolution 2>/dev/null); recordAdvection: $(foamDictionary -entry levelSet.recordAdvection -value system/fvSolution 2>/dev/null)"
# item 50 (2026-12-20): the wall arms. U_WALL sets the velocity condition of every wall patch (0.org/U, in place of
# noSlip). BOX_CELLS = n rebuilds the base mesh as a cube of n base cells per edge with the SAME base cell size, and
# shifts it so that the droplet centre and the base cells around the droplet stay where they are (the dictionaries
# that name the centre are unchanged).
if [ -n "${U_WALL:-}" ]; then
    sed -i "s/^\(\s*type\s*\)noSlip;/\1${U_WALL};/" 0.org/U
fi
echo "U wall types: $(sed -n '/boundaryField/,$p' 0.org/U | grep -w type | tr -s ' ' | tr '\n' ' ')"
if [ -n "${BOX_CELLS:-}" ]; then
    n0=$(sed -n 's/^n_cells\s*\([0-9]*\);.*/\1/p' system/blockMeshDict)
    L0=$(sed -n 's/^domain\s*\([0-9.eE+-]*\);.*/\1/p' system/blockMeshDict)
    L=$(python3 -c "print(repr($L0*$BOX_CELLS/$n0))"); SH=$(python3 -c "print(repr(-($L0*$BOX_CELLS/$n0-$L0)/2))")
    sed -i "s/^n_cells\s*[0-9]*;/n_cells $BOX_CELLS;/; s/^domain\s*[0-9.eE+-]*;/domain  $L;/" system/blockMeshDict
    blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
    transformPoints -translate "($SH $SH $SH)" > log.transformPoints 2>&1 || { echo "transformPoints failed"; exit 1; }
    checkMesh > log.checkMesh 2>&1
    echo "box: base cells $n0 -> $BOX_CELLS, edge $L0 -> $L m, shift $SH m; $(grep -m1 'cells:' log.checkMesh | tr -s ' '); $(grep 'bounding box' log.checkMesh | tr -s ' ')"
fi
# item 83 (2026-12-27): MESH_N rebuilds the uniform mesh with MESH_N cells per edge in the same box; the fixed time step follows
# the capillary law dt ~ h^1.5 of the source case.
if [ -n "${MESH_N:-}" ]; then
    n0=$(sed -n 's/^n_cells\s*\([0-9]*\);.*/\1/p' system/blockMeshDict); dt0=$(foamDictionary -entry deltaT -value system/controlDict)
    sed -i "s/^n_cells\s*[0-9]*;/n_cells $MESH_N;/" system/blockMeshDict
    foamDictionary -entry deltaT -set "$(python3 -c "print(repr($dt0*($n0/$MESH_N)**1.5))")" system/controlDict > /dev/null
    blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
    checkMesh > log.checkMesh 2>&1
    echo "mesh: $n0 -> $MESH_N cells per edge, deltaT $dt0 -> $(foamDictionary -entry deltaT -value system/controlDict); $(grep -m1 'cells:' log.checkMesh | tr -s ' ')"
fi
rm -rf 0; cp -r 0.org 0
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1 || { echo "leiaSetFields failed"; exit 1; }
if [ -n "${SEED_PSI:-}" ]; then   # item 78: a small seed on psi, "gauge 1e-3" or "wrinkle 1e-3" (the solver recomputes alpha)
    python3 "$ROOT/workflow/scripts/seed_psi.py" . $SEED_PSI || { echo "seed_psi failed"; exit 1; }
fi
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
if [ "${KE_FIELDS:-0}" = 1 ]; then    # item 49: the fields of leiaKineticEnergyBudget every 20 steps (KE_EXTRA: more fields, item 50)
    foamDictionary -entry functions -value system/controlDict > /dev/null 2>&1 || \
        foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
    foamDictionary -entry functions.keFields -set "{ type writeObjects; libs (utilityFunctionObjects); objects (U p_rgh alpha.water phi rhoPhi rho kappaStableFootFace muf ${KE_EXTRA:-}); writeOption anyWrite; writeControl timeStep; writeInterval $((20*${DT_DIV:-1})); }" system/controlDict > /dev/null
fi
mpirun --bind-to none -np "$NP" leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel \
    > log.leiaSemiLagrangianLevelSetTwoPhaseFoam 2>&1
echo "solver rc=$?"
bash "$ROOT/workflow/scripts/foam_log_state.sh" log.leiaSemiLagrangianLevelSetTwoPhaseFoam
[ "${KE_FIELDS:-0}" = 1 ] || rm -rf processor*
