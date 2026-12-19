#!/bin/bash
# THE interFlow CROSS-COMPARISON OF THE OSCILLATING DROPLET, item 46 (2026-12-19, STATUS 11.49; supervisor: "Run
# interFlow on the same case and cross-compare on the FE machine").
#
# The case is built from the rendered level-set case qvDropOscN80CellRec (uniform hexahedral blockMesh, 6 mm box,
# water drop R = 1 mm in air, sigma 0.07274, no gravity, the signedDistanceEllipsoid of axes 1.1, 0.9535, 0.9535 mm,
# closed box). Taken over unchanged: the mesh dictionary (n_cells set to N), 0.org, transportProperties, g,
# fvSchemes (BDF2 momentum, Gauss upwind for div(rhoPhi,U)), the PIMPLE settings (momentumPredictor yes,
# nOuterCorrectors 3, nCorrectors 2, nNonOrthogonalCorrectors 1, pRefCell 0), the linear solvers of p_rgh and U,
# the decomposition (scotch), the fixed time step of the level-set ladder (1.0861e-5, 7.05443e-6, 4.75934e-6 s at
# N = 60, 80, 104) and the end time 25 ms. The initial alpha.water comes from leiaSetFields with the level-set
# fvSolution, as in the level-set run. interFlow's own settings: isoAdvector with plicRDF and the alpha controls of
# the DLR reference case (as in cases/interFlowDroplet3D), surfaceForces RDF with alphaCSF. alpha.water is written
# every 10 steps (writeObjects); workflow/scripts/alpha_m2_metric.py computes m2 from it as the level-set solver
# computes m2 from psi.
#
# The interFlow build: TwoPhaseFlow 865555a (git archive) next to the leia trees, built inside the OpenFOAM v2606
# image (plicRDF.C from upstream master ba10702; the contact-angle library not built, interFlow does not link it).
#
# PRE-REGISTERED READ-OUT (2026-12-19, before the runs); Lamb 5.0 1/s; per cell 26.9 1/s at uniform N = 80:
#   I0 (instrument) m2 from alpha of the level-set run qvDropOscN80CellRec at its 10 write times agrees with the
#      solver's m2 from psi within 5 % of |m2(0)| (the alpha = 0.5 and psi = 0 surfaces differ by O(h^2)).
#      FAIL = the alpha metric is not comparable; the damping rates are then not compared.
#   I1 every interFlow run reaches End (foam_log_state.sh COMPLETED).
#   H-HISTORY (a curvature from a field rebuilt from the interface at every step does not over-damp): interFlow at
#      uniform N = 80 damps at 3 to 8 1/s. FALSIFIED if it damps at 15 1/s or more: then a history-free curvature
#      over-damps as well, and the cause is shared by the two methods (the momentum discretization, the CSF force,
#      the resolution of the Stokes layer), not the memory of psi.
#   Reported without a prediction: N = 60 and 104 (the level-set rungs there are adaptive meshes, finest level
#   N_f; interFlow runs uniform), the period against Lamb, the volume error.
#
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced (leiaSetFields, interFlow on PATH):
#   bash workflow/scripts/run_interflow_oscillation.sh <N> <deltaT> <np> <out dir> [<water nu>]
# The optional water nu is the equal-viscosity arm of item 47 (run_equal_mu_levelset.sh has its read-out).
# Environment switches (item 49, 2026-12-19): STF_MODEL (interFlow curvature model, default RDF); KE_FIELDS=1 writes
# U p_rgh alpha.water phi rhoPhi rho Kf_ every 20 steps for leiaKineticEnergyBudget.
set -u
N=$1; DT=$2; NP=$3; D=$4; NUW=${5:-}
STF=${STF_MODEL:-RDF}; KEF=${KE_FIELDS:-0}
ROOT=$(pwd)
S=$ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cp -r "$S/constant" "$S/system" "$S/0.org" "$D/"
rm -rf "$D/constant/polyMesh"
cp "$D/constant/dynamicMeshDict.staticMesh" "$D/constant/dynamicMeshDict"
cd "$D" || exit 1
# the level-set fvOption semiImplicitCapillaryForce runs with form off (inert) and is unknown to interFlow
[ -f system/fvOptions ] && mv system/fvOptions system/fvOptions.levelSet
sed -i "s/^n_cells .*;/n_cells $N;/" system/blockMeshDict
if [ -n "$NUW" ]; then foamDictionary -entry water.nu -set "$NUW" constant/transportProperties > /dev/null; fi
echo "water nu: $(foamDictionary -entry water.nu -value constant/transportProperties)"
foamDictionary -entry numberOfSubdomains -set "$NP" system/decomposeParDict > /dev/null
blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
rm -rf 0; cp -r 0.org 0
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1 || { echo "leiaSetFields failed"; exit 1; }
postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1
# --- interFlow dictionaries (the level-set ones are kept as *.levelSet for the record)
mv system/fvSolution system/fvSolution.levelSet
mv system/controlDict system/controlDict.levelSet
cat > system/fvSolution <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "alpha.*"
    {
        advectionScheme      isoAdvection;
        reconstructionScheme plicRDF;
        vof2IsoTol           1e-8;
        surfCellTol          1e-8;
        isoFaceTol           1e-8;
        nAlphaBounds         3;
        snapTol              1e-12;
        clip                 true;
        nAlphaSubCycles      2;
        nAlphaCorr           1;
        cAlpha               1;
        writeVTK             false;
        writeIsoFaces        false;
    }
    "pcorr.*"   { solver GAMG; smoother DIC; tolerance 1e-10; relTol 0; }
    p_rgh       { solver GAMG; smoother DIC; tolerance 1e-09; relTol 0.01; }
    p_rghFinal  { solver GAMG; smoother DIC; tolerance 1e-09; relTol 0; }
    U           { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-08; relTol 0; }
    UFinal      { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-08; relTol 0; }
}
PIMPLE
{
    momentumPredictor        yes;
    nOuterCorrectors         3;
    nCorrectors              2;
    nNonOrthogonalCorrectors 1;
    correctPhi               no;
    pRefCell                 0;
    pRefValue                0;
}
EOF
cat > system/controlDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     interFlow;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.025;
deltaT          $DT;
writeControl    runTime;
writeInterval   0.025;
purgeWrite      0;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   10;
runTimeModifiable false;
adjustTimeStep  no;
maxCo           1;
maxAlphaCo      1;
maxCapillaryNum 1;       // read by interFlow's alphaCourantNo.H; inert with adjustTimeStep no
maxDeltaT       1;
functions
{
    alphaOut
    {
        type            writeObjects;
        libs            (utilityFunctionObjects);
        objects         (alpha.water);
        writeOption     anyWrite;
        writeControl    timeStep;
        writeInterval   10;
    }
    phaseVolume
    {
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   1;
        operation       volIntegrate;
        fields          (alpha.water);
        regionType      all;
        writeFields     false;
        log             false;
    }
}
EOF
cat >> constant/transportProperties <<EOF

// interFlow (TwoPhaseFlow): the RDF curvature with the alphaCSF delta function, as in cases/interFlowDroplet3D.
surfaceForces
{
    sigma                     0.07274;
    surfaceTensionForceModel  $STF;
    accelerationForceModel    gravity;
    deltaFunctionModel        alphaCSF;
}
EOF
if [ "$KEF" = 1 ]; then
    foamDictionary -entry functions.keFields -set "{ type writeObjects; libs (utilityFunctionObjects); objects (U p_rgh alpha.water phi rhoPhi rho Kf_); writeOption anyWrite; writeControl timeStep; writeInterval 20; }" system/controlDict > /dev/null
fi
echo "curvature model: $(foamDictionary -entry surfaceForces.surfaceTensionForceModel -value constant/transportProperties); KE fields: $KEF"
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
mpirun --bind-to none -np "$NP" interFlow -parallel > log.interFlow 2>&1
echo "interFlow rc=$?"
bash "$ROOT/workflow/scripts/foam_log_state.sh" log.interFlow
reconstructPar -fields '(alpha.water)' > log.reconstructPar 2>&1
echo "reconstruct rc=$?"
python3 "$ROOT/workflow/scripts/alpha_m2_metric.py" . --centre 0.003 0.003 0.003 --radius 0.001 \
    --csv-out interFlow_m2.csv > interFlow_m2.txt 2>&1
echo "metric rc=$?"; cat interFlow_m2.txt
[ "$KEF" = 1 ] || rm -rf processor*
