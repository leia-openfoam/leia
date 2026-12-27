#!/bin/bash
# GATE G5 of item 90 (STATUS.md 11.49): the published interFlow case of the 3D test case 2 (case B; L. Gamet, OpenFOAM v1812,
# fetch_reference.sh) in our image. Changed only: the solver name, N, the ranks, the grammar of the interFlow of today (vof2IsoTol,
# accelerationForceModel), and the coded function object (it includes a header that v2606 no longer has), replaced by
# weighted averages with the same write interval, because that interval limits the time step. The shape comes from
# bubble_metrics.py. Runs inside the image like run_bubble.sh.
#   run_published.sh <folder HysingBenchmark_3D_wikitut> <N> <out dir>       (BUBBLE_CORES: the core of each rank)
set -u
SRC=$1; N=$2; D=$3; NP=$(echo "$BUBBLE_CORES" | tr ',' '\n' | wc -l); ROOT=$(pwd)
[ -e "$D" ] && { echo "$D exists"; exit 1; }
mkdir -p "$D"; cp -r "$SRC"/{system,constant} "$D/"; cp -r "$SRC/0.orig" "$D/0"; cd "$D" || exit 1
mv system/fvSolution.interFlow system/fvSolution; rm -f constant/transportProperties.C1
sed -i "s/^application.*/application     interFlow;/" system/controlDict
sed -i "s/^deltaT.*/deltaT $(python3 -c "print(0.002*20/$N)");/" system/controlDict
sed -i "s/^nx .*/nx $N;/" system/blockMeshDict
sed -i "s/^numberOfSubdomains.*/numberOfSubdomains $NP;/" system/decomposeParDict
sed -i "s/accelerationModel/accelerationForceModel/" constant/transportProperties
sed -i "s/isoFaceTol      1e-6;/isoFaceTol      1e-6; vof2IsoTol 1e-8;/" system/fvSolution
sed -i '/^functions/,$d' system/controlDict
cat >> system/controlDict <<'EOF'
functions
{
    gas          { type exprField; libs (fieldFunctionObjects); field gas; action new; expression "1 - alpha.phase1"; autowrite false; store true; executeControl timeStep; writeControl none; }
    cellPosition { type exprField; libs (fieldFunctionObjects); field cellPosition; action new; expression "pos()"; dimensions [0 1 0 0 0 0 0]; autowrite false; store true; executeControl timeStep; writeControl none; }
    bubbleMeans  { type volFieldValue; libs (fieldFunctionObjects); regionType all; operation weightedVolAverage; weightField gas; fields (U cellPosition); writeFields false; writeControl adjustableRunTime; writeInterval 0.002; log false; }
    stateOut     { type writeObjects; libs (utilityFunctionObjects); objects (gas U); writeOption anyWrite; writeControl adjustableRunTime; writeInterval 0.1; }
}
EOF
echo "{\"arm\": \"published\", \"case\": \"B\", \"N\": $N, \"dims\": 3, \"solver\": \"openfoam\", \"ranks\": $NP, \"alpha\": \"gas\"}" > run.json
blockMesh > log.blockMesh 2>&1 && setAlphaField > log.setAlphaField 2>&1 && decomposePar -force > log.decomposePar 2>&1 || { echo "preparation failed"; exit 1; }
t0=$(date +%s.%N)
mpirun --bind-to none -np "$NP" sh -c 'exec taskset -c "$(echo "$BUBBLE_CORES" | cut -d, -f$((OMPI_COMM_WORLD_LOCAL_RANK + 1)))" "$@"' sh interFlow -parallel > log.interFlow 2>&1
python3 -c "print('arm=published case=B N=$N ranks=$NP wall=%.3f' % ($(date +%s.%N) - $t0))" > wall.txt
bash "$ROOT/workflow/scripts/foam_log_state.sh" log.interFlow; cat wall.txt
# the area of the iso-surface 0.5, the definition of the published sphericity, from the written fields
cat > system/isoArea <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object isoArea; }
functions
{
    isoArea { type surfaceFieldValue; libs (fieldFunctionObjects sampling); regionType sampledSurface; name bubbleSurface;
        sampledSurfaceDict { type isoSurface; isoField gas; isoValue 0.5; regularise diagcell; }
        operation areaAverage; writeArea true; fields (gas); surfaceFormat none; writeFields false; writeControl timeStep; writeInterval 1; }
}
EOF
mpirun --bind-to none -np "$NP" postProcess -dict system/isoArea -field gas -time '0.05:' -parallel > log.isoArea 2>&1
