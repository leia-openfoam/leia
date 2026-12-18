#!/bin/bash
# The recorded coupled run of item 43 (2026-12-18, STATUS 11.49; pre-registered in
# config/slAmr/qvDropOscN80CellRec.yaml). The workflow renders the case (snakemake --until
# generate_case); this script repeats the workflow's pre-processing exactly (0 from 0.org,
# blockMesh, leiaSetFields -alphaName alpha.water), switches the advection recorder on
# (fvSolution levelSet.recordAdvection true, slAdvectionRecorder.H), decomposes into NP ranks,
# runs the coupled solver and reconstructs psi at the write times. Run inside the image from the
# clone root, with the core set given by the caller:
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/run_recorded_oscillation.sh [NP]
set -u
ROOT=$(pwd)
NP=${1:-8}
D=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
cd "$D" || exit 1
rm -rf constant/polyMesh processor* slRecord.csv
for d in [0-9]*; do [[ $d =~ ^[0-9.e+-]+$ ]] && rm -rf "$d"; done   # time directories only, not 0.org
cp -r 0.org 0
blockMesh > log.blockMesh 2>&1
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1
foamDictionary -entry levelSet.recordAdvection -set true system/fvSolution > /dev/null
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/" system/decomposeParDict
decomposePar -force > log.decomposePar 2>&1
mpirun --bind-to none -np $NP leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel > log.leiaSemiLagrangianLevelSetTwoPhaseFoam 2>&1
echo "solver rc=$?"
# only the write times (the recorder fills a time directory at every step)
T=$(cd processor0; for d in [0-9]*; do [ -f $d/psi ] && echo $d; done | paste -sd, -)
reconstructPar -time "$T" -fields '(psi)' > log.reconstructPar 2>&1
echo "reconstruct rc=$?"
