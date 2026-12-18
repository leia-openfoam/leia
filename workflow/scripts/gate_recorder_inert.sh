#!/bin/bash
# Inertness gate of the advection recorder (item 43, 2026-12-18): the coupled solver of TREE runs the
# rendered case of qvDropOscN80CellRec for 50 steps (endTime 3.5e-4 s) with the recorder OFF, in the
# folder studies/slAmr/qvRecorderInert/<LABEL>. Run once with the tree before the change and once with
# the tree after it, then compare the CSVs with compare_metrics_csv.py --tol 0. Run inside the image
# from the clone root that holds the rendered case:
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/gate_recorder_inert.sh <tree> <label> [NP]
ROOT=$(pwd)
TREE=$1
LABEL=$2
NP=${3:-8}
# no set -u before the sourced bashrc (it uses unset variables)
source /usr/lib/openfoam/openfoam2606/etc/bashrc
. "$TREE/etc/leia-env.sh"
set -u
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
D=$ROOT/studies/slAmr/qvRecorderInert/$LABEL
rm -rf "$D"; mkdir -p "$D"
cd "$S" && cp -r 0.org constant system case_params.json "$D"/ 2>/dev/null
cd "$D" || exit 1
rm -rf constant/polyMesh
cp -r 0.org 0
foamDictionary -entry endTime -set 3.5e-4 system/controlDict > /dev/null
blockMesh > log.blockMesh 2>&1
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/" system/decomposeParDict
decomposePar -force > log.decomposePar 2>&1
echo "solver: $(which leiaSemiLagrangianLevelSetTwoPhaseFoam)"
mpirun --bind-to none -np $NP leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel > log.leiaSemiLagrangianLevelSetTwoPhaseFoam 2>&1
echo "solver rc=$?"
