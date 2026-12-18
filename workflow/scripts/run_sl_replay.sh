#!/bin/bash
# A replay arm of item 43 (2026-12-18, STATUS 11.49): leiaReplaySLAdvection -mode MODE in a copy of
# the recorded case qvDropOscN80CellRec (the same mesh, decomposition, fvSolution and psi at t = 0;
# processor*/slRec and slRecord.csv linked, not copied). Function objects are switched off. psi is
# reconstructed at the write times. Run inside the image from the clone root:
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/run_sl_replay.sh exact|final|clean
set -u
ROOT=$(pwd)
MODE=$1
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
D=$ROOT/studies/slAmr/qvDropOscN80CellReplay_$MODE/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cd "$S" || exit 1
cp -r constant system case_params.json "$D"/
ln -s "$S/slRecord.csv" "$D/slRecord.csv"
NP=$(ls -d processor* | wc -l)
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"
    cp -r "$p/constant" "$D/$p/"
    cp "$p/0/psi" "$D/$p/0/psi"          # the solver leaves psi in 0 untouched (CLAUDE.md, provenance)
    ln -s "$S/$p/slRec" "$D/$p/slRec"
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
mpirun --bind-to none -np $NP leiaReplaySLAdvection -parallel -mode $MODE > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
reconstructPar -withZero -fields '(psi)' > log.reconstructPar 2>&1
echo "reconstruct rc=$?"
