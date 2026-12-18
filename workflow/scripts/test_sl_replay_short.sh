#!/bin/bash
# Short test of the recorder and of leiaReplaySLAdvection -mode exact (item 43, 2026-12-18), before
# the long recorded run: the rendered case of qvDropOscN80CellRec for 50 steps (endTime 3.5e-4 s,
# psi written every 1e-4 s) with the recorder ON, then the exact replay in a copy, then the written
# psi of both compared as text. Run inside the image from the clone root (leia env sourced):
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/test_sl_replay_short.sh [NP]
ROOT=$(pwd)
NP=${1:-8}
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
B=$ROOT/studies/slAmr/qvRecReplayShort
rm -rf "$B"; mkdir -p "$B/rec"
cd "$S" && cp -r 0.org constant system case_params.json "$B/rec"/ 2>/dev/null
cd "$B/rec" || exit 1
rm -rf constant/polyMesh; cp -r 0.org 0
foamDictionary -entry endTime -set 3.5e-4 system/controlDict > /dev/null
foamDictionary -entry writeInterval -set 1e-4 system/controlDict > /dev/null
blockMesh > log.blockMesh 2>&1
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1
foamDictionary -entry levelSet.recordAdvection -set true system/fvSolution > /dev/null
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/" system/decomposeParDict
decomposePar -force > log.decomposePar 2>&1
mpirun --bind-to none -np $NP leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel > log.leiaSemiLagrangianLevelSetTwoPhaseFoam 2>&1
echo "rec solver rc=$?"
D=$B/exact; mkdir -p "$D"
cp -r constant system case_params.json "$D"/
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"; cp -r "$p/constant" "$D/$p/"; cp "$p/0/psi" "$D/$p/0/psi"
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
mpirun --bind-to none -np $NP leiaReplaySLAdvection -parallel -mode exact -record $B/rec > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
cd "$B"
for t in $(cd rec/processor0; for d in [0-9]*; do [ -f $d/psi ] && [ "$d" != 0 ] && echo $d; done); do
    n=0; for p in $(cd rec; ls -d processor*); do
        if ! cmp -s <(sed -n '/internalField/,/^)/p' rec/$p/$t/psi) <(sed -n '/internalField/,/^)/p' exact/$p/$t/psi 2>/dev/null); then n=$((n+1)); fi
    done
    echo "t=$t processors with a different psi: $n"
done
echo "rows in slRecord.csv: $(($(wc -l < rec/slRecord.csv) - 1))"
