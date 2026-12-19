#!/bin/bash
# The strain-budget replay of item 45 (2026-12-19, STATUS 11.49): leiaReplaySLAdvection -mode clean -strainBudget in a copy of
# the recorded case qvDropOscN80CellRec (the same mesh, decomposition, fvSolution and psi at t = 0).
# The replay reads the recorded fields from the recorded case (-record, absolute path) and writes
# nothing there. Function objects are switched off. psi is reconstructed at the write times. Run inside the image from the clone root:
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/run_sl_strain_budget.sh
# Output: slStrainBudget.csv in the replay case (evaluated by strain_budget_eval.py).
set -u
ROOT=$(pwd)
MODE=clean
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
D=$ROOT/studies/slAmr/qvDropOscN80CellReplay_strainBudget/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cd "$S" || exit 1
cp -r constant system case_params.json "$D"/
NP=$(ls -d processor* | wc -l)
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"
    cp -r "$p/constant" "$D/$p/"
    cp "$p/0/psi" "$D/$p/0/psi"          # the solver leaves psi in 0 untouched (CLAUDE.md, provenance)
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
mpirun --bind-to none -np $NP leiaReplaySLAdvection -parallel -mode clean -strainBudget -centre "(0.003 0.003 0.003)" -record $S > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
reconstructPar -withZero -fields '(psi)' > log.reconstructPar 2>&1
echo "reconstruct rc=$?"
