#!/bin/bash
# Gate I0 of item 46 (2026-12-19, STATUS 11.49): alpha_m2_metric.py on the level-set run qvDropOscN80CellRec at its
# write times against the solver's m2CosCoefficient (from psi). alpha.water is reconstructed into a SCRATCH copy
# (mesh, system, the serial 0 of leiaSetFields, the write times), nothing is written into the recorded case.
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced:
#   bash workflow/scripts/alpha_m2_gate_I0.sh <out dir>
set -u
ROOT=$(pwd); OUT=$1
S=$ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_00000
rm -rf "$OUT"; mkdir -p "$OUT"
cp -r "$S/constant" "$S/system" "$OUT/"
mkdir -p "$OUT/0"; cp "$S/0/alpha.water" "$OUT/0/"            # the serial 0: leiaSetFields, before the solver
TIMES=$(cd "$S" && for d in $(ls -d [0-9]* | sort -g); do [ "$d" != 0 ] && [ -f "$d/psi" ] && printf "%s," "$d"; done)
TIMES=${TIMES%,}
for p in "$S"/processor*; do
    q=$OUT/$(basename "$p"); mkdir -p "$q"
    ln -s "$p/constant" "$q/constant"
    for t in ${TIMES//,/ }; do mkdir -p "$q/$t"; ln -s "$p/$t/alpha.water" "$q/$t/alpha.water"; done
done
cd "$OUT" || exit 1
reconstructPar -time "$TIMES" -fields '(alpha.water)' > log.reconstructPar 2>&1; echo "reconstruct rc=$?"
rm -rf processor*
postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1
python3 "$ROOT/workflow/scripts/alpha_m2_metric.py" . --centre 0.003 0.003 0.003 --radius 0.001 \
    --solver-csv "$S/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv" > I0.txt 2>&1
echo "metric rc=$?"; cat I0.txt
