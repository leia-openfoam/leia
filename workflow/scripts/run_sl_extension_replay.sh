#!/bin/bash
# THE QUADRATIC CLOSEST-POINT EXTENSION ON THE RECORDED VELOCITY, item 48 (2026-12-19, STATUS 11.49; supervisor: "yes,
# build the extension option into the replay / but the extension should also be higher order, not the PDE based
# extension ... we need consistency also between advection and navier stokes").
#
# leiaReplaySLAdvection -extension: every advect call uses u_ext(c) = Q_c[u](x_c + delta_c), the closest point of the
# cell centre on the zero set of the cell's own quadratic of psi^n, Q_c the same 27-point quadratic fit applied to each
# component of the recorded trace velocity (exact for a quadratic u, O(h^3)); band |psi/|grad psi|| < 6 h. On the zero
# set u_ext equals the trace velocity, so the interface, alpha and the force move as without the extension (the
# consistency with the momentum equation). Known simplification: both slots of a step are extended from the zero set
# of psi^n (the interface at t^{n+1} lies about u dt = 0.012 h away).
#
# PRE-REGISTERED READ-OUT (2026-12-19, before the runs):
#   X0 (exact-solution gate, -extensionTest): a quadratic velocity on the quadratic sphere psi = (r^2 - R^2)/(2R) is
#      extended exactly: relative L2 error at most 1e-9 serial and on 8 ranks, the same number of band cells, no band
#      cell without a converged closest point. FAIL = the extension is wrong; X1 and X2 are not read.
#   X1 (the jump): the replay "clean" with the extension against the replay "clean" without it (item 43): |J_P2| at
#      2.5 ms at most 0.2 of the plain replay's (0.274), and the water-side |dP0| at 25 ms at most 0.2 of 0.0164.
#      FALSIFIED if either ratio exceeds 0.5: the high-order constant extension then does not remove the jump on the
#      recorded velocity.
#   X2 (consistency): m2 from the psi crossings of the extension replay within 2 % of |m2(0)| of the plain replay at
#      the 10 write times (the interface moves the same).
#
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced:
#   bash workflow/scripts/run_sl_extension_replay.sh <np>
set -u
NP=${1:-8}
ROOT=$(pwd)
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)
P=$ROOT/studies/slAmr/qvDropOscN80CellReplay_clean/oscillatingDroplet3D_00000
D=$ROOT/studies/slAmr/qvDropOscN80CellReplay_cleanExt/oscillatingDroplet3D_00000
G=$ROOT/studies/slAmr/qvDropOscN80ExtGate/oscillatingDroplet3D_00000
# --- X0: the exact-solution gate, serial and on NP ranks
rm -rf "$G"; mkdir -p "$G/0"
cp -r "$S/constant" "$S/system" "$G/"; cp "$S/0/psi" "$G/0/psi"
foamDictionary -entry functions -set "{}" "$G/system/controlDict" > /dev/null
(cd "$G" && leiaReplaySLAdvection -extensionTest -centre "(0.003 0.003 0.003)" -radius 0.001 > log.extensionTest.serial 2>&1)
foamDictionary -entry numberOfSubdomains -set "$NP" "$G/system/decomposeParDict" > /dev/null
(cd "$G" && decomposePar -force > log.decomposePar 2>&1 && \
 mpirun --bind-to none -np "$NP" leiaReplaySLAdvection -parallel -extensionTest -centre "(0.003 0.003 0.003)" -radius 0.001 \
    > log.extensionTest.parallel 2>&1)
echo "X0 serial:   $(grep -h 'extension UText\|extensionTest:' $G/log.extensionTest.serial | tr '\n' ' ')"
echo "X0 parallel: $(grep -h 'extension UText\|extensionTest:' $G/log.extensionTest.parallel | tr '\n' ' ')"
# --- the replay with the extension (mode clean), as run_sl_replay.sh
rm -rf "$D"; mkdir -p "$D"
cd "$S" || exit 1
cp -r constant system case_params.json "$D"/
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"; cp -r "$p/constant" "$D/$p/"; cp "$p/0/psi" "$D/$p/0/psi"
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
mpirun --bind-to none -np "$(ls -d processor* | wc -l)" leiaReplaySLAdvection -parallel -mode clean -extension -record "$S" \
    > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
reconstructPar -withZero -fields '(psi)' > log.reconstructPar 2>&1; echo "reconstruct rc=$?"
# --- read-out
cp "$S/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv" "$D/"     # the m2 reference column of gradient_jump_test only
for c in "$P" "$D"; do
    (cd "$c" && { [ -f 0/C ] || postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1; })
    python3 "$ROOT/workflow/scripts/alpha_m2_metric.py" "$c" --field psi --centre 0.003 0.003 0.003 --radius 0.001 \
        --csv-out "$c/psi_m2.csv" > "$c/psi_m2.txt" 2>&1
done
python3 "$ROOT/workflow/scripts/gradient_jump_test.py" "$P" "$D" > "$D/gradient_jump_plain_vs_ext.txt" 2>&1
python3 - "$P/psi_m2.csv" "$D/psi_m2.csv" > "$D/m2_plain_vs_ext.txt" <<'PY'
import csv, sys
a = list(csv.DictReader(open(sys.argv[1]))); b = list(csv.DictReader(open(sys.argv[2])))
a0 = abs(float(a[0]["m2CosCoefficient"])); worst = 0
for ra, rb in zip(a, b):
    d = (float(rb["m2CosCoefficient"]) - float(ra["m2CosCoefficient"]))/a0; worst = max(worst, abs(d))
    print(f"{float(ra['TIME']):.6g} plain {float(ra['m2CosCoefficient']):+.6e} ext {float(rb['m2CosCoefficient']):+.6e} diff/|m2(0)| {d:+.4f}")
print(f"# X2 worst |diff|/|m2(0)| = {worst:.4f}")
PY
cat "$D/m2_plain_vs_ext.txt"; sed -E "s/J_mean.*\| P0/| P0/" "$D/gradient_jump_plain_vs_ext.txt"
