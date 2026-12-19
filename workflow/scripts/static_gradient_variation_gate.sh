#!/bin/bash
# STATIC GATE, item 44 (2026-12-19, STATUS 11.49; supervisor: "yes, run the static gate first, then the strain budget").
# Does an angular variation of ln|grad psi| off the zero set (or a jump of it across the zero set) spoil the per-cell
# foot-point face curvature, and by how much?
#
# Input: the rungs N = 32, 50, 80, 128 of the static study qvCurvatureSphere (quadratic sphere psi, R = 0.15, centre
# (0.35 0.35 0.35), unit box, R/h = 4.8 ... 19.2), copied to scratch. Per arm, psi is multiplied by
# exp(b_in P2) inside and exp(c + b_out P2) outside (modify_psi_gradient_variation.py, axis (1 0 0)); alpha is the
# unmodified one, so the zero set, alpha and the active faces are the same in every arm; only psi off the zero set
# changes. leiaTestMeanCurvature (serial) evaluates every delivery; static_gradient_variation_eval.py projects the
# face error on P2.
#
# Arms: ctrl (0, 0); s05, s10, s20 (b on both sides); o10, o20 (outside only); i20 (inside only); cpl (b_in = +0.08,
# b_out = -0.19, the P2 parts of ln|grad psi| of the coupled per-cell run at 2.5 ms, item 43); k02, k20 (a jump
# J = c = 0.02 and 0.2, no angular variation; 0.02 is the P0 jump of the coupled run at 25 ms).
#
# DERIVED (2026-12-19, first order, an estimate): the level set psi = c lies at the distance delta = c e^{-G}/|g0|
# from the zero set, G = ln|grad psi| - ln|g0|; its curvature differs from the zero set's by about delta Delta_s G.
# For G = b P2 on a sphere Delta_s G = -6 b P2/R^2, so a support cell at the signed distance delta reads an error of
# about 6 delta b P2/R^2 (sign not derived). With the mean |delta| of the support cells about 0.5 h:
# C = e2 R^2/(b h) about 3, i.e. e2 about 11 % of the restoring curvature of a 10 % l = 2 mode at R/h = 13.3.
#
# PRE-REGISTERED READ-OUT (2026-12-19, before the run), delivery per cell (solverCellFootEvalFace_fp0):
#   C0 (gate) ctrl: weighted relative L2 below 1e-9 on every rung (the per-cell delivery is exact on the quadratic
#      sphere, MEASURED 2e-12). FAIL = the copy or the modifier is wrong; nothing else is read.
#   M1 linearity: e2(o20)/e2(o10) within [1.8, 2.2] at N = 80 and 128.
#   M2 mechanism: the observed order of |e2| of o20 over N = 50, 80, 128 within [0.6, 1.4] (a reading at the distance
#      delta ~ h is first order). An order of 1.7 or more says the error is the fit's truncation of the non-quadratic
#      psi (h^2), a different mechanism; it is still reported by size.
#   M3 size (the question): SUPPORTED as large enough to matter if |C| >= 1.3 for o20 at N = 80 and 128 (|e2| at
#      least 5 % of the restoring curvature at R/h = 13.3, b = 0.2); FALSIFIED as a sizable mechanism if |C| < 0.4
#      (below 1.5 %); between: weak, reported as such.
#   Reported without a prediction: the symmetric arms (HYPOTHESIS: smaller than one-sided, because delta changes
#   sign across the zero set and the face value averages a cell on each side), cpl (rel400 at N = 80 is the number for
#   the droplet), the jump arms k02 and k20, and the parallel-surface delivery (solverCellCentreInverse_fp1).
#   How it could pass for the wrong reason: the modifier changes alpha or the active faces (checked: alpha is copied,
#   the active-face count of every arm must equal ctrl's), or the exact column is not 2/R (checked in the dump).
#
# Run on the FE host from the tree root inside the image (serial, one core per job):
#   bash workflow/scripts/static_gradient_variation_gate.sh <study dir of qvCurvatureSphere> <out dir> [jobs]
set -u
S=$1; OUT=$2; J=${3:-4}
ROOT=$(pwd)
ARMS="ctrl:0:0:0 s05:0.05:0.05:0 s10:0.1:0.1:0 s20:0.2:0.2:0 o10:0:0.1:0 o20:0:0.2:0 i20:0.2:0:0 cpl:0.08:-0.19:0 k02:0:0:0.02 k20:0:0:0.2"
mkdir -p "$OUT"
run_one() {
    d=$1; arm=$2; bi=$3; bo=$4; c=$5
    n=$(python3 -c "import json;print(json.load(open('$d/case_params.json'))['tokens']['N_CELLS'])")
    W=$OUT/$arm/N$n
    rm -rf "$W"; mkdir -p "$W"
    cp -r "$d/constant" "$d/system" "$W/"
    rm -rf "$W/constant/polyMesh/sets"
    mkdir -p "$W/0"
    for f in "$d"/0/*; do cp -r "$f" "$W/0/"; done
    rm -f "$W/0/C" "$W/0/Cx" "$W/0/Cy" "$W/0/Cz"
    foamDictionary -entry functions -set "{}" "$W/system/controlDict" > /dev/null
    (cd "$W" && postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1)
    python3 "$ROOT/workflow/scripts/modify_psi_gradient_variation.py" "$W/0/psi" "$W/0/C" \
        --centre 0.35 0.35 0.35 --b-in "$bi" --b-out "$bo" --c "$c" > "$W/log.modify" 2>&1
    an=alpha; [ -f "$W/0/alpha" ] || an=alpha.water
    (cd "$W" && leiaTestMeanCurvature -alphaName $an > log.leiaTestMeanCurvature 2>&1)
    echo "$arm N$n rc=$? $(tail -c 120 "$W/log.modify" | tr '\n' ' ')"
}
export -f run_one; export OUT ROOT
for d in "$S"/*_0000*; do
    for a in $ARMS; do
        IFS=: read arm bi bo c <<< "$a"
        echo "$d $arm $bi $bo $c"
    done
done | xargs -P "$J" -L 1 bash -c 'run_one "$0" "$1" "$2" "$3" "$4"'
python3 "$ROOT/workflow/scripts/static_gradient_variation_eval.py" "$OUT" --centre 0.35 0.35 0.35 --radius 0.15 \
    --length 1.0 > "$OUT/static_gradient_variation.txt"
for a in $ARMS; do
    arm=${a%%:*}
    for f in "$OUT"/$arm/N*/leiaTestFaceCurvatureField.csv; do
        echo "$arm $(basename $(dirname $f)) active faces $(($(wc -l < $f) - 1))"
    done
done > "$OUT/active_faces.txt"
echo "GATE44 END"
