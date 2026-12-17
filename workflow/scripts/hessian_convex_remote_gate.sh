#!/bin/bash
# C2b of cubicLatticeHessianConvex (STATUS 11.49 item 33): the remote branch of the convex
# interpolation. Runs inside the image from the root of a built tree.
#
# WHY. C2 (serial against 4 and 8 ranks, scotch) passed at 1e-7, but the log showed 0 remote
# evaluating cells on both parallel runs, so the two exchanges were never exercised. DERIVED:
# scotch cuts the centred droplet into near-octants, the seams pass through the droplet centre,
# and next to such a seam the foot-point direction is radial, so it lies in the seam plane and
# the box corner k never crosses it.
#
# SETUP. The rendered serial gate case qvGateHcSerialOsc is copied, 0/ is regenerated from 0.org
# (blockMesh, leiaSetFields), and the mesh is decomposed with method simple, n (5 1 1): seams at
# x = 1.2, 2.4, 3.6 and 4.8 mm of the 6 mm box. The droplet (R = 1 mm, centre 3 mm) is cut at
# 0.6 mm from its centre, where the radial direction has an x component. Ranks 0 and 4 hold no
# interface cell. The solver runs on 5 ranks.
#
# PRE-REGISTERED READ-OUT (2026-12-17, before the run):
#   PASS if (1) the run completes the 46 steps of the serial gate, (2) the log shows remote
#   evaluating cells (> 0) in every update after the first, (3) kErrL2ForceFaces,
#   kappaMeanForceFaces, l2MagUPrime and m2CosCoefficient agree with the serial run to 1e-7
#   relative at every step, (4) the convex cache gives at least 99 % of the evaluations, and
#   (5) ranks 0 and 4 have no cell with 0 < alpha < 1.
#   FAIL otherwise. A wrong remote Hessian changes kErrL2ForceFaces at the first step that uses
#   it; a lost or misrouted reply ends the run in the size check (FatalError) or a deadlock.
set -u
ROOT=$(pwd)
S=$ROOT/studies/slAmr/qvGateHcSerialOsc/oscillatingDroplet3D_00000
D=$ROOT/studies/slAmr/qvGateHcRemote5Osc/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cd "$S" && cp -r 0.org constant system Allrun.sh case_params.json *.stl "$D"/ 2>/dev/null
cd "$D" || exit 1
rm -rf constant/polyMesh
cat > system/decomposeParDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 5;
method simple;
coeffs { n (5 1 1); }
EOF
SOLVER=leiaSemiLagrangianLevelSetTwoPhaseFoam
rm -rf 0 && cp -r 0.org 0
blockMesh > log.blockMesh 2>&1
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1
decomposePar -force > log.decomposePar 2>&1
mpirun --oversubscribe -np 5 $SOLVER -parallel > log.$SOLVER 2>&1
echo "solver state: $(bash $ROOT/workflow/scripts/foam_log_state.sh log.$SOLVER 2>&1 | tail -1)"

python3 - "$S" "$D" <<'PY'
import csv, re, sys, glob, os
SV = "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"
cols = ["kErrL2ForceFaces", "kappaMeanForceFaces", "l2MagUPrime", "m2CosCoefficient"]
A = list(csv.DictReader(open(sys.argv[1] + "/" + SV)))
B = list(csv.DictReader(open(sys.argv[2] + "/" + SV)))
print(f"(1) rows: serial {len(A)}, 5 ranks {len(B)}  {'PASS' if len(A) == len(B) else 'FAIL'}")
log = open(sys.argv[2] + "/log.leiaSemiLagrangianLevelSetTwoPhaseFoam").read()
rem = [int(m) for m in re.findall(r"local and (\d+) with a remote", log)]
use = [(int(a), int(b)) for a, b in re.findall(r"(\d+) of (\d+) foot-point curvatures from the convex cache", log)]
print(f"(2) remote evaluating cells per update: min {min(rem) if rem else None}, max {max(rem) if rem else None}, "
      f"{len(rem)} updates  {'PASS' if rem and min(rem) > 0 else 'FAIL'}")
for c in cols:
    m = max(abs(float(x[c]) - float(y[c])) / max(abs(float(x[c])), abs(float(y[c])), 1e-300) for x, y in zip(A, B))
    print(f"(3) {c:22s} max rel {m:.3e}  {'PASS' if m <= 1e-7 else 'FAIL'}")
u = sum(a for a, b in use); t = sum(b for a, b in use)
print(f"(4) convex cache {u} of {t} = {100.0*u/max(t,1):.2f} %  {'PASS' if t and u >= 0.99*t else 'FAIL'}")
for p in sorted(glob.glob(sys.argv[2] + "/processor*/0/alpha.water")):
    txt = open(p).read()
    i = txt.index("internalField")
    if "nonuniform" not in txt[i:i+40]:
        n = 0
    else:
        body = txt[i:txt.index(")", i)]
        vals = [float(v) for v in body.split("(", 1)[1].split()]
        n = sum(1 for v in vals if 1e-12 < v < 1 - 1e-12)
    print(f"(5) {p.split('/')[-3]}: {n} interface cells")
PY
