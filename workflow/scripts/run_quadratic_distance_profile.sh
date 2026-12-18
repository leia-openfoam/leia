#!/bin/bash
# The quadratic-distance profile psi0 = phi + phi^2/(2 R) as a diagnostic arm (2026-12-18, STATUS 11.49 item 39;
# pre-registered in config/slAmr/qvDropOscN80SDPSUniform.yaml). Copies the rendered case of qvDropOscN80SDPSUniform
# (signed distance, parallel surface, uniform N = 80), repeats the workflow's pre-processing exactly (0 from 0.org,
# blockMesh, leiaSetFields -alphaName alpha.water), transforms the internal field of 0/psi by f, decomposes into NP
# ranks and runs the solver. Run inside the image from the clone root, with the core set given by the caller:
#   taskset -c <cores> apptainer exec ... bash workflow/scripts/run_quadratic_distance_profile.sh [NP] [R]
set -u
ROOT=$(pwd)
NP=${1:-8}
RAD=${2:-1e-3}
S=$(ls -d $ROOT/studies/slAmr/qvDropOscN80SDPSUniform/oscillatingDroplet3D_* | head -1)
D=$ROOT/studies/slAmr/qvDropOscN80QDPSUniform/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cd "$S" && cp -r 0.org constant system Allrun.sh case_params.json *.stl "$D"/ 2>/dev/null
cd "$D" || exit 1
rm -rf constant/polyMesh 0
cp -r 0.org 0
blockMesh > log.blockMesh 2>&1
leiaSetFields -alphaName alpha.water > log.leiaSetFields 2>&1
python3 - "$RAD" <<'PY'
import sys
R = float(sys.argv[1])
txt = open("0/psi").read()
i = txt.index("internalField"); s = txt.index("(", txt.index("List<", i)) + 1; e = txt.index("\n)\n", s)
v = [float(x) for x in txt[s:e].split()]
w = [p + p*p/(2*R) for p in v]
open("0/psi", "w").write(txt[:s] + "\n" + "\n".join("%.17g" % x for x in w) + txt[e:])
print("psi transformed: %d values, min %.6g max %.6g" % (len(w), min(w), max(w)))
PY
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/" system/decomposeParDict
decomposePar -force > log.decomposePar 2>&1
mpirun --bind-to none -np $NP leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel > log.leiaSemiLagrangianLevelSetTwoPhaseFoam 2>&1
echo "rc=$?"
