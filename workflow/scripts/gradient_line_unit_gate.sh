#!/bin/bash
# The exact-solution gate of a locator of the interface points, without a scheduler (STATUS 11.49 items 97, 107, 110, 139).
#   gradient_line_unit_gate.sh <locator> <N> <new work directory> <case>     (leia environment loaded; 4 cores)
# <case>: a rendered semi-Lagrangian case in the unit cube with cubic cells, for example 3Dshear (system/ and constant/ are copied).
# The cases of gradient_line_gate.sbatch: exact feet on two ellipsoids, a minimum and a maximum of |psi|, two valleys; serial and 4 ranks.
L=${1:?}; N=${2:?}; W=${3:?}; C=${4:?}; M=${LEIA_MPIRUN:-mpirun -np 4}
[ -e "$W" ] && { echo "$W exists"; exit 1; }
mkdir -p "$W/constant" || exit 1; cp -r "$C/system" "$W/" || exit 1
cp "$C"/constant/*Properties* "$C"/constant/*Dict "$W/constant/" 2>/dev/null; cd "$W" || exit 1
sed -i -E "s/\(([0-9]{2,}) \1 \1\)/($N $N $N)/" system/blockMeshDict
foamDictionary -entry numberOfSubdomains -set 4 system/decomposeParDict > /dev/null
blockMesh > log.blockMesh 2>&1 && decomposePar -force > log.decomposePar 2>&1 || { echo "no mesh"; exit 1; }
m=$([ "$N" = 60 ] && echo 0.50833333 || echo 0.50625001); bad=0
run() { local t=$1; shift; for r in 1 4; do
    local b=$(date +%s) p=""; [ $r = 4 ] && p=-parallel
    $([ $r = 4 ] && echo "$M") leiaTestGradientLine -locator "$L" "$@" $p > "log.$t.$r" 2>&1; local rc=$?
    [ $rc = 0 ] || bad=1; echo "$t, $r rank(s): rc=$rc $(($(date +%s) - b)) s; $(grep 'PASS\|FAIL' "log.$t.$r" | tail -1)"; done; }
run feetA -axes "(0.0748882 0.2486375 0.2486375)"
run feetB -axes "(0.10 0.16 0.25)"
run minimum -minimum -axes "(0.1 0.3 0.9)" -centre "(0.503 0.506 0.501)"
run maximum -axes "(0.0748882 0.2486375 0.2486375)" -centre "($m $m $m)"
run valley1 -valley 0.5
run valley2 -valley 0.507
[ $bad = 0 ] && echo "GATE PASS" || echo "GATE FAIL"; exit $bad
