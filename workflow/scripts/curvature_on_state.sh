#!/bin/bash
# curvature_on_state.sh <case> <time> <out> [<geometryFit type>]
#
# Run leiaTestMeanCurvature on ONE written time of a finished (reconstructed)
# two-phase case: every curvature delivery of the app is evaluated on the SAME
# psi and alpha, so that deliveries can be compared on a transported level set
# (2026-12-15, the field runs of the oscillating droplet, qvDropOscN80*Fields).
#
# The case is copied (mesh, system, the one time directory) to <out>; the copy
# starts at <time>; the app writes leiaTestFaceCurvature.csv and
# leiaTestFaceCurvatureField.csv into <out>. The original case is not touched.
# The exact curvature column of the dump is the curvature of the INITIAL
# implicit surface: it is meaningful at t = 0 only.
#
# Run inside the OpenFOAM environment with the leia binaries of the clone
# (source etc/leia-env.sh first). Serial.
set -u
case=$1; t=$2; out=$3; gfit=${4:-}
[ -d "$case/$t" ] || { echo "no time $t in $case" >&2; exit 1; }
rm -rf "$out"; mkdir -p "$out"
cp -r "$case/constant" "$case/system" "$out/"
# the copy starts at time 0: the app writes time names with timePrecision digits,
# which need not match the name of the written time
cp -r "$case/$t" "$out/0"
rm -rf "$out/constant/polyMesh/sets"
# The reconstruction of the two-phase cases reads the flux phi (its inflow faces). The
# initial state has none: give it a ZERO flux taken from the first later time (no inflow
# face, as for a drop at rest).
if [ ! -f "$out/0/phi" ]; then
    src=$(ls -d "$case"/[0-9]* | grep -v "/$t\$" | sort -t/ -k2 | while read d; do
          [ -f "$d/phi" ] && { echo "$d/phi"; break; }; done)
    [ -n "$src" ] || { echo "no phi in any time of $case" >&2; exit 1; }
    cp "$src" "$out/0/phi"
    foamDictionary -entry internalField -set "uniform 0" "$out/0/phi" > /dev/null
    for p in $(foamDictionary -entry boundaryField -keywords "$out/0/phi"); do
        foamDictionary -entry "boundaryField.$p.value" -found "$out/0/phi" > /dev/null 2>&1 &&
            foamDictionary -entry "boundaryField.$p.value" -set "uniform 0" "$out/0/phi" > /dev/null
    done
fi
foamDictionary -entry startFrom -set startTime "$out/system/controlDict" > /dev/null
# optional geometry fit of the curvature path (levelSet.geometryFit.type)
if [ -n "$gfit" ]; then
    foamDictionary -entry levelSet.geometryFit.type -set "$gfit" "$out/system/fvSolution" > /dev/null
fi
foamDictionary -entry startTime -set 0 "$out/system/controlDict" > /dev/null
# the app reads the reconstruction settings of the case; it refuses offsetCorrection != none
(cd "$out" && leiaTestMeanCurvature > log.leiaTestMeanCurvature 2>&1)
rc=$?
echo "curvature_on_state $case t=$t rc=$rc"
exit $rc
