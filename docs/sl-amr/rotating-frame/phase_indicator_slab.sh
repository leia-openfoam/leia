#!/bin/bash
# phase_indicator_slab.sh BASE_CASE OUT [N [PHASE_INDICATOR]]
#
# The volume fraction of the solver on a liquid sheet between two parallel planes
# (STATUS 11.49 item 173, pre-registered there before the run). The script uses the
# solver's own code path: leiaSetFields sets psi, computes the narrow band
# (signChange) and calls the phase indicator (detrixheAslam: one unweighted
# least-squares plane for each band cell from the cell and its face neighbours,
# tetrahedra). No solver runs.
#
# BASE_CASE  a rendered case of the workflow (system/, constant/, 0.org/ of 3Ddeformation)
# OUT        the output folder: OUT/d<k> the four cases, OUT/alpha the fields and CSV files
# N          the cells for each direction of the unit box (default 32)
# PHASE_INDICATOR  levelSet.phaseIndicator.type (default: the type of BASE_CASE, detrixheAslam).
#            Another type also sets stencilBoundaryFaces include, because leiaSetFields has no
#            flux field for inflowOnly; the read-out is 3 cells or more from the walls (item 177).
#
# The ensemble is the ensemble of thin_slab_fit.py (item 170): four directions of the
# sheet normal in the mesh frame, eight positions of the mid-plane inside one cell,
# seven thicknesses w in cells, two profiles of psi across the sheet:
#   parabola  psi = c ((s/a)^2 - 1)   implicitEllipsoid, axes (a 1e6 1e6), profile quadraticEllipsoid
#   distance  psi = |s| - a           implicitSlab, profile signedDistance
# with s the distance to the mid-plane and a = w h / 2.
# An oblique normal: transformPoints turns the mesh about the origin so that the
# direction n of the mesh frame points along x. The sheet normal is x in every case,
# and the mid-plane is x = n . (0.5 0.5 0.5) + b h.
# The environment (OpenFOAM, etc/leia-env.sh) is sourced by the caller.
BASE=$1; OUT=$2; N=${3:-32}; PI=${4:-}
DIRS=("1 0 0" "1 1 0" "1 1 1" "1 2 3")
mkdir -p $OUT/alpha
one_direction() {
    local k=$1 n="${DIRS[$1]}" c=$OUT/d$1
    mkdir -p $c && cp -r $BASE/system $BASE/0.org $c/ && mkdir -p $c/constant
    find $BASE/constant -maxdepth 1 -type f -exec cp {} $c/constant/ \;
    sed -i "s/^\( *hex (0 1 2 3 4 5 6 7)\) ([0-9 ]*)/\1 ($N $N $N)/" $c/system/blockMeshDict
    sed -i '/^ *implicitSurface *$/,/^ *}/c\    #include "slabSurface"' $c/system/fvSolution
    sed -i '/^ *profile *$/,/^ *}/c\    #include "slabProfile"' $c/system/fvSolution
    if [ -n "$PI" ]; then
        sed -i "/^ *phaseIndicator *$/,/^ *}/s/^\( *type\) .*;/\1 $PI;/" $c/system/fvSolution
        sed -i 's/^\( *stencilBoundaryFaces\) *[A-Za-z]*;/\1 include;/' $c/system/fvSolution
        grep -q "^ *type $PI;" $c/system/fvSolution || { echo "d$k: phase indicator edit failed"; return 1; }
    fi
    [ "$(grep -c '#include "slab' $c/system/fvSolution)" = 2 ] || { echo "d$k: fvSolution edit failed"; return 1; }
    printf 'implicitSurface { type implicitSphere; center (0.5 0.5 0.5); radius 0.2; }\n' > $c/system/slabSurface
    printf 'profile { type signedDistance; limit 0.1; }\n' > $c/system/slabProfile
    blockMesh -case $c > $c/log.blockMesh 2>&1 || { echo "d$k: blockMesh failed"; return 1; }
    [ $k = 0 ] || transformPoints -case $c -rotate "(($n) (1 0 0))" > $c/log.transformPoints 2>&1 || { echo "d$k: transformPoints failed"; return 1; }
    local xc=$(python3 -c "import math; n=[float(v) for v in '$n'.split()]; print(repr(0.5*sum(n)/math.sqrt(sum(v*v for v in n))))")
    for w in 0.5 1 1.5 2 3 4 6; do for b in 0 1 2 3 4 5 6 7; do
        read x a <<< $(python3 -c "print(repr($xc + ($b + 0.5)/8/$N), repr($w/2/$N))")
        for p in parabola distance; do
            if [ $p = parabola ]; then
                printf 'implicitSurface { type implicitEllipsoid; center (%s 0 0); axes (%s 1e6 1e6); }\n' $x $a > $c/system/slabSurface
                printf 'profile { type quadraticEllipsoid; limit 0.1; }\n' > $c/system/slabProfile
            else
                printf 'implicitSurface { type implicitSlab; centre (%s 0 0); direction (1 0 0); halfWidth %s; }\n' $x $a > $c/system/slabSurface
                printf 'profile { type signedDistance; limit 0.1; }\n' > $c/system/slabProfile
            fi
            rm -rf $c/0 && cp -r $c/0.org $c/0
            ( cd $c && leiaSetFields > log.leiaSetFields 2>&1 )
            grep -q '^End' $c/log.leiaSetFields || { echo "d$k $p w$w b$b: leiaSetFields failed"; continue; }
            cp $c/0/alpha $OUT/alpha/d${k}_${p}_w${w}_b${b}.alpha
            cp $c/leiaSetFields.csv $OUT/alpha/d${k}_${p}_w${w}_b${b}.csv
            grep '^quadricRoots:' $c/log.leiaSetFields >> $OUT/counters.d$k
        done
    done; done
    echo "d$k done"
}
for k in 0 1 2 3; do one_direction $k > $OUT/log.d$k 2>&1 & done
wait
cat $OUT/log.d?
