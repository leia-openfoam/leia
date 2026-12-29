#!/bin/bash
# phase_indicator_sphere.sh BASE_CASE OUT
#
# The volume fraction of a sphere and of an ellipsoid at rest, two phase indicators
# (STATUS 11.49 item 177, pre-registered there before the run). leiaSetFields only.
#
# BASE_CASE  a rendered case of the workflow (system/, constant/, 0.org/ of 3Ddeformation)
# OUT        the output folder: OUT/<shape>_<type>_N<N> the cases, OUT/alpha the fields and CSV files
#
# Shapes (the same numbers are in phase_indicator_sphere.py):
#   sphereQ     implicitSphere, center (0.35 0.35 0.35), radius 0.15, profile quadraticSphere
#   sphereD     the same sphere, profile signedDistance (the fit does not reproduce it)
#   ellipsoidQ  implicitEllipsoid, center (0.47 0.52 0.49), axes (0.3 0.2 0.15), profile quadraticEllipsoid
# Phase indicators: detrixheAslam (the default), quadricRoots. N = 32, 48, 64, 96, 128, serial.
# Both arms run with stencilBoundaryFaces include, because leiaSetFields has no flux field
# for inflowOnly; the interfaces are 6 cells or more from the walls at N = 32.
# Last: the 4-rank check, sphereQ, N = 64, quadricRoots, scotch, against the serial run.
# The environment (OpenFOAM, etc/leia-env.sh) is sourced by the caller.
BASE=$1; OUT=$2
mkdir -p $OUT/alpha
one_case() {   # shape type N [np]
    local s=$1 pi=$2 N=$3 np=${4:-1}; local c=$OUT/${s}_${pi}_N${N}; [ $np = 1 ] || c=${c}_np$np
    mkdir -p $c && cp -r $BASE/system $BASE/0.org $c/ && mkdir -p $c/constant
    find $BASE/constant -maxdepth 1 -type f -exec cp {} $c/constant/ \;
    sed -i "s/^\( *hex (0 1 2 3 4 5 6 7)\) ([0-9 ]*)/\1 ($N $N $N)/" $c/system/blockMeshDict
    sed -i '/^ *implicitSurface *$/,/^ *}/c\    #include "shapeSurface"' $c/system/fvSolution
    sed -i '/^ *profile *$/,/^ *}/c\    #include "shapeProfile"' $c/system/fvSolution
    sed -i "/^ *phaseIndicator *$/,/^ *}/s/^\( *type\) .*;/\1 $pi;/" $c/system/fvSolution
    sed -i 's/^\( *stencilBoundaryFaces\) *[A-Za-z]*;/\1 include;/' $c/system/fvSolution
    [ "$(grep -c '#include "shape' $c/system/fvSolution)" = 2 ] && grep -q "^ *type $pi;" $c/system/fvSolution || { echo "$c: fvSolution edit failed"; return 1; }
    case $s in
        sphereQ) printf 'implicitSurface { type implicitSphere; center (0.35 0.35 0.35); radius 0.15; }\n' > $c/system/shapeSurface
                 printf 'profile { type quadraticSphere; limit 0.1; }\n' > $c/system/shapeProfile ;;
        sphereD) printf 'implicitSurface { type implicitSphere; center (0.35 0.35 0.35); radius 0.15; }\n' > $c/system/shapeSurface
                 printf 'profile { type signedDistance; limit 0.1; }\n' > $c/system/shapeProfile ;;
        ellipsoidQ) printf 'implicitSurface { type implicitEllipsoid; center (0.47 0.52 0.49); axes (0.3 0.2 0.15); }\n' > $c/system/shapeSurface
                 printf 'profile { type quadraticEllipsoid; limit 0.1; }\n' > $c/system/shapeProfile ;;
    esac
    blockMesh -case $c > $c/log.blockMesh 2>&1 || { echo "$c: blockMesh failed"; return 1; }
    rm -rf $c/0 && cp -r $c/0.org $c/0
    if [ $np = 1 ]; then
        ( cd $c && leiaSetFields > log.leiaSetFields 2>&1 )
    else
        sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $np;/" $c/system/decomposeParDict
        ( cd $c && decomposePar -force > log.decomposePar 2>&1 && mpirun --bind-to none -np $np leiaSetFields -parallel > log.leiaSetFields 2>&1 )
    fi
    grep -q '^End' $c/log.leiaSetFields || { echo "$c: leiaSetFields failed"; return 1; }
    local tag=${s}_${pi}_N${N}; [ $np = 1 ] || tag=${tag}_np$np
    [ $np = 1 ] && cp $c/0/alpha $OUT/alpha/$tag.alpha
    cp $c/leiaSetFields.csv $OUT/alpha/$tag.csv
    echo "$tag $(tail -1 $c/leiaSetFields.csv) $(grep '^quadricRoots:' $c/log.leiaSetFields | tail -1)"
}
for s in sphereQ sphereD ellipsoidQ; do
    ( for pi in detrixheAslam quadricRoots; do for N in 32 48 64 96 128; do one_case $s $pi $N; done; done ) > $OUT/log.$s 2>&1 &
done
wait
one_case sphereQ quadricRoots 64 4 > $OUT/log.np4 2>&1
cat $OUT/log.sphereQ $OUT/log.sphereD $OUT/log.ellipsoidQ $OUT/log.np4
