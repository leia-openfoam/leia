#!/bin/bash
# k1_psi_error.sh <study dir>...   (run inside the tree, with OpenFOAM and etc/leia-env.sh sourced)
# The error of psi at the last written time of every case of the studies k1Translation* and k1Rotation* of the pre-print
# (STATUS 11.56): writes <case>/psiError.csv with workflow/scripts/sl_psi_error.py. The exact field is the quadratic
# sphere with R = 0.15 about (2.1, 0.5, 0.5) for the translation (start (0.5, 0.5, 0.5), velocity (1, 0, 0), T = 1.6)
# and about (0.5, 0.5, 0.75) for the rotation (one revolution). The workflow does not run this step.
HERE=$(cd "$(dirname "$0")" && pwd)
for s in "$@"; do
  case "$(basename "$s")" in
    *Translation*) C="2.1 0.5 0.5";;
    *Rotation*)    C="0.5 0.5 0.75";;
    *) echo "$s: not a translation or rotation study"; continue;;
  esac
  for c in "$s"/*_0*/; do
    [ -f "$c/log.leiaSemiLagrangeLevelSetFoam" ] || continue
    [ "$(tail -n 5 "$c/log.leiaSemiLagrangeLevelSetFoam" | grep -c '^End')" = 1 ] || { echo "$c: not complete"; continue; }
    ( cd "$c" && postProcess -func writeCellCentres -latestTime > log.writeCellCentres 2>&1
      python3 "$HERE/sl_psi_error.py" . $C 0.15 > log.psiError 2>&1; echo "$c: $(tail -n 1 log.psiError | cut -c1-120)" )
  done
done
