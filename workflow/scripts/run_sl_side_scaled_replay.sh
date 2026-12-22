#!/bin/bash
# THE SIDE-SCALED FIT IN THE TRANSPORT ON THE RECORDED VELOCITY (2026-12-22, STATUS 11.49 item 57; supervisor on the
# proposal "use the side-scaled fit in the transport, replay the recorded velocity, and see whether the corrugation
# falls": "Do this with a separate answer").
#
# leiaReplaySLAdvection -mode clean in a copy of the recorded case (the same mesh, decomposition and psi at t = 0),
# with levelSet semiLagrangian reconstruction set to <reconstruction>. Arms: the production word
# cubicLatticeWallTensorKeptInflow (the control: it must equal the clean replay of item 43) and
# cubicLatticeSideScaled (the production data model with the side-scaled quadric in the cells whose lattice holds both
# signs of psi; only the value that the transport copies changes).
#
# PRE-REGISTERED READ-OUT (2026-12-22, before the runs; the static one-step test of item 56 gave a relative difference
# of the two fits of 2 to 2.5 % of the step near the zero set). Measure: side_scaled_fit_test.py --kinds cell
# --alpha fromPsi on the replayed psi at the write times: the grid-scale rms of the PER-CELL curvature against the
# fitted ellipsoid (roughRms R; the clean replay has 0.04 to 0.05 from 5 ms on).
#   Y0 (control) the production arm in this tree gives psi equal to the clean replay of item 43 at every write time
#      (largest difference below 1e-12 of h).
#   Y1 SUPPORTED if roughRms R of the side-scaled arm is at most half of the control's at every write time from 5 ms
#      on. FALSIFIED if it is above 0.77 of the control's (a fall below 1.3 times) at those times: the smooth quadric
#      across the jump of |grad psi| is then not what makes the grid-scale curvature on this velocity.
#      CAUTION, written before the run: the recorded velocity holds the response of the capillary force to the
#      corrugation of the ORIGINAL run. A fall is evidence for the source. No fall is weaker evidence against it,
#      because the recorded velocity can imprint the corrugation by itself.
#   Y2 the mode-2 amplitude of the side-scaled arm stays within 2 % of |m2(0)| of the control at every write time.
#   Y3 (counter) the cells with gamma out of bounds stay below 1 % of the cells with both signs in every printed
#      update; the rms of gamma is reported (the jump of |grad psi|).
#
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced:
#   bash workflow/scripts/run_sl_side_scaled_replay.sh <recorded case> <out dir> <reconstruction>
set -u
S=$1; D=$2; RECON=$3
rm -rf "$D"; mkdir -p "$D"
cd "$S" || exit 1
cp -r constant system case_params.json "$D"/
NP=$(ls -d processor* | wc -l)
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"; cp -r "$p/constant" "$D/$p/"; cp "$p/0/psi" "$D/$p/0/psi"
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
foamDictionary -entry levelSet.semiLagrangian.reconstruction -set "$RECON" system/fvSolution > /dev/null
foamDictionary -entry levelSet.recordAdvection -value system/fvSolution > /dev/null 2>&1 && \
    foamDictionary -entry levelSet.recordAdvection -set false system/fvSolution > /dev/null
echo "reconstruction: $(foamDictionary -entry levelSet.semiLagrangian.reconstruction -value system/fvSolution)"
mpirun --bind-to none -np "$NP" leiaReplaySLAdvection -parallel -mode clean -record "$S" > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
grep "cubicLatticeSideScaled:" log.leiaReplaySLAdvection | awk 'NR<=2 || NR%4==0' | cut -c1-220
reconstructPar -withZero -fields '(psi)' > log.reconstructPar 2>&1; echo "reconstruct rc=$?"
