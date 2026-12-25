#!/bin/bash
# A replay arm with a geometry fit and a source model of the semi-Lagrangian step (STATUS 11.49 item 67, arms K0
# and K1, 2026-12-25): leiaReplaySLAdvection -mode clean in a copy of the recorded per-cell case
# qvDropOscN80CellRec (the same mesh, decomposition, fvSolution and psi at t = 0). No momentum equation and no
# surface tension force: the recorded trace velocities of the per-cell coupled run move psi. psi is written every
# 20 steps (the stored times of the coupled runs of item 67) and reconstructed. The replay has no end time: the
# caller stops it by its process id after the last time that it needs.
#
# PRE-REGISTERED (2026-12-25, before the runs). MEASURED on the coupled arm H4 (two-sided element quadric,
# continuation of the light side, cut-cell delivery): the element quadric stays clean (residual 0.010 to 0.012 in
# kappa R about the fit 1, P2, P4 until 3.7 ms), but the two-sided per-cell curvature of a pair of cells across the
# interface, at fixed places near the cell diagonal (x/R = (0.64, 0.49, 0.49) and its mirror images), has a
# residual of 0.35, 0.47, 0.59, 0.78, 1.02, 1.25 at 3.10 to 3.81 ms (1.3 times per 20 steps); the elements there
# fail at 4.2 ms and the run is lost at 4.45 ms. HYPOTHESIS: the loop between the continuation (light-side psi =
# the heavy-side quadric, an extrapolation) and the transport fit (which reads those values at the foot points of
# the heavy-side cells) is unstable for a grid-scale mode, without any force.
#   K0 (control) no source: the largest residual of the cells that hold their closest point stays below 0.3 until
#      4.4 ms and does not grow by more than 1.5 times between 3.1 and 4.4 ms.
#   K1 source heavySideExtension: SUPPORTED if the largest residual grows by more than 2 times between 3.1 and
#      3.8 ms at the places of H4 (or reaches 1). FALSIFIED if it stays within 1.5 times of K0: the growth then
#      needs the force, and the loop continuation-transport is cleared.
#   K2 (pre-registered 2026-12-25, after K1) source heavySideBlendedExtension (the mean of the quadrics of all set
#      cells of the stencil): SUPPORTED if the largest residual between 3.1 and 4.4 ms stays below 0.40 (K1 0.37 to
#      0.58, K0 0.21 to 0.25); FALSIFIED if it is 0.50 or more.
# Read-out: workflow/scripts/sl_replay_curvature_residual.py.
#
# Run inside the image from the clone root, with the core set given by the caller:
#   REC=<recorded case, absolute> [GEOM_FIT=<type>] [SL_SOURCE=<type>] bash workflow/scripts/run_sl_replay_source.sh <name>
set -u
ROOT=$(pwd)
NAME=$1
S=${REC:-$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)}
D=$ROOT/studies/slAmr/$NAME/oscillatingDroplet3D_00000
rm -rf "$D"; mkdir -p "$D"
cd "$S" || exit 1
cp -r constant system case_params.json "$D"/
NP=$(ls -d processor* | wc -l)
for p in $(ls -d processor*); do
    mkdir -p "$D/$p/0"
    cp -r "$p/constant" "$D/$p/"
    cp "$p/0/psi" "$D/$p/0/psi"          # the solver leaves psi in 0 untouched (CLAUDE.md, provenance)
done
cd "$D" || exit 1
foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
foamDictionary -entry writeControl -set timeStep system/controlDict > /dev/null
foamDictionary -entry writeInterval -set 20 system/controlDict > /dev/null
if [ -n "${GEOM_FIT:-}" ]; then
    foamDictionary -entry levelSet.geometryFit.type -set "$GEOM_FIT" system/fvSolution > /dev/null
fi
if [ -n "${SL_SOURCE:-}" ]; then
    foamDictionary -entry levelSet.semiLagrangian.source -set "{ type $SL_SOURCE; }" system/fvSolution > /dev/null
fi
echo "geometry fit: $(foamDictionary -entry levelSet.geometryFit.type -value system/fvSolution 2>/dev/null); source: $(foamDictionary -entry levelSet.semiLagrangian.source.type -value system/fvSolution 2>/dev/null); write: $(foamDictionary -entry writeControl -value system/controlDict) $(foamDictionary -entry writeInterval -value system/controlDict)"
mpirun --bind-to none -np $NP leiaReplaySLAdvection -parallel -mode clean -record $S > log.leiaReplaySLAdvection 2>&1
echo "replay rc=$?"
