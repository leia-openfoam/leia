#!/bin/bash
# Reconstruct ONE time of a decomposed case: reconstruct_time.sh 0|latest
#
# Run in the case directory (serial, OpenFOAM environment loaded). A dynamic mesh that blastAMR
# has redistributed (load balancing) writes processor*/<time>/polyMesh WITHOUT the files
# *ProcAddressing, so reconstructPar stops with "cannot find ... pointProcAddressing"
# (MEASURED 2026-12-03, config/slAmr/amrTranslatingGuard5Amr3D.yaml). For such a time this script
# first runs reconstructParMesh, which merges the processor meshes and writes the addressing,
# then reconstructPar. A time without its own processor mesh, or with the addressing, goes
# directly to reconstructPar, as before (inert for every static or not redistributed case).
set -u
which=${1:?usage: reconstruct_time.sh 0|latest}
if [ "$which" = latest ]; then
    t=$(ls -1 processor0 | grep -E '^[0-9.eE+-]+$' | sort -g | tail -1)
    sel="-latestTime"
else
    t=0
    sel="-time 0"
fi
pm=processor0/$t/polyMesh
if [ -f "$pm/faces" ] && [ ! -f "$pm/pointProcAddressing" ]; then
    echo "[leia] reconstruct_time: processor mesh of time $t has no addressing (redistributed); reconstructParMesh first"
    reconstructParMesh $sel -withZero || exit $?
fi
reconstructPar $sel -withZero
