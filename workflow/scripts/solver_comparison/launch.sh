#!/bin/bash
# Starts one run of item 88 in the image, on the host. Usage: launch.sh <arm> <case> <N> <L> <cores> <out name> [<steps>]
# CMP_ROOT: the host folder bound to /leia (the leia trees, images/, TwoPhaseFlowHF/); the harness runs from the
# tree CMP_HARNESS (default leia-cmp88), the leia binaries from CMP_TREE (default leia-amr-ve8).
R=${CMP_ROOT:?}; H=${CMP_HARNESS:-leia-cmp88}; T=${CMP_TREE:-leia-amr-ve8}
ARM=$1; CASE=$2; N=$3; L=$4; CORES=$5; OUT=$6; SEG=${7:-0}
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "item88 $OUT" "tree $T, cores $CORES" >> "$R/jobs.tsv"
mkdir -p "$R/$H/runs"
# interFlow: 7564767 of the fork tmaric/TwoPhaseFlow, branch performance-engineering = upstream master ba10702 plus the fix of the
# RDF curvature at processor boundaries (STATUS 11.49 item 63); ifu: the older build, whose RDF.C has no fix
case $ARM in ifu) TPF=TwoPhaseFlowHF;; *) TPF=TwoPhaseFlowRDFfix;; esac; TPF=${CMP_TPF:-$TPF}
taskset -c "$CORES" apptainer exec --cleanenv --no-home -B "$R:/leia" --pwd "/leia/$H" "$R/images/solver-comparison.sif" \
    bash -c "export HOME=/leia/home LEIA_TPF_DIR=/leia/$TPF CMP_CORES=$CORES CMP_SNAP=${CMP_SNAP:-1e-4} CMP_SEGSNAP=${CMP_SEGSNAP:-0} CMP_DT=${CMP_DT:-capillary} CMP_DTFRAC=${CMP_DTFRAC:-1} CMP_STF=${CMP_STF:-} CMP_TEND=${CMP_TEND:-}
             source /usr/lib/openfoam/openfoam2606/etc/bashrc; cd /leia/$T; . ./etc/leia-env.sh; cd /leia/$H
             bash workflow/scripts/solver_comparison/run_case.sh $ARM $CASE $N $L /leia/$H/runs/$OUT $SEG" > "$R/$H/runs/$OUT.log" 2>&1
echo "$OUT DONE $(date -u +%FT%TZ) $(tail -1 "$R/$H/runs/$OUT.log")" >> "$R/$H/runs/done.log"
