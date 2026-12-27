#!/bin/bash
# Starts one run of item 90 in the image, on the host.
#   launch_bubble.sh <arm> <case> <N> <cores> <out name> [<end time>]
#   launch_bubble.sh published <case folder in the image> <N> <cores> <out name>      (gate G5, run_published.sh)
# BUBBLE_ROOT: the host folder bound to /leia (the leia trees, images/, TwoPhaseFlowHF/); BUBBLE_TREE: the built tree
# (default leia-bubble90) that holds the harness and the binaries; the runs go to <root>/runs90/<out name>.
R=${BUBBLE_ROOT:?}; T=${BUBBLE_TREE:-leia-bubble90}
ARM=$1; CASE=$2; N=$3; CORES=$4; OUT=$5; TEND=${6:-}
printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "item90 $OUT" "tree $T, cores $CORES" >> "$R/jobs.tsv"
mkdir -p "$R/runs90"
taskset -c "$CORES" apptainer exec --cleanenv --no-home -B "$R:/leia" --pwd "/leia/$T" "$R/images/solver-comparison.sif" \
    bash -c "export HOME=/leia/home LEIA_TPF_DIR=/leia/TwoPhaseFlowHF BUBBLE_CORES=$CORES SNAP=${SNAP:-0.1} BUBBLE_SET='${BUBBLE_SET:-}'
             source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh
             if [ $ARM = published ]; then bash workflow/scripts/rising_bubble/run_published.sh $CASE $N /leia/runs90/$OUT
             else bash workflow/scripts/rising_bubble/run_bubble.sh $ARM $CASE $N /leia/runs90/$OUT $TEND; fi" > "$R/runs90/$OUT.log" 2>&1
echo "$OUT DONE $(date -u +%FT%TZ) $(tail -2 "$R/runs90/$OUT.log" | tr '\n' ' ')" >> "$R/runs90/done.log"
