#!/bin/bash
# inv-thinliquid: finishes rows whose job ran every window and reconstructed the compared times but
# could not store the fields (no numpy in the compute nodes' /usr/bin/python3 before tl_post.py
# called an environment that has it). Stores npz/<row>.npz and removes the row's field files, as
# the end of a row in tl.sbatch. Reads binary fields of at most 1.16 million cells: seconds.
# Usage: tl_fin.sh ROW:RES ...   (run on the login node from anywhere)
I=/work/scratch/tm83tomy/davof/agents/iterlin/inv-thinliquid
PYN=$HOME/miniconda3/envs/lband-snakemake/bin/python
mkdir -p $I/npz
for spec in "$@"; do
  TAG=${spec%%:*}; RES=${spec##*:}
  C=$I/runs/$TAG
  cd $C || continue
  if [ -f .row_done ]; then echo "$TAG already stored"; continue; fi
  last=$(ls log.solver.[0-9] | tail -n 1)
  if [ ! -f 0.3/alpha.water ] || ! grep -a -q '^End' $last; then echo "$TAG not finished or not reconstructed"; continue; fi
  $PYN $I/tl_post.py $C $RES $I/npz/$TAG.npz; prc=$?; echo "tl_post rc $prc"
  if [ $prc = 0 ] && [ -s $I/npz/$TAG.npz ]; then
    rm -rf processor* geom dynamicCode 0 0.1 0.2 0.24 0.28 0.3
    [ "$RES" != 1 ] && rm -rf constant/polyMesh
    touch .row_done
    echo "row $TAG stored, field files removed, files left in the row folder: $(find . -type f | wc -l)"
  fi
done
