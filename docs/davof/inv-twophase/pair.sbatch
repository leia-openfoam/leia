#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-twophase/logs/%x.%j.out
#SBATCH -e inv-twophase/logs/%x.%j.err
# inv-twophase, addendum 3: several rows of tp.sbatch one after the other in ONE job (same node).
# Env: PAIR (space-separated ROW:TAG), EDIT, WINS, FO2, LMD5 as tp.sbatch. Submit from $W.
W=${SLURM_SUBMIT_DIR:?}
: ${PAIR:?} ${LMD5:?}
echo "pair job $SLURM_JOB_ID node $(hostname) $(date) PAIR [$PAIR] EDIT [$EDIT] WINS [$WINS] FO2 [$FO2]"
for spec in $PAIR; do
  IFS=: read ROW TAG <<< "$spec"
  export ROW TAG
  bash $W/inv-twophase/tp.sbatch
done
echo "PAIR-DONE $(date)"
