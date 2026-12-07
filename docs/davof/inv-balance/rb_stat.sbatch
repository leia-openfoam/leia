#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-balance/logs/%x.%j.out
#SBATCH -e inv-balance/logs/%x.%j.err
# inv-balance, static read-out (REPORT-inv-balance.md, S1/S2): interface cells per rank of the stored
# round-N runs (scotch, 64 ranks) and of candidate decompositions (decomposePar -cellDist on the same mesh).
# Env: CASE (S3_N128_co0.5 | D_N128_co0.5), CANDS (names of $B/dicts/<name>). Submit from $W.
W=${SLURM_SUBMIT_DIR:?}
B=$W/inv-balance
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
: ${CASE:?} ${CANDS:?}
echo "job $SLURM_JOB_ID CASE $CASE CANDS $CANDS node $(hostname) $(date)"
S=$B/stat/$CASE
mkdir -p $S
OUT=$S/counts.tsv
rm -f $OUT
for row in PLIC6 G6xn; do
  python3 $B/rb_count.py proc $W/roundN/$CASE/${row}_r1 $row $OUT $S/idx || echo "COUNT FAILED $row"
done
echo "counted stored runs $(date)"
SRC=$W/roundN/$CASE/PLIC6_r1
for c in $CANDS; do
  C=$S/cand_$c
  rm -rf $C; mkdir -p $C/constant $C/0
  ln -s $SRC/constant/polyMesh $C/constant/polyMesh
  cp -r $SRC/system $C/system
  cp $B/dicts/$c $C/system/decomposeParDict
  case $c in scotchW*)
    w=${c#scotchW}
    python3 $B/rb_count.py weight $SRC $S/idx/G6xn_0.idx $w $C/0/wband;;
  esac
  t0=$(date +%s)
  (cd $C && decomposePar -cellDist -no-fields -force > log.decomposePar 2>&1); rc=$?
  echo "CAND $c rc=$rc $(( $(date +%s) - t0 )) s; $(grep -a -E 'Number of processor faces' $C/log.decomposePar) | $(grep -a -E 'Max number of cells' $C/log.decomposePar) | $(grep -a -E 'Max number of faces between' $C/log.decomposePar)"
  rm -rf $C/processor*
  if [ -f $C/constant/cellDecomposition ]; then
    python3 $B/rb_count.py cand $C/constant/cellDecomposition 64 "$S/idx/*.idx" $c $OUT
  else
    echo "NO cellDecomposition for $c"; tail -n 20 $C/log.decomposePar
  fi
  rm -f $C/0/cellDist
done
echo "RBSTAT-DONE $(date)"
