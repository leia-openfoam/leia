#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --exclusive
#SBATCH --constraint=i02
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-balance/logs/%x.%j.out
#SBATCH -e inv-balance/logs/%x.%j.err
# inv-balance (REPORT-inv-balance.md): rows PLIC6 and G6xnK of one N 128 case at several rank counts and
# decompositions, interleaved in one job on one exclusive node (type i02 = mpsd).
# Env: CASE (S3_N128_co0.5|D_N128_co0.5), FLOW (shear|defo), GROUP, SPECS = "label:row:np:decomp:prof ..."
#   row PLIC6 = fvSolution of roundN/CASE/PLIC6_r1; G6xnK = fvSolution of roundN/CASE/G6xn_r1 + ringLinearStencilWhenNew true;
#   + davofFewSyncs true; (the current row since 2026-12-07). decomp = name of $B/dicts/<decomp>. prof 0|1.
# One base directory per (np, decomp): mesh copied from roundN, fields initialised once, decomposed once; each row
# runs in it after its fvSolution is put in place and the written times and postProcessing are removed.
JOBSTART=$(date +%s)
W=${SLURM_SUBMIT_DIR:?}
B=$W/inv-balance
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $W/leia/etc/leia-env.sh || exit 1
: ${GROUP:?} ${SPECS:?}  # rb2: SPECS = "label:row:np:decomp:prof:map:case:flow", map = default | pack (--map-by ppr:8:numa --bind-to core: 8 ranks per NUMA domain of 13 cores, the density of 64 ranks)
echo "job $SLURM_JOB_ID CASE $CASE GROUP $GROUP node $(hostname) cpus $(nproc) $(date)"
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) solver $(md5sum $(command -v davofAdvectorFoam) | cut -c1-8) leia head $(git -C $W/leia log --oneline -1 | cut -c1-8)"
R=$B/runs/$GROUP; RES=$B/results/$GROUP
mkdir -p $R $RES
prep() {  # np decomp
  local D=$R/base_${CASE}_$1_$2
  if [ -f $D/.ready ]; then return 0; fi
  rm -rf $D; mkdir -p $D/constant
  (cd $W/roundN/src/$CASE/K10 && tar cf - --exclude=constant/polyMesh 0.org system constant *.stl) | (cd $D && tar xf -)
  cp -r $N0/PLIC6_r1/constant/polyMesh $D/constant/polyMesh
  cp $N0/G6xn_r1/system/fvSolution $D/system/fvSolution
  cp $N0/G6xn_r1/system/controlDict $D/system/controlDict
  cp $B/dicts/$2 $D/system/decomposeParDict
  sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $1;/" $D/system/decomposeParDict
  case $2 in simpleX|simpleY|simpleZ|hier*) echo "WARNING: coeffs n of $2 are for 64 domains";; esac
  (cd $D && rm -rf 0 && cp -r 0.org 0 && davofInitFields > log.initFields 2>&1)
  if [ $FLOW = shear ]; then (cd $D && davofInitShearFlow3D > log.initShear 2>&1); fi
  (cd $D && decomposePar -force > log.decomposePar 2>&1) || { echo "DECOMPOSE FAILED $D"; return 1; }
  echo "BASE $1 $2: $(grep -a -E 'Number of processor faces' $D/log.decomposePar) | $(grep -a 'Max number of cells' $D/log.decomposePar)"
  touch $D/.ready
}
for spec in $SPECS; do
  IFS=: read label row np decomp prof map CASE FLOW <<< "$spec"; N0=$W/roundN/$CASE
  el=$(( $(date +%s) - JOBSTART ))
  if [ $el -gt 1500 ]; then echo "SKIP $label (elapsed $el s)"; continue; fi
  prep $np $decomp || continue
  D=$R/base_${CASE}_${np}_${decomp}
  cd $D
  rm -rf processor*/[1-9]* processor*/0.[0-9]* postProcessing log.davofAdvectorFoam log.bind
  case $row in
    PLIC6) cp $N0/PLIC6_r1/system/fvSolution system/fvSolution;;
    G6xnK) cp $N0/G6xn_r1/system/fvSolution system/fvSolution
           sed -i '/^ *ringLinearExplicitCentroids true;/a\        ringLinearStencilWhenNew true;\n        davofFewSyncs true;' system/fvSolution;;
  esac
  if [ "$prof" = 1 ]; then sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active true;/' system/controlDict; else sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict; fi
  echo "RUN $label row $row np $np decomp $decomp prof $prof; diff of fvSolution against roundN $row source:"
  case $row in PLIC6) diff $N0/PLIC6_r1/system/fvSolution system/fvSolution;; *) diff $N0/G6xn_r1/system/fvSolution system/fvSolution;; esac
  echo "diff of controlDict against roundN:"; diff $N0/G6xn_r1/system/controlDict system/controlDict
  echo "end of diff"
  t0=$(date +%s)
  MAPOPT=""; [ "$map" = pack ] && MAPOPT="--map-by ppr:8:numa --bind-to core"; echo "mpirun options: $MAPOPT"; mpirun -np $np $MAPOPT --report-bindings davofAdvectorFoam -parallel > log.davofAdvectorFoam 2> log.bind; rc=$?
  t1=$(date +%s)
  f=$(ls postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  ex=$(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print $3}')
  E=$(tail -1 $f 2>/dev/null | awk '{print $2, $3, $4}')
  ref=$(tail -1 $(ls $N0/${row%K}_r1/postProcessing/volumeFractionError/*/volumeFractionError.dat | head -1) | awk '{print $2, $3, $4}')
  steps=$(grep -a -c '^Time = ' log.davofAdvectorFoam)
  echo "RESULT $label rc=$rc np $np decomp $decomp prof $prof steps $steps ExecutionTime $ex wall $((t1-t0)) E: $E | roundN 64-rank scotch $row: $ref | equal $([ "$E" = "$ref" ] && echo yes || echo NO)"
  printf 'map=%s\ncase=%s\nlabel=%s\nrow=%s\nnp=%s\ndecomp=%s\nprof=%s\nrc=%s\nsteps=%s\nexec=%s\nwall=%s\nE=%s\nEref=%s\nnode=%s\njob=%s\n' "$map" "$CASE" "$label" "$row" "$np" "$decomp" "$prof" "$rc" "$steps" "$ex" "$((t1-t0))" "$E" "$ref" "$(hostname)" "$SLURM_JOB_ID" > $RES/$label.res
  grep -a -m 8 'bound to' log.bind > $RES/$label.bind
  cp log.decomposePar $RES/$label.decomposePar.log 2>/dev/null
  if [ "$prof" = 1 ]; then
    for p in processor*; do for t in $(ls $p | grep -E '^[0-9.e-]+$'); do
      [ -f $p/$t/uniform/profiling ] && { mkdir -p $RES/$label/prof/$p; cp $p/$t/uniform/profiling $RES/$label/prof/$p/$t; }
    done; done
    python3 $B/rb_count.py proc $D $label $RES/$label.counts.tsv || echo "COUNT FAILED $label"
  fi
  cd $W
done
echo "RB-DONE $(date)"
