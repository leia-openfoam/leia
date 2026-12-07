#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-wisps/logs/%x.%j.out
#SBATCH -e inv-wisps/logs/%x.%j.err
# inv-wisps (REPORT-inv-wisps.md): dam break restart windows from the stored
# fields of round DB2 at T0. Env: RND (round folder), ROWS, T0, END, [BIN main|own].
# Rows are copied, never run in $W/dambreak2 (read only).
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-wisps
: ${RND:?} ${ROWS:?} ${T0:?} ${END:?}
BIN=${BIN:-main}
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
if [ $BIN = own ]; then . $I/leia/etc/leia-env.sh || exit 1; else . $W/leia/etc/leia-env.sh || exit 1; fi
echo "job $SLURM_JOB_ID RND $RND ROWS $ROWS T0 $T0 END $END BIN $BIN node $(hostname) $(date)"
LIBMD5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8)
SOLMD5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
echo "md5 libleiaDavof.so $LIBMD5 davofInterIsoFoam $SOLMD5 ($FOAM_USER_LIBBIN)"
ldd $(command -v davofInterIsoFoam) | grep leiaDavof

E='solvers/"alpha.water.*"'
setup_row () {
  local row=$1 src fvs
  case $row in
    P|P25|Pr) src=DP; fvs=DP;;
    KP|KP25|KPc) src=DK; fvs=DP;;
    *) src=DK; fvs=DK;;
  esac
  local C=$I/$RND/$row
  rm -rf $C; mkdir -p $C
  cp -r $W/dambreak2/$src/system $W/dambreak2/$src/constant $C/
  cp $W/dambreak2/$fvs/system/fvSolution $C/system/fvSolution
  for p in $(seq 0 7); do
    mkdir -p $C/processor$p
    cp -r $W/dambreak2/$src/processor$p/constant $W/dambreak2/$src/processor$p/$T0 $C/processor$p/
  done
  cd $C
  rm -f system/alphaBinsDict
  case $row in
    KnP) sed -i 's/^\( *normalModel\) *ringLinear;/\1     plicRDF;/' system/fvSolution;;
    KnPv) sed -i 's/^\( *normalModel\) *ringLinear;/\1     plicRDF;/; s/^\( *positioning\) *ccs;/\1     vofCutCell;/' system/fvSolution;;
    Kc0) sed -i 's/^\( *ringLinearCorrection\) *true;/\1 false;/' system/fvSolution;;
    KxF) sed -i 's/^\( *ringLinearExplicitCentroids\) *true;/\1 false;/' system/fvSolution;;
    KxC) sed -i '/^ *ringLinearExplicitCentroids true;/a\        ringLinearExplicitCCS true;' system/fvSolution;;
    Kw10) sed -i 's/^\( *ringLinearKernelWidth\) *0.75;/\1 1.0;/' system/fvSolution;;
    KrA) sed -i 's/^\( *normalModel\) *ringLinear;/\1     ringArea;/' system/fvSolution;;
    Koff) sed -i 's/^\( *ringLinearDiag\) *false;/\1   true;/' system/fvSolution;;
    KX) sed -i 's/^\( *ringLinearDiag\) *false;/\1   true;/; /^ *ringLinearExplicitCentroids true;/a\        ringLinearConvex true;' system/fvSolution;;
  esac
  case $row in
    *25) sed -i 's/^maxCo .*/maxCo           0.25;/; s/^maxAlphaCo .*/maxAlphaCo      0.25;/' system/controlDict;;
  esac
  case $row in
    KG*) ;;  # variants of later rounds: keys applied by EDIT_<row> below
  esac
  ed=EDIT_$row; [ -n "${!ed}" ] && eval "${!ed}"
  sed -i 's/^writeInterval .*/writeInterval   0.02;/; s/^startFrom .*/startFrom       latestTime;/' system/controlDict
  cat $I/wispsFO >> system/controlDict
  foamDictionary -entry endTime -set $END system/controlDict > /dev/null
  echo "----- $row: source fields $src, fvSolution of $fvs; diff of system against dambreak2/$src"
  diff -r $W/dambreak2/$src/system $C/system | grep -v '^[<>] *//' | grep -v -E '^> *(#|$)' | head -60
  echo "----- end diff $row"
  case $row in
    Kc|KPc)
      cp $I/cleanDict system/cleanDict
      mpirun -np 8 postProcess -parallel -dict system/cleanDict -time $T0 -fields '(alpha.water alphaf.water phi)' > log.clean 2>&1
      echo "clean rc=$? $(grep -a WISPCLEAN log.clean)"
      grep -a -q WISPCLEAN log.clean || { echo "CLEAN FAILED $row"; tail -n 20 log.clean | cut -c1-200; return 1; }
      ;;
  esac
}

for row in $ROWS; do
  setup_row $row || continue
  cd $I/$RND/$row || exit 1
  mpirun -np 8 davofInterIsoFoam -parallel > log.solver 2>&1; rc=$?
  t1=$(grep -a '^Time = ' log.solver | tail -n 1)
  n=$(grep -a -c '^Time = ' log.solver)
  np=$(grep -a 'Solving for p_rgh' log.solver | sed 's/.*No Iterations //' | awk '{s+=$1} END{print s}')
  ex=$(grep -a '^ExecutionTime' log.solver | tail -n 1)
  echo "ROW $row rc=$rc last [$t1] steps $n p_rgh_iter $np | $ex | host $(hostname) | md5 lib $LIBMD5 solver $SOLMD5"
  [ $rc -ne 0 ] && tail -n 30 log.solver | cut -c1-250
done
echo "WW-DONE $(date)"
