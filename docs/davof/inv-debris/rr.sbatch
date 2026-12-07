#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -J dbr_rr
#SBATCH -o inv-debris/logs/%x.%j.out
#SBATCH -e inv-debris/logs/%x.%j.err
# inv-debris (REPORT-inv-debris.md): short jet runs from t = 0, rows one variable each against JSu / JGu of round JU.
# Env: RND (folder name), ROWS (space separated), END (end time), FROZEN (0|1: U and phi of JSu at 2e-4, frozenFlow yes)
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-debris
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
: ${RND:?} ${ROWS:?} ${END:?} ${FROZEN:=0}
ROWS=${ROWS//+/ }
echo "job $SLURM_JOB_ID RND $RND ROWS $ROWS END $END FROZEN $FROZEN node $(hostname) $(date)"
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) davofInterIsoFoam $(md5sum $(command -v davofInterIsoFoam) | cut -c1-8) interIsoFoam $(md5sum $(command -v interIsoFoam) | cut -c1-8)"
echo "lib in use: $(ldd $(command -v davofInterIsoFoam) | grep leiaDavof)"
for row in $ROWS; do
  case $row in
    P*) SRC=$I/d0/JSu; APP=interIsoFoam;;
    *)  SRC=$I/d0/JGu; APP=davofInterIsoFoam;;
  esac
  C=$I/$RND/$row
  rm -rf $C; mkdir -p $C
  cp -r $SRC/0 $SRC/constant $SRC/system $C/
  cd $C || exit 1
  rm -f system/d0Dict system/alphaBinsDict
  F=system/fvSolution; E='solvers/"alpha.water.*"'
  # the row's one variable (key suffix after the base name P / G)
  case $row in
    P|G) ;;
    GnP) foamDictionary -entry "$E/normalModel" -set plicRDF $F > /dev/null;;
    GnoGrad) foamDictionary -entry "$E/ringLinearGradAlpha" -set false $F > /dev/null;;
    GnoX) foamDictionary -entry "$E/ringLinearExplicitCentroids" -set false $F > /dev/null;;
    GxN) foamDictionary -entry "$E/ringLinearExplicitNewton" -add true $F > /dev/null;;
    Gyo) foamDictionary -entry "$E/normalModel" -set youngs $F > /dev/null;;
    GxS) foamDictionary -entry "$E/ringLinearExcludeSelf" -add true $F > /dev/null;;
    Gw10) foamDictionary -entry "$E/ringLinearKernelWidth" -set 1.0 $F > /dev/null;;
    *) echo "unknown row $row"; continue;;
  esac
  if [ "$FROZEN" = 1 ]; then
    cp $I/d0/JSu/${FROZEN_T:-0.0002}/U $I/d0/JSu/${FROZEN_T:-0.0002}/phi 0/; echo "frozen U, phi from JSu ${FROZEN_T:-0.0002}"
    foamDictionary -entry PIMPLE/frozenFlow -add true $F > /dev/null
  fi
  foamDictionary -entry endTime -set $END system/controlDict > /dev/null
  echo "ROW $row app $APP; diffs against $SRC:"
  diff $SRC/system/fvSolution $F; diff $SRC/system/controlDict system/controlDict | grep -v endTime
  decomposePar > log.decomposePar 2>&1 || echo "decomposePar failed"
  t0=$(date +%s)
  mpirun -np 8 $APP -parallel > log.solver 2>&1; rc=$?
  t1=$(date +%s)
  echo "ROW $row rc=$rc wall $((t1-t0)) s: $(grep -a '^Time = ' log.solver | tail -n 1) ; $(grep -a '^ExecutionTime' log.solver | tail -n 1)"
  echo "  steps $(grep -a -c '^Time = ' log.solver) ; p_rgh iterations $(grep -a 'Solving for p_rgh' log.solver | awk '{s+=$NF} END {print s+0}') ; max Courant $(grep -a '^Courant Number' log.solver | awk '{if ($6+0 > m) m = $6+0} END {print m}')"
  grep -a 'Phase-1 volume fraction' log.solver | awk 'NR%200==0' | cut -c1-140
  reconstructPar -time '0.0001:' > log.reconstructPar 2>&1 || echo "reconstructPar failed"
  cp $I/d0dict system/d0Dict
  postProcess -dict system/d0Dict -fields '(alpha.water alphaf.water phi)' -time '0.0001:' > log.d0 2>&1 || echo "postProcess rc $?"
  grep -a '^D0' log.d0 | grep -v jetInlet
  rm -rf processor*
done
echo "RR-DONE $(date)"
