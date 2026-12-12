#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --exclusive
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -J cx_dam
#SBATCH -o inv-convex256/logs/%x.%j.out
#SBATCH -e inv-convex256/logs/%x.%j.err
# inv-convex256: dam-break window T0 -> T1 restarted from the stored KCX run (roundKCX/dam/DKCX) at T0,
# rows interleaved (ORDER = space-separated row names, repeated), row keys in ROWKEYS ("name:keys" with keys
# '+'-joined key=value tokens inserted after 'ringLinearExplicitCentroids true;', or '-').
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-convex256
: ${T0:?} ${T1:?} ${ORDER:?} ${ROWKEYS:?} ${LMD5:?}
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $P/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID dam window $T0 -> $T1 node $(hostname) $(date) mpirun $(command -v mpirun)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5"; ldd $(command -v davofInterIsoFoam) | grep leiaDavof
if [ "$L5" != $LMD5 ] || [ "$S5" != 58b14668 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
S=$W/roundKCX/dam/DKCX
i=0
for row in $ORDER; do
  i=$((i+1))
  keys=$(for rk in $ROWKEYS; do [ "${rk%%:*}" = "$row" ] && echo "${rk#*:}"; done)
  C=$P/dam/${row}_$i
  rm -rf $C; mkdir -p $C
  cp -r $S/system $S/constant $C/
  for p in $S/processor*; do b=$(basename $p); mkdir -p $C/$b; cp -r $p/constant $C/$b/; cp -r $p/$T0 $C/$b/; done
  cd $C
  if [ -n "$keys" ] && [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do sed -i "/^ *ringLinearExplicitCentroids true;/a\\        ${k/=/ };" system/fvSolution; done
  fi
  foamDictionary -entry endTime -set $T1 system/controlDict > /dev/null
  foamDictionary -entry writeInterval -set 1 system/controlDict > /dev/null
  echo "RUN $row ($i) keys $keys; diff against the stored DKCX:"; diff $S/system/fvSolution system/fvSolution; diff $S/system/controlDict system/controlDict
  mpirun -np 8 davofInterIsoFoam -parallel > log.solver 2>&1; rc=$?
  n=$(grep -a -c '^Time = ' log.solver)
  ex=$(grep -a '^ExecutionTime' log.solver | tail -n 1 | awk '{print $3}')
  last=$(grep -a '^Time = ' log.solver | tail -n 1)
  pit=$(grep -a 'Solving for p_rgh' log.solver | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
  ps=$(grep -a -c 'Solving for p_rgh' log.solver)
  echo "RESULT $row rep $i rc=$rc steps $n last [$last] ExecutionTime $ex p_rgh_solves $ps p_rgh_iterations $pit opposed_lines $(grep -a -c 'convex only in cells whose ring' log.solver) limit_lines $(grep -a -c 'ringLinear limit on' log.solver) convex_lines $(grep -a -c 'ringLinear convex on' log.solver)"
  cd $W
done
echo "DAM-DONE $(date)"
