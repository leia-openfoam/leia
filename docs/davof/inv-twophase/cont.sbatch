#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-twophase/logs/%x.%j.out
#SBATCH -e inv-twophase/logs/%x.%j.err
# inv-twophase: runs the windows of a row again that its job did not finish within the time limit.
# The case folder of tp.sbatch is kept. The first window to run is the one after the last window
# end (0.76, else 0.5) whose state is stored. The time folders after that state are removed, so
# every window starts from the stored state at its start as in the protocol.
# Env: ROW, TAG, LMD5. Submit from $W.
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-twophase
: ${ROW:?} ${TAG:?} ${LMD5:?}
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID CONT ROW $ROW TAG $TAG node $(hostname) $(date)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5"
if [ "$L5" != "$LMD5" ] || [ "$S5" != 58b14668 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
C=$I/runs/$TAG
cd $C || exit 1
# a window end counts as stored only if the window's log reached it
if [ -d processor7/0.76 ] && grep -a -q '^Time = 0.76$' log.solver.3; then FROM=0.76; i0=4; ENDS="1"
elif [ -d processor7/0.5 ] && grep -a -q '^Time = 0.5$' log.solver.2; then FROM=0.5; i0=3; ENDS="0.76 1"
else echo "no stored window end, STOP"; exit 4; fi
for k in 3 4; do [ $k -ge $i0 ] && [ -f log.solver.$k ] && mv log.solver.$k log.partial.$k; done
for p in processor*; do
  for d in $p/*; do
    b=$(basename $d)
    echo "$b" | grep -q -E '^[0-9.]+$' || continue
    if awk -v a="$b" -v f="$FROM" 'BEGIN {exit !(a > f + 1e-9)}'; then rm -rf "$d"; fi
  done
done
echo "CONT from $FROM, windows ending at [$ENDS], latest time folders: $(ls processor0 | grep -E '^[0-9.]+$' | sort -g | tail -2 | tr '\n' ' ')"
i=$((i0-1))
for END in $ENDS; do
  i=$((i+1))
  foamDictionary -entry endTime -set $END system/controlDict > /dev/null
  mpirun -np 8 davofInterIsoFoam -parallel > log.solver.$i 2>&1; rc=$?
  n=$(grep -a -c '^Time = ' log.solver.$i)
  pit=$(grep -a 'Solving for p_rgh' log.solver.$i | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
  ex=$(grep -a '^ExecutionTime' log.solver.$i | tail -n 1 | awk '{print $3}')
  last=$(grep -a '^Time = ' log.solver.$i | tail -n 1 | awk '{print $3}')
  echo "WIN $TAG $i END $END rc=$rc steps $n last $last p_rgh_iterations $pit ExecutionTime $ex TPH_lines $(grep -a -c '^TPH' log.solver.$i) TPC_lines $(grep -a -c 'TPC t' log.solver.$i) TPW_lines $(grep -a -c '^TPW' log.solver.$i) first $(grep -a -m1 '^Time = ' log.solver.$i)"
  [ $rc -ne 0 ] && { tail -n 30 log.solver.$i | cut -c1-250; break; }
done
TS=$(cat log.solver.[1-4] | grep -a -c '^Time = ')
TP=$(cat log.solver.[1-4] | grep -a 'Solving for p_rgh' | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
echo "RESULT $TAG ROW $ROW DT0 0.001 steps $TS p_rgh_iterations $TP md5 lib $L5 solver $S5 host $(hostname) job $SLURM_JOB_ID (windows from $FROM run again)"
echo "TP-DONE $(date)"
