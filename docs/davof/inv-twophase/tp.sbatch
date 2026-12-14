#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-twophase/logs/%x.%j.out
#SBATCH -e inv-twophase/logs/%x.%j.err
# inv-twophase (docs/davof/REPORT-inv-twophase.md): one row of the 3D dam break from t = 0 in the
# windows of rounds DB2 / KCX / KCXL (restarts at 0.26, 0.5, 0.76), with the read-out tpFO appended.
# Set-up as roundKCXL/winxl.sbatch (dambreak/{DP,DG}, base/constant, mkalphaf.py). Submit from $W.
# Env: ROW (P | K | KCX | KCXL), TAG (folder inv-twophase/runs/$TAG), DT0 (first deltaT, default
#      0.001), WINS (default "0.26 0.5 0.76 1"), EDIT (optional shell commands run in the case
#      after the row's keys and before decomposePar), XKEYS (optional '+'-joined key=value tokens
#      added to the alpha solver dictionary of a DAVOF row), LMD5 (expected md5 of libleiaDavof.so).
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-twophase
: ${ROW:?} ${TAG:?} ${LMD5:?}
DT0=${DT0:-0.001}
WINS=${WINS:-"0.26 0.5 0.76 1"}
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID ROW $ROW TAG $TAG DT0 $DT0 WINS [$WINS] node $(hostname) $(date) mpirun $(command -v mpirun)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5 ($FOAM_USER_LIBBIN)"; ldd $(command -v davofInterIsoFoam) | grep leiaDavof
if [ "$L5" != "$LMD5" ] || [ "$S5" != 58b14668 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
echo "EDIT [$EDIT] XKEYS [$XKEYS] PERT [$PERT]"

case $ROW in P) old=DP;; *) old=DG;; esac
C=$I/runs/$TAG
rm -rf $C; mkdir -p $C
cp -r $W/dambreak/$old/0.orig $C/0.orig
cp -r $W/dambreak/base/constant $C/constant
cp -r $W/dambreak/$old/system $C/system
cd $C || exit 1
A='/^ *ringLinearExplicitCentroids true;/a\'
if [ $ROW != P ]; then
  sed -i 's/^\( *ringLinearKernelWidth\) 1.0;/\1 0.75;/' system/fvSolution
  sed -i "$A        ringLinearStencilWhenNew true;\n        davofFewSyncs true;" system/fvSolution
  case $ROW in KCX|KCXL)
    sed -i "$A        ringLinearExplicitCCS true;" system/fvSolution
    sed -i "$A        ringLinearConvex true;" system/fvSolution;;
  esac
  [ $ROW = KCXL ] && sed -i "$A        ringLinearLimit true;" system/fvSolution
  if [ -n "$XKEYS" ]; then
    for k in ${XKEYS//+/ }; do sed -i "$A        ${k/=/ };" system/fvSolution; done
  fi
fi
sed -i 's/^startFrom .*/startFrom       latestTime;/; s/^writeInterval .*/writeInterval   0.02;/' system/controlDict
sed -i 's/^writeFormat .*/writeFormat     ascii;/' system/controlDict
foamDictionary -entry deltaT -set $DT0 system/controlDict > /dev/null
[ -n "$EDIT" ] && eval "$EDIT"
if [ -n "$PERT" ]; then
  # ensemble member: alpha = PERT in the top cell layer of the water column (addendum 1)
  python3 - "$PERT" <<'PY'
import sys
t = open('system/setFieldsDict').read()
i = t.rindex(');')
new = ("    boxToCell\n    {\n        box (0 0.2842 -1) (0.1461 0.292 1);\n        fieldValues\n        (\n"
       "            volScalarFieldValue alpha.water %s\n        );\n    }\n" % sys.argv[1])
open('system/setFieldsDict', 'w').write(t[:i] + new + t[i:])
PY
fi
cp -r 0.orig 0
blockMesh > log.blockMesh 2>&1; echo "blockMesh rc $?"; grep -a 'nCells' log.blockMesh | head -1
setFields > log.setFields 2>&1; echo "setFields rc $?"
[ -n "$PERT" ] && echo "PERT $PERT: cells with this alpha $(grep -c "^$PERT\$" 0/alpha.water), cells with alpha 1 $(grep -c '^1$' 0/alpha.water)"
if [ $ROW != P ]; then python3 $W/dambreak/mkalphaf.py; fi
sed -i 's/^writeFormat .*/writeFormat     binary;/' system/controlDict
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains 8;/" system/decomposeParDict
decomposePar > log.decomposePar 2>&1; echo "decompose rc $?"
case $ROW in
  P) ref=$W/dambreak2/DP;; K) ref=$W/dambreak2/DK;; KCX) ref=$W/roundKCX/dam/DKCX;; KCXL) ref=$W/roundKCXL/dam/DKCXL;;
esac
echo "----- audit: diff of system and constant files against the stored row $ref (before the read-out is appended)"
for f in fvSolution fvSchemes controlDict decomposeParDict; do echo "--- $f"; diff <(grep -v '^ *//' $ref/system/$f | grep -v '^ *$' | sed 's/  */ /g') <(grep -v '^ *//' system/$f | grep -v '^ *$' | sed 's/  */ /g'); done
for f in transportProperties g turbulenceProperties; do echo "--- constant/$f"; diff $ref/constant/$f constant/$f; done
echo "----- end audit"
if [ -n "$FO2" ]; then
  # addendum 2: the second read-out (line TPW) inside the same functions block
  awk 'NR==FNR {if ($0 == "}") last = NR; next} FNR != last' $I/tpFO $I/tpFO >> system/controlDict
  cat $I/tpFO2 >> system/controlDict; echo "}" >> system/controlDict
  echo "FO2 appended: $(grep -c 'twophaseTPW' system/controlDict) twophaseTPW, $(grep -c 'twophaseTP2' system/controlDict) twophaseTP2"
else
  cat $I/tpFO >> system/controlDict
fi

i=0; TS=0; TP=0
for END in $WINS; do
  i=$((i+1))
  foamDictionary -entry endTime -set $END system/controlDict > /dev/null
  mpirun -np 8 davofInterIsoFoam -parallel > log.solver.$i 2>&1; rc=$?
  n=$(grep -a -c '^Time = ' log.solver.$i)
  pit=$(grep -a 'Solving for p_rgh' log.solver.$i | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
  ex=$(grep -a '^ExecutionTime' log.solver.$i | tail -n 1 | awk '{print $3}')
  last=$(grep -a '^Time = ' log.solver.$i | tail -n 1 | awk '{print $3}')
  TS=$((TS+n)); TP=$((TP+pit))
  echo "WIN $TAG $i END $END rc=$rc steps $n last $last p_rgh_iterations $pit ExecutionTime $ex TPH_lines $(grep -a -c '^TPH' log.solver.$i) TPC_lines $(grep -a -c 'TPC t' log.solver.$i) TPW_lines $(grep -a -c '^TPW' log.solver.$i) limit_lines $(grep -a -c 'ringLinear limit on' log.solver.$i) convex_lines $(grep -a -c 'ringLinear convex on' log.solver.$i) ccs_lines $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.solver.$i)"
  if [ $rc -ne 0 ]; then tail -n 30 log.solver.$i | cut -c1-250; break; fi
done
echo "RESULT $TAG ROW $ROW DT0 $DT0 steps $TS p_rgh_iterations $TP md5 lib $L5 solver $S5 host $(hostname) job $SLURM_JOB_ID"
echo "TP-DONE $(date)"
