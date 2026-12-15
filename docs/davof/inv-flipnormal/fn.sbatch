#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-flipnormal/logs/%x.%j.out
#SBATCH -e inv-flipnormal/logs/%x.%j.err
# inv-flipnormal run script, from inv-convex256/cx.sbatch. Env:
#   SPECS  space-separated "name:srcdir:np:keys:opts"
#          keys: '+'-joined 'key=value' tokens inserted after 'ringLinearExplicitCentroids true;'
#                ('=' becomes the blank), or '-'
#          opts: letters, or '-': O = function object opposedNormal first in the list (printCells true),
#                P = printCells true in the areaFractionError dictionary
#   GROUP  run directory inv-flipnormal/$GROUP/name
#   LMD5   md5 (8 characters) of this clone's libleiaDavof.so
#   TMO    optional: seconds after which a run is stopped (timeout)
#   MPIOPT optional: options of mpirun (job v3: --bind-to none, after a 2-rank run of job v1 ran at
#          1 s per step with ClockTime twice ExecutionTime)
# Submit from $W with -n <largest np>.
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-flipnormal
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
echo "mpirun $(command -v mpirun)"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
: ${SPECS:?} ${GROUP:?} ${LMD5:?}
. $P/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID GROUP $GROUP node $(hostname) $(date)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)
F5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavofFunctionObjects.so | cut -c1-8)
echo "md5 lib $L5 solver $S5 fo $F5 libpath $FOAM_USER_LIBBIN"; ldd $(command -v davofAdvectorFoam) | grep leiaDavof
if [ "$L5" != $LMD5 ] || [ "$S5" != ff0180aa ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
for spec in $SPECS; do
  IFS=: read name src np keys opts <<< "$spec"
  S=$W/$src
  C=$P/$GROUP/$name
  rm -rf $C; mkdir -p $C
  (cd $S && tar cf - --exclude='processor*' --exclude=postProcessing --exclude='log.*' --exclude='prof_ranks.txt' --exclude='./0' --exclude='./[1-9]*' --exclude='./0.[0-9]*' .) | (cd $C && tar xf -)
  cd $C || continue
  if [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do
      sed -i "/^ *ringLinearExplicitCentroids true;/a\\        ${k/=/ };" system/fvSolution
    done
  fi
  case "$opts" in *P*) sed -i 's/^\( *\)reconstructionError true;/\1reconstructionError true;\n\1printCells true;/' system/controlDict;; esac
  case "$opts" in *O*) sed -i "/^functions/{n;s/^{/{\n    opposedNormal\n    {\n        type            opposedNormal;\n        libs            (\"libleiaDavofFunctionObjects.so\");\n        field           alpha.water;\n        printCells      true;\n    }/}" system/controlDict;; esac
  sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict
  echo "RUN $name from $src np $np keys $keys opts $opts; diff of fvSolution and controlDict against the source:"
  diff $S/system/fvSolution system/fvSolution; diff $S/system/controlDict system/controlDict
  rm -rf 0; cp -r 0.org 0
  test -d constant/polyMesh || blockMesh > log.blockMesh 2>&1
  davofInitFields > log.initFields 2>&1
  if [ -f $S/log.initShear ]; then davofInitShearFlow3D > log.initShear 2>&1; fi
  if [ -f $S/log.initVortex ]; then davofInitVortex2D > log.initVortex 2>&1; fi
  if [ $np -gt 1 ]; then
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $np;/" system/decomposeParDict
    decomposePar -force > log.decomposePar 2>&1
    ${TMO:+timeout $TMO} mpirun $MPIOPT -np $np davofAdvectorFoam -parallel > log.davofAdvectorFoam 2>&1; rc=$?
  else
    ${TMO:+timeout $TMO} davofAdvectorFoam > log.davofAdvectorFoam 2>&1; rc=$?
  fi
  f=$(ls postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  e=$(ls postProcessing/reconstructionError/*/error.dat 2>/dev/null | head -1)
  planes=$(awk '/^# Time/ {for (i=1;i<=NF;i++) if ($i=="nInterface") c=i-1; next} /^#/ {next} {l=$0} END {n=split(l,a," "); print (c ? a[c] : "nocol")}' $e 2>/dev/null)
  nrm=$(awk '/^# Time/ {for (i=1;i<=NF;i++) {if ($i=="LNormalDiff1") c1=i-1; if ($i=="LNormalDiff2") c2=i-1; if ($i=="LNormalDiffInf") c3=i-1}; next} /^#/ {next} {l=$0} END {n=split(l,a," "); print a[c1], a[c2], a[c3]}' $e 2>/dev/null)
  bnd=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | awk '{mn=$0; sub(/.*min\(alpha\) = /,"",mn); sub(/,.*/,"",mn); mx=$0; sub(/.*max\(alpha\) = 1 \+ /,"",mx); mx+=0; mn+=0; if (NR==1||mn<amin) amin=mn; if (NR==1||mx>amax) amax=mx} END {print "min_over_run", amin, "max-1_over_run", amax}')
  echo "RESULT $name rc=$rc np $np steps $(grep -a -c '^Time = ' log.davofAdvectorFoam) E: $(tail -1 $f | awk '{print $1, $2, $3, $4}') | $(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print "ExecutionTime", $3}') | planes_at_end $planes | normal_d1_d2_dinf $nrm | $bnd | FLIPC $(grep -a -c 'FLIPC' log.davofAdvectorFoam) RECCELL $(grep -a -c 'RECCELL' log.davofAdvectorFoam) OPPC $(grep -a -c 'OPPC' log.davofAdvectorFoam) fliplines $(grep -a -c 'ringLinear flip:' log.davofAdvectorFoam) | End $(grep -a -c '^End' log.davofAdvectorFoam)"
  fs=$(ls $S/postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  es=$(ls $S/postProcessing/reconstructionError/*/error.dat 2>/dev/null | head -1)
  [ -n "$fs" ] && echo "SOURCE $name E: $(tail -1 $fs | awk '{print $1, $2, $3, $4}')  equal: $([ "$(tail -1 $f | awk '{print $2, $3, $4}')" = "$(tail -1 $fs | awk '{print $2, $3, $4}')" ] && echo yes || echo NO)  recErr equal: $([ "$(tail -1 $e)" = "$(tail -1 $es)" ] && echo yes || echo NO)"
  cd $W
done
echo "FN-DONE $(date)"
