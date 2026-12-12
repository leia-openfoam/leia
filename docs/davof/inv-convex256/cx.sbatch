#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-convex256/logs/%x.%j.out
#SBATCH -e inv-convex256/logs/%x.%j.err
# inv-convex256 run script, from roundKCX/rkx.sbatch. Env:
#   SPECS  space-separated "name:srcdir:np:keys:dt" (keys '+'-joined 'key=value' tokens inserted after
#          'ringLinearExplicitCentroids true;' ('=' becomes the blank), or '-'; dt: deltaT or '-' for the source's)
#   GROUP  run directory inv-convex256/$GROUP/name
#   BIN    main (the main clone's binaries, md5 pinned 52a859da / ff0180aa) | own (this clone, pinned LMD5)
#   AW     alpha write interval of an added writeObjects function object (runTime), or '-' for none
# Submit from $W with -n <largest np>.
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-convex256
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
echo "mpirun $(command -v mpirun)"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
: ${SPECS:?} ${GROUP:?} ${BIN:?} ${AW:?}
if [ "$BIN" = main ]; then . $W/leia/etc/leia-env.sh || exit 1; WL=52a859da; else . $P/leia/etc/leia-env.sh || exit 1; WL=${LMD5:?}; fi
echo "job $SLURM_JOB_ID GROUP $GROUP BIN $BIN node $(hostname) $(date)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5 libpath $FOAM_USER_LIBBIN"; ldd $(command -v davofAdvectorFoam) | grep leiaDavof
if [ "$L5" != $WL ] || [ "$S5" != ff0180aa ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
for spec in $SPECS; do
  IFS=: read name src np keys dt <<< "$spec"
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
  [ "$dt" != "-" ] && sed -i "s/^deltaT .*/deltaT          $dt;/" system/controlDict
  [ "$AW" != "-" ] && sed -i "/^functions/{n;s/^{/{\n    alphaWrite\n    {\n        type            writeObjects;\n        libs            (utilityFunctionObjects);\n        objects         (alpha.water);\n        writeControl    runTime;\n        writeInterval   $AW;\n        writeOption     anyWrite;\n    }/}" system/controlDict
  sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict
  echo "RUN $name from $src np $np keys $keys dt $dt; diff of fvSolution and controlDict against the source:"
  diff $S/system/fvSolution system/fvSolution; diff $S/system/controlDict system/controlDict
  rm -rf 0; cp -r 0.org 0
  test -d constant/polyMesh || blockMesh > log.blockMesh 2>&1
  davofInitFields > log.initFields 2>&1
  if [ -f $S/log.initShear ]; then davofInitShearFlow3D > log.initShear 2>&1; fi
  if [ -f $S/log.initVortex ]; then davofInitVortex2D > log.initVortex 2>&1; fi
  if [ $np -gt 1 ]; then
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $np;/" system/decomposeParDict
    decomposePar -force > log.decomposePar 2>&1
    mpirun -np $np davofAdvectorFoam -parallel > log.davofAdvectorFoam 2>&1; rc=$?
  else
    davofAdvectorFoam > log.davofAdvectorFoam 2>&1; rc=$?
  fi
  f=$(ls postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  e=$(ls postProcessing/reconstructionError/*/error.dat 2>/dev/null | head -1)
  planes=$(awk '/^# Time/ {for (i=1;i<=NF;i++) if ($i=="nInterface") c=i-1; next} /^#/ {next} {l=$0} END {n=split(l,a," "); print (c ? a[c] : "nocol")}' $e 2>/dev/null)
  bnd=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | awk '{mn=$0; sub(/.*min\(alpha\) = /,"",mn); sub(/,.*/,"",mn); mx=$0; sub(/.*max\(alpha\) = 1 \+ /,"",mx); mx+=0; mn+=0; if (NR==1||mn<amin) amin=mn; if (NR==1||mx>amax) amax=mx} END {print "min_over_run", amin, "max-1_over_run", amax}')
  neg=$(grep -a 'negative weight in' log.davofAdvectorFoam | awk '{s=$0; sub(/.*negative weight in /,"",s); sub(/,.*/,"",s); t+=s} END {print t+0}')
  echo "RESULT $name rc=$rc np $np steps $(grep -a -c '^Time = ' log.davofAdvectorFoam) E: $(tail -1 $f | awk '{print $1, $2, $3, $4}') | $(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print "ExecutionTime", $3}') | planes_at_end $planes | $bnd | negsum $neg | NEGW lines $(grep -a -c 'NEGW' log.davofAdvectorFoam) | keylines CCS $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.davofAdvectorFoam) convex $(grep -a -c 'ringLinear convex on' log.davofAdvectorFoam) window $(grep -a -c 'ringLinear convex only for' log.davofAdvectorFoam) opposed $(grep -a -c 'convex only in cells whose ring' log.davofAdvectorFoam) limit $(grep -a -c 'ringLinear limit on' log.davofAdvectorFoam) diagcells $(grep -a -c 'ringLinear diag cells on' log.davofAdvectorFoam)"
  cd $W
done
echo "CX-DONE $(date)"
