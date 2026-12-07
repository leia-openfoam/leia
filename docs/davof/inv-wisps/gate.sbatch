#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-wisps/logs/%x.%j.out
#SBATCH -e inv-wisps/logs/%x.%j.err
# inv-wisps gate runs (REPORT-inv-wisps.md), copied from roundP5/rp5.sbatch with the clone inv-wisps/leia. Env SPECS: space-separated "name:srcdir:np:keys:prof", keys = '+'-joined tokens:
# 'key=value' lines inserted after 'ringLinearExplicitCentroids true;' ('=' is the blank), the token NOEXPL (sets ringLinearExplicitCentroids false, applied last), or '-' for none; prof 0|1.
# The run directory is roundP5/$GROUP/name. Submit from $W with -n <largest np>.
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-wisps
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $W/inv-wisps/leia/etc/leia-env.sh || exit 1
: ${SPECS:?} ${GROUP:?}
echo "job $SLURM_JOB_ID GROUP $GROUP node $(hostname) $(date)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5"
ldd $(command -v davofAdvectorFoam) | grep leiaDavof
for spec in $SPECS; do
  IFS=: read name src np keys prof <<< "$spec"
  S=$W/$src
  C=$P/$GROUP/$name
  rm -rf $C; mkdir -p $C
  (cd $S && tar cf - --exclude='processor*' --exclude=postProcessing --exclude='log.*' --exclude='prof_ranks.txt' --exclude='./0' --exclude='./[1-9]*' --exclude='./0.[0-9]*' .) | (cd $C && tar xf -)
  cd $C || continue
  if [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do
      [ "$k" = NOEXPL ] && continue
      sed -i "/^ *ringLinearExplicitCentroids true;/a\\        ${k/=/ };" system/fvSolution
    done
    case "+$keys+" in *+NOEXPL+*) sed -i 's/^\( *ringLinearExplicitCentroids \)true;/\1false;/' system/fvSolution;; esac
  fi
  if [ "$prof" = 1 ]; then sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active true;/' system/controlDict; else sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict; fi
  echo "RUN $name from $src np $np keys $keys prof $prof; diff of fvSolution and controlDict against the source:"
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
  echo "RESULT $name rc=$rc steps $(grep -a -c '^Time = ' log.davofAdvectorFoam) E: $(tail -1 $f | awk '{print $2, $3, $4}') | $(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print "ExecutionTime", $3}') | pattern set up $(grep -a -c 'ringLinear exchange pattern set up' log.davofAdvectorFoam) | gradAlpha lines $(grep -a -c 'ringLinear gradAlpha in' log.davofAdvectorFoam)"
  e=$(ls postProcessing/reconstructionError/*/error.dat 2>/dev/null | head -1)
  planes=$(awk '/^# Time/ {for (i=1;i<=NF;i++) if ($i=="nInterface") c=i-1; next} /^#/ {next} {l=$0} END {n=split(l,a," "); print (c ? a[c] : "nocol")}' $e 2>/dev/null)
  bnd=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | awk '{mn=$0; sub(/.*min\(alpha\) = /,"",mn); sub(/,.*/,"",mn); mx=$0; sub(/.*max\(alpha\) = 1 \+ /,"",mx); mx+=0; mn+=0; if (NR==1||mn<amin) amin=mn; if (NR==1||mx>amax) amax=mx; lmn=mn; lmx=mx} END {print "min_over_run", amin, "max-1_over_run", amax, "min_last", lmn, "max-1_last", lmx, "n", NR}')
  echo "EXTRA $name planes_at_end $planes bounding $bnd"
  echo "COND $name ccs_lines $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.davofAdvectorFoam) explicit_centroids_on_lines $(grep -a -c 'ringLinear explicit centroids on' log.davofAdvectorFoam)"
  fs=$(ls $S/postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  [ -n "$fs" ] && echo "SOURCE $name E: $(tail -1 $fs | awk '{print $2, $3, $4}')  equal: $([ "$(tail -1 $f | awk '{print $2, $3, $4}')" = "$(tail -1 $fs | awk '{print $2, $3, $4}')" ] && echo yes || echo NO)"
  if [ "$prof" = 1 ]; then
    for p in processor*; do t=$(ls $p | grep -E '^[0-9.e-]+$' | sort -g | tail -1); pf=$p/$t/uniform/profiling; [ -f $pf ] || continue
      awk -v P=$p '
        /description/ {d=$0; sub(/.*description *"?/,"",d); sub(/"?;.*/,"",d)}
        /calls/ {c=$2; sub(/;/,"",c)}
        /totalTime/ {v=$2; sub(/;/,"",v); v+=0; if (c+0 > 5) {
          if (d ~ /davof::reconstruct\(bool\)/) r=v;
          if (d ~ /reconstruct::A/) A=v; if (d ~ /reconstruct::B/) B=v; if (d ~ /reconstruct::C/) C=v; if (d ~ /reconstruct::D/) D=v;
          if (d ~ /reconstruct::E boundaries/) E=v; if (d ~ /reconstruct::E2/) E2=v; if (d ~ /reconstruct::E3/) E3=v;
          if (d ~ /fit::setup/) fs=v; if (d ~ /fit::exchange/) fx=v; if (d ~ /fit::loop/) fl=v; if (d ~ /fit::reduce/) fr=v;
          if (d ~ /predictFaceFractions\(\)/) pf=v; if (d ~ /predictFaceFractions::internal/) p1=v; if (d ~ /predictFaceFractions::swaps/) p2=v; if (d ~ /predictFaceFractions::boundary/) p3=v;
          if (d ~ /isoAdvection::advect/) a=v; if (d ~ /timeIntegratedFlux/) t=v; if (d ~ /limitFluxes/) lf=v; if (d ~ /time.run\(\)/) lp=v}}
        END {printf "%-12s loop %7.2f advect %7.2f recon %6.2f A %5.2f B %5.2f C %5.2f D %5.2f E %5.2f E2 %5.2f E3 %5.2f | fit: setup %5.2f exch %5.2f loop %5.2f reduce %5.2f | predict %5.2f int %5.2f swaps %5.2f bnd %5.2f | flux %6.2f limit %6.2f\n", P, lp, a, r, A, B, C, D, E, E2, E3, fs, fx, fl, fr, pf, p1, p2, p3, t, lf}' $pf
    done > prof_ranks.txt
    echo "PROFILE $name: ranks $(wc -l < prof_ranks.txt)."
  fi
  cd $W
done
echo "RP5-DONE $(date)"
