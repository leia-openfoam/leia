#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o roundF/logs/%x.%j.out
#SBATCH -e roundF/logs/%x.%j.err
# Round F (docs/davof/REPORT-fan.md), from inv-warpedcut/cg.sbatch. Main binaries only. Env:
#   SPECS  space-separated "name:srcdir:np:keys:init:ref"
#          srcdir relative to $W: a stored run directory (system, constant, 0.org)
#          keys: '+'-joined tokens. 'key=value' is inserted after the line 'isoFaceTol ...;' of
#                system/fvSolution ('=' becomes the blank). NAB12 sets nAlphaBounds 6 -> 12. '-' for none.
#          init: std  the case as stored (davofInitShearFlow3D, davofInitVortex2D or setFlow)
#                sol  davofInitShearFlow3D -solenoidal
#                dsol davofInitDeformationFlow3D -solenoidal, the dictionary setFlow removed, spirallingFlow $DPERIOD
#          ref:  '-' none | src the source directory | a directory relative to $W. The E line and the
#                bounding lines of the run are compared with it.
#   GROUP  run directory roundF/$GROUP/name
# Submit from $W with -n <largest np>. The runs of SPECS run one after the other on one node.
W=${SLURM_SUBMIT_DIR:?}
P=$W/roundF
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $W/leia/etc/leia-env.sh || exit 1
: ${SPECS:?} ${GROUP:?}
DPERIOD=${DPERIOD:-3}
echo "job $SLURM_JOB_ID GROUP $GROUP node $(hostname) $(date) cpu $(lscpu | awk -F: '/Model name/ {print $2}' | xargs) load $(cut -d' ' -f1-3 /proc/loadavg) ntasks $SLURM_NTASKS"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)
H5=$(md5sum $(command -v davofInitShearFlow3D) | cut -c1-8); D5=$(md5sum $(command -v davofInitDeformationFlow3D) | cut -c1-8); I5=$(md5sum $(command -v davofInitFields) | cut -c1-8)
echo "md5 lib $L5 solver $S5 shear $H5 deform $D5 initFields $I5 leia $(git -C $W/leia rev-parse --short=8 HEAD)"
if [ "$L5" != cd2f24f9 ] || [ "$S5" != ff0180aa ] || [ "$H5" != b8477c3b ] || [ "$D5" != 69e0bc49 ] || [ "$I5" != 813e1475 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
for spec in $SPECS; do
  IFS=: read name src np keys init ref <<< "$spec"
  S=$W/$src
  R=""; [ "$ref" = src ] && R=$S; [ "$ref" != "-" ] && [ "$ref" != src ] && R=$W/$ref
  C=$P/$GROUP/$name
  rm -rf $C; mkdir -p $C
  (cd $S && tar cf - --exclude='processor*' --exclude=postProcessing --exclude='log.*' --exclude='prof_ranks.txt' --exclude='./0' --exclude='./[1-9]*' --exclude='./0.[0-9]*' .) | (cd $C && tar xf -)
  cd $C || continue
  nk=0; nab=0
  if [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do
      if [ "$k" = NAB12 ]; then nab=1; sed -i 's/^\( *nAlphaBounds *\)6;/\112;/' system/fvSolution
      else nk=$((nk+1)); sed -i "/^ *isoFaceTol /a\\        ${k/=/ };" system/fvSolution; fi
    done
  fi
  if [ "$init" = dsol ]; then
    sed -i '/^setFlow$/,/^}$/d' system/fvSolution
    sed -i "/^isoAdvector\$/,/^}\$/ s/^\( *\)abortEnabled .*/&\n\1spirallingFlow $DPERIOD;/" system/fvSolution
  fi
  sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict
  echo "RUN $name from $src np $np keys $keys init $init ref $ref load $(cut -d' ' -f1 /proc/loadavg); diff of fvSolution and controlDict against the source:"
  dfv=$(diff $S/system/fvSolution system/fvSolution); echo "$dfv"; diff $S/system/controlDict system/controlDict
  ngt=$(echo "$dfv" | grep -c '^>'); nlt=$(echo "$dfv" | grep -c '^<'); egt=$((nk+nab)); elt=$nab
  if [ "$init" = dsol ]; then
    egt=$((egt+1)); ok=$([ "$ngt" = "$egt" ] && [ "$(echo "$dfv" | grep -c '^> *spirallingFlow')" = 1 ] && echo OK || echo FAIL)
  else
    ok=$([ "$ngt" = "$egt" ] && [ "$nlt" = "$elt" ] && echo OK || echo FAIL)
  fi
  echo "DIFFCHECK $name $ok (lines added $ngt expected $egt, removed $nlt, key tokens $nk, NAB12 $nab, init $init)"
  if [ "$ok" != OK ]; then echo "SKIP $name"; cd $W; continue; fi
  rm -rf 0; cp -r 0.org 0
  test -d constant/polyMesh || blockMesh > log.blockMesh 2>&1
  davofInitFields > log.initFields 2>&1
  if [ "$init" = sol ] && [ ! -f $S/log.initShear ]; then echo "SKIP $name: init sol but the source has no log.initShear"; cd $W; continue; fi
  if [ -f $S/log.initShear ]; then
    if [ "$init" = sol ]; then davofInitShearFlow3D -solenoidal > log.initShear 2>&1; else davofInitShearFlow3D > log.initShear 2>&1; fi
    echo "INIT $name $(grep -a 'max |sum_f phi_f|' log.initShear | sed 's/.*max |sum_f phi_f| \/ V \([^,]*\),.*/divMax \1/') $(grep -a 'max |phi_f - U' log.initShear | sed 's/.*max |phi_f - U(x_f) . S_f| /maxDiff /; s/[(),]//g')"
  fi
  if [ "$init" = dsol ]; then
    davofInitDeformationFlow3D -solenoidal > log.initDeformation 2>&1
    echo "INIT $name $(grep -a 'max |sum_f phi_f|' log.initDeformation | sed 's/.*max |sum_f phi_f| \/ V \([^,]*\),.*/divMax \1/') $(grep -a 'max |phi_f - U' log.initDeformation | sed 's/.*max |phi_f - U(x_f) . S_f| /maxDiff /; s/[(),]//g')"
  fi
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
  bmd5=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | md5sum | cut -c1-12)
  icN=$(grep -a '^davof: [0-9]* interface cells' log.davofAdvectorFoam | awk '{l=$2} END {print l}')
  echo "RESULT $name rc=$rc np $np init $init steps $(grep -a -c '^Time = ' log.davofAdvectorFoam) E: $(tail -1 $f | awk '{print $1, $2, $3, $4}') | $(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print "ExecutionTime", $3, "ClockTime", $7}') | planes_at_end $planes | $bnd | ic_last $icN | bounding_md5 $bmd5 host $(hostname)"
  if [ -n "$R" ]; then
    rmd5=$(grep -a 'After conservative bounding' $R/log.davofAdvectorFoam 2>/dev/null | md5sum | cut -c1-12)
    fr=$(ls $R/postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
    rbnd=$(grep -a 'After conservative bounding' $R/log.davofAdvectorFoam 2>/dev/null | awk '{mn=$0; sub(/.*min\(alpha\) = /,"",mn); sub(/,.*/,"",mn); mx=$0; sub(/.*max\(alpha\) = 1 \+ /,"",mx); mx+=0; mn+=0; if (NR==1||mn<amin) amin=mn; if (NR==1||mx>amax) amax=mx} END {print "min_over_run", amin, "max-1_over_run", amax}')
    if [ -n "$fr" ]; then
      echo "REF $name dir ${R#$W/} E: $(tail -1 $fr | awk '{print $1, $2, $3, $4}') | $rbnd | equal_E: $([ "$(tail -1 $f | awk '{print $2, $3, $4}')" = "$(tail -1 $fr | awk '{print $2, $3, $4}')" ] && echo yes || echo NO) equal_bounding: $([ "$bmd5" = "$rmd5" ] && echo yes || echo NO)"
    else
      echo "REF $name dir ${R#$W/} MISSING"
    fi
  fi
  echo "COND $name fan $(grep -a -c 'davof: cellCut fan' log.davofAdvectorFoam) advdiag $(grep -a -c 'isoAdvector: advectDiag on' log.davofAdvectorFoam) corrected $(grep -a -c 'isoAdvector: isoFluxIntegration corrected' log.davofAdvectorFoam) ccs $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.davofAdvectorFoam) limit $(grep -a -c 'ringLinear limit on' log.davofAdvectorFoam) setFlow $(grep -a -c '^setFlow:' log.davofAdvectorFoam) recon $(grep -a -m1 'reconstruction scheme' log.davofAdvectorFoam | sed 's/.*reconstruction scheme //') nAlphaBounds $(grep -a -m1 '^ *nAlphaBounds' system/fvSolution | awk '{print $2}' | tr -d ';') triangleFaces $(grep -a '^FLUXINT' log.davofAdvectorFoam | tail -n 1 | awk '{print $3}')"
  grep -a 'positioning ccs:' log.davofAdvectorFoam | awk -v name=$name '{
      s=$0; sub(/.*positioning ccs: /,"",s)
      n=s; sub(/ positionings.*/,"",n); N+=n
      c=s; sub(/.*cuts per cell /,"",c); sub(/ .*/,"",c); C+=c*n
      m=s; sub(/.*\(max /,"",m); sub(/,.*/,"",m); if (m+0>M) M=m+0
      r=s; sub(/.*residual max /,"",r); sub(/ .*/,"",r); if (r+0>R) R=r+0
      q=s; sub(/.* mean /,"",q); sub(/,.*/,"",q); Q+=q*n
      fl=s; sub(/.*floor exits /,"",fl); sub(/,.*/,"",fl); F+=fl
      x=s; sub(/.*maxIter exits /,"",x); sub(/,.*/,"",x); X+=x; L++ }
    END { if (L) printf "EXITS %s lines %d positionings %d cutsPerPositioning %.4f maxCuts %d floor %d maxIter %d share %.5f resMax %.3e resMean %.3e\n", name, L, N, C/N, M, F, X, X/N, R, Q/N }'
  grep -a '^ADVDIAG' log.davofAdvectorFoam | awk -v name=$name '{dm+=$3; ds+=$5; bo+=$7; b=$9; if (b<0) b=-b; if (b>mb) mb=b; if ($11+0>dv) dv=$11+0; fa+=$14; if ($16+0>mr) mr=$16+0; fv+=$18; ca+=$21; if ($23+0>om) om=$23+0; if ($21>0) st++; of+=$27; we+=$29; cov+=$32; orr+=$34; onr+=$36; ri+=$39; rie+=$41; ric+=$43; rir+=$45; rin+=$47; ov+=$25; L++}
    END { if (L) printf "ADVSUM %s steps %d sum_dM %.6e sum_divSource %.6e sum_boundaryOut %.3e max|balance| %.3e max|divPhi|liquid %.4e | facesAbovePhi %d maxRel %.4e volume %.4e | cellStepsAbove1 %d stepsWithCellAbove1 %d maxOver %.4e oldFull %d withExcessInflow %d ownRes %d nbrRes %d | rising %d withExcessInflow %d sumPhiNeg %d ownRes %d nbrRes %d\n", name, L, dm, ds, bo, mb, dv, fa, mr, fv, ca, st, om, of, we, orr, onr, ri, rie, ric, rir, rin }'
  # scratch file quota: the fields are not read by any table, the processor folders go at once
  rm -rf processor[0-9]* 0.[0-9]* [1-9] [1-9].[0-9]* [1-9][0-9]*
  cd $W
done
echo "RF-DONE $(date)"
