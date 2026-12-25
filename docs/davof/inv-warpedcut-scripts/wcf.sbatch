#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-warpedcut/logs/%x.%j.out
#SBATCH -e inv-warpedcut/logs/%x.%j.err
# inv-warpedcut run script with the test instrument (Addendum A), from wc.sbatch. Env:
#   SPECS  space-separated "name:srcdir:np:keys:bin:init:pre"
#          keys: '+'-joined 'key=value' tokens inserted after the line 'isoFaceTol ...;' of system/fvSolution
#                ('=' becomes the blank), or '-' for none
#          bin:  main (the main clone's binaries, library pinned MAINMD5) | own (this clone, pinned OWNMD5)
#          init: std | sol (davofInitShearFlow3D -solenoidal, own binary only)
#          pre:  '-' no preload | 0..7 LD_PRELOAD of libwcCutFaceAdvectFix.so (pinned FIXMD5) with WC_TRIFIX=<pre>
#   GROUP  run directory inv-warpedcut/$GROUP/name
# Submit from $W with -n <largest np>. The runs of SPECS run one after the other on one node.
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-warpedcut
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
echo "mpirun $(command -v mpirun)"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
: ${SPECS:?} ${GROUP:?} ${MAINMD5:?} ${OWNMD5:?} ${FIXMD5:?}
echo "job $SLURM_JOB_ID GROUP $GROUP node $(hostname) $(date) cpu $(lscpu | awk -F: '/Model name/ {print $2}' | xargs) load $(cut -d' ' -f1-3 /proc/loadavg)"
for spec in $SPECS; do
  IFS=: read name src np keys bin init pre <<< "$spec"
  (
  if [ "$bin" = main ]; then . $W/leia/etc/leia-env.sh || exit 1; WL=$MAINMD5; else . $P/leia/etc/leia-env.sh || exit 1; WL=$OWNMD5; fi
  L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)
  LDD=$(ldd $(command -v davofAdvectorFoam) | grep leiaDavof.so | awk '{print $3}')
  if [ "$L5" != "$WL" ] || [ "$S5" != ff0180aa ]; then echo "MD5 DIFFERENT ($bin lib $L5 solver $S5), STOP"; exit 3; fi
  FIXSO=$P/leia/platforms/linux64GccDPInt32Opt/lib/libwcCutFaceAdvectFix.so
  PRE=""
  if [ "$pre" != "-" ]; then
    F5=$(md5sum $FIXSO | cut -c1-8)
    if [ "$F5" != "$FIXMD5" ]; then echo "MD5 DIFFERENT (fix lib $F5), STOP"; exit 3; fi
    PRE="env LD_PRELOAD=$FIXSO WC_TRIFIX=$pre"
  fi
  S=$W/$src
  C=$P/$GROUP/$name
  rm -rf $C; mkdir -p $C
  (cd $S && tar cf - --exclude='processor*' --exclude=postProcessing --exclude='log.*' --exclude='prof_ranks.txt' --exclude='./0' --exclude='./[1-9]*' --exclude='./0.[0-9]*' .) | (cd $C && tar xf -)
  cd $C || exit 1
  if [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do
      sed -i "/^ *isoFaceTol /a\\        ${k/=/ };" system/fvSolution
    done
  fi
  sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict
  echo "RUN $name from $src np $np keys $keys bin $bin init $init pre $pre lib $L5 ($LDD) solver $S5; diff of fvSolution and controlDict against the source:"
  diff $S/system/fvSolution system/fvSolution; diff $S/system/controlDict system/controlDict
  rm -rf 0; cp -r 0.org 0
  test -d constant/polyMesh || blockMesh > log.blockMesh 2>&1
  davofInitFields > log.initFields 2>&1
  if [ -f $S/log.initShear ]; then
    if [ "$init" = sol ]; then davofInitShearFlow3D -solenoidal > log.initShear 2>&1; else davofInitShearFlow3D > log.initShear 2>&1; fi
    echo "INIT $name $(grep -a 'max |sum_f phi_f|' log.initShear | sed 's/.*max |sum_f phi_f| \/ V \([^,]*\),.*/divMax \1/') $(grep -a 'solenoidal' log.initShear | sed 's/.*max |phi_f - U(x_f) . S_f| //')"
  fi
  if [ -f $S/log.initVortex ]; then davofInitVortex2D > log.initVortex 2>&1; fi
  if [ $np -gt 1 ]; then
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $np;/" system/decomposeParDict
    decomposePar -force > log.decomposePar 2>&1
    mpirun -np $np $PRE davofAdvectorFoam -parallel > log.davofAdvectorFoam 2>&1; rc=$?
  else
    $PRE davofAdvectorFoam > log.davofAdvectorFoam 2>&1; rc=$?
  fi
  f=$(ls postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  e=$(ls postProcessing/reconstructionError/*/error.dat 2>/dev/null | head -1)
  planes=$(awk '/^# Time/ {for (i=1;i<=NF;i++) if ($i=="nInterface") c=i-1; next} /^#/ {next} {l=$0} END {n=split(l,a," "); print (c ? a[c] : "nocol")}' $e 2>/dev/null)
  bnd=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | awk '{mn=$0; sub(/.*min\(alpha\) = /,"",mn); sub(/,.*/,"",mn); mx=$0; sub(/.*max\(alpha\) = 1 \+ /,"",mx); mx+=0; mn+=0; if (NR==1||mn<amin) amin=mn; if (NR==1||mx>amax) amax=mx} END {print "min_over_run", amin, "max-1_over_run", amax}')
  bmd5=$(grep -a 'After conservative bounding' log.davofAdvectorFoam | md5sum | cut -c1-12)
  smd5=$(grep -a 'After conservative bounding' $S/log.davofAdvectorFoam 2>/dev/null | md5sum | cut -c1-12)
  icN=$(grep -a '^davof: [0-9]* interface cells' log.davofAdvectorFoam | awk '{l=$2} END {print l}')
  echo "RESULT $name rc=$rc np $np bin $bin pre $pre steps $(grep -a -c '^Time = ' log.davofAdvectorFoam) E: $(tail -1 $f | awk '{print $1, $2, $3, $4}') | $(grep -a '^ExecutionTime' log.davofAdvectorFoam | tail -n 1 | awk '{print "ExecutionTime", $3, "ClockTime", $7}') | planes_at_end $planes | $bnd | ic_last $icN | bounding_md5 $bmd5 source_bounding_md5 $smd5"
  fs=$(ls $S/postProcessing/volumeFractionError/*/volumeFractionError.dat 2>/dev/null | head -1)
  [ -n "$fs" ] && echo "SOURCE $name E: $(tail -1 $fs | awk '{print $1, $2, $3, $4}')  equal_E: $([ "$(tail -1 $f | awk '{print $2, $3, $4}')" = "$(tail -1 $fs | awk '{print $2, $3, $4}')" ] && echo yes || echo NO) equal_bounding: $([ "$bmd5" = "$smd5" ] && echo yes || echo NO)"
  echo "COND $name fan $(grep -a -c 'davof: cellCut fan' log.davofAdvectorFoam) exitdiag $(grep -a -c 'davof: positioningExitDiag on' log.davofAdvectorFoam) advdiag $(grep -a -c 'isoAdvector: advectDiag on' log.davofAdvectorFoam) ccs $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.davofAdvectorFoam) limit $(grep -a -c 'ringLinear limit on' log.davofAdvectorFoam) wcfixLoaded $(grep -a -c '^WCFIX loaded' log.davofAdvectorFoam) $(grep -a '^WCFIX loaded' log.davofAdvectorFoam | sort -u | tr '\n' ' ')"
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
  grep -a 'davof: EXITDIAG' log.davofAdvectorFoam | awk -v name=$name '{n4+=$4; ef+=$6; ee+=$8; ij+=$10; ot+=$12; nm+=$14; if ($16+0>mj) mj=$16+0; if ($18+0>mo) mo=$18+0; sr+=$20; sa+=$22; L++}
    END { if (L) printf "EXITDIAGSUM %s lines %d maxIter %d endFull %d endEmpty %d innerJump %d other %d nonMonoLevel %d maxJump %.3e maxResOther %.3e sumResV %.6e sumAbsResV %.6e\n", name, L, n4, ef, ee, ij, ot, nm, mj, mo, sr, sa }'
  grep -a '^ADVDIAG' log.davofAdvectorFoam | awk -v name=$name '{dm+=$3; ds+=$5; bo+=$7; b=$9; if (b<0) b=-b; if (b>mb) mb=b; if ($11+0>dv) dv=$11+0; fa+=$14; if ($16+0>mr) mr=$16+0; fv+=$18; ca+=$21; if ($23+0>om) om=$23+0; if ($21>0) st++; of+=$27; we+=$29; cov+=$32; orr+=$34; onr+=$36; ri+=$39; rie+=$41; ric+=$43; rir+=$45; rin+=$47; ov+=$25; L++}
    END { if (L) printf "ADVSUM %s steps %d sum_dM %.6e sum_divSource %.6e sum_boundaryOut %.3e max|balance| %.3e max|divPhi|liquid %.4e | facesAbovePhi %d maxRel %.4e volume %.4e | cellStepsAbove1 %d stepsWithCellAbove1 %d maxOver %.4e oldFull %d withExcessInflow %d ownRes %d nbrRes %d | rising %d withExcessInflow %d sumPhiNeg %d ownRes %d nbrRes %d\n", name, L, dm, ds, bo, mb, dv, fa, mr, fv, ca, st, om, of, we, orr, onr, ri, rie, ric, rir, rin }'
  grep -a '^WCFIX mode' log.davofAdvectorFoam | awk -v name=$name '{m=$3; N+=$5; D+=$7; a0+=$10; b0+=$12; a3+=$20; b3+=$22; sd+=$30; sa+=$33; if ($5>0) { if (!k || $14+0>x0) x0=$14+0; if (!k || $16+0<n0) n0=$16+0; if (!k || $24+0>x3) x3=$24+0; if (!k || $26+0<n3) n3=$26+0; k=1 } L++}
    END { if (L) printf "WCFIXSUM %s mode %d ranks %d triangleCalls %d differ %d | original above %d negative %d maxRel %.6e minRel %.6e | bothFixed above %d negative %d maxRel %.6e minRel %.6e | sum(orig-fixed)/(magSf dt) %.6e sum|orig-fixed|/(magSf dt) %.6e\n", name, m, L, N, D, a0, b0, x0, n0, a3, b3, x3, n3, sd, sa }'
  grep -a '^WCFLUX mode' log.davofAdvectorFoam | awk -v name=$name '{p=$5; N[p]+=$7; A[p]+=$9; G[p]+=$11; S[p]+=$17; if ($7>0) { if (!k[p] || $13+0>X[p]) X[p]=$13+0; if (!k[p] || $15+0<M[p]) M[p]=$15+0; k[p]=1 } m=$3}
    END { for (p=1; p<=4; p++) if (p in N) printf "WCFLUXSUM %s mode %d path %d faces %d aboveBeforeClip %d negativeBeforeClip %d maxRel %.6e minRel %.6e sumExcessRel %.6e\n", name, m, p, N[p], A[p], G[p], X[p], M[p], S[p] }'
  rm -rf processor[0-9]*
  cd $W
  )
done
echo "WCF-DONE $(date)"
