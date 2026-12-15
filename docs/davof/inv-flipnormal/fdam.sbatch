#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -J fn_dam
#SBATCH -o inv-flipnormal/logs/%x.%j.out
#SBATCH -e inv-flipnormal/logs/%x.%j.err
# inv-flipnormal: dam-break window T0 -> T1 (8 ranks, shared node, counts only, no timing claim), from
# inv-convex256/dam.sbatch. Every row restarts from the stored time directory T0 of its source row in
# roundKCXL/dam (read only, copied). Env:
#   ROWS  space-separated "name:sourceRow:keys" (keys '+'-joined key=value tokens inserted after
#         'ringLinearExplicitCentroids true;', or '-')
#   T0 T1 LMD5
# The function object opposedNormal (counts only) is appended to every row's controlDict.
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-flipnormal
: ${T0:?} ${T1:?} ${ROWS:?} ${LMD5:?}
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $P/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID dam window $T0 -> $T1 node $(hostname) $(date) mpirun $(command -v mpirun)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
F5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavofFunctionObjects.so | cut -c1-8)
echo "md5 lib $L5 solver $S5 fo $F5"; ldd $(command -v davofInterIsoFoam) | grep leiaDavof
if [ "$L5" != $LMD5 ] || [ "$S5" != 58b14668 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
for spec in $ROWS; do
  IFS=: read row srow keys <<< "$spec"
  S=$W/roundKCXL/dam/$srow
  C=$P/dam/$row
  rm -rf $C; mkdir -p $C
  cp -r $S/system $S/constant $C/
  for p in $S/processor*; do b=$(basename $p); mkdir -p $C/$b; cp -r $p/constant $C/$b/; cp -r $p/$T0 $C/$b/; done
  cd $C
  if [ -n "$keys" ] && [ "$keys" != "-" ]; then
    for k in ${keys//+/ }; do sed -i "/^ *ringLinearExplicitCentroids true;/a\\        ${k/=/ };" system/fvSolution; done
  fi
  foamDictionary -entry endTime -set $T1 system/controlDict > /dev/null
  # writeInterval stays 0.02 as in the stored run (the adjustable write sets the step sequence), so that
  # the steps and the p_rgh iterations can be compared with the stored log up to T1
  foamDictionary -entry purgeWrite -set 1 system/controlDict > /dev/null
  sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active false;/' system/controlDict
  cat >> system/controlDict <<'FO'

functions
{
    opposedNormal
    {
        type            opposedNormal;
        libs            ("libleiaDavofFunctionObjects.so");
        field           alpha.water;
        printCells      false;
    }
}
FO
  echo "RUN $row from $srow keys $keys; diff against the stored row:"; diff $S/system/fvSolution system/fvSolution; diff $S/system/controlDict system/controlDict
  mpirun -np 8 davofInterIsoFoam -parallel > log.solver 2>&1; rc=$?
  n=$(grep -a -c '^Time = ' log.solver)
  ex=$(grep -a '^ExecutionTime' log.solver | tail -n 1 | awk '{print $3}')
  first=$(grep -a '^Time = ' log.solver | head -1)
  last=$(grep -a '^Time = ' log.solver | tail -n 1)
  pit=$(grep -a 'Solving for p_rgh' log.solver | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
  ps=$(grep -a -c 'Solving for p_rgh' log.solver)
  fo=$(ls postProcessing/opposedNormal/*/opposedNormal.dat 2>/dev/null | head -1)
  echo "RESULT $row rc=$rc steps $n first [$first] last [$last] ExecutionTime $ex p_rgh_solves $ps p_rgh_iterations $pit fo_lines $(grep -v -c '^#' $fo 2>/dev/null) fliplines $(grep -a -c 'ringLinear flip:' log.solver) member_area_lines $(grep -a -c 'ringLinear member plane area on' log.solver) End $(grep -a -c '^End' log.solver)"
  if [ -n "$SLOG" ] && [ -f $S/$SLOG ]; then
    awk -v t1=$T1 -v r=$srow '/^Time = / {t=$3+0; if (t > t1+1e-9) exit; n++} /Solving for p_rgh/ {s=$0; sub(/.*No Iterations /,"",s); it+=s+0; ps++} END {printf "STORED %s (%s up to %s) steps %d p_rgh_solves %d p_rgh_iterations %d\n", r, FILENAME, t1, n, ps, it}' $S/$SLOG
  fi
  [ -n "$fo" ] && awk '!/^#/ {n++; pl+=$2; op+=$3; rg+=$4; sl+=$5; mi+=$6; if ($3>mx) mx=$3; a86+=$10; a62+=$11; pa+=$12} END {if (n) printf "FO %s steps %d mean_planes %.1f opposed_cellsteps %d regular %d sliver %d mist %d max_per_step %d mean_alpha_1e-8_1e-6 %.2f mean_alpha_1e-6_1e-2 %.2f mean_partial %.1f\n", r, n, pl/n, op, rg, sl, mi, mx, a86/n, a62/n, pa/n}' r=$row $fo
  grep -a 'ringLinear flip:' log.solver | awk '{for (i=4;i<NF;i+=2) s[$i]+=$(i+1); n++} END {if (n) printf "FLIP %s reconstructions %d planes %d opposed %d grad %d fit %d kept %d reg %d sliver %d mist %d oppRing %d keptAll %d ownOpp %d\n", r, n, s["planes"], s["opposed"], s["grad"], s["fit"], s["kept"], s["reg"], s["sliver"], s["mist"], s["oppRing"], s["keptAll"], s["ownOpp"]}' r=$row
  cd $W
done
echo "DAM-DONE $(date)"
