#!/bin/bash
#SBATCH -J eff10rec
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 32
#SBATCH --exclusive
#SBATCH --constraint=i02
#SBATCH --mem-per-cpu=3500
#SBATCH -t 00:20:00
#SBATCH -o eff10rec.%j.out
#SBATCH -e eff10rec.%j.err
# STATUS 11.49 item 116, DIAGNOSTIC: ten steps of the growing resting droplet from a written state, with the velocity that the level-set update really uses
# (levelSet.recordAdvection), for the samplers fluxBalance (the final setup) and cellPoint. The field Uext on disk is the plain cell velocity.
# usage: sbatch --export=ALL,SRC=<case dir>,T0=<time>,OUT=<new dir> record_update_steps.sbatch
cd "${SLURM_SUBMIT_DIR:?}" || exit 1
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2 LEIA_BLASTAMR_DIR="${LEIA_BLASTAMR_DIR:-$HOME/OpenFOAM/blastAMR-v2606-fix}"
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . "$PWD/etc/leia-env.sh" || exit 1
B=$PWD/workflow/scripts/bind_rank.sh; F=leiaSemiLagrangianLevelSetTwoPhaseFoam; : "${T0:?}"; SRC=$(realpath "$SRC"); mkdir -p "$OUT" || exit 1; OUT=$(realpath "$OUT")
for s in fluxBalance cellPoint; do
  d=$OUT/$s; [ -e "$d" ] && { echo "$d exists"; exit 1; }; mkdir -p "$d"; cp -r "$SRC/system" "$SRC/constant" "$SRC/case_params.json" "$d/"
  if [ -d "$SRC/processor0/$T0" ]; then for p in $(seq 0 $((SLURM_NTASKS-1))); do mkdir "$d/processor$p"; cp -r "$SRC/processor$p/constant" "$SRC/processor$p/$T0" "$d/processor$p/"; done
  else [ -f "$SRC/$T0/psi" ] || { echo "no state $T0 in $SRC"; exit 1; }; cp -r "$SRC/$T0" "$d/"; ( cd "$d" && decomposePar -time "$T0" > log.decomposePar 2>&1 ); [ -f "$d/processor0/$T0/U_0" ] || echo "WARNING: no old velocity level"; fi
  dt=$(awk '$1=="deltaT"{gsub(";","");print $2}' "$d/system/controlDict"); end=$(python3 -c "print($T0+10.5*$dt)")
  sed -i "s/^startFrom .*/startFrom       startTime;/; s/^startTime .*/startTime       $T0;/; s/^endTime .*/endTime         $end;/; s/^writeControl .*/writeControl    timeStep;/; s/^writeInterval .*/writeInterval   1;/; s/^writeFormat .*/writeFormat     binary;/; s/^writePrecision .*/writePrecision  16;/; s/^timePrecision .*/timePrecision   10;/" "$d/system/controlDict"
  sed -i "s/traceSampler .*{ type .*/traceSampler    { type $s; }/; 0,/^levelSet/{/^levelSet/{n;s/{/{\n    recordAdvection true;/}}" "$d/system/fvSolution"
  grep -n "recordAdvection\|traceSampler" "$d/system/fvSolution"; grep "^startTime\|^endTime\|^write\|^deltaT" "$d/system/controlDict"
  ( cd "$d" && srun --ntasks=$SLURM_NTASKS --overlap --cpu-bind=none --kill-on-bad-exit=1 $B $F -parallel > log.$F 2>&1; echo "$s rc=$? $(bash "$SLURM_SUBMIT_DIR/workflow/scripts/foam_log_state.sh" log.$F)"
    sed -i "s/^writeFormat .*/writeFormat     ascii;/" system/controlDict; reconstructPar -fields '(psi U phi alpha.water kappaStableFootFace slRecUnew1 slRecUnew2 slRecUold1)' > log.reconstructPar 2>&1; echo "reconstructPar rc=$?"; ls -d 0.0*; ls "$(ls -d 0.0* | tail -1)" ) &
  [ $s = fluxBalance ] && wait
done; wait
