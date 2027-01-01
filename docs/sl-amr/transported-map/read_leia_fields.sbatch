#!/bin/bash
#SBATCH -J c1-read
#SBATCH -A special00005
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem-per-cpu=2000
#SBATCH -t 00:25:00
#SBATCH -o c1-read.%j.out
# the read-out of map_transport.cpp on the psi fields of the four c1Deformation studies; submit from the clone root. First written time = T/2, last one = the end; a write just before the end is left out
cd $SLURM_SUBMIT_DIR; export OMP_NUM_THREADS=24 OMP_PROC_BIND=close OMP_PLACES=cores MAPCACHE=$PWD/readcache KAPPA=1; mkdir -p $MAPCACHE; B=./mr$SLURM_JOB_ID; g++ -O3 -march=native -fopenmp docs/sl-amr/transported-map/map_transport.cpp -o $B || exit 1
for S in EulerianOneWay SemiLagrangianOneWay EulerianReversed SemiLagrangianReversed; do for c in studies/slAmr/c1Deformation$S/3Ddeformation_*/; do
  N=$(sed -nE 's/^ *hex .*\(\$nxy \$nxy ([0-9]+)\).*/\1/p' $c/system/blockMeshDict); g=$(grep -E '^ *grad\(psi\)' $c/system/fvSchemes | sed 's/^ *grad(psi) *//'); p=$(sed -n '/^ *profile/,/}/p' $c/system/fvSolution | grep -oE 'type +[a-zA-Z]+')
  t=($(ls $c | grep -E '^[0-9.]+$' | grep -vx 0 | sort -g)); echo "# $S N=$N | $g | $p | times ${t[*]} | $(workflow/scripts/foam_log_state.sh $(ls $c/log.*LevelSetFoam* | head -1) 2>&1 | head -1)"
  grep -q "^End" $c/log.*LevelSetFoam 2>/dev/null && [ -n "$N" ] && [ ${#t[@]} -ge 2 ] || { echo "not finished"; continue; }; unset ONEWAY; [[ $S == *OneWay ]] && export ONEWAY=1; FIELD1=$c/${t[0]}/psi FIELD2=$c/${t[-1]}/psi $B $N file lsq 2>/dev/null; done; done; rm -f $B; rm -rf $MAPCACHE; echo END
