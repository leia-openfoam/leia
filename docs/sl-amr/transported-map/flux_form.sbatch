#!/bin/bash
#SBATCH -A special00005
#SBATCH -J map-flux
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem-per-cpu=3800
#SBATCH -t 03:00:00
#SBATCH -a 0-7
#SBATCH -o out-%x-%A_%a.txt
#SBATCH -e err-%x-%A_%a.txt
# flux form with the face value of the quadratic fit (e12, e8) against linear upwind (eul) and the present step (psi), STATUS 11.59 item 26; first line: the present step must not change
cd $SLURM_SUBMIT_DIR; I=$SLURM_ARRAY_TASK_ID; export OMP_NUM_THREADS=24 OMP_PROC_BIND=close OMP_PLACES=cores TAYLOR=1 ONEWAY=1 KAPPA=1 INTPSI=1; B=./me$SLURM_JOB_ID; g++ -O3 -march=native -fopenmp map_transport.cpp -o $B || exit 1
export MAPCACHE=$SLURM_SUBMIT_DIR/c$I; mkdir -p $MAPCACHE; F=(deformation shear two hill); f=${F[$((I%4))]}; N=$((64*(1+I/4))); [ $f = deformation ] || export FLOW=$f
if [ $f = hill ]; then export EXT=1 TURNS=5; for m in psi eul e12 e8; do echo "# $N hill 10 periods $m"; $B $N $m lsq; done; echo END; rm -f $MAPCACHE/exact_*.bin $B; exit; fi
for p in quadratic distance; do for m in e12 e8 eul psi; do echo "# $N $f one-way $p $m"; PROFILE=$p $B $N $m lsq; done; done
echo "# $N $f reversed quadratic"; unset ONEWAY; for m in e12 e8 eul psi; do $B $N $m lsq; done
echo END; rm -f $MAPCACHE/exact_*.bin $B
