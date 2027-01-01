#!/bin/bash
#SBATCH -A special00005
#SBATCH -J map-flux3
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem-per-cpu=3800
#SBATCH -t 03:00:00
#SBATCH -a 0-5
#SBATCH -o out-%x-%A_%a.txt
#SBATCH -e err-%x-%A_%a.txt
# the complete third-order flux form (e3) for a variable velocity, STATUS 11.59 item 29
cd $SLURM_SUBMIT_DIR; I=$SLURM_ARRAY_TASK_ID; export OMP_NUM_THREADS=24 OMP_PROC_BIND=close OMP_PLACES=cores TAYLOR=1 ONEWAY=1 KAPPA=1 INTPSI=1; B=./me$SLURM_JOB_ID; g++ -O3 -march=native -fopenmp map_transport.cpp -o $B || exit 1
export MAPCACHE=$SLURM_SUBMIT_DIR/c$I; mkdir -p $MAPCACHE; F=(deformation shear two hill); f=${F[$((I%3))]}; N=$((64*(1+I/3))); [ $f = deformation ] || export FLOW=$f
if [ $I = 0 ]; then g++ -O3 -march=native -fopenmp map_transport_before.cpp -o ${B}_old || exit 1; for m in e12 eul psi; do for b in $B ${B}_old; do $b 32 $m lsq > in_$m$(basename $b | grep -o _old) 2>/dev/null; done; cmp in_$m in_${m}_old && echo "G3 $m identical"; done; rm -f ${B}_old; fi # inertness: compared with the same rows of the program before the change
for n in 32 $N; do echo "# $n $f one-way quadratic e3"; $B $n e3 lsq; done
echo "# $N $f reversed quadratic"; unset ONEWAY; $B $N e3 lsq
echo END; rm -f $MAPCACHE/exact_*.bin $B
