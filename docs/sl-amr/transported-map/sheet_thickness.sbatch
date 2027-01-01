#!/bin/bash
#SBATCH -A special00005
#SBATCH -J map-sheet
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem-per-cpu=3800
#SBATCH -t 03:00:00
#SBATCH -a 0-7
#SBATCH -o out-%x-%A_%a.txt
#SBATCH -e err-%x-%A_%a.txt
# shear and deformation at the same thickness of the sheet in cells, STATUS 11.59 item 34: present step (psi), linear upwind (eul) and the classical WENO5 (weno), one-way, several durations
cd $SLURM_SUBMIT_DIR; I=$SLURM_ARRAY_TASK_ID; export OMP_NUM_THREADS=24 OMP_PROC_BIND=close OMP_PLACES=cores TAYLOR=1 ONEWAY=1; B=./ms$SLURM_JOB_ID; g++ -O3 -march=native -fopenmp map_transport.cpp -o $B || exit 1
export MAPCACHE=$SLURM_SUBMIT_DIR/c$I; mkdir -p $MAPCACHE; F=(deformation deformation deformation deformation shear shear shear shear); D=(0.25 0.5 0.75 1 1 2 3 4); f=${F[$I]}; [ $f = deformation ] || export FLOW=$f
if [ $I = 0 ] || [ $I = 4 ]; then g++ -O3 -march=native -fopenmp map_transport_before.cpp -o ${B}_old || exit 1; for m in psi eul; do for b in $B ${B}_old; do $b 32 $m lsq > in${I}_$m$(basename $b | grep -o _old) 2>/dev/null; done; cmp in${I}_$m in${I}_${m}_old && echo "inert $f $m"; done; rm -f ${B}_old $MAPCACHE/*; fi
export DURATION=${D[$I]}; [ $I = 0 ] && { echo "check: a sphere that has hardly moved, area 1, thickness 0.3"; DURATION=0.001 $B 64 sheet lsq; }; echo "# $f duration $DURATION"; $B 64 sheet lsq; for N in 64 128; do for m in psi eul weno; do $B $N $m lsq 2>/dev/null; done; echo "# distance start"; PROFILE=distance $B $N weno lsq 2>/dev/null; PROFILE=distance $B $N psi lsq 2>/dev/null; done; echo END; rm -f $MAPCACHE/exact_*.bin $B
