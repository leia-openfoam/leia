#!/bin/bash
#SBATCH -A special00005
#SBATCH -J rep-play
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem-per-cpu=3800
#SBATCH -t 03:00:00
#SBATCH -a 0-2
#SBATCH -o out-%x-%A_%a.txt
#SBATCH -e err-%x-%A_%a.txt
# sbatch --export=ALL,N=<48|64> bubble_replay.sbatch      needs disp<N>.bin of bubble_record.sbatch
cd $SLURM_SUBMIT_DIR; M=(psi map rule); export OMP_NUM_THREADS=24 OMP_PROC_BIND=close OMP_PLACES=cores; B=./bp$SLURM_JOB_ID; g++ -O3 -march=native -fopenmp bubble_replay.cpp -o $B
time $B disp$N.bin ${M[$SLURM_ARRAY_TASK_ID]} 0.005,0.5,1,1.5,2,2.5,3,3.49
rm -f $B; echo END
