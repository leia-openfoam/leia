#!/bin/bash
#SBATCH -A special00005
#SBATCH -J rep-record
#SBATCH -N 1
#SBATCH --mem-per-cpu=3500
#SBATCH -o rep-record.%j.out
#SBATCH -e rep-record.%j.err
# the coupled run of p2BubbleBN<N> once more with the recorder of the transport calls (fvSolution levelSet.recordAdvection true)
cd /work/scratch/$USER/leia-p2 || exit 1
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2 LEIA_BLASTAMR_DIR=$HOME/OpenFOAM/blastAMR-v2606-fix
set --; source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . "$PWD/etc/leia-env.sh" || exit 1
SRC=$PWD/studies/slAmr/p2BubbleBN$N/risingBubble3D_00000; D=/work/scratch/$USER/leia-research-map/bubble/rec$N; [ -e $D ] && exit 2
mkdir -p $D; cp -r $SRC/0.org $SRC/system $SRC/case_params.json $D/; mkdir $D/constant; cp $SRC/constant/{dynamicMeshDict,g,transportProperties,turbulenceProperties} $D/constant/; cd $D || exit 1
cp -r 0.org 0; blockMesh > log.blockMesh 2>&1; leiaSetFields -alphaName alpha.gas > log.leiaSetFields 2>&1; leiaSetTimeStep > log.leiaSetTimeStep 2>&1
foamDictionary -entry levelSet.recordAdvection -set true system/fvSolution > /dev/null; grep -m1 recordAdvection system/fvSolution; grep ^deltaT system/controlDict $SRC/system/controlDict
decomposePar -force > log.decomposePar 2>&1; srun --ntasks=$SLURM_NTASKS --cpu-bind=cores leiaSemiLagrangianLevelSetTwoPhaseFoam -parallel > log.solver 2>&1; echo "solver rc=$?"
/work/scratch/$USER/leia-p2/workflow/scripts/foam_log_state.sh log.solver
C=leiaSemiLagrangianLevelSetTwoPhaseFoam.csv; cmp <(cut -d, -f1-9 $C) <(cut -d, -f1-9 $SRC/$C) && echo "equals the run without the recorder"
cd ..; g++ -O3 -march=native -fopenmp bubble_replay.cpp -o br.$SLURM_JOB_ID && OMP_NUM_THREADS=$SLURM_NTASKS ./br.$SLURM_JOB_ID convert $D $N disp$N.bin; rm -f br.$SLURM_JOB_ID; ls -l disp$N.bin; echo END
