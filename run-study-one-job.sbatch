#!/bin/bash
#SBATCH -J leia-one
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH --mem-per-cpu=3500
#SBATCH -t 12:00:00
#SBATCH -o leia-one.%j.out
#SBATCH -e leia-one.%j.err
#
# One study in ONE job: mesh, initialisation, decomposition, solve, reconstruction and report run inside this
# allocation with the local profile. Use it for meshes up to about 2 million cells. With profiles/slurm the serial steps
# ask for 16 to 24 GB per core, which the scheduler of Lichtenberg moves to the partition `mem`; on 2026-12-27 their
# estimated start was three days later, against three hours for a job of this form and at once for 30 minutes or less.
#
# JOBS=1 runs the cases of a serial study one after the other (memory).
#
#   sbatch -n <np of the config> [-t <limit>] --export=ALL,STUDY=slAmr/<study> run-study-one-job.sbatch
set -o pipefail
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from the clone root}" || exit 1
: "${STUDY:?}"
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core   # off the default path since 2026-12
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export LEIA_BLASTAMR_DIR="${LEIA_BLASTAMR_DIR:-$HOME/OpenFOAM/blastAMR-v2606-fix}"
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. "$PWD/etc/leia-env.sh" || exit 1
export PATH="$HOME/.local/bin:$PATH"
N=${SLURM_NTASKS:-1}
python3 workflow/scripts/guard_finished_cases.py "config/$STUDY.yaml" --profile profiles/local || exit 1
sleep $((SLURM_JOB_ID % 20))     # two starts in one second collide on the .snakemake migration
echo "BEGIN $STUDY $(date) on $(hostname), $N tasks, commit $(git rev-parse --short HEAD), $LEIA_BLASTAMR_DIR"
snakemake --workflow-profile profiles/local --nolock --cores "$N" --jobs "${JOBS:-$N}" --resources tasks="$N" \
    --rerun-triggers mtime --configfile "config/$STUDY.yaml" \
    --config "mpi_launcher=srun --ntasks={np} --overlap --cpu-bind=none --kill-on-bad-exit=1 $PWD/workflow/scripts/bind_rank.sh"
echo "END $STUDY rc=$? $(date)"
