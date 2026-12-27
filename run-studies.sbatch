#!/bin/bash
#SBATCH -J leia-studies
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem-per-cpu=4000
#SBATCH -t 7-00:00:00
#SBATCH -o leia-studies.%j.out
#SBATCH -e leia-studies.%j.err
#
# Orchestrator for a study GROUP on Lichtenberg.
#
# Why a batch job and not just `make ... &` on a login node: a login-node run of
# `make studies-euler` was SIGTERMed after ~5.5 h, mid-sweep (login nodes reap
# long-lived user processes). This job only orchestrates -- one core, little
# memory -- while snakemake submits the real work as separate jobs.
#
#   sbatch run-studies.sbatch                              # TARGET=studies-euler
#   sbatch --export=ALL,TARGET=studies-sdpls run-studies.sbatch
#   sbatch --export=ALL,STUDY=sdplsConv3Dshear run-studies.sbatch   # one study
#
# Resuming is free: snakemake skips cases whose outputs already exist, so
# re-submitting after any interruption continues where it stopped.
set -o pipefail   # NOTE: no `set -u` -- OpenFOAM etc/bashrc reads WM_PROJECT_DIR unset

# The clone to run is the one this script was submitted FROM: `cd <clone> && sbatch
# run-studies.sbatch`. Every clone carries its own binaries (etc/leia-env.sh), so one
# committed script serves every clone; a session that wants another job name
# overrides it on the command line: `sbatch -J leia-curv run-studies.sbatch`.
cd "${SLURM_SUBMIT_DIR:?run-studies.sbatch: submit it with sbatch from the clone root}" || exit 1
[ -f etc/leia-env.sh ] || { echo "run-studies.sbatch: $PWD is not a leia clone (no etc/leia-env.sh)" >&2; exit 1; }
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core   # off the default path since 2026-12
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. "$PWD/etc/leia-env.sh" || exit 1   # this clone's binaries; AFTER etc/bashrc, which defines WM_OPTIONS
export PATH="$HOME/.local/bin:$PATH"

# The workflow profile: profiles/slurm unless the submission exports another
# (PROFILE=profiles/slurm-fat for a study whose serial mesh, initialisation,
# decomposition and reconstruction steps hold tens of millions of cells;
# 2026-10-25). The Makefile lifts its local tasks cap for both.
PROFILE="${PROFILE:-profiles/slurm}"

# STUDY runs exactly one config; TARGET runs a whole group.
if [ -n "$STUDY" ]; then
    echo "===== BEGIN study $STUDY  $(date) on $(hostname) with $PROFILE ====="
    make studies-one STUDY="$STUDY" PROFILE="$PROFILE"
    echo "===== END study $STUDY rc=$?  $(date) ====="
else
    TARGET="${TARGET:-studies-euler}"
    echo "===== BEGIN $TARGET  $(date) on $(hostname) with $PROFILE ====="
    make "$TARGET" PROFILE="$PROFILE"
    echo "===== END $TARGET rc=$?  $(date) ====="
fi
echo "ALL-STUDIES-DONE"
