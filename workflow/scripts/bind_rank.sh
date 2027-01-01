#!/bin/bash
# Pin one MPI rank to one core of the set that the job owns:  srun --cpu-bind=none ... bind_rank.sh <solver> <args>
# On shared nodes SLURM gives a small job cores that are far apart (MEASURED 2026-12-27: 13,237,279,333), and without a
# pin Linux left two of four ranks on one core for minutes, while the others waited in MPI (32 s per step against 3 s).
# ONE solver run at a time per allocation: every srun of a job sees the same cores and starts at the first one. MEASURED 2027-01-01: three cases at once
# in a job of 48 cores shared 16 of them (CPU efficiency 33 %). Submit a study with -n <np>, not with a multiple of it.
expand() { local IFS=,; for r in $1; do seq "${r%-*}" "${r#*-}"; done; }
mapfile -t cores < <(expand "$(sed -n 's/^Cpus_allowed_list:[[:space:]]*//p' /proc/self/status)")
id=${SLURM_LOCALID:-${OMPI_COMM_WORLD_LOCAL_RANK:-0}}
if [ "${SLURM_STEP_NUM_TASKS:-1}" -gt "${#cores[@]}" ]; then exec "$@"; fi   # fewer cores than ranks: no pin
exec taskset -c "${cores[$id]}" "$@"
