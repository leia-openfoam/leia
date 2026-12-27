#!/bin/sh
# One MPI rank on one core (item 88): rank r takes entry r of the comma list CMP_CORES. mpirun starts with
# --bind-to none; the same list for every solver gives every solver the same cores, caches and memory channels.
core=$(echo "$CMP_CORES" | cut -d, -f$((OMPI_COMM_WORLD_LOCAL_RANK + 1)))
exec taskset -c "$core" "$@"
