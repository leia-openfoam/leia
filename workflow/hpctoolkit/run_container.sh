#!/bin/bash
# One study of a machine without a scheduler under HPCToolkit (STATUS.md 11.49 item 147). Run INSIDE the image of
# etc/apptainer/solver-comparison-hpctoolkit.def, from the root of a BUILT clone, on a core set of <np> cores (taskset by the caller):
#
#   workflow/hpctoolkit/run_container.sh <study of config/slAmr, without .yaml> <np>
#
# The workflow prepares the case up to `decompose`; the solver then runs under hpcrun (one sample per 5 ms of wall clock and rank).
# LEIA_SOLVER: another solver. LEIA_PROFILE: another workflow profile. LEIA_PLAIN=1: without the profiler. LEIA_SOLVER_ARGS: more arguments, e.g. "-opt-switch nodeComms=8" (two machines of 8 ranks). LEIA_MPI_BIND: other mpirun binding, e.g. "--cpu-set 24-31 --bind-to cpu-list:ordered". LEIA_HPC_EVENTS: other hpcrun events.
# Results in the case folder: hpctoolkit-database, report.search.txt. A solved case is refused.
set -o pipefail
S=${1:?study}; NP=${2:?np}
SOLVER=${LEIA_SOLVER:-leiaSemiLagrangianLevelSetTwoPhaseFoam}
source /usr/lib/openfoam/openfoam2606/etc/bashrc; . ./etc/leia-env.sh || exit 1
REPO=$PWD
snakemake --workflow-profile ${LEIA_PROFILE:-profiles/container16} --configfile config/slAmr/$S.yaml --until decompose || exit 1
PAR=-parallel; [ "$NP" = 1 ] && PAR=   # one rank: the serial solver on the serial fields
D=$(ls -d studies/slAmr/$S/*_00000) && cd "$D" || exit 1
[ -e log.$SOLVER ] && { echo "refuse: $D was solved" >&2; exit 1; }
RUN="hpcrun ${LEIA_HPC_EVENTS:--e REALTIME@5000} -o $PWD/hpctoolkit-measurements"; [ -n "$LEIA_PLAIN" ] && RUN=
mpirun ${LEIA_MPI_BIND:---bind-to none} -np $NP $RUN $SOLVER $PAR $LEIA_SOLVER_ARGS > log.$SOLVER 2>&1
echo "solver rc=$?  $("$REPO/workflow/scripts/foam_log_state.sh" log.$SOLVER)"
[ -n "$LEIA_PLAIN" ] && exit 0
hpcstruct -j $(nproc) hpctoolkit-measurements > log.hpcstruct 2>&1; echo "hpcstruct rc=$?"
hpcprof -j $(nproc) -o hpctoolkit-database hpctoolkit-measurements > log.hpcprof 2>&1; echo "hpcprof rc=$?"
python3 "$REPO/workflow/hpctoolkit/hpcdb_report.py" hpctoolkit-database --top 60 > report.search.txt 2>&1; echo "report rc=$?"
