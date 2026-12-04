# Workflow, infrastructure and the traps

CLAUDE.md, CLUSTER.md and SLURM.md hold the full rules; KB `decisions/process-operating-rules`
holds the incident rules. This file is the short list that a long autonomous run needs.

## Adding a model

1. Find the RTS family (`src/leiaLevelSet/<family>/`); add one class with
   `addToRunTimeSelectionTable`, one line in that family's `Make/files`; inert default.
2. Add the case token with its inert default to `cases/default.parameter` and render it in every
   template that can select the model, in the same commit. Problem data go to
   `cases/<case>.parameter`, never method settings.
3. Compile on the laptop: `source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && . ./etc/leia-env.sh`
   then `wmake libso <dir>` or `./Allwmake`; after a header change of an inline/virtual member,
   build from the root. `python3 etc/leia-check-deps.py` must pass.
4. Render without running: `snakemake --workflow-profile profiles/local --configfile <cfg>
   --until generate_case --cores 1`, then `foamDictionary -entry <path>` on the rendered case;
   diff the rendered dictionaries of the old and new template for inertness.
5. Inertness gate on the cluster: a bit-identity run against a clone on the pre-change commit
   (`compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`).

## Running on Lichtenberg

- `ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de`; account `special00005`; `--mem-per-cpu` always.
- One clone per study series under `/work/scratch/tm83tomy/<name>` (or `$HOME` when scratch is
  full); build it with `.github/scripts/ci-build-and-smoke.sh` in a `set --` subshell; verify the
  ARTEFACT (`ls -la` the binary, `strings <lib> | grep -c <new symbol>`), never the exit code.
- Drivers: one sbatch per config running snakemake with `profiles/slurm`, `--default-resources
  slurm_account=special00005 mem_mb_per_cpu=<MB> runtime=<min>`; stagger concurrent starts in one
  worktree. A read-out job with `--dependency=afterany:<ids>`.
- Ledger: append every job id (drivers and their children) to the clone's `.my_jobs`; cancel only
  by id or by your job name. Cancelling a driver does not cancel its children.
- ssh can lose long stdout: write remote output to a file, read it in a second call. Start long
  remote scripts with `setsid nohup ... < /dev/null &`.
- `cquota` first when runs fail fast. The account's scratch has a 25 M file hard limit; use the
  lean output (workflow key `keep_fields: last`, token `PURGE_WRITE`/`purge_write: 2`, STATUS
  11.43) and archive finished studies (one tar per study, member count verified before removal).
- Waiters: `foam_log_state.sh --wait`, or a loop with `timeout`; never grep for a pattern your own
  command line contains; never `pkill -f`.

## Running on the FE host

- Bind ranks with `mpirun --cpu-set <set> --bind-to cpu-list:ordered`; check with
  `--report-bindings` on `true`. A set across two NUMA nodes with `--bind-to none` stacks ranks;
  plain `--bind-to core` ignores the taskset mask.

## Traps that produced false results before

- The trapFpe banner contains "Floating point exception": never grep solver logs.
- OpenFOAM silently ignores a field patch entry that matches no mesh patch.
- A finished case's `0/` is not its initial state (the solver writes back projected fields).
- Rebuild the library AND relink every solver that links it; a stale solver segfaults with an
  empty log.
- `pgrep -x` needs the 15-character name; `set -e`/`set -u` die when sourcing OpenFOAM's bashrc;
  `set --` clears `$1`.
- blastAMR: the time index must not advance before step 1 (BDF2 start-up), fixed on the branch
  `fix/update-once-per-time-index`.
- In parallel, `runTime.path()` is `processorN`; a function object writes its CSV with
  `time.globalPath()`.
- Face norms summed over internal faces only drop the processor faces at np > 1; count each
  coupled face once on its owner side.
