# Running leia on Lichtenberg (TU Darmstadt)

Canonical, agent-readable description of the laptop <-> cluster workflow. All
values below are **verified** against the live cluster (2026-07-27).

> **[SLURM.md](SLURM.md) is the site-independent version of this file** — the same
> recipes (a case by hand, then the Snakemake workflow) and the same traps, with every
> hostname, account, module version and quota replaced by "look this up once". Read that
> one if you run anywhere other than Lichtenberg, or if you want the workflow without the
> site detail. This file is its worked instance: it supplies the concrete values.

The KISS rule that dissolves every "two machines, one branch" headache:

> **Git carries code. rsync carries raw output. Neither carries the other.**
>
> The laptop (WSL) and Lichtenberg are two *equal clones* of the GitHub repo
> (`git@github.com:leia-openfoam/leia.git`). GitHub is the only hub — you never
> `scp` code and never `git push` into the cluster. Heavy simulation output
> (`studies/`, `runs/`) is git-ignored and lives on the cluster; it comes to the
> laptop by `rsync`, on demand, only to look at it.

## Why there is no "two commits for one milestone" problem

Laptop and cluster commit **disjoint paths**, so git merges them and
`git pull --rebase` keeps history linear:

| Machine    | Role                                    | Commits these paths                                           |
|------------|-----------------------------------------|---------------------------------------------------------------|
| Laptop/WSL | method dev (with Claude), viewing decks | solver/library `src/`, `*.template.html`, prose, plot scripts |
| Lichtenberg| heavy runs + BO orchestration           | regenerated results `docs/**/data/{figures,tables,mechanism}` |

`docs/**/data/*.{csv,png,svg}` are the small tracked results the decks + papers
consume (re-included past the global `*.csv`/`*.png` ignore). Built deck HTML is
git-ignored — rebuild it locally in seconds with `make docs`. So slides are
*authored* on the laptop but *fed* by data the cluster committed. Discipline:
**`git pull --rebase` before you start and before you push.**

## Verified cluster environment (Lichtenberg / HHLR)

- **User / login:** `tm83tomy@lclusterN.hrz.tu-darmstadt.de`. Helper `~/bin/licht N`
  opens `ssh -vvX tm83tomy@lclusterN...`. Login nodes: **1–7** (Phase 2 / i02),
  **13–19** (Phase 1 / i01); any is fine for submission. Passwordless (SSH key).
- **SLURM account:** `special00005` (the default for runs since 2026-11-13, supervisor's
  decision; `special00004` before that, and the build recipes below still name it). Also
  available: `special00004`, `project00186/00450/00524/00727/01204/01456`.
- **SLURM gotcha:** the `job_submit` plugin **rejects any job without
  `--mem-per-cpu`**; partition is auto-routed from the time limit (default
  `deflt`, 24 h; `deflt_short` 30 min; `long` 7 d). The snakemake slurm profile
  supplies `--mem-per-cpu` via `mem_mb_per_cpu`.
- **Filesystems:** `$HOME` (=/home/tm83tomy) and `/work/home/tm83tomy` share a
  268 G quota (lots free); `/work/scratch/tm83tomy` has ~40 T for run output;
  the group tree is `/work/groups/da_mma_b`.
- **Module tree (2026-12-27):** the cluster's default module path moved to `spmodules_2026_02`, which has no `gcc/11.5.0-z7mc` and no
  `openmpi/4.1.8-6xzv`. OpenFOAM-v2606 is linked to the tree of 2026-01, which is still installed: every preamble runs `module use
  /shared/spmodules_2026_01/linux-rhel9-x86_64/Core` before `module load`. Without it the build takes `/usr/bin/mpicc` with a warning only.
- **Toolchain modules:** `gcc/11.5.0-z7mc` (also 13.4.0, 14.3.0),
  `openmpi/4.1.8-6xzv`. `cmake 4.2`, `flex 2.6.4`, `bison 3.7.4`, `git 2.52`.
- **Login `.bashrc` noise:** it tries to `module load gcc/11.4.1 python/3.11.9`
  which don't exist on every node — harmless Lmod errors. Batch jobs ignore it
  (`module purge` + explicit loads in the job).
- **OpenFOAM:** built from source in **`$HOME/OpenFOAM/OpenFOAM-v2606`** (the leia standard since 2026-09-28; built on Lichtenberg on 2026-09-30, recipe below; every preamble sources it). `$HOME/OpenFOAM/OpenFOAM-v2512` stays for the clones that still run v2512 binaries
  (matches the WSL laptop version). Defaults `WM_COMPILER=Gcc`,
  `WM_COMPILER_TYPE=system`, `WM_MPLIB=SYSTEMOPENMPI` — uses the module gcc +
  module OpenMPI, no ThirdParty compiler/MPI build. A system spack module
  `openfoam/2512` also exists but does NOT populate the classic `wmake`
  environment, so we use the source build.

### How OpenFOAM-v2606 was built (2026-09-30; reproduce with `$HOME/OpenFOAM/build-of2606.sbatch`)

```bash
# on a login node (internet only exists here):
cd $HOME/OpenFOAM
curl -fsSL -o OpenFOAM-v2606.tgz      https://dl.openfoam.com/source/v2606/OpenFOAM-v2606.tgz
curl -fsSL -o ThirdParty-v2606.tar.gz https://dl.openfoam.com/source/v2606/ThirdParty-v2606.tar.gz   # .tar.gz; .tgz is a 404
tar xzf OpenFOAM-v2606.tgz && tar xzf ThirdParty-v2606.tar.gz
mv OpenFOAM-v2606/modules/OpenQBMM OpenFOAM-v2606/OpenQBMM.disabled   # the v2512 gotcha below
sbatch build-of2606.sbatch           # pass 1: -A special00004, -c 48, --mem-per-cpu=3600, -t 4 h
sbatch build-of2606-rebuild.sbatch   # pass 2 (after pass 1): the same with etc/bashrc sourced again
# every job id goes to $HOME/OpenFOAM/.my_jobs
```

> **BUILD GOTCHA (MEASURED 2026-09-30, and it is why v2512 also has a `-rebuild` script).** Pass 1
> builds ThirdParty (FFTW among it) AFTER the job has sourced `etc/bashrc`, so FFTW's `lib/` is not
> on the loader path. `librandomProcesses.so` links `libfftw3.so.3`, the link of `noise` against it
> fails, and make stops before the standard solvers: 151 applications and 113 libraries, `icoFoam`,
> `interFoam`, `simpleFoam` and `setFields` missing, `foamInstallationTest` "1 critical error" --
> with job exit code 0. Pass 2 sources `etc/bashrc` with FFTW present and completes the build.
> Check the solver list and `foamInstallationTest` in the job output, never the exit code.

The job is the v2512 recipe below with v2606, followed by cfMesh: it copies the release's own
`plugins/cfmesh` to `$HOME/OpenFOAM/cfmesh-v2606`, builds it there with
`./Allwmake -prefix=$HOME/OpenFOAM/cfmesh-v2606/platforms/$WM_OPTIONS` and writes the version stamp
`platforms/$WM_OPTIONS/.openfoam-version` that `etc/leia-env.sh` checks (the laptop's layout, STATUS
10.6). The result is in STATUS.md 11.21.

### How OpenFOAM-v2512 was built (reproduce with `$HOME/OpenFOAM/build-of2512-rebuild.sbatch`)

```bash
# on a login node (internet only exists here):
cd $HOME/OpenFOAM
curl -L -o OpenFOAM-v2512.tgz     https://dl.openfoam.com/source/v2512/OpenFOAM-v2512.tgz
curl -L -o ThirdParty-v2512.tar.gz https://dl.openfoam.com/source/v2512/ThirdParty-v2512.tar.gz   # NOTE: .tar.gz
tar xzf OpenFOAM-v2512.tgz && tar xzf ThirdParty-v2512.tar.gz
mv OpenFOAM-v2512/modules/OpenQBMM OpenFOAM-v2512/OpenQBMM.disabled   # see gotcha below
sbatch build-of2512-rebuild.sbatch   # -A special00004, -c 48, --mem-per-cpu=3600
```

The job does: `module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv`,
`source etc/bashrc`, then `./Allwmake -j 48 -s -l`. Result (verified 2026-07-27):
**270 apps, 128 libs, `foamInstallationTest` = "Critical systems ok".**

> **BUILD GOTCHA (cost one failed build).** Do **not** use `Allwmake`'s `-q`
> (queue / `wmakeCollect`) mode here. `-q` batches src+applications+modules into
> one parallel make, so when the bundled **OpenQBMM** module (population balance,
> unused by leia) fails a compile, `make` aborts scheduling and the standard
> solver *links* never run — you get all 128 libraries but `icoFoam`/`interFoam`
> missing. Fix = disable OpenQBMM **and** drop `-q` (build src -> applications ->
> modules in order, so a module failure can't poison the solvers). The other
> bundled modules (adios, visualization, external-solver) are optional and their
> ADIOS2/CGAL warnings are harmless.

### Runtime MPI (proven on the interconnect)

OpenMPI on Lichtenberg wants these (from the group's working job scripts); the
slurm profile exports them:

```bash
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
```

## Cancelling jobs: only your own, never the account

`scancel -u $USER` is FORBIDDEN on this cluster. The `tm83tomy` account is
shared by several concurrent sessions (curvature / SDPLS / DED), so an
account-wide cancel destroys other people's running work.

MEASURED 2026-08-28: the 2x2x2 coupled matrix died 19 minutes into its run.
`sacct` gave the reason as

    54425589  leia-curv  deflt  CANCELLED by 64+  ...  DUE to SIGNAL Terminated

and `64+` is not an administrator -- it is how sacct truncates uid 643395244,
i.e. `tm83tomy` itself. Five `ded-*` jobs of another session died the same way
half an hour earlier. Roughly two hours of cluster time was lost to a cleanup
aimed at a different session's jobs.

**How to do it instead.** Record the ids you submit and cancel from that list;
each study driver appends its id to `.my_jobs` in the clone:

```bash
sbatch --parsable ... 2>/dev/null | tail -1 >> .my_jobs   # record at submission (the LUA submit
                                                        # plugin now prints three chatter lines to STDOUT
                                                        # before the id; without tail -1 they land in the ledger)
scancel 54426007                        # explicit id: always safe
scancel -n leia-curv                    # by JOB NAME (this session's name)
```

**Cancelling a snakemake driver does NOT cancel its jobs.** MEASURED 2026-09-05: the
orchestrator of a study was cancelled by id during its mesh phase; its already-submitted
solver child (96 cores) kept running for 53 minutes as an orphan under a UUID job name
until the driver's `.err` was read for its `has been submitted with SLURM jobid N` lines
and the child cancelled by id. Order: read the driver's `.err`, `scancel` the child ids,
then the driver -- and record all of them in `.my_jobs`. Never identify the children by
name or by user: the UUID-named jobs next to yours belong to other sessions.

**A cancelled driver is not gone until `sacct` says so, and its study directory is not
clean until you clean it.** MEASURED 2026-09-05 (twice in one evening): (1) a driver
cancelled seconds after submission had already rendered two arms; the corrected driver
resubmitted next to it found those outputs present and reused them -- two arms of a
different case, dead at step 0, inside a sweep that looked complete. (2) That first driver
kept running for two more hours: snakemake's `--keep-going` re-queued the dead arms as new
SLURM jobs (32 cores each) while its study directory had been renamed away under it. Order
after any cancel: `sacct -j <id>` until CANCELLED/COMPLETED, then read the `.err` for
`SLURM jobid` children and cancel those, then rename or delete `studies/<study>`, and only
then resubmit.

Identify your work by **job name**, never by user: `squeue -u $USER` lists
every session's jobs, which is why the job-name filter matters --

```bash
squeue -u $USER -n leia-curv -o "%.10i %.10P %.16j %.9T %.10M %R"
```

A job you did not submit is not yours to kill, even when it looks stale: what
looks like a leftover is usually another session's live run. If a driver has to
be replaced, cancel it **by id** and resubmit; never clear the queue.

## Where leia lives on the cluster

Clones on 2026-09-30 (one clone per line, each with its own `platforms/`):

| clone | branch | OpenFOAM of its binaries | owner |
|---|---|---|---|
| `/work/scratch/tm83tomy/leia-dev` | `development` | v2606 | the development line (created 2026-09-30) |
| `/work/scratch/tm83tomy/leia` | `feature/gradient-controlled-level-set` | v2512 | the SDPLS session, and the 2D method gate |
| `/work/scratch/tm83tomy/leia-gcls` | `feature/gradient-controlled-level-set` | v2512 | the gradient-control line |
| `/work/scratch/tm83tomy/leia-curvature` | `development` (at c431677) | v2512 | the curvature line |
| `/work/scratch/tm83tomy/davof/leia` | `development` | v2606 | the DAVOF line (the clone `leia-davof` of 2026-10-05, moved into the `davof/` workspace on 2026-10-13 next to the TwoPhaseFlow fork `davof/TwoPhaseFlow`, so that `etc/leia-env.sh` finds the fork by its default `LEIA_TPF_DIR`; the advectorVoF studies of `config/davof/*Translation3D_*.yaml` run here) |
| `/work/scratch/tm83tomy/leia-static` | detached worktree of `leia-dev` at 010b553a | v2606 | the static source test, first run (2026-10-14); its studies are VOID (`studies/staticSource_VOID_psiSolverDeadZone_2026-10-14`, STATUS 11.27 part 2); no new runs here |
| `/work/scratch/tm83tomy/leia-static2` | detached worktree of `leia-dev` at the fix commit of STATUS 11.27 part 2 | v2606 | the static source test, the re-run with `PSI_MIN_ITER 1` |
| `/work/scratch/tm83tomy/leia-static-m` | detached worktree of `leia-dev` (no build) | — | the metrics scripts of the static source test (`static_source_metrics.py`), run against the studies of `leia-static2` |

A clone moves to v2606 by `git switch development && git pull --ff-only`, then `./Allwclean` and
`./Allwmake` under the v2606 environment (the version stamp refuses a v2512 build). Only its owner
does that.

**`/work/scratch/tm83tomy/leia`** — the checkout is on the **parallel file
system**, because that is where simulations must run (fast parallel I/O).
`/work/scratch` is periodically **purged**; that is fine because the repo is only
ever a clone of the GitHub hub and its heavy output is regenerable — if scratch
is wiped, re-clone. The OpenFOAM install and leia's compiled binaries
(`$FOAM_USER_APPBIN`) live in the persistent `$HOME`, so only the source + run
output are at risk.

## GitHub SSH from the cluster (git protocol, so push+pull work)

The cluster authenticates to GitHub with its **own** key
`~/.ssh/id_github_ed25519` (pinned for github.com in `~/.ssh/config` with
`IdentitiesOnly yes`, so the ~15 other keys in `~/.ssh` don't cause
"too many authentication failures"). The matching public key is registered on
GitHub. Regenerate + re-register only if it is ever lost:
```bash
ssh-keygen -t ed25519 -C "tm83tomy@lichtenberg-github" -f ~/.ssh/id_github_ed25519 -N ""
cat ~/.ssh/id_github_ed25519.pub   # add to GitHub -> Settings -> SSH keys
```

## One-time laptop setup

`~/.ssh/config` (so the Makefile's `CLUSTER=lichtenberg` and rsync helpers work):

```
Host lichtenberg
    HostName lcluster5.hrz.tu-darmstadt.de
    User tm83tomy
    IdentityFile ~/.ssh/id_ed25519
```

Clone on the cluster once (into scratch, over SSH):

```bash
ssh lichtenberg
cd /work/scratch/tm83tomy
git clone git@github.com:leia-openfoam/leia.git && cd leia
git checkout development
git submodule update --init --recursive        # pyFoamStudy (legacy)
python3 -m pip install --user --break-system-packages "snakemake>=8" snakemake-executor-plugin-slurm
source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && ./Allwmake     # build leia against v2606
```

## Parallel-run status (verified 2026-07-28)

A single reversed 2D-vortex case with quadratic semi-Lagrangian advection
(`quadraticWeightedLeastSquares`) **runs to completion on 4 MPI ranks** on
Lichtenberg (`mpirun -np 4 leiaSemiLagrangeLevelSetFoam -parallel`, OpenFOAM-v2512
+ leia, account `special00004`). The proven pattern is a **standalone `#SBATCH -n 4`
job** (like the group's `isoAdv.sbatch`): `blockMesh -> decomposePar -force ->
mpirun -np {np} <solver> -parallel -> reconstructPar`.

### RESOLVED 2026-08-08 — parallel studies now run under `profiles/slurm`

The former gap ("`make studies PROFILE=profiles/slurm` does NOT drive parallel
solves") is **fixed**. The launcher in `profiles/slurm/config.yaml` is now:

```yaml
  - "mpi_launcher=srun --ntasks={np} --overlap"
```

Diagnosis, because the symptom points the wrong way. snakemake's
`slurm-jobstep` executor wraps every rule in an `srun` step with **one task**.
The group sbatch itself is allocated correctly — measured `NCPUS=4, ReqCPUS=4` —
but `mpirun -np 4`, launched *inside* that one-task step, sees a single slot and
aborts with *"There are not enough slots available in the system to satisfy the
4 slots that were requested"*. Because a plain `sbatch -n 4` runs the identical
case fine (verified: `SLURM_NTASKS=4`, whole case in < 60 s), this reads as an
allocation problem and is not one.

`--overlap` lets the inner step share the allocation rather than demand
exclusive resources — which is also what produced the original 2026-07-28
"CPU binding outside of job step allocation" failure with bare `srun`.

**The launcher alone was not enough.** With every rule still bundled into one
`group: "case"` sbatch, the group's allocation did not reliably carry the
solve's `tasks={np}`, and ~4% of jobs died with *"srun: error: Unable to create
step ...: More processors requested than permitted"* — scattered across all
arms, including `noSource` at N=32, so plainly not physics. The structural fix
is the rule layout below.

**MEASURED 2026-09-23: a command-line `--config` replaces the profile's `config:` list.**
`snakemake --workflow-profile profiles/slurm --configfile config/X.yaml --config
studies_dir=/other/tree` runs every solve with `mpirun -np N` and without the module
preamble, because the profile's `mpi_launcher` and `env_preamble` are command-line
defaults that the explicit `--config` overrides as a whole (jobs 54888391-2 and
54888082-90: launch failures, no result recorded). Repeat both entries in the same
`--config` whenever you add one; the WP3 gate driver does.

### Serial steps and the parallel step are separate jobs

Only the CFD solve is an MPI job:

| rule | parallelism | group | what it does |
|---|---|---|---|
| `mesh` | serial | `case_pre` | `blockMesh` / `pMesh` |
| `preprocess` | serial | `case_pre` | `leiaSetFields` on the **undecomposed** case |
| `decompose` | serial | `case_pre` | `decomposePar -force` |
| **`solve`** | **MPI, `tasks={np}`** | **ungrouped** | the solver — its own sbatch |
| `reconstruct` | serial | `case_post` | `reconstructPar -withZero` |
| `paraview_stub` | serial | `case_post` | `.foam` marker |

This is the standard OpenFOAM order — `blockMesh -> setFields -> decomposePar ->
solver -> reconstructPar` — and `leiaSetFields` running serially before
decomposition is also free of processor-boundary artefacts in the signed
distance and the narrow band. Because `solve` is ungrouped it gets its own
allocation with exactly `--ntasks={np}`, so the launcher always has the ranks it
asks for; the cheap serial steps still share one sbatch per case at each end.

#### The solve must also be pinned to ONE node (`resources: nodes=1`)

Ungrouping fixed np=4 but **not** np=8. SLURM satisfied `--ntasks=8` across
**two** nodes, so the `.batch` step held only 7 CPUs and `srun --ntasks=8`
inside it failed:

```
srun: error: Unable to create step for job 54042738:
      More processors requested than permitted
```

Measured allocations for that one rule before the pin: 8, 7, 6, 5 and 4 CPUs.
After `resources: nodes=1`: `ReqCPUS=8, NNodes=1` on every solve, and the study
went 12/18 -> 18/18.

> **Do NOT write this as `slurm_extra='--nodes=1'`.** The executor plugin
> rejects it — *"The --number-of-nodes option is not allowed in the
> 'slurm_extra' parameter. The number of nodes is set by the snakemake executor
> plugin"* — and the rejection is a **submission-time exception**, so no solve
> job is created at all and the study simply stalls with zero allocations. Use
> the plugin's own `nodes` resource.

#### The inner srun must also be given the CPUs (`--cpu-bind=none`)

**Added 2026-08-15, and it is the single largest performance fact on this page.**
`--overlap` lets the inner step share the outer jobstep's allocation -- including
its **CPU mask**. snakemake's slurm-jobstep wrapper creates that outer step with
one task, so every rank of the inner `srun --ntasks={np}` inherited a **1-CPU**
mask. OpenMPI's busy-wait progress engine then collapses: each rank spins its
whole timeslice waiting for ranks that are not scheduled.

There is **no error message**. The run is simply ~4 orders of magnitude slower,
and the CPU time looks plausible because spinning *is* CPU time.

Measured on `stationaryDroplet2D` N=64, np 8, everything else identical:

| launcher | steps/s | wall/CPU |
|---|---|---|
| `srun --ntasks=8 --overlap` | 0.0077 | 9.05 |
| `srun --ntasks=8 --overlap --cpu-bind=none` | **86** | **1.08** |

> **The diagnostic is the RATIO.** OpenFOAM prints `ExecutionTime` (CPU) and
> `ClockTime` (wall) every step. `wall/CPU ~= np` means the ranks are sharing one
> core; `~1` means they are not. Check this on any new cluster study before
> trusting its pace, and size time limits only from a ratio-1 measurement.

This is why a plain `sbatch -n 8` was always fast (60 steps in 1 s) while the
same case under snakemake needed 4 h for 111 steps -- which reads as a cluster
load or filesystem problem and is neither. Studies run under `profiles/slurm`
before 2026-08-15 were all affected; their results are unchanged (it is a pace
bug, not a numerics one) but their measured runtimes mean nothing.

#### A diverged solve is a result; a launch failure is not

`aggregate` needs every case's CSV, so one divergent arm used to leave a study
with no curated table. The solve rule therefore records a non-zero solver exit
(`.leia_solver_failed`, a `solverFailed` CSV column, blank metrics) instead of
stalling — **but only when the solver actually ran**. If the per-case
`log.<solver>` carries a launcher error the rule fails loudly with no marker and
no touched output. Without that discrimination the np=8 launch failures above
were logged as 11 "divergences", including the `euler` baseline at N=32, which
cannot fail for physical reasons. Infrastructure faults must never enter the
record as physics.

**A dead rank must end the step: `--kill-on-bad-exit=1` (2026-09-27).** When one rank of an
`srun` step dies (a floating-point exception is the usual end of a diverged run), `srun`
kept the step alive by default and the other ranks waited in MPI until the job time limit.
The solve rule records a divergence only AFTER `srun` returns, so the result was not written
and the case held its cores. MEASURED on `methodGate2D` (orchestrator 55044205): 20 diverged
cases held 4 cores each for more than an hour. The launcher now carries
`--kill-on-bad-exit=1`. A case that hangs this way under an older profile is released by
cancelling ONLY its solver step, `scancel <jobid>.1` (step `.0` is snakemake's wrapper): `srun`
then returns and the rule records the divergence. Never cancel the whole job for this: the
rule then fails and snakemake deletes the case's CSV.

Measured on `sdplsStability` (18 parallel np=4 cases, one command):

| launcher | solver CSVs produced |
|---|---|
| `mpirun -np {np}` | **0 / 18** |
| `srun --ntasks={np} --overlap` | **18 / 18** |

`profiles/local` keeps `mpirun -np {np}` and needs no change — there is no
`srun` nesting there. The same study therefore runs both ways, switching only
`PROFILE`:

```bash
make studies-sdpls PROFILE=profiles/local     # laptop / WSL
make studies-sdpls PROFILE=profiles/slurm     # Lichtenberg, one sbatch per case
```

**On the cluster, submit the orchestrator as a job — do not run it on a login
node.** A login-node `make studies-euler` was SIGTERMed after ~5.5 h mid-sweep
(login nodes reap long-lived processes), losing the driver while its submitted
case jobs kept running:

```bash
sbatch run-studies.sbatch                                   # TARGET=studies-euler
sbatch --export=ALL,TARGET=studies-sdpls run-studies.sbatch
```

The orchestrator takes one core and only submits work. Resuming is free —
snakemake skips cases whose outputs exist — so re-submitting after any
interruption continues where it stopped.

### Study groups, and when they must be re-run together

`make studies-euler` runs **every** study whose level-set transport is a
finite-volume `div(phi,psi)` — the SDPLS line plus the GRL, velocity-extension
and remaining comparison lines. They share one discretization
(`div(phi,psi) Gauss linearUpwind grad(psi)`, `grad(psi) cellLimited leastSquares 1`,
`nDefCorr >= 3`), so **whenever that changes they must be re-run together**:
mixing discretizations inside one comparison table is exactly how the 2D/3D
SDPLS confound happened (2D ran `linearUpwind grad(psi)`, the newer 3D configs
ran `linear`, and nothing in the curated CSV recorded the difference).

The ~82 semi-Lagrangian studies have no `div(phi,psi)` term at all — that update
is a pointwise assignment — so they are unaffected and are not in the group.

What each run actually used is now recorded per case in the curated CSV
(`divPsi`, `divPsiGrad`, `divPsiGradScheme`, `gradPsiSdpls`, `gradUSdpls`,
`nDefCorr`), parsed from the **rendered** `system/fvSchemes` rather than from
study tokens — see `workflow/scripts/fvschemes.py` for why the tokens are not
trustworthy (2Dvortex hardcodes its div scheme and has no `DIV` token at all).

## Study safety: touched once, guarded every time

MEASURED 2026-09-22: a sweep over `/work/scratch` gave every file of both clones a new
mtime (STATUS.md section 9); with the Makefile's `--rerun-triggers mtime`, 6 of the 42
finished cases of `sdplsConv2Dvortex` and 2 of 14 of `sdplsExpSource2Dvortex` were due for
re-running, and the solve rule deletes a case's CSV before it starts. Two measures
(docs/plan-library-split-and-build-policy.md, WP4):

1. **Touched once.** On 2026-09-24 every study directory with a config was marked up to
   date in both clones with `snakemake ... --touch` (existing outputs only; it creates no
   file, measured on a scratch copy with one CSV removed). The list is in STATUS.md 10.4.
2. **Guarded every time.** `workflow/scripts/guard_finished_cases.py` runs before every
   `make studies*` launch and refuses a `solve` over a case whose log is COMPLETED or
   DIVERGED. Override only after preserving the directory: `LEIA_ALLOW_RERUN=1`.

## The daily loop

```bash
# --- laptop: develop with Claude, then hand off ---
git pull --rebase && <edit / build / smoke-test in WSL> && git commit -am "..." && git push

# --- cluster: pull + run (this is all "run on Lichtenberg" means) ---
ssh lichtenberg
cd /work/scratch/tm83tomy/leia && git pull --rebase && ./Allwmake
make studies PROFILE=profiles/slurm                       # one sbatch per case
git commit -am "results: <study>" docs/**/data && git push  # only the tracked data

# --- laptop: see the new results ---
git pull --rebase && make docs        # rebuild decks + papers from docs/**/data
make pull-runs                        # OR rsync raw fields back to visualise
```

`make studies` swaps backend purely via `PROFILE` — identical study, local
(`mpirun`, WSL smoke test) vs Lichtenberg (`sbatch`/case).

## The three workflows

**(3) Method development (interactive, with Claude).** Edit + commit on the
laptop; smoke-test in WSL with `profiles/local`. Push. On the cluster
`git pull && ./Allwmake`, run the real resolution with `profiles/slurm`. `rsync`
raw fields back only to visualise (`make pull-runs`).

**(2) Automated BO runs.** Snakemake + SLURM fans out one iteration's candidate
simulations as independent `sbatch` jobs. Launch inside `tmux` on a login node so
it survives disconnect:
```bash
ssh lichtenberg && tmux new -s bo
cd /work/scratch/tm83tomy/leia && python3 workflow/scripts/bo_driver.py
```

**(1) Sequential BO (each sim triggered by the previous argmax).** BO is
inherently sequential, so the **outer loop is a thin Python driver**, not the
snakemake DAG. Per iteration: render candidate -> `snakemake --workflow-profile
profiles/slurm` (submit + wait) -> read objective from the study database CSV ->
fit GP -> argmax -> repeat. Snakemake still runs the inner simulation (reusing
caching/resume/launcher); it just doesn't decide the next point. DAG for fan-out,
Python for the feedback loop.

## rsync helpers (Makefile)

Raw output is git-ignored and stays on the cluster; pull it only to visualise:

```bash
make pull-runs                    # all of studies/ from the cluster
make pull-study STUDY=bulkVortexSL
```

`CLUSTER` (default `lichtenberg`) is the ssh alias; `REMOTE` the repo path.
Everything that feeds a deck or paper already travels via git as `docs/**/data`.

> **Check the size before pulling a 3D study.** These targets rsync the whole
> tree, raw fields included. `sdplsConv3Dshear` is **195 GB** — 17 GB for the
> single 203³ case — while everything the tables and figures need is **9 MB** of
> CSV. `make pull-study` there is a mistake, not a slow success.
>
> Aggregate in place and pull only the curated result:
>
> ```bash
> ssh $CLUSTER "cd $REMOTE && python3 -c \"
> import sys, glob; sys.path.insert(0,'workflow/scripts'); import aggregate
> d = sorted(glob.glob('studies/<study>/<case>_[0-9]*'))
> aggregate.build_database(d, 'studies/<study>/<study>_database.csv')\""
> rsync $CLUSTER:$REMOTE/studies/<study>/'<study>_*.csv' studies/<study>/
> ```
>
> Pull raw fields only for the one case you actually intend to visualise. The 3D
> iso-surface montages are generated locally regardless (no vtk on the cluster).

## Every clone runs its own binaries: `etc/leia-env.sh`

**Source `etc/leia-env.sh` after OpenFOAM's `etc/bashrc` in every shell that builds
or runs a leia binary.** It sets `WM_PROJECT_USER_DIR` to the clone root, so the
binaries of a clone live in `<clone>/platforms/<WM_OPTIONS>/{bin,lib}` (git-ignored),
and it puts those directories first on `PATH` and `LD_LIBRARY_PATH` after removing
every OpenFOAM user dir that `etc/bashrc` put there. Two clones on one account never
share binaries. The repository sources the file itself where it launches OpenFOAM:
`Allwmake`, `Allwclean`, `run-studies.sbatch`, and the Snakefile's shell helper
`sh()`, which every workflow job passes through AFTER the profile's or config's
`env_preamble`. So a job's preamble may still source `etc/bashrc` (it resets the user
dir to the account default); the helper corrects it before any command runs.

```bash
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc
. ./etc/leia-env.sh                      # in the clone; AFTER the line above
./Allwmake                               # installs into <clone>/platforms/
grep -m1 '^Exec' studies/<study>/<case>_00000/log.<solver>   # names <clone>/platforms/
```

**The check that ends any doubt in one line**, before believing a cluster result:
the `Exec` line OpenFOAM prints is the absolute path the solver was launched as. If
it does not name the clone you built, nothing downstream is about your code. Note
that verifying the solver binary is not enough; check the library too, with
`strings <lib> | grep -c <a symbol you added>`; and since WP2 (2026-09-23) every solver
prints the stamp of every loaded leia library in its banner, `leia library <lib> :
<git describe[-dirty]>`, and writes the same lines to `<case>/leia.version`, which the
aggregator carries as the `libStamps` column next to `gitCommit`. Since the split of 2026-09-23 (WP3: `libleiaCore` and seven method libraries, each
with its own stamp; `libleiaGradientControl` is the ninth library since 2026-09-26) a solver banner lists one
such line per leia library it loads; they name the same commit
when the clone was built as one, and a lone different line marks a library that was
rebuilt from another tree.

### History: the private overlays this file replaces

Retired 2026-09-24 (WP6, STATUS.md 10.5): `curvature-v2512`, `sdpls-v2512` and `~/.leia_env`
carry the suffix `.retired-2026-09-24`; the leia files of the account default `tm83tomy-v2512`
sit in its `retired-leia-2026-09-24/` (the folder itself stays for another project's library).
Deletion is due on or after 2026-10-01.

Until 2026-09-22 each session pinned its binaries by hand: an unversioned
`$HOME/.leia_env` exporting `WM_PROJECT_USER_DIR=$HOME/OpenFOAM/curvature-v2512`
plus the APPBIN, LIBBIN, PATH and LD_LIBRARY_PATH overlay, sourced in the driver
shell, and an uncommitted edit of `profiles/slurm/config.yaml` line 132 appending the
same exports to the job preamble. Both are retired (dated `.retired-*` renames; see
STATUS.md section 10). The incidents that taught the rule stay on record:

- MEASURED 2026-09-01: fourteen arms of the two 2D ladders ran an August 19 binary
  from the account default, failed at 0-1 steps with `Unknown fvOption type
  semiImplicitCapillaryForce`, and were recorded as fourteen divergences. Three
  resubmissions failed identically while `env_preamble` was changed in the study
  config, the global config and via `--config`; the driver shell's PATH, not the job
  environment, decided which binary `mpirun` baked into the launch.
> **MEASURED 2026-09-09, found 2026-09-22.** A build from the curvature clone was written to
> the account-default user dir `tm83tomy-v2512` twenty seconds after that clone pulled 0046961
> (`libleiaLevelSet.so` of 11:00:40; `strings … | grep -c compositeFlux` gives 2). The SDPLS
> clone `/work/scratch/tm83tomy/leia`, at b3aa65e with object files of 2026-08-19, thereby ran
> a library about 200 commits ahead of its own source until it was rebuilt. Rules: print
> `$WM_PROJECT_USER_DIR` before every `./Allwmake`; every session pins its own user dir; the
> SDPLS clone pins through `run-studies.sbatch`, which sources the clone-local `.leia_env`
> (`sdpls-v2512`) after `etc/bashrc` -- MEASURED 2026-09-22 (job 54823248): that driver-side
> hook alone does NOT reach the ranks, because the profile's `env_preamble` re-sources
> `etc/bashrc` in every job; the job side must source the overlay too, or the ranks run the
> account default. After every launch read the `Exec` line of one solver log. Record:
> STATUS.md section 9.
