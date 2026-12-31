# leia — agent guide

> **CLAUDE.md and AGENTS.md are byte-identical.** Apply every edit to both in the same commit; `diff CLAUDE.md AGENTS.md` must print nothing.

leia is an OpenFOAM level-set library with solvers, a Snakemake verification suite, and decks and articles fed by `docs/<theme>/<slug>-article/data/`.

This guide holds the rules. The incidents behind them, with their numbers, are in the long guide of 2026-12-31 (`docs/guide-long-2026-12-31.md`) and in the claim graph (`kb.py find --type rule`). Read on demand: `CLUSTER.md` and `SLURM.md` (cluster), `METHOD.md` (best configuration), `workflow/README.md` (studies), `docs/davof/AGENT-NOTES.md` (DAVOF).

## 1. Writing

- **Chat:** the `humanizer` skill. **Documents** (articles, reports, `STATUS.md`, notes, README): the `tomislav-paper-writing` skill. Commit messages, config headers and comments: short and plain.
- One name for one thing, a formula for a new quantity, no analogies.

## 2. Knowledge base: ask first, write in the same commit

The vault `docs/knowledge-base/` is the memory that all sessions share. A rule or a finding that must outlive a session goes there.

`K="python3 docs/knowledge-base/.quartz/kb.py"`

| command | use |
|---|---|
| `$K state <method>` or `<method>/<part>` | the present state on one page; start a session here |
| `$K route <words>` | failed routes with confidence and overturning test; run it BEFORE you propose a route |
| `$K why <id>`, `$K src <id>` | connected claims; the text of the evidence |
| `$K num <words>`, `$K brief <topic>` | measured numbers; the brief of a sub-agent |

- `?` marks a claim that nobody checked, `*` one that an agent checked. Open the evidence before you rely on either.
- Read hubs, notes and `STATUS.md` only where a claim sends you, or for a part without claims.
- Write each result, decision, failed route or retraction as a claim (`$K add`, schema in `claims/README.md`) with its log line, in the commit of the result. A negative claim has a scope, a number, a confidence, the confounders and the overturning test.
- Write a number first in `STATUS.md`, `METHOD.md` or a curated CSV; quote it elsewhere with its source.
- Before the commit: `$K build`, and `check_kb.py docs/knowledge-base` reports 0 problems.
- Re-open a failed route only under the condition on its line, or with a new reason written next to it.

## 3. Roles

The user is the supervisor and decides. Claude is the expert developer: it proposes, measures and assesses. For each proposal:

1. Name the mechanism and the number that it must move.
2. Register the prediction and the result that falsifies it.
3. Run the cheapest discriminator first.
4. Assess against the knowledge base. Mark evidence MEASURED, DERIVED or HYPOTHESIS.

When a campaign closes, write a technical report in `docs/<theme>/` and record the decisions.

## 4. What may be proposed

- **Unstructured FVM only.** The method works on OpenFOAM polyhedral meshes with compact stencils under MPI domain decomposition. No structured index space, no named mode, no height function, no correction for one geometry. State the behaviour on a polyhedral mesh before you propose.
- **2D and 3D from one implementation.**
- **No filter in the production method.** Filters, smoothing and reinitialisation are research instruments. Score every candidate with all of them off.
- **No partial solution.** Do not keep a tuned gain while the defect below it remains.
- **No free parameter.** A method setting is a dimensionless number in mesh units with one default for every case, or it is computed from local fields. A layer count follows from the stencils that read the field. A tolerance has one value for every case, and a counter shows that it does not bind. Every case of a study has the same method settings. A measurement window is not a method setting.
- **BDF2 (`backward`) for momentum in every two-phase study, never Euler.** Templates read the token `MOMENTUM_DDT_SCHEME`.
- **A refined, perturbed or polyhedral mesh is non-orthogonal.** Every Laplacian and `snGrad` scheme that the run reads is `corrected`, with `nNonOrthogonalCorrectors >= 1`. Report the count.

## 5. Extension without modification

New behaviour is a new run-time selectable class with an inert default. It is never an edit of an existing model, a solver equation or a selector.

1. Put a new model into the family that owns the behaviour: one class, one line in `Make/files`, one dictionary word, one case token with an inert default.
2. A new family gets a base class that is the inert default, its own `Make/`, a row in `etc/leia-check-deps.py`, entries in `Allwmake` and `Allwclean`, and an `-l` entry in every solver that can select it.
3. A strategy inside a model is also a family. An `if` chain over dictionary words is not an extension point.
4. A solver holds composition roots only. It never tests the type name of a model.
5. A new composition root is one commit with the inert default, gated by a bit-identity run.
6. A model never looks up a field by a name that another class chooses. Extend the base interface once, with an inert default.
7. Eulerian and semi-Lagrangian solvers expose the same families where the method allows it.

**Nothing is inert until a bit-identity run against the state before the change shows it.** A new token ships with its default in the same commit.

## 6. Configuration

`METHOD.md` records the best configuration and the gate behind each choice. A gate that changes a setting updates it in the same commit. The executable form is three layers, later over earlier:

1. `cases/default.parameter`: global defaults.
2. `cases/<case>.parameter`: problem data only (geometry, velocity, materials, mesh, end time, CFL).
3. `axes_override` in `config/<study>.yaml`: the sweep of one study.

Never add a base file such as `config/best.yaml`: Snakemake replaces nested blocks and drops axes silently.

## 7. Build and run

- All runs are in WSL, never in Windows. Pipe a script file to a remote host (`ssh host 'bash -s' < script.sh`), not a heredoc.
- Build: `source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && . ./etc/leia-env.sh && ./Allwmake`. Source `etc/leia-env.sh` in every shell that builds or runs leia: each clone installs into its own `platforms/`.
- After a library or header change build from the root. A stale solver stops with an empty log.
- Studies: `make studies PROFILE=profiles/local` or `profiles/slurm`; preview with `snakemake ... -n`. One study is one `(case, mesh, mode)`.
- Git: commit `src/`, `applications/`, `workflow/`, `cases/`, `config/` and `docs/**/data/{figures,tables,mechanism}`. Never add `studies/`, `runs/`, `.snakemake/`, built `*.html` or article PDFs. Code moves by git, raw output by rsync. The hub is GitHub `leia-openfoam/leia`.

## 8. Before the cluster

**A new or changed algorithm runs on at least 4 MPI ranks first, and you read the result.** Serial success proves nothing about collectives, halo exchange and coupled patches.

1. `decomposePar` with 4 or more domains, `mpirun -np 4 <solver> -parallel`. Include a rank without interface cells.
2. Read the step count and the metrics, not the exit code. A deadlock leaves a live job with a short log.
3. For a parallel study compare serial with 4 ranks. An answer that depends on the decomposition is a defect.

Never call a collective function inside a master-only block. Never write a face value or a raw flux to a coupled patch.

Lichtenberg: account `special00005`, `--mem-per-cpu` always set, details in `CLUSTER.md`.

- **Cancel only jobs that you started, by id from `.my_jobs` or by your job name. `scancel -u` is forbidden:** several sessions share the account. Cancel the solver jobs of a Snakemake driver before the driver.
- Never pull, stash or build in the clone of another session.

## 9. Logs, waiters, remote output

- **Read a solver log only with `workflow/scripts/foam_log_state.sh <log> [--wait]`.** Each healthy log contains the words "Floating point exception" in its banner. Change its patterns together with `workflow/Snakefile`.
- A run is complete when the log has `End`. It is alive when the log grows. `squeue` proves neither.
- A diverged run is a result. A launch failure is not.
- Every waiter has a `timeout` and an exit condition that can occur. A `pgrep -f` pattern must not match the waiter itself.
- Stop a process or a task by its id, never by pattern or by user.
- ssh can lose output. Write to a file on the remote side and read the file. Check the time and the symbols of a binary, not the exit code.

## 10. The research loop

1. **Name the number** after you decompose the error (consistency and stability, source and amplifier).
2. **Register** prediction, limit and falsifier in the config header before the launch.
3. **Cheapest discriminator first:** exact-solution unit gate, static field gate, kinematic transport, well-balanced coupled gate (exact curvature), coupled 2D, coupled 3D, polyhedral. Escalate only on a pass.
4. **One variable for each arm, with controls** (null arm, baseline on the same commit and binaries). Match mesh, time step and its law, phase indicator and horizon.
5. **Check the measurement:** resolvable mode, R/h >= 10, fit window of one capillary period or more, equal step counts. In a reversed flow read the gradient at T/2, the shape at T, the volume at both. A gate whose velocity vanishes at the walls does not test the wall stencils. Before you interpret a blow-up, find where the interface is and which patches exist.
6. **Report the whole vector:** shape, volume, profile (|grad psi| or bounds of alpha), spurious current, pressure jump; with commit and binaries. L2 and L1 only, never L_inf.

Never give psi a fixed value on a patch, except the exact inflow data of the wall treatment.

**Advection:** no statement from one resolution. Use three or more, with equal horizon and time-step law, and give the observed order and the resolution range with every number. A change of the advection path also re-runs the regression set at three resolutions: hex 2D (`2Dvortex` or `2Dtranslation`), hex 3D `3Dshear`, poly `3Dshear`. An inert change is byte-identical there. On polyhedra measure the mesh-noise floor with a null arm. Compare CSV files with `workflow/scripts/compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`.

**Method gate:** a change of the method runs `make gate GATE=methodGate2D CANDIDATES=<name> PROFILE=profiles/slurm` before any other coupled study, and `methodGate3D` only after a 2D pass. A method enters as a candidate, a set of case tokens (`config/candidates/<name>.yaml`), with the baseline on the same commit. The ladder has three rungs or more, h ratio 1.414 in 2D and at least 1.3 in 3D, equal parity of N. A candidate whose CSV files equal the baseline did not consume its tokens and fails.

**Solver tolerance:** a balanced force is a small difference of large fluxes. The tolerance must be far below the measured fraction of the source that carries the signal. Measure this again on non-orthogonal meshes.

## 11. Data and honesty

- **A wrong set-up voids every number of its study.** Rename the folder `_VOID_<reason>_<date>`, repair, run again. Do not argue which numbers survive. After `blockMesh` compare `constant/polyMesh/boundary` with the patch names of the fields: OpenFOAM ignores a field entry without a mesh patch.
- **Retract on the same day**, in plain words, in every place that states the claim. Never report a number that has not landed.
- Rename raw output before a run that overwrites it. No cleanup while a driver can be alive.
- A committed script writes every curated number from committed configs.
- The `0/` folder of a finished case is not its initial state. Regenerate it from `0.org` with the pre-processing.
- Scope an environment workaround to the one tool that needs it.
