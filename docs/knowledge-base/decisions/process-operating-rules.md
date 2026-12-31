---
title: "Process: the operating rules that came from incidents"
description: "Fifteen operating rules from incidents, fourteen of which lived only in one machine's session memory, now shared through the vault: the solver iterations of a static test, L2 and L1 never L_inf, the full advection in static cases, the STATUS hand-off, clone ownership, large runs on Lichtenberg, the shell and snakemake traps, the rebuild rule, incremental agents, the replace refs, the exact criterion form, CI without gh, the writing and media preferences; each with the incident that produced it"
aliases: [operating rules, agent rules, session memory rules]
kind: decision
status: settled
part: all
tags: [decision, part/all]
date: 2026-10-13
date_settled: 2026-10-13
decided_by: ["author decisions 2026-08-07 to 2026-10-01 (the date of each rule is in its row)"]
code: [CLAUDE.md, CLUSTER.md, workflow/scripts/foam_log_state.sh, docs/knowledge-base/.quartz/kb.py]
sources: ["the laptop's Claude session memory, 2026-08 to 2026-10", "STATUS 11.20"]
---
# Process: the operating rules that came from incidents

> Settled 2026-10-13. These rules were kept in the session memory of one machine, where no other agent, no cluster session and no other tool can read them. The vault is the permanent memory that every agent shares through git, so they live here now. Each row names the incident that produced the rule; the rules that `CLAUDE.md` already states in full (BDF2, the log classifier, the account-wide `scancel`, the 4-rank gate, the unstructured-FVM constraint, no filtering in production, the research loop) are not repeated here.

## The rules

| rule | why: the incident | since | where else |
|---|---|---|---|
| Report L2 and L1 of every metric, never L_inf, in tables, prose, commits, plots and curated CSVs. | L_inf is a single-cell extremum set by the sub-cell position of the interface; it does not converge even in simple cases on unstructured meshes, and a verdict built on it had to be retracted. | 2026-09-03 | [[concepts/error-vector-and-read-out-instants]] |
| A static case (the stationary droplet) runs the full advection every step, exactly as a moving one; a stabiliser must work identically for a deforming interface. | A shortcut that exploits a static interface makes the static test meaningless and produces models that cannot be used. | 2026-08-07 | [[cases/stationary-droplet]] |
| `STATUS.md` is the hand-off for sessions run from a phone, which use Lichtenberg only: keep it current, with what is running, what was falsified, and where the data are; keep the clones synced. | A phone session cannot inspect a working tree; what is not written in the repository is invisible there. | 2026-08 | [[sessions/current]] |
| Every cluster clone has one owner. Never pull, stash or build in another session's clone; identify your jobs by your own ledger. | Sessions share the `tm83tomy` account and one laptop; a cleanup aimed at one session's work hit another's. | 2026-08-15 | [[concepts/cluster-provenance-and-binaries]], `CLUSTER.md` |
| Everything runs on Lichtenberg: solver runs, smoke tests, the 4-rank gate (a small sbatch job with np 4 and its serial twin) and every metrics script over study data. The laptop only edits, commits and reads pulled tables. | Two polyhedral pairs filled the laptop's memory while the author worked on it (2026-10-01: large runs moved); the author's instruction of 2026-10-31: "Do not run anything on the laptop, everything should run on Lichtenberg". | 2026-10-31 | [[decisions/flux-projection-polyhedral]] |
| `pgrep -x` needs the 15-character truncated name (`leiaSemiLagrang`); `pgrep -f` matches its own shell. A script with `set -e` or `set -u` dies silently when it sources OpenFOAM's `etc/bashrc`. The `set --` before that source clears `$1` and `$2`: save the arguments first. | A rebuild and five census runs "completed" with empty output (2026-09-05); a gate driver (2026-10-01) and a build script (2026-10-13) lost their arguments. | 2026-09-05 | [[concepts/log-classifier-and-waiters]] |
| Start concurrent snakemake runs in one worktree a few seconds apart, and retry a start that fails on `.snakemake/incomplete/migration_underway`. | 13 of 250 parallel render jobs and one of three bit-identity queues failed on this race; each passed alone. | 2026-09-26 | — |
| After a header change, above all of an inline or virtual member, build from the root (`./Allwmake`), never only the library. | GCC speculative devirtualisation kept the old inlined body in a stale test binary; the test failed against correct code. | 2026-09-26 | — |
| Delegated agents save per unit: a source digest before the draft, each unit to disk when done, a manifest and a "what is missing" script, a commit per batch. | The API spend limit stopped all eight writer agents twice in one day, and those that had drafted nothing lost everything. | 2026-09-28 | `.quartz/manifest.md`, `.quartz/missing_notes.py` |
| Every command that relates `main` to `development` (merge, merge-base, push) runs with `git --no-replace-objects`. | 446 local replace refs hide the history split of 2026-07-09; with them git reports "up to date" where GitHub sees a 2022 merge base and 112 conflicts. `main` was superseded on 2026-09-29. | 2026-09-29 | STATUS 11.20 |
| A pre-registered read-out that invokes an existing criterion quotes how that criterion was applied: the rung, the fit window, the amplitude. | A stricter paraphrase of the ellipse gain criterion nearly gave a false FAIL. | 2026-09-29 | [[decisions/curvature-extension-cell-centre-inverse]] |
| The laptop has no `gh`: read CI states through the public check-runs and annotations API with curl (60 requests per hour), in a bounded poll. | The job logs need admin rights; the annotations carry the CI script's PASS and FAIL lines. | 2026-09-30 | [[concepts/ci-build-tests]] |
| Write fully, not tersely, in plain language, with a formula for every new quantity and no analogies. Since 2026-12-31: the `humanizer` skill in the chat, the `tomislav-paper-writing` skill in documents, no ASD-STE100. | Dense tables and short verdicts cost the author more time to unpack. | 2026-09 | `CLAUDE.md`, communication |
| Animations for the author are GIF, with explicit colour-bar axes and fonts readable in a GIF; mp4 stays for the decks. | mp4 downloads fail for the author. | 2026-09 | — |
| In a test where an equation's signal is small next to its field (zero velocity, a static gate, late time near a steady state), count the linear solves without an iteration before reading any metric (`static_source_metrics.py iterations`, the row S0), and set `minIter 1` where a diagonal solve carries the signal. | At u = 0 the psi matrix of the static source test is diagonal and OpenFOAM normalises the residual by the whole field: a small source update started below tolerance 1e-10 and PBiCGStab returned psi unchanged in 68 % of the psi solves; 39 cases never changed psi, and the whole first run was voided (2026-10-14). | 2026-10-14 | [[retractions/static-source-solver-dead-zone]] |

## What it does not cover

1. The rules of `CLAUDE.md` and `AGENTS.md`, which every agent loads at the start; this note holds what they did not.
2. One machine's session memory may still hold rules that are not here. A rule that must outlive a session is written in the vault, not only in a memory.

## Related

[[decisions/process-gates-2d-first-and-no-best-yaml]] - [[decisions/kinematic-solver-per-flow-solver]] - [[concepts/log-classifier-and-waiters]] - [[concepts/cluster-provenance-and-binaries]] - [[sessions/current]] - [[conventions]] - [[decision-log]]

## Log

### 2026-10-13
SETTLED: moved from the laptop's session memory into the vault, so that every agent can read it. Entered in [[decision-log#2026-10]].
The `set --` trap added to the shell row (a build script lost its log path the same day).

### 2026-10-14
The solver-iteration rule added (the void of the first static source test, [[retractions/static-source-solver-dead-zone]]). Entered in [[decision-log#2026-10]].

### 2026-10-31
The laptop rule tightened by the author: nothing runs on the laptop; smoke tests and the 4-rank gate run on Lichtenberg too. Entered in [[decision-log#2026-10]].

### 2026-12-01
PROPOSED by the development session from three incidents of this day; not yet decided by the author, so not in the table above (STATUS 11.47, [[concepts/sl-dynamic-amr]], [[concepts/sl-marginal-structure-damping]]).
- A study of a reversed flow reports the error against the exact field at T/2 next to the error at T (`endReference characteristic`). Incident: the error at T of the deformation flow was 6 times below its error at T/2, and a corrected step with a 200 times lower error at T had the same error at T/2.
- An adapted run is compared with its uniform control only after a check of the step count. Incident: on a dynamic mesh the time step of a reversed flow stayed at its first value (1520 steps against 1046), which hid a part of the deficit of the dynamic mesh.
- On a machine without a scheduler, a core set that spans two NUMA nodes needs an explicit binding of the MPI ranks to its cores, and the per-core load is checked after the start. Incident: with `--bind-to none` 16 ranks ran on 14 cores and a step took 20 times longer; `--bind-to core` without a core list bound ranks outside the allowed set.

### 2026-12-01
PROPOSED (from a measured deadlock, STATUS 11.47 O5): a parallel smoke of code that has a branch on local data (band cells, interface cells, refined cells) must include a rank WITHOUT that data. 4 ranks around a centred droplet give every rank band cells and hide a collective call inside the branch; 16 ranks at N = 104 showed it. OpenFOAM's demand-driven mesh data (`geometricD`, `solutionD`) contain such collectives after a topology change.

### 2026-12-01 (time index)
PROPOSED: a solver must not change the time index before its first step. OpenFOAM's backward scheme decides its start-up Euler step by `timeIndex < 2`; an initial adaptation that advanced the index made the first step of every dynamic two-phase run a BDF2 step (0.6 % in the largest velocity at step 70, 29.5 % at step 1). Code that needs extra index steps before the loop sets the index back. STATUS 11.47 Q.

### 2026-12-04 (deterministic decomposition)
RULE (from a measured defect, STATUS 11.47 U): every run decomposes with ONE Scotch thread (`SCOTCH_PTHREAD_NUMBER=1`, exported by `etc/leia-env.sh`). Scotch 7 (the Ubuntu library of the FE image) partitions with several threads and gives a different partition in every call: three `decomposePar` runs of one mesh gave three `cellDist` checksums; with one thread three equal ones. Two identical runs then had different decompositions and different round-off (two-phase stationary droplet: 34 against 36 GAMG iterations in the first pressure solve, 3.3e-5 in the largest velocity at T), and the blastAMR redistributions differed as well. With one thread, two runs with forced balancing are bit-identical over 150 steps. A bit-identity gate that decomposes twice is valid only with this setting (or with a decomposition that is made once and copied).

### 2026-12-04 (foamDictionary expands includes)
RULE (from a void diagnostic, STATUS 11.47 U8): `foamDictionary -set` writes the whole dictionary back with every `#include` expanded. After it ran on `system/controlDict`, an edit of `system/fobjects` had no effect, and a run wrote at the old interval. Edit the dictionary that the solver reads, after any `foamDictionary -set`, and check the effect in the log (the function-object lines), not in the file. Also: the initial adaptation of the semi-Lagrangian solvers advances the time index (here by 15), so `writeControl timeStep` writes of an adapted and a static run fall on different steps; compare runs at written TIMES, never at write counts.


### 2026-12-18 (a stopped container chain launched its solver as an orphan)
RULE (from an incident, STATUS 11.49 item 36): on the FE host, killing the tmux session of a container chain does not stop the snakemake that runs inside the image. A chain stopped while its next study was still meshing (no `mpirun` yet) went on and started a 16-rank solver as an orphan; it ran for 2 h on cores that a new study used, and slowed that study about 30 times. Stop a chain from its process tree: TERM the `snakemake` process inside the pane tree first, then every `mpirun` below it, then kill the session; afterwards list the processes on the core set (`ps -eo pid,ppid,psr,pcpu,args`) and confirm that only the intended ranks are left. The orphan's study was renamed `_STOPPED_orphan_2026-12-18`.

### 2026-12-24 (every parameter of a fit has an expected value)
RULE (from a miss, STATUS 11.49 items 55 and 61; supervisor: "make an amendment ... that avoids mistakes like this one"): before one parameter of a fit is used, the expected value of every other parameter is written next to the fitted one (offset = equilibrium, amplitude and phase = initial condition, frequency = theory), and a miss is explained first. The fit of the benchmark's oscillating droplet had c/R = 0.972 and A/R = 0.075 for a drop that starts 5 % prolate about a sphere; only the rate was read, and the decomposition defect of the reference solver stayed hidden for two days. Related rules: check a curve against the invariants of the case (a system at rest cannot swing beyond its initial amplitude; the equilibrium has the symmetry of the mesh) before a comparison; a match with a published curve proves the same setup and not a right setup; a reference solver runs with no processor boundary through the interface or with two decompositions; a localisation read-out compares with a control region far from the suspected place.

### 2026-12-24 (foamDictionary rounds to 6 digits)
RULE (from a failed control, STATUS 11.49 item 59): `foamDictionary -set` rewrites the whole file with 6 significant digits; an edit of another entry of `system/controlDict` changed `deltaT` by 1.1e-6 relative, and the control differed from the run it had to reproduce by 1.7e-4 R. A number that must keep its digits is written last with `sed` and read back; the rendered case of a control arm is compared with the case it must reproduce BEFORE the run.

### 2026-12-25 (a mesh query with a hidden parallel exchange)
RULE (from a hang, STATUS 11.49 item 67): `polyMesh::pointInCell` (and every query that needs `tetBasePtIs`) runs a parallel exchange on its FIRST call. Called inside a loop over interface cells, a rank without interface cells never makes the call and the others wait: an 18-rank run hung at the first curvature delivery, while the 6- and 8-rank runs of the same code passed because every rank held interface cells. Use a local geometric test, or make the demand-driven call on every rank before the loop. The 4-rank gate needs a decomposition with at least one rank WITHOUT interface cells.

### 2026-12-25 (a nearest-cell choice with ties breaks the symmetry of the mesh)
RULE (from a failed arm, STATUS 11.49 item 67, H4 and K1): a rule that takes a value from "the nearest cell" has ties wherever the interface is oblique to a cubic mesh (two or three cells at the same distance), and the stencil order then decides. The result is rough at exactly those places and is not symmetric under the mirror images of the mesh. Check before the run whether the choice can tie, and replace it by a weighted mean over all candidates. Check after the run: on a symmetric case the worst cells of a symmetric operator come in mirror-image groups with equal values; single worst cells show a broken symmetry.

### 2026-12-25 (the horizon of a stationary verdict)
RULE (from a late growth, STATUS 11.49 item 67, H4): the stationary run of the nearest-cell continuation was flat for 2.1 ms and then grew 10 times per 3.4 ms; a read-out at 1.4 ms had called it flat. A stationary verdict on a model that changes psi in every step (a source model, a continuation, a rescaling) is read over the full horizon of the oscillating case, 25 ms here; an earlier read-out is written as "flat until t", not as a pass.

### 2026-12-27 (the plot of the largest velocity)
RULE (supervisor: "next to tables, show the plot of the maximal velocity over time always"): every table of flow results comes with the largest velocity over time of all its runs, `workflow/scripts/plot_max_velocity.py`. The plot is a history; verdicts and orders stay on L2 and L1. See [[cases/stationary-droplet]].
