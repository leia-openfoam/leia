---
title: "Current handover"
description: "The living handover, rewritten each sitting: branch, commit, what is being worked on, what is open in order, the traps, where the numbers live"
kind: session
status: open
part: all
tags: [session]
date: 2026-12-04
---
# Current handover

> Since 2026-09-29 the line is `development`: the merge commit 4f12ae71 brought
> `feature/gradient-controlled-level-set` (tip 537a6011) onto the OpenFOAM-v2606 move of
> development, and `main` carries the same tree (a merge that supersedes the pre-rewrite `main`).
> The feature's measurements ran on v2512 in the laptop clone `~/OpenFOAM/repos/leia-gcls`, which
> stays on the feature branch with its v2512 binaries. Last data commit of the gcls pre-print
> 8867581, gate data stamp `shared-method-config-2026-09-01-192-g1150e68`. Last dated handover:
> [[sessions/2026-09-27-gcls-first-campaign]]. Read [[decision-log#2026-09]] and
> [[retraction-log#2026-09]] from 2026-09-26.

## What is being worked on

000000. 2026-12-27: THE ORDER OF WORK is in [roadmap.md](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/docs/sl-amr/roadmap.md) (decisions of the supervisor, steps R1 to R7, owners).

00000. 2026-12-27: stages 0 to 2 (arm A) of the plan are done, STATUS 11.49 items 78 to 87; the candidate setup of item 87 waits for the decisions of the supervisor listed there. The plan for Lamb's decay rate, [plan-overdamping.md](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/docs/sl-amr/plan-overdamping.md). Diagnosis: the rate is a 1.3 % part of the restoring force, so three structural properties decide (the force depends on the interface only; the flux that receives the force moves the interface; the face inertia fits the face force). Next: seeds about the sphere, then the interface speed from the flux balance. Related: [[concepts/level-set-gradient-jump]], [[concepts/variational-capillary-force]].

0000. 2026-12-26, branch `feature/slls-amr`: the over-damped oscillating droplet of the SLLS two-phase solver. Entry point for a new agent: [handover-overdamping.md](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/docs/sl-amr/handover-overdamping.md) (what to read, what is measured, the code map, how to run, the open problem). The record is STATUS 11.49 items 12 to 72; the notes are [[concepts/level-set-gradient-jump]] and [[concepts/face-curvature-deliveries]]. State: every arm without the difference of |grad psi| across the interface grows and is lost (H6, H7, the velocity extension `closestPointTrace`); the per-cell baseline is stable and damps at 31.2 1/s against 5.0 1/s of Lamb.

000. 2026-12-03/04 (night), branch `feature/slls-amr`, FE host trees `leia-amr-x` (binaries 25ce7d80, runs) and `leia-amr-z` (a87a4628 + the band `interfaceStencilResidual`, the PB0 smoke): load balancing and the guard-5 reruns (STATUS 11.47 U, [[concepts/sl-dynamic-amr]]).
   - LOAD BALANCING WORKS: the blastAMR redistribution changes no metric of the advection (1e-11 after 444 redistributions, 1.65 times faster) and of the three droplets (at most 5.8e-6, 1.12 to 1.43 times faster). Two identical runs were not identical because Scotch 7 with threads partitions randomly; `SCOTCH_PTHREAD_NUMBER=1` in `etc/leia-env.sh` fixes it ([[decisions/process-operating-rules]], 2026-12-04). Reconstruction of a redistributed case: `workflow/scripts/reconstruct_time.sh`.
   - Guard 5 (default since 2026-12-03): translating, stationary and oscillating droplet ladders within 3.9 %, 0.1 %, 0.31 % of the uniform mesh with equal orders.
   - THE DEFORMATION DEFICIT IS THE COARSENING (1.77 at finest 1/256 with coarsening; 1.0009 / 0.9999 at 1/64 / 1/128 without; one level 1.140 at 1/256). DECISION NEEDED (supervisor): the coarsening rule (none, delayed, or a merge that keeps information); the 1/256 run without coarsening and the translating droplet without coarsening (guard 5) end in the morning of 2026-12-04.
   - PB0 re-registered for the 3D gate (metric `gradPsiL2ErrorDistBand`, `notScored`); smoke passes as a pipeline; the full 3D gate is not started.
   - Wall route (b): the update-matrix model does not reproduce the solver event; next a static mesh with a level edge on the outflow wall.
00. 2026-12-01, branch `feature/slls-amr` (worktree `leia-integration` on the laptop; runs on the FE host in an Apptainer image, clones `leia-amr` to `leia-amr-l`): the campaign of one night on three jobs of the supervisor, STATUS 11.47 A to I, technical report `docs/sl-amr/sl-amr-technical-report/slAmrTechnicalReport.tex` (`make report-sl-amr`).
   - The deformation flow: the error is the resolution of the sheet at T/2 and the damping of what the mesh does not resolve; three remedies are excluded; N = 256 has the orders 1.73 and 1.82 ([[concepts/sl-marginal-structure-damping]]). A reversed flow needs the error at T/2 against the exact field (`endReference characteristic`).
   - The shear ladder of the pre-print draft with the unit-cube fit is RETRACTED as evidence ([[retraction-log]], 2026-12-01): the fit with zero-gradient data is unstable where the flow enters, N = 256 is destroyed. The wall treatment with exact inflow data (`characteristicProfile`) replaces it; the pre-print draft is updated as a proposal (commit f9ff8e81; revert it to return to the text of 2026-11-30) ([[concepts/sl-wall-boundary-treatment]]).
   - The dynamic mesh: the time-step defect is corrected; the band `interfaceGraded` (and `interfaceGradedAndWalls`) with the mesh dictionary `blastAMRgraded`; adaptation in every floor(1/CFL)-th step; the deficit at T of a reversed flow remains (1.9 times at the finest cell 1/128, quadratic) and is the information that coarse cells lose; two indicator bands are negative ([[concepts/sl-dynamic-amr]], [[negative-log]]).
   - AFTER the supervisor's rule of 2026-12-01 (STATUS 11.47 M): the band class `interfaceStencil` (seed = sign change across a face, 3 + 1 + guard + travel finest layers, whole cells) keeps the interface and the stencils of the force in the finest cells in every step of a translation; the static curvature gate on banded meshes equals the uniform mesh to 10 digits; the difference to the uniform run falls with the layers (volume +6.7 %, +1.2 %, -0.3 % for 6, 8, 10 layers) and does not depend on the Courant number. PROPOSED: 3 guard layers as the default (decision open). A void study found that the far field at an outflow wall grows without bound when a transition nears the wall: a requirement for the two-phase port. FE host trees `leia-amr-n` to `leia-amr-q`; running at 10:00Z: `stencilBandDeformationB32` (arm with the adaptation in every step) and `stencilBandDeformationGuardB32`.
   - THE PORT (STATUS 11.47 N): the two-phase solver has the dynamic mesh roots; identity gate PASS; first coupled runs on 4 ranks: the adapted stationary droplet equals the dynamic uniform run to 3e-5, the adapted translating droplet (31 mesh changes) follows the uniform run step by step. FOUND on the uniform mesh: the start kick and the periodic spikes of the translating droplet come from cells cut at a corner (band `signChange`); candidate band `pointSignChange` removes them (115 times smaller largest velocity) and waits for the 2D method gate and the supervisor. NEXT: the ladder (three resolutions, full horizon, 16 ranks, three droplet cases), the dynamic against the static formulation (0.6 %), a case with a velocity gradient at the band edge, walls. FE host tree `leia-amr-r`.
   - OPEN at the end of the sitting: the runs `exactShearWallN256`, `shearKeptInflowN256`, `amrGradedDeformationB64`, `linearQuadraticMatched3D` (read their RESULT blocks; a block that is missing means the run had not ended); the decisions of the supervisor listed in the report, section "Decisions"; one shared reconstruction object for the advection and the mesh transfer; the report column MAX_ABS_SUM_VOL_FLUXES is not reproducible on a dynamic mesh.
   - Traps of this sitting: a core set across two NUMA nodes needs bound MPI ranks ([[decisions/process-operating-rules]], log of 2026-12-01); a run with reports at write times showed its CSV rows only at its end (flushed since 9e76300b); two parallel runs of one case on two builds are equal in the printed results and not bit for bit in every row.

0. 2026-11-13: the branch `integration/sl-pde` joins three lines: the PDE level-set work on the hub's `development` ([[concepts/pde-level-set-verification]], STATUS 11.29 and 11.30), the semi-Lagrangian amplification analysis that lived only in laptop commits ([[concepts/sl-amplification-symbol]]), and the ghost-cell reconstruction for 2:1 transitions ([[concepts/sl-ghost-cell-reconstruction]], STATUS 11.35).  The SLURM account is `special00005` since this date. Result: the identity check passes for 0ba14c08 against 87a70b22 (STATUS 11.37); the hub then moved to 4e89b060, which is merged, and round 2 passes for d9b1e2c2 against 4e89b060; `development` was fast-forwarded to 31c4a032 on 2026-11-14 and round 3 (31c4a032 against 45fa83f2) passes. The profile of the ghost class and its decomposition dependence are in STATUS 11.36.

1. 2026-09-28: this knowledge base (Quartz site, three.js graph), the separation of the
   semi-Lagrangian topic from the source-term topic (four sections of the gcls pre-print moved to
   the SL article; [[sessions/sl-session-handover]]), the technical report on the first
   gradient-control campaign
   ([gclsTechnicalReport.tex](https://github.com/leia-openfoam/leia/blob/d1e3414/docs/gradient-controlled-level-set/gcls-technical-report/gclsTechnicalReport.tex)),
   the two rule sections of CLAUDE.md (the knowledge base as the point of reference; supervisor
   and expert developer), and the record corrections of STATUS.md, METHOD.md and the configs.
2. Gradient control: E1 and E2.1 ran on 2026-10-13 (STATUS 11.26): the centred q of the source fails
   at zero velocity and its growth law is retracted
   ([[retractions/centred-q-eigenmode-growth-rate]]); the one-sided `GC_Q_SCHEME upwindFit` passes;
   the combined source fails the kinematic arms of the 2D method gate on the shape order, and the 2D
   cause is open ([[hubs/gradient-control]], open item 2).
3. 2026-09-29 ([STATUS 11.19](https://github.com/leia-openfoam/leia/blob/537a6011/STATUS.md#L4168-L4326)): `2Dtranslation` was a reversed flow and
   every earlier number of the case is void ([[retractions/reversed-2dtranslation]]); the case now
   translates one way, and its three studies re-ran on the laptop. Fixed psi values on a patch make
   the SL update unstable (the CLAUDE.md corollary). The production curvature `cellCentreInverse`
   is scored on the signed-distance ellipse and ellipsoid ([[cases/curvature-static-gates]]). The SL
   session has three tasks in [[sessions/sl-session-handover]].
4. 2026-09-30 ([STATUS 11.22](https://github.com/leia-openfoam/leia/blob/6bd5b7b7/STATUS.md#L4859-L4939)): `leiaRedistancedLevelSetFoam` is retired; the
   redistancing studies run in `leiaLevelSetFoam`, bit for bit the same
   ([[decisions/retire-redistanced-solver]]). The kinematic semi-Lagrangian solver stays: the
   `semiLagrangian` member of `leiaLevelSetFoam` has no `projectedFlux` trace.
5. 2026-10-01 ([STATUS 11.23](https://github.com/leia-openfoam/leia/blob/d2984c5e/STATUS.md#L4947-L5055)): the kinematic SL solver computes the narrow band before
   alpha, as its flow solver does (6f63418a; psi byte-identical in 27 pairs); the CFL 1.0 row of the
   SL 2D convergence table is retracted ([[retractions/sl-stale-band-alpha-metrics]]).
6. 2026-10-01 to 02 ([STATUS 11.24 to 11.25](https://github.com/leia-openfoam/leia/blob/2793c9a7/STATUS.md#L5057-L5172)): `L_INF_E_PSI` fixed in the
   writer that also serves both two-phase solvers; the prescribed flux is projected on polyhedral
   meshes ([[decisions/flux-projection-polyhedral]]). Large runs go to Lichtenberg, not the laptop
   (author instruction 2026-10-01).

7. 2026-10-13, the author's direction: the SL work waits until the error amplification of the
   quadratic reconstruction is understood (task T5 in [[sessions/sl-session-handover]], sent to the
   SL session); this session builds the knowledge base into the permanent memory of every agent,
   decisions and negative findings included, and pushes the combined source of Bothe and Soga
   ([[concepts/combined-source-note]], [[concepts/gradient-control-next-experiments]]).
8. 2026-10-14 (STATUS 11.27), the author's request before the return to advection: every Eulerian
   source term of `leiaLevelSetFoam` alone at zero velocity, on a circle from eight initial fields
   ([[concepts/static-source-gate-eulerian]]). The first cluster run was void: at u = 0 the psi
   solver did nothing below its tolerance ([[retractions/static-source-solver-dead-zone]]). The
   re-run runs on Lichtenberg in the worktree `/work/scratch/tm83tomy/leia-static2` (commit
   3727b9e9, job names `leia-s2-*`, ledger `.my_jobs` there); the metrics run from
   `/work/scratch/tm83tomy/leia-static-m`. Read no result before the row S0 passes.
   Settled 2026-10-29.
9. 2026-10-29 to 31 (STATUS 11.28), D. Bothe's notes: the algebraic rescaling (use A,
   [[concepts/algebraic-rescaling-eulerian]], settled: once works, every step fails) and the
   blended projection extension (use B, [[concepts/projection-blend-extension]], B1 FAIL on the 2D
   vortex and the 3D shear). Worktree `/work/scratch/tm83tomy/leia-rescale` (binaries 049cfa66,
   ledger `.my_jobs`, drivers `.my_jobs.drivers`, `.my_jobs.drivers3dd`); the 3D deformation
   re-run is driver 55814176. Since 2026-10-31 nothing runs on the laptop
   ([[decisions/process-operating-rules]]). The SL version is task T6 of
   [[sessions/sl-session-handover]].

## What is open, in order

0. Publishing: the `github-pages` environment allows deployments from `main` only. Since the merge
   of 2026-09-29 `main` has the vault; its Knowledge base run publishes the site.
1. Author decisions on the gate repairs ([[concepts/method-gates]]), the next gradient-control
   experiments ([[concepts/gradient-control-open-decisions]]), `boundRho`
   ([[decisions/mass-flux-bound-rho]]), which parallel studies to re-run
   ([[concepts/coupled-face-density-defect]]), the void of the five frozen-density Eulerian studies
   ([[concepts/eulerian-solver-mass-flux-port]]), a box-length token and the oscillating horizon
   ([[cases/translating-droplet]], [[cases/oscillating-droplet]]), and the record inconsistencies the note
   writers found, listed with the corrections to make at the source in [[sessions/sl-session-handover]]
   (among them: a row of the SL article's viscous table comes from the frozen-muf run, and the
   published polyhedral orders ran with the clip on; the ellipse scoring of the production curvature
   is done since 2026-09-29).
2. The third rung of the 40 mm translating box ($N = 200$) on the cluster.
3. Regenerate the `advConv2Dvortex` convergence CSV with the corrected script
   ([[retractions/advection-orders-3-2-factor]]); the translation table is regenerated (one-way,
   2026-09-29).
4. DONE 2026-09-30 ([STATUS 11.21](https://github.com/leia-openfoam/leia/blob/a177025d/STATUS.md#L4818-L4848)): OpenFOAM-v2606 is built on Lichtenberg, and
   the new clone `/work/scratch/tm83tomy/leia-dev` runs the development line on it through
   `profiles/slurm`. Open: the clones `leia` (the SDPLS session) and `leia-gcls` still run v2512
   binaries on `feature/gradient-controlled-level-set`, which stays on GitHub until their owners
   move them; `leia-curvature` is on `development` with v2512 binaries.
5. CI: `Build Tests` builds leia on OpenFOAM-v2606 at every push and pull request to `main` and
   `development` ([[concepts/ci-build-tests]]); run `.github/scripts/ci-build-and-smoke.sh` before a push.
6. Author decision: regenerate the curated tables of the kinematic SL solver ([STATUS 11.23](https://github.com/leia-openfoam/leia/blob/d2984c5e/STATUS.md#L4947-L5055)).
   The stale narrow band is fixed (6f63418a); the CFL 1.0 row of the SL 2D convergence table is
   retracted ([[retractions/sl-stale-band-alpha-metrics]]). 19 tables carry rows of this solver, 8 of them at CFL 0.8
   or 1.0; the 2D ones run on the laptop in minutes, the 3D ones belong on Lichtenberg, and the SL
   article belongs to the SL session (task T4 in [[sessions/sl-session-handover]]). The solver stays:
   one kinematic solver per flow solver ([[decisions/kinematic-solver-per-flow-solver]]).

## Build progress of the vault (incremental, restart-safe)

Complete on 2026-09-29: 131 notes (7 hubs, 17 models, 55 concepts, 16 decisions, 13 retractions,
8 cases, 12 studies, 3 sessions), both logs, `check_kb.py` 0 problems. The work stayed
restart-safe through three stops by the spend limit: the manifest `.quartz/manifest.md` fixes every
slug and owner, `.quartz/missing_notes.py` lists what is missing, each writer saves a source digest
in `.quartz/digests/` (git-ignored) before it drafts and each note at once, and the tree is committed
after each batch. To add a batch of notes later:

1. Add the rows to `.quartz/manifest.md` (slug, title, scope, sources, owner).
2. Launch one writer per three to five notes with `.quartz/writing-brief.md`; pin every link to the
   commit whose tree the writer reads.
3. Run `python3 docs/knowledge-base/.quartz/check_kb.py docs/knowledge-base` and
   `python3 docs/knowledge-base/.quartz/check_links.py docs/knowledge-base --words` before the commit.

Link integrity: the first writers read the tree of d1e3414 and pinned many links to 8867581;
`check_links.py` moved 65 pins on decisive evidence and a reviewer decided 159 ambiguous links by
hand (`.quartz/link-audit-2026-09-29.txt`).

## Traps that cost time

- Never `scancel -u`; cancel by id from `.my_jobs` ([[concepts/cluster-provenance-and-binaries]]).
- Never grep a solver log; use `workflow/scripts/foam_log_state.sh` ([[concepts/log-classifier-and-waiters]]).
- A finished `0/` is not the initial state; regenerate from `0.org` ([[concepts/bit-identity-and-inertness-gates]]).
- Check `constant/polyMesh/boundary` before reading any droplet metric ([[concepts/wrong-setup-voids]]).
- Every SL two-phase result on more than one rank before 2026-09-27 carries the two seam defects ([[concepts/coupled-face-density-defect]]).
- The cluster clone `/work/scratch/tm83tomy/leia` belongs to the SDPLS session and is on the feature branch at 40c39d7; no job of this session runs there.
- Never give psi a fixed value on a patch: the SL fit reads patch values as stencil data ([STATUS 11.19](https://github.com/leia-openfoam/leia/blob/537a6011/STATUS.md#L4202-L4226)).
- Run a verification study with `--until solve`: the finalize rule overwrites curated figures and tables.
- A clone that built a solver which `git pull` deletes keeps the untracked `Make/<WM_OPTIONS>/`, and `wmake` stops on it; `Allwmake` removes the one of `leiaRedistancedLevelSetFoam` ([STATUS 11.22](https://github.com/leia-openfoam/leia/blob/6bd5b7b7/STATUS.md#L4859-L4939)).

## Where the numbers live

- The gate and the laptop runs: `docs/gradient-controlled-level-set/gcls-level-set-article/data/archive/shared-method-config-2026-09-01-192-g1150e68/` (README, MANIFEST) ([[concepts/data-archive-per-version]]).
- The lab notebook: [STATUS 11](https://github.com/leia-openfoam/leia/blob/8867581/STATUS.md#L3218-L4041); the best configuration: [METHOD 8.1](https://github.com/leia-openfoam/leia/blob/8867581/METHOD.md#L341-L500).
- Raw runs (git-ignored): `runs/gcls-laptop-20260927` on the laptop and on Lichtenberg under `/work/scratch/tm83tomy/leia/runs/`.

## Log

### 2026-09-28
Created with the vault.

### 2026-09-29
The vault is complete (131 notes); the link review is done; publishing waits for the Pages setting.
Rewritten for the merge into `development` and `main` and the results of 2026-09-29 (132 notes).

### 2026-09-30
OpenFOAM-v2606 on Lichtenberg and the CI (Build Tests) added to the open list (STATUS 11.21).
The redistanced solver retired, the semi-Lagrangian pair measured (STATUS 11.22); open item 6 added.

### 2026-10-01
The stale band fixed and gated (STATUS 11.23); item 5 added; open item 6 replaced by the regeneration decision.

### 2026-10-02
Item 6 (STATUS 11.24 and 11.25).

### 2026-10-13
Item 7: the author's direction of 2026-10-13.

### 2026-10-13
Item 1 of the author's direction: the vault is the shared memory (negative log, query tool,
operating rules; cb4026eb). Item 2: STATUS 11.26, the combined source.
