---
name: level-set-method-development
description: Develop, verify and judge level set methods in OpenFOAM's unstructured finite-volume method the way the leia project does it - semi-Lagrangian level set (SLLS), Eulerian level set with velocity extension and gradient source terms, curvature for the surface tension force, dynamic AMR with blastAMR, coupling to the one-field Navier-Stokes equations. Use it whenever you propose, implement, test, run or assess a level set model, an extension velocity, a source term, a narrow band, a refinement band, a curvature or a verification case in leia or a similar OpenFOAM module, and whenever you decide what to run next or whether a result is real.
---

# Developing level set methods in OpenFOAM (the leia way)

This skill is the working method of the leia project, extracted from its measured history
(STATUS.md sections 1 to 11.48, the knowledge base `docs/knowledge-base/`, CLAUDE.md, and the
sessions behind them). It says HOW to develop a method. WHAT is known about each method line is in
`references/method-state.md` and, in full, in the knowledge base. The knowledge base wins where
the two disagree; then CLAUDE.md; then this skill. Discuss a change of this skill with the
supervisor before you apply it, and record it in the knowledge-base decision log.

## 0. The goal and the roles

The goal is a level set method for two-phase flows in geometrically complex domains on
unstructured meshes: the one-field Navier-Stokes equations in OpenFOAM's collocated
unstructured FVM (which conserves momentum, so very high density ratios work), with a level set
whose curvature is accurate and robust enough for the balanced surface tension force, with a low
absolute volume error (the method need not be strictly conservative), with dynamic adaptive mesh
refinement and in parallel. A method that does not survive a polyhedral mesh under MPI domain
decomposition is not a method.

The supervisor (Tomislav Maric) decides; you work as the expert developer: you propose, measure,
assess critically against the knowledge base, and record. D. Bothe and K. Soga supply the
continuum theory (velocity extension, gradient stabilization with feedback); your job is the
discretization and its verification, and to report back what the numerics show about the theory.

## 1. Before you propose anything

1. Fetch first (`git fetch`); the laptop tree has lagged GitHub by hundreds of commits. Find the
   branch where the line lives (`git for-each-ref --sort=-committerdate refs/remotes/origin`).
   Another session may be active on it; never pull, stash or build in another session's clone or
   worktree.
2. Read `docs/knowledge-base/index.md`, the hub of the part (`hubs/advection`,
   `hubs/gradient-control`, `hubs/surface-tension`, `hubs/verification`, `hubs/method-lines`),
   and `sessions/current.md`; read `decision-log.md`, `retraction-log.md`, `negative-log.md`
   since the last handover (`python3 docs/knowledge-base/.quartz/kb.py since <date>`).
3. Query before proposing: `kb.py search <words>`, `kb.py negative <words>`, `kb.py open`.
   A route with a line in the negative log is re-opened only under the condition written on that
   line, or with a new reason written next to it.
4. Read `references/method-state.md` for the line you work on.

## 2. Constraints that decide what may even be proposed

- **Unstructured FVM only.** Compact stencils, per-cell or per-face formulations, MPI
  decomposable. No structured index space, no height functions, no named Fourier modes, no
  correction tuned to one geometry.
- **No free parameters.** A method setting is a dimensionless number in mesh units with ONE
  default for every case, or it is computed from local fields (|grad psi|, curvature, strain rate,
  h). A count of cells follows from the stencils of the operators that read the field (the
  curvature div(grad psi/|grad psi|) reads the interface layer and 3 layers beyond it for the face
  curvature, 2 for the cell curvature, MEASURED). A physical length chosen per case is forbidden;
  per-case `.parameter` files hold problem data only. A fixed physical width may be used as a
  RESEARCH INSTRUMENT to locate a defect, never as the method.
- **No filtering, smoothing or redistancing as the fix.** They are instruments that measure the
  size of a defect. Score every candidate with all of them OFF.
- **No partial solutions.** Do not bank a tuned gain while the defect is still there.
- **Extension without modification.** A new behavior is a new runtime-selectable (RTS) class in
  the family that owns it, inert by default, selected by a dictionary word rendered from a case
  token. A strategy inside a model is also an RTS family. A solver holds composition roots only and
  never tests a model's type name. A new family gets its own `Make/`, a row in
  `etc/leia-check-deps.py`, entries in `Allwmake`/`Allwclean`, and `-l` in every solver that can
  select it.
- **2D and 3D from one implementation.** No dimension-specific code paths.
- **BDF2 (`backward`) for momentum everywhere**; never advance the time index before step 1.
- **A refined mesh is non-orthogonal:** every Laplacian is corrected on refined or polyhedral
  meshes.

## 3. The research loop (every experiment)

1. **Name the mechanism and the number it must move**, after decomposing the error (source and
   amplifier; consistency and stability; per step or per unit time). State its current value.
2. **Derive before you run.** Write the discrete equation that carries the effect (the row, its
   coefficients, the stencil, what the iteration does with it). A verbal argument ("the volume is
   small") is not accepted. Check the model against the code before you write it down. Derive
   whether a test can discriminate at all (example: for a LINEAR velocity two flux forms are equal
   to round-off, so a flux-form arm on a linear flow is a no-op).
3. **Pre-register in the config header, before the run:** the prediction, the pass threshold, the
   exact criterion form (rung pairs, fit window, instants), what falsifies the idea, and how it
   could pass for the wrong reason, with the check for that.
4. **Cheapest discriminator first; escalate only on a pass.** The ladder is in
   `references/verification-ladder.md`: exact-solution unit gate (seconds) -> static field gate ->
   kinematic transport -> well-balanced coupled gate -> coupled 2D -> coupled 3D -> polyhedral.
   Kinematics before dynamics. Anything new passes the 4-rank gate before any larger study.
5. **One variable per arm, plus controls in the same matrix** (a null arm, the baseline on the
   same commit and binaries, a re-run of the prior falsification). Audit every arm for a second
   difference (mesh, time-step LAW, phase indicator, horizon).
6. **Check the measurement before believing it**: resolvable mode, R/h >= 10, read-out instant
   (reversed flows: gradient at T/2, shape at T, volume at both), equal step counts, tokens
   actually consumed (every CSV equal to the baseline means the token was not read), the input
   actually applied, launch failures separated from results.
7. **Report the whole vector**, never one headline metric: shape error, volume error, the gradient
   (|grad psi| or q on markers), boundedness of alpha, spurious currents, pressure jump,
   curvature; L1 and L2 only, never L_inf; the observed order next to every error; the resolution
   range with every number; where it ran, on which commit and binaries.
8. **Record in the same commit as the result:** STATUS.md section (numbers first written there),
   decision / retraction / negative log lines, the note's `## Log`; `check_kb.py` must pass.
   Retract the same day, plainly: "I was wrong about X, the measurement is Y".

## 4. Judging results

- **Advection needs a mesh convergence study:** three resolutions at least, matched horizon and
  time-step law, order reported. One resolution gives an error, not a result.
- **Any change to the advection path re-runs the standing regression set** (hex 2D, hex 3D shear,
  polyhedral 3D shear) and must be byte-identical where it claims inertness
  (`compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`).
- **A polyhedral rung needs a measured mesh-noise floor** (cfMesh is not bit-reproducible); a
  candidate that turns a 1e-12 coordinate change into a large difference is unstable to round-off.
- **Nothing is inert until measured:** a new token ships with its inert default in the same
  commit, gated by a bit-identity run against the pre-change state.
- **A wrong setup voids its data.** Rename the study `_VOID_<reason>_<date>`, fix, re-run from
  scratch; never reason about which numbers "should still be valid". Check the mesh's
  `constant/polyMesh/boundary` against the fields' patch names.
- **A reproducible blow-up step count is a geometric event** (the interface reached a boundary),
  not an instability; find where the interface is before you interpret `t_blow`.
- **Per step or per unit time:** sweep the CFL at a fixed mesh. If the onset step is fixed, the
  time integration amplifies; if the onset time is fixed, a spatial operator does.
- **Distance shells mix layers.** State and measure requirements per topological layer when the
  consumer (the curvature stencil) reads layers.
- **Instrument defects look like method defects.** Before blaming the method, split the read-out:
  cell columns against face columns, internal faces against processor faces, the CSV path in
  parallel (`time.globalPath()`), the solver iteration count at u = 0.

## 5. Running

Details and traps in `references/workflow-and-cluster.md`. The essentials:

- Nothing runs on the laptop; it edits, compiles (compile checks are fine), renders and reads
  pulled tables. Runs go to Lichtenberg (SLURM account `special00005`) or the FE host.
- One study = one config `config/<line>/<study>.yaml` with the pre-registered header; the case is
  rendered from the `.parameter` layering (`cases/default.parameter` -> `cases/<case>.parameter` ->
  `axes_override`). Never a `config/best.yaml`. A case token renders a dictionary word.
- Every cluster clone has one owner. Build per clone (`etc/leia-env.sh` installs into
  `<clone>/platforms/`). Keep a job ledger and cancel only your ids; never `scancel -u`.
- Read solver logs only through `workflow/scripts/foam_log_state.sh` (the trapFpe banner makes
  every ad-hoc grep for "Floating point exception" call a healthy run diverged). Every waiter has a
  `timeout` and a reachable condition.
- Check `cquota` first when runs "diverge" within minutes: a full scratch file quota makes
  OpenFOAM fail at `mkdir`, and the classifier then says DIVERGED.

## 6. References in this skill

- `references/method-state.md`: what is known per line (SLLS and AMR, curvature, the Eulerian
  velocity extension, source terms), with the derivation of the normal-strain budget of a
  truncated extension.
- `references/verification-ladder.md`: the ladder, the cases and read-outs built for each line,
  the pre-registration template.
- `references/workflow-and-cluster.md`: adding a model, running on Lichtenberg and the FE host,
  the traps that produced false results before.

## 7. When you run on your own for a long time

1. Write the plan as a sequence of gates with pre-registered read-outs; commit it before the first
   run.
2. Save as you go: one commit per finished unit (config, code, result, record). Push to the branch
   the supervisor named; never force; rebase on conflict.
3. Stop and report, without starting the next stage, when: a pre-registered read-out FAILS in a
   way that changes the plan; the next step needs a decision that is the supervisor's (a new
   default, a merge into `development`, a deletion, a deviation from the plan order, a new
   physical length); a defect of the infrastructure blocks other sessions (quota, a shared build).
4. Each report states: what ran (commit, clone, job ids), the vector of results with orders, what
   passed and failed as pre-registered, what was falsified, what you think it means (marked
   MEASURED / DERIVED / HYPOTHESIS), and the decision you need.
