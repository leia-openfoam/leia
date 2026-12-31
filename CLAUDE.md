# leia — agent guide

> **CLAUDE.md and AGENTS.md are byte-identical duplicates of this guide.**
> Claude Code auto-loads `CLAUDE.md`; other agent tools auto-load `AGENTS.md`;
> neither one loads the other, and a markdown link is documentation, not a load
> instruction. Both files therefore carry the complete guide.
> **Any edit must be applied to both in the same commit** — `diff CLAUDE.md
> AGENTS.md` must print nothing. `CLUSTER.md` (cluster workflow),
> `STATUS.md` (current state of the work) and `METHOD.md` (the current best
> configuration) stay separate and are read on demand.

OpenFOAM level-set library + solvers, a Snakemake verification suite, and
thematic docs (reveal decks + Elsevier articles) fed by a single per-theme
`docs/<theme>/<slug>-article/data/`.

## Communication: ASD-STE100 Simplified Technical English

All communication uses ASD-STE100 Simplified Technical English (STE): chat replies,
STATUS.md, README files, commit messages, config headers, code comments and article
prose. The rules that matter most:

- One topic per sentence. Maximum 20 words in a procedure, 25 words in a description.
- Active voice. Name the agent: "the solver writes the CSV", not "the CSV is written".
- One approved meaning per word. Use the technical name of a thing every time (level
  set, narrow band, BDF2, Brackbill limit). Do not use synonyms for variety.
- No slang, no idioms, no analogies. No noun cluster of more than three words. Keep the
  articles: "the mesh", not "mesh".
- Write a sequence as a numbered list, one instruction per item.
- Write "the run diverged at step 508", not "the run blew up at 508".

## Execution environment

- **All OpenFOAM / Python / Snakemake runs happen in WSL (Ubuntu), never Windows.**
  From a Windows shell, prefix commands with `wsl bash -lc '...'`. When passing a
  script to a remote host, pipe a file (`ssh host 'bash -s' < script.sh`) rather
  than a heredoc — nested Windows→WSL→ssh quoting expands `$VAR`/`$(...)` in the
  wrong shell.
- **Build:** `source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && . ./etc/leia-env.sh && ./Allwmake`.
  Every clone installs into its own `<clone>/platforms/` (git-ignored): `etc/leia-env.sh`,
  sourced AFTER OpenFOAM's `etc/bashrc` in every shell that builds or runs a leia
  binary, sets `WM_PROJECT_USER_DIR` to the clone root. Two clones never share
  binaries, so a rebuild in one cannot change what another runs (MEASURED 2026-09-09:
  a build from one clone landed in the shared account default, and a second clone would
  have loaded a library ~200 commits ahead of its source; no job ran, STATUS.md 9.5). The
  workflow sources the file itself in every job (`workflow/Snakefile`, `sh()`);
  `Allwmake`, `Allwclean` and `run-studies.sbatch` source it too.
  `src/leiaLevelSet` builds as TEN libraries: `libleiaCore` and one per method
  (`gradientControl`, `sdplsSource`, `semiLagrangian`, `velocityExtension`,
  `redistancer`, `volumeCorrection`, `surfaceTensionForce` with the capillary fvOption,
  `advection`, `pressureCoupling`), each with its own `Make/` and version stamp (split
  2026-09-23, WP3 of `docs/plan-library-split-and-build-policy.md`; `gradientControl` added
  2026-09-26, `pressureCoupling` added 2026-12-26). Every solver links every library it
  can select a model from; a new model goes into the library of its family, a new
  family gets its own `Make/` and a row in `etc/leia-check-deps.py`, which `Allwmake`
  runs and which refuses a header include that the link graph does not cover.
  (OpenFOAM-v2606 is the current standard version since 2026-09-28, in
  `$HOME/OpenFOAM` on the WSL laptop; Lichtenberg still has only v2512 and needs a
  v2606 build before cluster studies run. `etc/leia-env.sh` stamps the version into
  `platforms/<WM_OPTIONS>/.openfoam-version` and refuses another one, because v2512
  and v2606 share `WM_OPTIONS`. It also appends two sibling builds after the clone's
  own directories: cfMesh, `$HOME/OpenFOAM/cfmesh-<version>` if present, else
  `$HOME/OpenFOAM/cfmesh`; and TwoPhaseFlow, `$LEIA_TPF_DIR`, default the
  `TwoPhaseFlow` clone next to this one, which is how the `interFlow` benchmark arm
  finds its solver.)

## Repo layout & git discipline

- Versioned: `src/`, `applications/`, `workflow/`, `cases/`, `config/`, and the
  small results `docs/**/data/{figures,tables,mechanism}` (decks/papers build
  from these without re-running studies).
- Git-ignored (never `git add`): `studies/`, `runs/`, `.snakemake/`, built deck
  `*.html` (keep `*.template.html`), article PDFs.
- Hub is GitHub `leia-openfoam/leia`. Code moves by git; raw simulation output
  moves by rsync. See **[CLUSTER.md](CLUSTER.md)**.

## Extension without modification

**The level-set method is open to extension and closed to modification.** New
behaviour is a new runtime-selectable (RTS) class. It is not an edit of an
existing model class, of a solver equation or of a selector.

1. A new model goes into the RTS family that owns the behaviour: one class with
   `addToRunTimeSelectionTable` and one line in that family's `Make/files`. A
   dictionary word selects it. A case token with an inert default renders that
   word.
2. If no family owns the behaviour, add a new family. Its base class is the
   inert default model. It gets its own `Make/`, a row in
   `etc/leia-check-deps.py`, an entry in `Allwmake` and `Allwclean`, and an
   `-l` entry in the `EXE_LIBS` of every solver that can select it.
3. An alternative inside a model is a strategy, and a strategy is also a RTS
   family. The pattern is the `discretization`, `gradPsi` and `mollifier`
   strategies of `sdplsSource`. An `if` chain over dictionary words is not an
   extension point.
4. A solver holds composition roots only. It constructs each family with
   `New()` and calls the family interface. A solver or a selector never tests
   the type name of a model.
5. A solver without a composition root for a family gets one as a one-time
   infrastructure change. The change ships with the inert default, in its own
   commit, gated by a bit-identity run against the pre-change state.
6. A model that needs data that the family interface does not give extends the
   base interface once, with an inert default, gated as in item 5. A model
   never looks up a field by a name that another class chooses.
7. The Eulerian solvers and the semi-Lagrangian solvers expose the same
   families where the method allows it. An Eulerian model runs in an Eulerian
   solver. A semi-Lagrangian model runs in a semi-Lagrangian solver.

MEASURED 2026-09-26: the rule was broken in four places. The Eulerian two-phase
solver cannot select a velocity extension. The semi-Lagrangian two-phase solver
ignores any extension with the default `projectedFlux` trace.
`sdplsSource::New` lists `"Rdiv"` and `"RdivStrictSp"` by name. `sdplsRdiv`
finds its flux by the registry name `"phi"`. The plan that removes these four
breaks is `docs/plan-halo-limited-gradient-control.md`.

## The knowledge base is the point of reference and the shared memory

`docs/knowledge-base/` is an Obsidian vault, published by Quartz to
<https://leia-openfoam.github.io/leia/> (`make kb` builds it locally; `make kb-graph` checks it
and regenerates the 3D graph). It holds the concise, cross-linked record of every method line and
every moving part: what was decided and on which measurement, what was retracted, which routes
were tried and failed, why something failed or why we think so, and what is open. **It is the
permanent memory that every agent and every session shares, through git.** The memory of one
machine or one session is not shared: a rule or a finding that must outlive a session goes into
the vault. Start a session there:

**Ask the claim graph first.** `python3 docs/knowledge-base/.quartz/kb.py state <method>` prints the
present state of a method on one page (`slls`, `eulerian-ls`; `kb.py methods` lists them), and
`state <method>/<part>` the state of one part. Before you propose a route, run `kb.py route <words>`:
it lists the failed routes with a confidence and the test that would overturn each. `kb.py why <id>`
shows the evidence and the connected claims, `kb.py num <words>` the measured numbers, and
`kb.py brief <topic>` writes the brief of a sub-agent. `85%?` marks a rating that the supervisor has not
reviewed. Read the hub, the notes and `STATUS.md` only where a claim sends you, or for a part that has
no claims yet. **Write a result, a decision, a failed route or a retraction as a claim** (`kb.py add`,
schema in `docs/knowledge-base/claims/README.md`) in the commit of the result, together with its log
line; then run `kb.py build`. A negative claim has a scope, a number, a confidence, the confounders and
the overturning test.

1. Read `docs/knowledge-base/index.md`, then the hub of the part you work on (`hubs/advection`,
   `hubs/viscosity`, `hubs/surface-tension`, `hubs/mass-flux`, `hubs/gradient-control`,
   `hubs/verification`) and `sessions/current.md`.
2. Follow the links of the hub to the notes, and from the notes to the pre-print sections, the
   deck slides, the `STATUS.md` sections and the code. The graph (`graph3d/`, and the graph view
   of the site) shows what relates to what.
3. Read `decision-log.md`, `retraction-log.md` and `negative-log.md` from the date of the last
   handover, or run `python3 docs/knowledge-base/.quartz/kb.py since <YYYY-MM-DD>`.

**Query it before you propose a route.** `kb.py search <words>` ranks the notes, `kb.py show
<note>` prints the verdict and the log of one note, `kb.py negative <words>` lists the routes that
were tried and failed, and `kb.py open` lists the open questions. A route with a line in
`negative-log.md` is re-opened only under the condition written on that line, or with a new reason
written next to it.

When a session takes a decision, retracts a claim, finds that a route fails, opens or closes a
question, or finishes a gate, it writes the note or the log line **in the same commit as the
result**: a decision in `decision-log.md`, a retraction in `retraction-log.md`, a failed route in
`negative-log.md` (and `outcome: negative` on a note whose main finding is the failure). The
`## Log` of a note is append-only. A number is written first in `STATUS.md`, `METHOD.md` or a
curated CSV, and quoted in the knowledge base with its link. `python3
docs/knowledge-base/.quartz/check_kb.py docs/knowledge-base` must pass before the commit; it also
checks that this guide and its duplicate are byte-identical. `kb_coverage.py` lists the
`STATUS.md` sections and `METHOD.md` tokens that no note covers yet. The conventions are in
`docs/knowledge-base/conventions.md`; the operating rules that came from incidents are in
`decisions/process-operating-rules.md`; a note without links is not finished.

## How we work: supervisor and expert developer

The user is the supervisor. Claude works as an expert developer of numerical methods for
multiphase flow, and the two develop the method together. This applies to every method line of
leia: the semi-Lagrangian transport, the Eulerian lines, the surface-tension models, the
mass-flux models, the gradient-control direction, and any new line. For each proposal:

1. Name the mechanism and the number it must move. Pre-register the prediction and the outcome
   that falsifies it (the research loop section below).
2. Run the cheapest discriminator first. Escalate only on a pass.
3. Assess the result critically against the knowledge base: what was tried before, what failed,
   and why. State which routes to abandon and which to pursue, with the reasons, and mark the
   evidence MEASURED, DERIVED or HYPOTHESIS.
4. When a campaign closes, write the assessment as a technical report in the theme's docs folder
   (`docs/<theme>/<slug>-technical-report/`, LaTeX, the summary first and the details after; the
   pattern is `docs/gradient-controlled-level-set/gcls-technical-report/`), and record the
   decisions in the knowledge base.

Decisions are taken together: Claude proposes and assesses, the supervisor decides, and the
knowledge base records.

## The best configuration lives in METHOD.md and in the `.parameter` files

**`METHOD.md` is the record of the current best configuration**: what it is, why each
choice was made, and which gate measured it. **Any gate that changes a setting updates
`METHOD.md` in the same commit**, and every entry names the config that decided it and
the number it was decided on. A setting nobody can trace to a measurement is folklore,
and this file exists to keep it out. Do NOT put the table in this guide: it changes with
every gate, it would have to be kept byte-identical in two files, and it would load into
every session's context.

**Its executable form is the `.parameter` layering, not a separate config.** A document
drifts from the code; the token files cannot, because the workflow renders every case
from them. Three layers, later overriding earlier:

1. `cases/default.parameter` — the global default, flat (`TOKEN value;`).
2. `cases/<case>.parameter` — the per-case values, in a `values { ... }` block. Since
   2026-11-14 this layer holds PROBLEM DATA only: geometry, velocity field, material
   properties, mesh resolution, end time, CFL. A METHOD setting here is a free parameter
   tuned to one case, which the section "No free parameters" below forbids; an existing
   one is a defect to remove, not a precedent.
3. `axes_override` in `config/<study>.yaml` — the per-study sweep.

**This guide holds no case- or study-specific method settings.** (The BDF2 mandate below is
a repository-wide rule, not a tuned setting.) The working settings
live in the configuration files: the `.parameter` layers, and every study config (a method
gate included) that pins a case-dependent value names it explicitly, with the measurement
that decided it. A value quoted here drifts from the files and is read as a rule, which is
how a study once inherited a global default that this guide described as case-specific
(2026-09-27, the translating arm of `methodGate2D`).

So changing the best configuration means editing a `.parameter` file, and every study
that does not override that axis inherits the change — which is exactly why such a change
is gated like any other, with a bit-identity run against the pre-change state.

**Never add a `config/best.yaml` base file.** Snakemake merges multiple `--configfile`
arguments SHALLOWLY, so a study's `axes_override` replaces the base's entirely rather
than merging into it. MEASURED 2026-09-09: a base setting `SL_FIT` plus a study setting
only `N_CELLS` rendered a case that had silently LOST `SL_FIT`. A base config drops axes
without warning, which is worse than having none.

## Running studies

```bash
make studies PROFILE=profiles/local     # WSL, mpirun (smoke tests, small N)
make studies PROFILE=profiles/slurm     # Lichtenberg, one sbatch per case
snakemake --workflow-profile profiles/local --configfile config/<study>.yaml -n   # preview
```

One study = one `(case, mesh, mode)`; backend switches purely via `PROFILE`.
`workflow/README.md` documents every `config/*.yaml` study.
`make studies-davof` runs the DAVOF (dual area/volume-of-fluid) static gates:
`config/davof/*.yaml` with `cases/davof/*` (a `case:` may name a sub-folder of
`cases/`; the per-case directories use the basename), output in `studies/davof/`,
theme `davof` -> `docs/davof/davof-article/data/` (README section "DAVOF").
`cases/davof/planeNormal3D/Allrun` is their exact-solution gate (exits non-zero).
`libleiaDavofInterface` writes the PLIC surfaces (VTK, `sampledSurface`
`davofInterface`); `make davof-proposal DEST=...` exports the proposal's table
and figures (README section "DAVOF").
Curvature of the DAVOF state: run-time-selectable models in `libleiaDavof`
(`src/leiaLevelSet/davof/curvature`, `fvSolution davof.curvature`, NOT in the
level-set libraries), delivered to cells and faces with the parallel-surface
closed form; measured on the ellipsoid ladder `config/davof/ellipsoidNormal3D.yaml`
(STATUS 10.11; the config header records prediction 5 and what held, missed
and was falsified). That study needs 9 GB per N = 160 case: ONE case at a time
(`--jobs 1`); a detached (`nohup &`) run dies when the last WSL session closes,
so long runs go through an attached session. Still open: the zero-step
regeneration and one-step translation gates (the proposal package's
`research/projects/2026-DFG-AVOF/AGENTS.md` lists them).
The TRANSPORTED face fractions (2026-10-13) run through the TwoPhaseFlow
fork's `advectorVoF` (branch `davof`, the sibling clone found by
`LEIA_TPF_DIR`; its face update, normal models and abort guard are the
fork's, nothing of it is in leia): `config/davof/{plane,sphere}Translation3D_hex.yaml`
with `cases/davof/*Translation3D`, the rows as ONE token `TPF_ROW`
(`workflow/scripts/tpf_rows.py`, expanded by `materialize._with_derived_tokens`),
`post_solve` = `tpf_advection_metrics.py` (one CSV row per step, `status
diverged` from the guard's ABORT line), the report = `make_davof_advection_table.py`
(README section "DAVOF: the TwoPhaseFlow advection studies"); `*_hexSmoke.yaml`
are the laptop smokes (`--jobs 1`, N = 20 plane, N = 32 sphere).
`mesh: hexRefined | polyRefined` = statically refined around the interface by
`workflow/scripts/leiaRefineHexMesh.py` / `leiaRefinePolyMesh.py` in the `mesh`
rule (pre-processing only, solver unchanged, fields re-initialised on the final
mesh; `REFINE_LEVELS >= 1`, `N_CELLS` = the FINE count) -- README section
"Static local refinement around the interface".

### The DAVOF zero-step regeneration (2026-10-04)

`src/leiaLevelSet/davof/davofRegeneration.H` (header-only) and the option
`leiaTestDavofNormal -regenerate <arm>` (or `fvSolution davof.regenerate`,
token `DAVOF_REGEN_ARM`, default `none`): from the static state every
interface cell recovers its normal (eq. 1), its explicit plane (eq. 2) and the
ring tensor of the FIRST curvature model (a `quadricFit`, so the paraboloid
arms need `davof.curvature.models (normalsOnly ...)`), builds a clipping
surface, re-cuts its own faces with it and compares the regenerated face
fractions with a reference AS FRACTIONS; the normal and the position are then
recovered from the regenerated data (`davofState::setRegenerated`). Arms:
`plane`, `paraboloidPlane` (vertex on the plane polygon's centroid),
`paraboloidFaces` (offset from the cell's own face fractions: the total wetted
face area is reproduced; THE METHOD'S anchoring, Tomislav 2026-10-03),
`paraboloidVolume` (offset from alpha_k with the Detrixhe-Aslam tet
quadrature of the paraboloid) and `paraboloidVolumeExact` (offset from
alpha_k with the LINEAR tet cut on tets split twice: NOT exact, its chord
defect is 1/16 of the Detrixhe-Aslam one, see STATUS 10.13); since 2026-10-05
`paraboloidVector` (offset and in-plane vertex position from the cell's
wetted area vector, Newton) and since 2026-10-12 `paraboloidFull` (offset,
two slopes and the three tensor components fitted to the cell's F face
fractions by Gauss-Newton with Marquardt damping, the ring tensor as the
prior through the null space; the identity of the zero-velocity map where
the fit converges; failures counted in N_NO_BRACKET, the best iterate kept;
`cellSurface` carries the slopes a1, a2, zero for every other arm;
predictions P7-P10 in the `*RegenIter3D.yaml` headers; smoke 2026-10-12 at
N = 20: 2.3 % / 2.8 % of the cells fail on the chord / exact state, the
converged cells reproduce the state's fractions, `leiaTestDavofRegen.csv`
has the input state's own error `E0_ALPHAF_*` as the floor). Reference: the
exact fractions on the `exactSphere` state, otherwise the quadratic cut of
the exact distance on every fan triangle subdivided twice. Output:
`leiaTestDavofRegen.csv` per case (E_ALPHAF_L1/L2/LINF over the (cell, face)
pairs of the interface cells, each cell with its own view;
E_ALPHAF_MISMATCH_* owner against neighbour; the regenerated normal and
position, also as the model row `davofRegen`; counts and the anchoring
residual; the eight worst pairs in the log), `plic.davofRegen.vtk`, and the
tables and figures of `workflow/scripts/make_davof_regen_table.py`
(`davof_regen_*_<study>.{csv,tex,png}`, run by the report step for a study
with that CSV; the compact table exported by `make davof-proposal`).
Studies: `config/davof/ellipsoidRegeneration3D.yaml` (the proposal's state,
quadraticFaces) and `sphereRegeneration3D.yaml` (the cross-check with the
exact fractions); predictions pre-registered in their headers (PREDICTION 6,
with the smoke-run note of 2026-10-04). Gate:
`cases/davof/planeNormal3D/Allrun_regenerate` (every arm regenerates the
plane to round-off, both surface-based states). Serial studies only: a
neighbour's surface across a processor boundary is not exchanged. Results in
STATUS.md 10.13.

A regression found and fixed the same day: `computeFromExactSphere` let the
Detrixhe-Aslam fan sums (`mTri_`, 2026-10-02) stand in for the exact face
fractions, so the exact state's normal was first order between 2026-10-02 and
2026-10-04; the sphere ladder of 2026-09-29 and the proposal's numbers predate
the fan and are unaffected. `hasMTri_` is false for the exact state now.

WSL (2026-10-04): run the N = 160 cases with `--jobs 1`. An N = 160 sphere
case peaks at 5.1 GB; six parallel jobs of the local profile exhaust the
16 GB VM, and the OOM kill of one solver poisons systemd's `init.scope`
cgroup of the WSL VM (`/sys/fs/cgroup/init.scope/memory.events` keeps
`oom_kill 1` across distro restarts; `OOMPolicy=stop`), after which every
new WSL session is SIGKILLed 90 s after it starts (`journalctl`:
`init.scope: Stopping timed out. Killing.`; `wsl.exe` reports `Catastrophic
failure`, `Wsl/Service/E_UNEXPECTED`). `systemctl reset-failed` does not
clear it; `wsl.exe --shutdown` does.

### The DAVOF plane test on perturbed meshes (2026-10-02)

`cases/davof/planeNormal3D/Allrun_perturbed vertex|column <amplitude>`. Column-wise
perturbation (`workflow/scripts/perturb_columns.py`, faces stay planar): every DAVOF
state recovers the plane to round-off. Vertex-wise perturbation (`leiaPerturbMesh`,
faces warp): the scalar face fraction loses the plane (8 % of the normal at 0.1 h),
the face-triangulation sum (`davofState::mTri`, the fan about Cf circulated over
the face points, computed on the fly, nothing stored per face) recovers it to
1e-13 and is the davof normal of the test; the scalar identity is a diagnostic. The proposal states both (STATUS 10.12). The explicit position uses the same fan (the first moment of every
wet triangle part, `momentTri_`): both surface-based states pass on the
perturbed meshes, the position within 1e-11 h (round-off of corner slivers).
Open: the plane indicator's own fan sums and its realizability diagnostic on
non-cubic cells.

## Cluster (Lichtenberg, TU Darmstadt)

Full, verified workflow in **[CLUSTER.md](CLUSTER.md)**; the site-independent
recipe (any SLURM cluster, same traps) is **[SLURM.md](SLURM.md)**. Essentials:
`ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de` (passwordless; `~/bin/licht N` helper);
SLURM account `special00005` (since 2026-11-13); jobs **must** set `--mem-per-cpu` (the slurm
profile does); OpenFOAM-v2512 source-built in `$HOME/OpenFOAM` (a v2606 build is
needed there since the preambles moved to v2606 on 2026-09-28); pull raw output
back with `make pull-runs` / `make pull-study STUDY=<name>`.

### Never cancel jobs you did not start

**`scancel -u $USER` is forbidden.** Several sessions share the `tm83tomy`
account, so an account-wide cancel destroys other people's running work, not
just your own. MEASURED 2026-08-28: the 2x2x2 coupled matrix was killed 19
minutes in by exactly this -- `sacct` recorded `CANCELLED by 64+`, which is the
truncation of uid 643395244 = `tm83tomy`, NOT an administrator; the same signal
took out five `ded-*` jobs of another session at 18:08. Two hours of cluster
time, lost to a cleanup that was aimed at somebody else's jobs.

**Keep a ledger and cancel from it.** Record every job id you submit -- the
studies append theirs to `.my_jobs` in the clone -- and cancel only those:

```bash
scancel <jobid> [<jobid> ...]        # explicit ids: always safe
scancel -n leia-curv                 # by JOB NAME, this session's own name
```

Corollaries: identify your work by **job name**, never by user (`squeue -u
$USER` lists every session's jobs on the shared account); a job you did not
submit is not yours to kill even when it looks stale; and if a driver must be
replaced, cancel it by id and resubmit rather than clearing the queue.

Corollary, MEASURED 2026-09-05: **cancelling a snakemake driver does not cancel the SLURM
jobs it submitted.** A driver cancelled by id during its mesh phase left its 96-core solver
child running as an orphan for 53 minutes under a UUID job name. Read the driver's `.err`
for its `has been submitted with SLURM jobid N` lines, cancel those ids first, then the
driver, and record every id in `.my_jobs`; the UUID-named jobs next to yours belong to
other sessions and are not yours to touch.

## Run it on 4 ranks before it leaves the laptop

**No new or changed algorithm is submitted to the cluster -- and above all not
as a parameter study -- until it has run on at least FOUR MPI RANKS locally and
the result has been looked at.** Serial success proves nothing about the code
paths that only exist in parallel: processor-patch values, halo exchange, and
above all COLLECTIVE calls.

MEASURED 2026-08-28. `semiImplicitCapillaryForce` was gated on bit-identity,
equilibrium behaviour and cost -- all in SERIAL, because the gate config is
`mode: serial, np: 1` -- and shipped. Its diagnostics block called `gAverage`,
`gMax` and `gSum`, every one of them COLLECTIVE, from inside a
`Pstream::master()` guard: rank 0 blocked in the reduction and the other ranks
never entered it. Four cluster arms sat ALIVE BUT SILENT for 76 minutes inside
the first momentum assembly before anyone noticed, and the failure is invisible
in every serial test that could have been run.

That is one instance of a class this repository has hit repeatedly, always the
same way -- code that is correct on one rank and wrong on several:
`setVelocity` writing FACE values into coupled patches, biasing `fvc::grad(U)`
by O(1) at every processor boundary; `interfaceExtension::updateFlux` assigning
the raw flux over the whole boundary field; the psi filter's `fvc::average`
inheriting `calculated` patch types so `L(psi)` was uncoupled across seams; a
narrow-band dilation looping internal faces only, making the filtered CELL SET
decomposition-dependent; `computeFaceAreaFractions` filling a processor face from
each rank's own cell, so the two sides of a seam used different rho_f and mass
was not conserved across it (2026-09-27); the droplet metrics sampling the zero
set and the band on internal faces only, 3-8 % apart between serial and np 4 on
fields equal to 1e-8 (the same day). The 2D method gate now runs the coupled
solver's decomposition check (`translatingSeamNp1`).

**The gate.** Before `sbatch`, on the laptop:

```bash
decomposePar -force            # numberOfSubdomains >= 4 -- a serial case
mpirun -np 4 <solver> -parallel  # decomposes to ONE domain and proves nothing
```

and then CHECK the result rather than the exit code: a deadlock leaves the job
alive with a truncated log and rc = 0 nowhere in sight, so read the step count
and the metrics CSV. Where the study is itself parallel, add the
serial-vs-np=4 equivalence check (`config/seamConsistency3D{serial,par4}.yaml`
is the committed pattern); a decomposition-dependent answer is a defect even
when both runs complete.

Specifically for anything that touches an `fvMatrix` -- an `fvOption`, a new
term, a new solver -- the parallel smoke test is part of the inertness gate,
not an extra.

## Time integration: BDF2 (`backward`) everywhere

**Momentum uses OpenFOAM's `backward` (BDF2) scheme in every leia two-phase
study — never Euler.** There is no "historical Euler default" to fall back to:
`MOMENTUM_DDT_SCHEME backward;` is the repository default and any new case
template must reference the token rather than hardcoding a scheme. The SL
foot-point trace is second-order in time and must not be fed a first-order
velocity; BDF2 evaluates fluxes and sources at t^{n+1}, matching the
interface-pipeline placement (force built from psi^{n+1}).

Measured basis: BDF2 vs Euler on matched windows moved the stationary-droplet
gain by +11.1/+2.9/-3.0 percent (sign-flipping, i.e. noise) with volume and
shape within 1.2 percent — BDF2 costs nothing and is formally right, so it is
mandatory, not optional.

## Reading OpenFOAM logs: use the classifier, never ad-hoc greps

Every OpenFOAM solver prints, in its STARTUP banner:

    trapFpe: Floating point exception trapping enabled (FOAM_SIGFPE).

so any grep for a bare `Floating point exception` (or bare `core dumped`, which
SLURM attaches to unrelated kill text) classifies EVERY healthy run as diverged.
This false positive has bitten three times in this repository -- the original
Snakefile divergence classifier, a dt-bisection probe, and a completion waiter
that declared three live studies finished; the same class of mistake once
deleted a live 16-hour interFoam arm.

**The rule: never write a new grep against a solver log.** Call

    workflow/scripts/foam_log_state.sh <log> [--stall S] [--wait [--poll S]]

which returns COMPLETED / RUNNING / STALLED / DIVERGED / LAUNCH_FAILURE /
MISSING (distinct exit codes, plus `steps=` and `age=`), using exactly the
Snakefile's tightened patterns (`sigFpe::sigHandler`, genuine
`... (core dumped)` signal lines, `FOAM FATAL`; launch failures separated so
they are never recorded as results). `--wait` replaces hand-rolled completion
loops. If the patterns ever need changing, change them in BOTH the helper and
workflow/Snakefile in the same commit.

Corollaries, learned the hard way:
- **Completeness** comes from OpenFOAM's terminating `^End$` (or the solver's
  per-step CSV), never from a post-processing output that only exists after a
  run finishes.
- **Liveness** comes from log mtime and step count (the helper's `age=`/
  `steps=`), never from `squeue` alone -- an empty `squeue` during a SLURM
  controller outage reads exactly like "all jobs finished".
- A DIVERGED run is a RESULT (a blow-up is data); a LAUNCH_FAILURE is not.

### Every waiter carries a timeout, and its exit condition must be reachable

Prefer `foam_log_state.sh --wait` over a hand-rolled loop. When a poll loop is
genuinely needed, three rules -- each written from an orphan this repository
actually produced:

- **`timeout` is mandatory.** An `until <cond>; do sleep N; done` with no
  timeout does not fail when its condition never arrives; it polls until the
  session ends. MEASURED 2026-08-31: THREE such waiters were still spinning
  hours after the work they watched had finished, and they were found only
  because someone asked whether anything was obsolete. An unbounded waiter is
  not a safety net, it is a leak.
- **Never grep for a pattern your own command line contains.** A waiter whose
  condition was `! pgrep -f "configfile config/<study>"` could never exit: the
  `pgrep` matched the shell running it, so the negation was permanently false.
  Same family as `pkill -f <pattern>` killing its own shell (exit 144), which
  this repository has hit repeatedly. Match on a file's CONTENT, or on a
  narrowly anchored process name, never on a string that appears in the
  invocation itself.
- **Ask whether the pattern can ever appear.** Two of the three orphans waited
  for text that the remote command never emitted, because ssh had swallowed it
  (below). A condition that is unreachable by construction is the same defect
  as an infinite loop, and it hides as "still running".

Corollary: identify the ORPHAN the way jobs are identified on the cluster --
from a ledger of what you started, by id. Never sweep by pattern or by user:
this laptop is shared with other sessions exactly as the `tm83tomy` account is,
and a `pkill`-style cleanup here takes out another session's container build or
job waiter. A background task from an earlier turn has a different parent PID
than the current shell, so "its parent is not my shell" does NOT mean "not
mine" -- that inference produced a wrong all-clear on 2026-08-31; query the
task list by id instead.

### ssh loses stdout: redirect on the remote side and read the file back

Long output from `ssh host 'bash -s' < script.sh` can vanish -- the command
exits 0 with nothing to show, so a build that never ran looks exactly like a
build that succeeded silently. MEASURED 2026-08-31: a cluster rebuild reported
nothing and was believed to have run; the binary was still eight days old, and
the study would have been submitted against stale code. It also cost two
orphaned waiters (above) that were waiting for text ssh had eaten.

Write the remote output to a file and read that file in a second call:

```bash
ssh host 'bash -s' < build.sh          # script redirects into /tmp/x.log
ssh host 'cat /tmp/x.log'
```

And verify the ARTEFACT, never the exit code: `ls -la` the binary for a current
timestamp and `strings <binary> | grep -c <a symbol you just added>` for the
change you expect. This is the same rule as reading a solver log rather than
`rc` -- exit 0 is not evidence that work happened.

## Method constraint: unstructured FVM only

**Never propose or pursue a method that depends on a structured or Cartesian
discretisation, on a named mode, or on a specific interface shape.** Everything
must work for the **unstructured Finite Volume Method as OpenFOAM implements it**
— or at minimum for unstructured methods that admit OpenFOAM meshes, use
**compact stencils**, and parallelise efficiently under **MPI domain
decomposition**.

Ruled out, non-exhaustively:

- filtering or projecting out named azimuthal/Fourier modes (e.g. "remove the
  m = 4, 8, 16 mesh-locked curvature content") — those modes exist only because
  the mesh is Cartesian and the interface is a circle or sphere;
- height-function constructions needing mesh-aligned columns;
- anything requiring a structured index space (i, j, k), a global transform, a
  wide or unbounded stencil, or a non-local solve that will not decompose cleanly
  across ranks;
- corrections tuned to one benchmark geometry.

**Why.** A mode- or mesh-specific correction can look excellent on the
stationary-droplet test and be worthless in general — and worse, it hides the
underlying defect behind a tuning parameter nobody can justify later. The target
is a method for arbitrary unstructured meshes and arbitrary interface topology; a
fix that does not survive that transition is not a fix.

**No partial solutions.** Do not bank a partial gain while the underlying defect
remains — e.g. do not raise the capillary time-step coefficient for a 2x speedup
when the growth it papers over is still there. That bakes a tuned number into
every case file for a problem that is about to be removed.

### No filtering in the production method

Filtering is a **research instrument only**. The psi filter (`biharmonicBand`),
curvature relaxation, and any smoothing of the level set, the curvature or the
force may be used to understand the defect; none of them may be what makes a
production run stable. The goal is a **Basilisk-like discretisation that is stable
on its own** — the stationary droplet relaxing to its numerical equilibrium with
the velocity falling to round-off because the operators are right.

A filter that stabilises hides the defect behind a coefficient nobody can justify,
and that coefficient then needs retuning per resolution. Measured: at matched
initial kick the theta = 0.2 band filter is 5.86x BETTER at R/h = 15.8 and 1.61x
WORSE at R/h = 10.0, turning damping into growth where there is no corrugation to
remove. That behaviour is a tuning knob, not a model.

Consequence: **score every candidate with all filters OFF**, and treat a filter's
benefit as a measurement of the defect's size rather than as a fix.

**How to apply.** When proposing a fix, state explicitly how it behaves on a
polyhedral unstructured mesh under MPI decomposition *before* proposing it.
Prefer formulations stated per cell or per face and summed — those are
mesh-agnostic by construction. Worked example that passes the test: the
variational capillary force, `f_c = -sigma * dA_h/dpsi_c` derived from a discrete
surface-energy functional `A_h = sum_c V_c |grad_h alpha_c|` — a sum over cells,
compact stencil, no structure assumed, no modes named, and zero net work around
any closed cycle by construction.

## Developing a numerical method for multiphase flow: the research loop

Six steps per experiment. They are cheap; the re-runs they prevent are not.
Every rule below is written from an incident in this repository's own history.

**1. Name the number, after decomposing the error.** State which measured
quantity the change must move, and its current value. Multiphase error metrics
almost always mix mechanisms, so decompose first — into *consistency* (the error
one step commits) and *stability* (how the scheme amplifies it), or into source
and amplifier. `max|U|(T) = u_0(h)*exp(G(h))` split a stalled question into a
converging kick and a growing amplifier, and showed that implicitness attacks
`G` while variational pairing attacks `u_0`. A proposal that cannot name its
target factor is not ready to run.

**2. Pre-register the read-out.** Prediction, pass/fail threshold, and what
result would *falsify* the idea — written in the config header BEFORE launching.
Then the data decides. Campaign-turning results came from gates written this way
(the 2x2 alignment probe, the varying-curvature ellipse gate that retracted an
adopted delivery); every expensive retraction came from a run launched without
one.

**3. Cheapest discriminator first.** The multiphase ladder is fixed:

    exact-solution unit gate    seconds  curvature of a sphere, alpha of a plane,
                                        closest point on an ellipsoid; the app
                                        exits nonzero on failure
    static field gate           minutes  no flow: estimator accuracy and its
                                        noise gain on a frozen interface
    kinematic transport         min-hrs  prescribed velocity, reversed flow:
                                        transport order with NO force in the loop
    well-balanced coupled gate  hours    coupled, but with EXACT or prescribed
                                        curvature: isolates the force balance
                                        from the estimator
    coupled 2D                  hours
    coupled 3D, then polyhedral core-hrs

Escalate only on a pass, and never spend a coupled run on a question a static
gate answers. **Anything new crosses the 4-rank gate before the cluster rung**
(see "Run it on 4 ranks before it leaves the laptop") -- a serial pass says
nothing about collectives, halo exchange or coupled patches. Two rungs are multiphase-specific and are the ones most often
skipped: **kinematics before dynamics** (a coupled failure is otherwise
ambiguous between transport and force), and the **well-balanced gate**
(prescribed exact curvature gave identically zero velocity in all six arms,
cleanly separating force-balance bugs from estimator error). Prefer a case with
a closed-form answer over one without.

**4. One variable, plus controls.** Audit every arm for a second difference
before launching — confounded verdicts have cost two full studies (a 3D verdict
confounded with a divergence scheme; a volume-conservation comparison confounded
with the psi time scheme). Multiphase arms are matched on mesh, time step AND
ITS LAW (`dt ~ h^p` hides an h-dependence inside a dt sweep), phase indicator,
and horizon. Put controls in the same matrix — a null arm, and where relevant a
re-run of the prior falsification — so the matrix validates itself.

**5. Check the measurement before believing it.** Is the perturbation mode
resolvable at this resolution (m <= 4 at N = 64)? Is `R/h >= 10`? Is the fit
window at least one capillary period? Are there enough ladder points — a fourth
point falsified a trend that three had made look like clean second order? Is
each metric read at the right instant (reversed flows: gradient at T/2, shape at
T, volume at both, because the reversal cancels errors at the endpoint)? Are the
compared runs at equal step counts (endpoint estimators are not comparable
across unequal horizons)? A number failing these is not a result.

**A kinematic gate whose velocity vanishes on the walls has not tested the boundary
stencils.** MEASURED 2026-09-05: the semi-Lagrangian quadratic fit was ill-conditioned
(condition numbers to 1e12, curvature coefficients to 1e8) on cfMesh's boundary-layer
polyhedra in every polyhedral study this repository ever ran, and nothing showed --
the kinematic gates (shear, deformation) have u = 0 on the walls, so the foot never
leaves the cell centre there, and the stationary droplet moves 1e-10 per step, where
coefficient x (u dt)^2 is invisible. The first translating polyhedral case (U = 1) put
the far field 1.4 h wrong after one step and diverged at step 3. A discretisation error
of the form coefficient x displacement^n needs a gate with O(1) displacement IN THE
CELLS IT CAN AFFECT; a passing convergence table is not evidence for cells the flow
never moved.

**Corollary, MEASURED 2026-09-29: never give psi a fixed value on a patch.** The SL fit reads
every physical patch value as a stencil datum (`SL_STENCIL_BOUNDARY_FACES include`). On the
one-way `2Dtranslation`, the exact psi on the outflow patch grew by a factor of about 1.1 per
step at the outflow edge, and the exact psi on the inflow patch failed at CFL 1, where the
departure point leaves the domain. zeroGradient is stable in both.

**Is the interface still inside the domain?** Before any conclusion is drawn from
`t_blow`, compute where the interface IS at that step and how far it is from the
nearest boundary -- and check what that boundary actually IS, in
`constant/polyMesh/boundary` rather than in the field files. A blow-up whose step count
reproduces to better than a percent (9337/9331/9367/9324 on four independent occasions,
against the 5-38% scatter this campaign documents for genuine instabilities) is a
GEOMETRIC event, not an instability; the reproducibility is the tell. It can also
invert a refinement reading -- "finer blows first" was really "the finer mesh transports
the droplet more accurately, so it reaches the boundary sooner".

RETRACTED 2026-09-02, and kept here because the retraction is the lesson: this rule was
first written as "the leading edge reaches the OUTLET at t = 0.08". There was no outlet.
`translatingDroplet2D` had all four sides in one `walls` patch, so every measurement
behind that text came from a closed slip box (see "A wrong setup voids its data"). The
general point survives -- proximity to a boundary explains reproducible blow-ups -- but
the specific mechanism was wrong because nobody checked which patches the mesh actually
had. Check the mesh first, then the distance.

**6. Report the whole vector.** Never a headline metric alone. For an interface
method that vector is **shape/geometric error, volume conservation error, the
interface-profile diagnostic (`|grad psi|`, or boundedness of alpha), the
spurious-current level, and the pressure-jump error** — reported together. A
candidate improved volume order while failing the gradient; a single-metric view
would have called it a win. State where it ran, on which commit, and with which
binaries.

### Touch advection, run a mesh convergence study — before stating anything

**Any change that touches the advection of the level set is measured on a MESH
CONVERGENCE STUDY for that study, and no statement is made from a single
resolution.** A single mesh gives an error, not a result. An error that is lower
at one resolution can still be a floor, a crossover, or a coarse-mesh artefact,
and the order is the only column that separates them.

MEASURED 2026-09-10, and this rule is written from it. The semi-Lagrangian
distance-cone bound lowered EVERY interface metric by 25 to 68 percent on the
coupled 2D hexahedral case at N = 64, and that was reported as a gain. At
N = 128 the eikonal error moved 7.119e-03 to 7.066e-03 — an order of 0.01, a
FLOOR — the spurious-current order fell 0.24 to 0.03, and the centroid error
REVERSED to 119 percent worse than no bound. The unbounded run converges at
order 1.10 and reaches the bound's floor at about N = 256. One rung said "a
large gain"; two rungs said "no gain beyond N = 256, and one metric is worse".

Three requirements:

1. **At least three resolutions**, matched horizon, matched time-step LAW. A
   fourth rung has already falsified a trend that three had made look like clean
   second order, so treat three as the minimum and not as the target.
2. **Report the observed ORDER next to the error**, for every metric in the
   vector of step 6. `workflow/scripts/value_bound_ladder_table.py` is the
   pattern.
3. **State the resolution range with every number.** "The error falls 60
   percent" is not a result. "The error falls 60 percent at N = 64 and 0 percent
   at N = 128, order 0.01" is.

### The standing advection regression set

**Any change to the advection path also re-runs the advection regression set,
before any conclusion is drawn from any other study.** The set is three coarse
studies, and it exists because a coupled two-phase gate does not exercise the
transport the same way:

| rung | case | mesh | why it is in the set |
|---|---|---|---|
| hex 2D | `2Dvortex` or `2Dtranslation` | `hex` | the cheapest transport order, and `2Dtranslation` is the only O(1)-displacement gate (one-way since 2026-09-29; before that it reversed, and its numbers are void) |
| hex 3D | `3Dshear` | `hex` | 3D stencils and the cross terms of the quadratic fit |
| polyhedral 3D | `3Dshear` | `poly` | the only rung where the polyhedral amplification defect appears |

Run the DEFAULT configuration at three resolutions on each rung, and compare
against the preserved pre-change study. A change that claims to be inert must be
BYTE-IDENTICAL there; a change that is not inert must show its order.

MEASURED 2026-09-10: the `slValueBound` refactor was gated for bit-identity on
the coupled two-phase solver over 1563 steps and 8 arms, and NOT on the
advection solver at all — although `robustEvaluate`, the function it rewrote,
is reached from `pointValueScheme` in both. The coupled gate cannot stand in for
the advection gate.

**A polyhedral rung does NOT need bit-identical meshes. It needs a measured
mesh-noise floor.** The workflow's `mesh` rule runs once per ARM, and cfMesh is
not bit-reproducible, so each arm gets its own mesh. MEASURED 2026-09-10, and
the SIZE of that difference is the whole point: two runs of `pMesh` from the
IDENTICAL rendered case produced meshes with the same point count whose
coordinates differ in the LAST DIGIT of 1.3 percent of points -- 2658 of 206528,
at about 3e-12 relative -- plus some face ordering. The two meshes are the same
mesh to eleven significant digits.

Whether that matters is a property OF THE CANDIDATE, not of the mesher, and it
is measured with a null arm: run the SAME configuration on two independently
built meshes and read the spread. On the 3D shear polyhedral rung:

| arm | geometric error spread | volume error spread |
|---|---|---|
| `valueBound none` | 0.0 % | 0.0 % |
| `valueBound stencilBounds` | 0.0 % | 0.0 % |
| `valueBound lipschitzCone` | 0.3 % | **14.2 %** |

So the mesh noise is NOT a general confound to be engineered away — two of the
three arms are insensitive to it at four significant figures. It is a
DIAGNOSTIC: a candidate that turns a 3e-12 coordinate change into a 14 percent
volume difference is telling you it is unstable to round-off, and that is a
finding about the candidate. Report the floor next to the differences, and treat
a difference at the floor as noise.

Share one mesh across arms only where the effect under test is expected to sit
AT that floor. `workflow/scripts/advect_bound_arm.sh` does that -- it copies
`constant/polyMesh` into every arm and prints the digest -- and it is the
exception, not the default.

**Compare metric CSVs with the committed comparator, and skip the timing
columns.** `ELAPSED_CPU_TIME` and `ELAPSED_CLOCK_TIME` are wall-clock and always
differ, so a `cmp` of the whole file reports DIFFERS for two runs that are
bit-identical in every physical quantity. That is the same class of mistake as
an ad-hoc grep against a solver log. Use

    workflow/scripts/compare_metrics_csv.py A.csv B.csv --tol 0 \
        --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME


## Method gates: 2D first, 3D on a pass

**Any change to the level-set method runs the 2D method gate before any other
coupled study.** A change is a new model, a changed default, or a composition
root that is not inert. The command is

    make gate GATE=methodGate2D CANDIDATES=<name> PROFILE=profiles/slurm

and it runs, on Lichtenberg, the exact 1D arm first and then the 2D shear,
stationary, translating and oscillating droplet arms at np 4. The 3D method gate
(`GATE=methodGate3D`) runs only after a 2D pass. The laptop runs only the unit
tests and the 4-rank smoke (`SMOKE=1`) that "Run it on 4 ranks before it leaves
the laptop" requires. Reason: a method has given good advection and bad
hydrodynamics here before, and only the coupled arms show that.

1. ONE 2D study and ONE 3D study test every method. A method enters only as a
   candidate, a set of case tokens: `config/candidates/<name>.yaml` with the
   pre-registered read-out in its header, or `SET="TOKEN=value,..."` for an
   exploratory run that the summary marks as not pre-registered. A method that
   cannot be configured by tokens alone is not modular. The gate definitions are
   `config/gates/methodGate{2D,3D}.yaml`; the baseline takes its method settings
   from the `.parameter` layering, never from a copy.
2. Every gate run carries the `baseline` candidate on the same commit and
   binaries. A verdict against a baseline from another commit is not a verdict.
3. The resolution ladder is a Richardson ladder. In 2D the cell count doubles
   per rung (h ratio sqrt(2) = 1.414). In 3D the h ratio is at least 1.3 per
   rung, about 2.2 times the cells, because doubling the cells (h ratio
   2^(1/3) = 1.26) puts the rungs too close for a stable order estimate (Celik
   et al., J. Fluids Eng. 130, 078001, 2008). Three rungs at least. The first
   rung has R/h >= 10. All rungs have the same parity of N.
4. The gate reports the whole vector per arm: shape, gradient band error,
   volume, phase-indicator bounds, spurious currents, pressure-jump error,
   curvature, rank count and wall clock. It reports the observed order of every
   L2 and L1 metric, and the Richardson extrapolation with the GCI for a quantity
   without an exact value. It never reports an L_inf order.
5. The renderer refuses a candidate token that an arm's case does not render.
   The verdict fails a candidate whose every CSV equals the baseline's: its
   tokens were not consumed. MEASURED 2026-09-26: `VELOCITY_EXTENSION
   closestPoint` on the semi-Lagrangian line is such a no-op, because the default
   `projectedFlux` trace ignores the extension.

## Constraints that gate what may even be proposed

- **Unstructured FVM only** (see the section above), compact stencils,
  MPI-decomposable. A fix that does not survive a polyhedral mesh under domain
  decomposition is not a fix.
- **2D and 3D from one implementation.** A model is written once and must work
  in both; dimension-specific code paths are how a method acquires a defect that
  only one geometry ever sees.
- **Every new model is runtime-selectable and inert by default** (dictionary
  entry / case token, never a hardcoded switch), so it can be swept as a study
  axis and so every existing study is unaffected.
- **Regularisation is an instrument, not a fix** (see "No filtering in the
  production method"). Score every candidate with filters, smoothing and
  reinitialisation OFF.
- **No partial solutions.** Do not bank a tuned coefficient that papers over a
  defect that is still there.
- **No free parameters** (see the section below). No method setting is tuned to a
  problem or to a family of problems.

## No free parameters: every method setting is derived or global

**A method setting is either a dimensionless number in mesh units (cells, layers, CFL)
with ONE default for every case, or it is computed from local fields (|grad psi|, the
curvature, the normal strain rate, h).** A physical length, time or rate chosen for one
case or for a family of cases is not allowed (supervisor, 2026-11-14). Every case of a
study runs with the same method settings; a gate fails a study whose method tokens differ
between its cases.

1. **A count of cells follows from the stencils.** A band width, a number of anchor
   layers or a halo depth is DERIVED from the stencils of the operators that read the
   field, and the derivation is checked by an exact-solution gate. Example, the PDE
   level-set line: the curvature kappa = div(grad(psi)/|grad(psi)|) with compact schemes
   reads psi in the cell layers l <= 2 around the interface layer (l <= 3 for the face
   curvature), so the extension and the transport must keep psi second order and smooth
   in those layers plus the transport margin; a first-order value in a layer that the
   stencil reads enters the curvature at the interface (`config/pdeLevelSet/a4CurvStencil2D.yaml`).
2. **A rate or a strength gets a rule from local quantities** with one dimensionless
   constant for every case, and the gate shows that the result converges at the same
   order over a range of that constant.
3. **A tolerance or a safety cap has one value for every case** and is allowed only if
   a counter in the log shows that it does not bind.
4. **A measurement window is not a method setting.** A metric may use the geometry of
   the case (for example a band of fixed physical width for an error norm).

MEASURED 2026-11-14: a fade width of fixed physical size made the face flux of the
velocity extension second order (orders 1.85 to 1.92), but the width had to stay below
the drop radius and the distance to the wall, so it was a case-specific value and was
not adopted. Known violations to remove: the source mollifier widths `SDPLS_W1 0.05`
and `SDPLS_W2 0.15` (physical lengths of one preprint case) and the hardcoded `nLayers`
of several case templates (plan-velocity-extension-verification.md, step A0.4).

## A wrong setup voids its data. Re-run, do not reuse

**When a case is found to be set up wrong, every number it produced is void --
including the ones that look unaffected, and including arms that were merely
"adjacent" to the defect.** Rename the study directory with a `_VOID_<reason>_<date>`
suffix so it can never be curated by accident, fix the setup, and re-run from
scratch. Aim at EXACTNESS AT THE COST OF CPU HOURS: cluster time is cheap next to a
conclusion built on a case that was not what anyone thought it was.

Do NOT reason about which metrics "should still be valid" under the defect. That
reasoning is exactly as unreliable as the setup was, it cannot be audited later, and
a partially-trusted table is worse than no table because nobody downstream knows
which rows to distrust.

MEASURED 2026-09-02. `cases/translatingDroplet2D` had all four sides of its
blockMeshDict in a single `walls` patch, so the mesh had NO `inlet` and NO `outlet`
-- while every field in `0.org` had always declared both. OpenFOAM errors when a MESH
patch is missing from a field, but SILENTLY IGNORES a field entry that matches no
mesh patch, so `inlet { type fixedValue; value uniform (0.05 0 0); }` was parsed and
discarded on every run this case ever did. The case was a CLOSED BOX with slip walls;
slip imposes `U.n = 0`, so on the x-normal faces the uniform stream the case is
initialised with is incompatible with its own boundaries and the pressure projection
annihilated it on step 1 (first-step local continuity error 1.0e-05 against 1.6e-12
by step 3). `maxMagUPrime = max|U - (U0,0,0)|` then measured the ANNIHILATED FREE
STREAM at ~2*U0 from the first step onward -- not a spurious current. An entire
`div(rhoPhi,U)` scheme comparison, a droplet-leaves-the-domain mechanism, and a
"scheme-independent kick" were read off that metric before anyone checked
`constant/polyMesh/boundary`.

The equal-density control then running on the same case was STOPPED rather than
allowed to finish, even though its isolation argument (`ddt(rho) = 0` and
`div(rhoPhi) = rho div(phi) = 0` at ratio 1) does not formally depend on the boundary
conditions. On the author's decision: a setup that was wrong in one way cannot be
assumed wrong in only that way.

**Corollary -- verify the mesh has the patches the fields talk about.** After
`blockMesh`, `constant/polyMesh/boundary` is the authority on what exists; the
boundaryField entries in `0.org` are a wish list. A one-line check belongs in any new
case's gate:

```bash
foamDictionary -entry entry0 -keywords constant/polyMesh/boundary   # what EXISTS
```

and any field patch name not in that list is silently doing nothing.

## Retraction is a first-class action

When data contradicts a previous claim, retract it explicitly and propagate the
retraction the same day: `STATUS.md`, the plan document, the slides, and any
curated table. The record has twice carried a retracted mechanism while the real
one sat only in a commit message — the reader then gets the wrong story with no
signal. Write "I was wrong about X, the measurement is Y" in plain terms: a
retraction that is easy to find is worth more than one that is well hedged.

Corollary: **never report a number you have not seen land.** If a run is
incomplete, say so and give the partial state; do not extrapolate a verdict from
arms that have not finished.

## Nothing is inert until measured

A new template token ships with its inert default **in the same commit** — a
valueless token once broke materialization of every study sharing that case. And
"this default changes nothing" is a claim to be TESTED, not asserted: a
`residualControl` block with `tolerance 0` is NOT equivalent to no block, because
its presence changes which corrector PIMPLE treats as final and therefore which
solver settings (`U`/`p_rgh` vs `*Final`) the last pass uses. The gate is a
bit-identity run against the pre-change state on a committed case, run before any
physics.

## Solver convergence in a cancellation-dominated problem

A balanced-force formulation is a **catastrophic-cancellation problem**: the net
force is a small difference of two large fluxes, and the parasitic current is
the fraction the pressure projection fails to absorb — measured here at
0.02-0.15%, i.e. 2.5e-3 m/s out of a 1.7 m/s capillary predictor at N = 128.
OpenFOAM normalises the linear-solver residual by
`sum(|A psi - A psibar| + |b - A psibar|)`, which at convergence is `2 sum|b|`:
THE LARGE QUANTITY. A relative tolerance is therefore safe only when

    tolerance  <<  (fraction of the source that carries the signal)

and that fraction must be MEASURED, not assumed. On uniform orthogonal hex the
margin is six orders and the exoneration is direct: a ~30x tighter pressure
solve moved max|U|, the velocity residual and the non-absorbable fraction by at
most 2.4e-4 RELATIVE over a whole run. **That result does not transfer to
non-orthogonal meshes** — the same measurement records that there the solver
residual CAN exceed the structural residual, and strict PCG once gained 18-29x.
Re-establish the margin before quoting solver-converged results on polyhedral or
strongly non-orthogonal meshes.

Two corollaries. Only the final corrector of the final outer iteration uses
`relTol 0`; with the interface re-advected inside the outer loop, an
under-converged intermediate velocity moves psi and kappa before any tight solve
happens. And a **diverging smoother destroys diagnosability**: a momentum
`smoothSolver` reaching 1e+98 at 1000 iterations makes a physical blow-up
indistinguishable from a linear-algebra one in the log (there it was a symptom —
max|U| had already grown 3.5x per step for six steps — but establishing that
took a timing analysis that a robust Krylov solver would have made unnecessary).

## A refined mesh is non-orthogonal: correct every Laplacian

**As soon as a mesh has refinement, the run uses the non-orthogonal correction**
(supervisor, 2026-12-01). This applies to a static refinement (`hexRefined`,
`polyRefined`), to a dynamic mesh (`DYNAMIC_MESH` other than `staticMesh`), and also
to `perturbed` and `poly` meshes.

Why. A refined hexahedron next to a level change is a polyhedron. A coarse cell next
to finer cells has four faces (two in 2D) in place of one, and hanging nodes. The
vector between the two cell centres is not parallel to the face normal. At a 2:1
level change on cubes the angle is atan(sqrt(2)/3) = 25.2 degrees in 3D and
atan(1/3) = 18.4 degrees in 2D (DERIVED: coarse cell size h, fine cell centre at
(3h/4, h/4, h/4) from the coarse cell centre). An `orthogonal` scheme drops the
tangential part of the face gradient there.

1. On such a mesh every `laplacianSchemes` and `snGradSchemes` entry that a run
   reads is `corrected` (or `limited corrected`), never `orthogonal` or `uncorrected`.
2. Every equation with a Laplacian (the pressure equation, `correctPhi`, the
   `fluxCorrection` projection, a Laplacian of a model) runs
   `nNonOrthogonalCorrectors >= 1`. `materialize.py` refuses a case that reads
   `N_NON_ORTHOGONAL_CORRECTORS` with a value below 1 on such a mesh, and raises the
   value to 8 on `perturbed` meshes (the measurement is in the comment at
   `_MIN_PERTURBED_NONORTHOGONAL_CORRECTORS`).
3. The count for refined meshes is not measured yet. Until a sweep measures it, use
   the default 1, and report the count with every result on a refined mesh.

MEASURED 2026-12-01: the floor of 8 for `perturbed` meshes did not run from
2026-09-04 (ac77c4aa) to 2026-12-01. An edit put its block after a `raise`, and
nothing failed. No study lost data: no case that a `perturbed` study rendered reads
the token (STATUS 11.48). Known violations of item 1 (2026-12-01): `cases/2Dvortex`
(`Gauss linear orthogonal` in the `-fluxCorrection` projection on `perturbed`), and
the kinematic templates `3Dtranslation`, `3Ddeformation`, `3Dshear`,
`3DsphereRotation` and `ellipsoidDroplet3D` (`orthogonal`, 0 correctors), which run
on `hexRefined` and dynamic meshes. Which operator of the kinematic solvers reads
these schemes is OPEN.

## Provenance and preservation

- Raw output that a re-run will overwrite is preserved FIRST (rename the study
  directory with a dated suffix); solvers truncate their metrics CSV on restart.
- Every curated number under `docs/**/data/` is regenerated by a committed
  script from committed configs. A number nobody can regenerate is a number
  nobody can defend.
- Destructive cleanup never runs while any driver may be alive, and liveness
  comes from log mtime and step count via `workflow/scripts/foam_log_state.sh` —
  never from a declared output, never from `squeue` alone.
- Rebuild the library **and relink every solver that links it**: a stale solver
  against a rebuilt library segfaults at startup with an EMPTY log, which reads
  exactly like a divergence. When sessions share `$FOAM_USER_LIBBIN`, pin
  binaries into a session-local directory for anything being measured.
- Environment workarounds are scoped to the tool that needs them: a
  study-global `LD_PRELOAD` for the mesher segfaulted the MPI solver.

- **A finished case's `0/` is not its initial state.** At startup the two-phase solver
  writes its projected initial pressure AND its recomputed phase indicator back into
  time 0 of the processor directories, and `reconstructPar -withZero` copies them into
  the serial `0/` (`psi` and `U` survive untouched). MEASURED 2026-09-05: a same-mesh
  re-run copied from a completed study's `0/` differed from that study's own CSV from
  step 1 (first pressure solve: initial residual 6e-7 in 6 iterations against 1 in 27;
  with the pressure restored, alpha still moved the velocities at 1e-15) and was nearly
  blamed on a library change that a tolerance-0 control proved bit-inert. For a
  bit-identity re-run regenerate `0/` exactly as the workflow does -- `0.org` plus the
  pre-processing (`leiaSetFields`) -- never from the finished `0/`; done that way the
  re-run reproduced the study byte for byte over 458 steps.
