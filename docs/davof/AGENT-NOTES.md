# DAVOF: notes for agents

Moved from `CLAUDE.md` on 2026-12-31, word for word. Keep this file current when the DAVOF studies change. The state of the method: `kb.py state davof` and the skill `davof-method-development`.

## Running the DAVOF studies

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

## The DAVOF zero-step regeneration (2026-10-04)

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

## The DAVOF plane test on perturbed meshes (2026-10-02)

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
