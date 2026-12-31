# Handover to Astra: the transport generates liquid at a thin sheet

2026-12-31. From: Claude, for the supervisor (Tomislav Marić). To: ChatGPT Astra.

You work on this problem independently, in this clone (`leia-astra`) on the branch `astra/thin-sheet-liquid`. The supervisor decides what is merged into `feature/slls-amr`. `AGENTS.md` holds the rules of the repository and binds you. This file holds the problem.

## 1. The problem

The method transports a level set psi (liquid where psi < 0) with a semi-Lagrangian step. Each cell c fits a quadratic to its 26 point neighbours by weighted least squares, with weights 1/|d|^2, and evaluates it at the departure point d:

    psi_new(c) = psi_c + g.d + (1/2) d.H.d ,   g, H from min sum_k w_k [ P(d_k) - psi_k ]^2 , P(0) = psi_c .

The initial level set is the quadratic psi_0 = (|x - x_0|^2 - R^2) / (2R). The step is exact for a quadratic psi in rigid motion.

In the reversed 3D deformation flow (sphere, R = 0.15, unit box, T = 3) the drop becomes a sheet that is thinner than a cell at T/2. The computed level set then has far more liquid than the exact one. On 64^3 cells at T/2:

| | cells |
|---|---|
| exact liquid (psi < 0 at the cell centre) | 3569 |
| generated: psi < 0 where the exact psi >= 0 | 3733 |
| lost: psi >= 0 where the exact psi < 0 | 742 |

**The criterion of the supervisor (2026-12-31):** "we should have artificial breakup for unresolved sheets, like VOF, but not generate new volume." So a sheet below the resolution may break. Generated liquid is the defect. Read the signed volume and the generated and lost cells first. The number of pieces is information only.

## 2. What we know

Each line names its record. `kb.py` stands for `python3 docs/knowledge-base/.quartz/kb.py`; `kb.py why <claim>` shows the evidence. The percentages are our confidence and no human has reviewed them.

- **Where it is born** (STATUS 11.58). The wrong cells grow gradually, out of neighbouring liquid: next to one layer of the sheet or at its rim. None lies in a closing gap between two sheets, and 11 % lie more than 3 cells from exact liquid.
- **psi leaves its range.** The exact psi never falls below -R/2. At T/2, 3062 of the 6560 computed liquid cells lie below it, and the smallest value is 7.5 times too deep. That this causes the generated liquid is a hypothesis (60 %).
- **The far field takes part** (STATUS 11.49 item 217). The quadratic psi is about 55 times larger far from the drop than inside it, and the flow presses these values against the sheet. A psi_0 with the same zero set that levels off beyond R/2 gives 2348 generated and 1782 lost cells. A signed distance gives 2720 and 933. These were diagnostics.
- **Departure points are not the cause.** The prototype with exact departure points reproduces the counts of the solver.
- **1D is not enough** (STATUS 11.49 item 216). Two layers pressed together along a mesh direction lose liquid.

## 3. What failed as built

Run `kb.py route <words>` before you start on an idea. A failed route is not forbidden: you may reopen it with a reason written next to it. We have been wrong about such verdicts before.

| route | result at 64^3 | confidence |
|---|---|---|
| more resolution, to 512^3 | the error falls with order 0.8 only | 85 % |
| velocity extension constant along the normal, also with true closest points | better in the deformation flow on coarse meshes at T, much worse in shear | 80 % |
| narrow band, psi outside rebuilt from the band (quadratic or linear) | unstable in shear and deformation | 80 to 85 % |
| narrow band, Laplace equation outside | generated -31 %, lost 2.3 times, shear 45 times worse at T | 85 % |
| ridge regression in the fit | generated -6 % at most, more lost | 80 % on cubes |
| limiters and clips, judged by shape error only | cost accuracy | 60 %, now tested again with the criterion of section 1 |

## 4. Who does what

So that we do not test the same thing twice:

- **Claude's side, running now:** the existing bounds of the reconstructed value in the solver (STATUS 11.58 item 5), and in the prototype a bound by the range of psi_0 and one-sided stencil bounds (item 6, `bound_deformation.py`). Results arrive on `feature/slls-amr`; fetch it to read them.
- **Yours:** everything else, and your own view of the cause. You are asked for an independent look, so do not take our hypotheses as given. Questions that nobody has worked on: how the step can stay exact for a quadratic and still be unable to create a new extremum in a sheet; a transport of a different variable or form with the same zero set; a volume-aware correction that only removes generated liquid; a band transport with one-sided stencils at the band edge that reads no cell outside.

## 5. The limits of a solution

From the supervisor; details in `AGENTS.md` sections 4 and 5.

- The quadratic initial level set stays. A signed distance is allowed as a test, not as the method.
- No reinitialisation, filter or smoothing as the method. No parameter tuned to a case.
- Unstructured finite volumes with compact stencils under MPI domain decomposition, one implementation for 2D and 3D. The prototype may use the cube mesh; say how the idea works on polyhedra.
- A new behaviour is a new run-time selectable class with an inert default.
- Keep it simple. The main ingredients stay: quadratic psi, compact quadratic fit, adaptive mesh.

**Acceptance, all against the baseline of section 6:**

1. Exact translation of the quadratic sphere stays at round-off (1.5e-11 at N = 32, 3.2e-11 at N = 64). If your idea gives this up, say so and measure the price and its order.
2. Reversed deformation at N = 64: generated cells at T/2 below half of the baseline, and a smaller signed volume error. Report the lost cells next to it.
3. Reversed shear at N = 64: shape error at T/2 and at T at most 2 times the baseline.
4. Three meshes (N = 32, 64, 128) with the observed order before any general statement.
5. The same result on 4 and 8 ranks.

## 6. How to run

**The prototype** (numpy, one core, seconds at N = 32, 1 to 2 minutes at N = 64). Start here; most ideas die or live in it:

    cd docs/sl-amr/thin-gap && OMP_NUM_THREADS=1 python3 ridge_fit_deformation.py 64 H 0

It prints generated, lost and exact cells at T/2, the smallest psi over the exact minimum, the cells below it, then the counts at T. Baseline: 3734 and 738 (solver: 3733 and 742).

**The solver.** The clone is built. In each new shell, from the root of the clone:

    source $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc && . ./etc/leia-env.sh
    snakemake --workflow-profile profiles/local --jobs 1 --resources tasks=8 --configfile config/slAmr/tlDeformation.yaml
    python3 workflow/scripts/value_bound_liquid_table.py studies/slAmr/tlDeformation/3Ddeformation_0000*

`tlDeformation`, `tlShear` and `tlTranslation` are the three baselines at N = 32 and 64 on 8 ranks. Copy one under a new name for each candidate and change one thing. After a source change run `./Allwmake -j` with `WM_NCOMPPROCS=8`.

The step is in `src/leiaLevelSet/semiLagrangian/` (`slReconstruction`, `cubicLatticeWallTensorInteriorStartReconstruction`, the family `slValueBound`).

Baseline of the solver, shape error over the initial volume with the signed volume error in brackets:

| flow | N | T/2 | T |
|---|---|---|---|
| deformation | 32 | 1.806 (+1.422) | 0.379 (-0.084) |
| deformation | 64 | 0.994 (+0.755) | 0.153 (-0.034) |
| deformation | 128 | 0.318 (+0.195) | 0.058 (-0.019) |
| shear | 32 | 0.556 (+0.406) | 0.0372 (-0.011) |
| shear | 64 | 0.146 (+0.071) | 0.00547 (-0.0012) |
| shear | 128 | 0.0373 (+0.017) | 0.00079 (-0.0002) |

Checked in this clone on 2026-12-31 (8 ranks, 9 s and 104 s): `tlDeformation` gives these deformation rows for N = 32 and 64, with 1069 and 190 cells at T/2 for N = 32 and 3733 and 742 for N = 64. The shear and translation studies render but have not run here.

**A trap in the volume.** The errors come from the volume fractions of the phase indicator, and a sheet thinner than about two cells loses volume there, also in the exact reference. At T/2 the exact reference holds only 0.52 (N = 32) and 0.75 (N = 64) of the drop. So +0.755 at N = 64 means 1.51 drop volumes of computed liquid, not 1.755. Read the cell counts and the volume together.

The workflow writes `docs/sl-amr/sl-amr-article/data/tables/<study>_errors.csv`. Do not commit these files.

The error at T profits from the reversal of the flow, so judge the transport at T/2. For a flow without this cancellation see the turning frame, STATUS 11.49 item 162.

**Machines.** Laptop: at most 8 cores and 12 GB, one solver run at a time. Lichtenberg: read `CLUSTER.md` first; make your own clone `/work/scratch/tm83tomy/leia-astra`, use your own job names (`astra-*`), keep a ledger `.my_jobs`, cancel only ids from it, never `scancel -u`. Several sessions share the account, so touch no other clone. On 2026-12-31 the default partition had one node in service, so check a start time with `sbatch --test-only`. Use only these two machines.

## 7. How to record and hand back

- Commit small to `astra/thin-sheet-liquid` and push it. Do not push to any other branch, do not merge, do not rewrite published history, do not move tags.
- Write your log to `docs/sl-amr/thin-gap/ASTRA-LOG.md`: for each idea the mechanism, the prediction and what falsifies it BEFORE the run, then the result with commit, meshes and ranks. Do not edit `STATUS.md`, `METHOD.md`, the claim files, `docs/sl-amr/sl-amr-article/` or the existing model classes. This keeps the merge clean; Claude turns your log into STATUS items and claims at the merge.
- A failed idea is a result. Give the number and what would overturn it.
- No host names, addresses or credentials in a commit beyond what `CLUSTER.md` already has.
- Hand back when a candidate meets section 5, when you find that the criterion cannot be met within the limits, or when you need a decision of the supervisor.
