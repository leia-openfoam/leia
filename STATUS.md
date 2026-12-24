# STATUS — where the work stands

Living hand-off file. Written to be usable from a phone: every command below is
meant to be run **on Lichtenberg**, and nothing here needs a local OpenFOAM.

Last updated: 2026-10-14 (section 11.27: the static test of the Eulerian source terms at zero velocity. The first cluster run is VOID: at u = 0 the psi matrix is diagonal, a small source update started below the solver tolerance, and PBiCGStab did nothing in 68 % of the psi solves (39 cases never changed psi); stage C was cancelled; fixed with minIter 1 and a solver-iteration check (S0); the laptop gate passes except the bit-inertness prediction G3, which was wrong about PBiCGStab (the change is round-off except for softWall on the whole domain); the re-run on Lichtenberg is next. Part 1 corrected: only softWall (and less cubicQ) on the whole domain is decomposition-dependent. section 11.26: the combined source F = a + lambda (1 - q): the centred q of the source step fails at zero velocity and its growth law is retracted; the one-sided q `upwindFit` passes gate E2.1 at order 3.6; the kinematic arms of the 2D method gate fail on the shape order for the combined source and both single terms; the band breaks the strain term in 1D; the 2D shape loss is open. section 11.25: the prescribed flux is projected to divergence-free on polyhedral meshes, after fixing two defects of correctFlux; no transport metric degrades by more than 1.1 %. Section 11.24: L_INF_E_PSI fixed in the shared error writer, which served three solvers; one writer for four solvers. Section 11.23: the kinematic SL solver computes the narrow band before alpha and stays, one kinematic solver per flow solver; the CFL 1.0 row of the SL 2D convergence table is retracted. Section 11.22: leiaRedistancedLevelSetFoam retired, leiaLevelSetFoam reproduces it bit for bit; the semi-Lagrangian solver is not yet reproducible by leiaLevelSetFoam. Section 11.21: Build Tests runs on OpenFOAM-v2606 in our own CI image and passes; Lichtenberg has OpenFOAM-v2606, and the new clone leia-dev runs the development line there through profiles/slurm. Section 11.20: the feature is merged into development and main, the knowledge-base site is live, two branches are pruned. Section 11.19. `2Dtranslation` was a REVERSED flow until today, so every earlier number of the case is void; re-run one-way: the cone bound is 14x worse than no bound at N = 64 and does not converge, the unbounded scheme converges at order 2.90, 2.16, 1.86. Fixed psi values on a patch make the SL update unstable. The production curvature cellCentreInverse is second order on the signed-distance ellipse and ellipsoid, and its gain equals the per-face inverse's (0.647 at N = 512). Earlier, 2026-09-28: FALSIFIED: the distance-cone bound is NOT a transport bound. The advection ladder settles it -- on pure advection with every arm on the IDENTICAL mesh it is WORSE than no bound on uniform translation, where its L = 1 is exactly valid (the 2.3-3.6x of that date was read from the reversed flow; one-way 14x), 9-19x worse in strained flow, and the stencil L mode LOSES THE PHASE on 3D shear hex (E_VOL_REL = 1.0000). The resolution ladder agrees: the eikonal error is 7.119e-03 at N = 64 and 7.066e-03 at N = 128, a FLOOR at order 0.01, and the centroid error reverses to +119 % worse than none. RETRACTED: the earlier 'every interface metric improves 25-68 %' holds only at N = 64 on Popinet's NEARLY UNIFORM velocity, the single regime where L = 1 is defensible. The unbounded POLYHEDRAL advection arm does diverge at step 198 and every bound prevents it, but the falsified monotone clip beats the cone bound on every advection gate. WHAT SURVIVES: the slValueBound family (none | stencilBounds | lipschitzCone as one gated, byte-inert study axis, the seat for the review's Rank 1) and the -mode growth instrument, self-validated against the power iteration. See METHOD.md 8.3.)

Conventions this file assumes are already known: [CLAUDE.md](CLAUDE.md) (layout,
build, git discipline) and [CLUSTER.md](CLUSTER.md) (full verified cluster
workflow). This file is the *current state*, not the manual. Since 2026-09-28 the concise, cross-linked record of every method line (the decisions, the retractions, why something failed, what is open) is the knowledge base `docs/knowledge-base/` (start at its `index.md`; section 11.18).

---

## 0. READ THIS FIRST — the translating droplet case was a CLOSED BOX (2026-09-02)

**Everything this file previously said about the translating droplet is VOID.** The
whole of the old section 0 — "rhoLENT + a matched momentum time scheme makes the
translating droplet run", the pairing table, the best-configuration table, the
droplet-leaves-the-domain retraction, the `div(rhoPhi,U)` scheme comparison — was read
off `maxMagUPrime`, `t_blow` and the travelled fraction on a case that had **no inlet
and no outlet**.

`cases/translatingDroplet2D/system/blockMeshDict` put left, right, top and bottom into
a single `walls` patch. Every field in `0.org` has always declared `inlet` and
`outlet`; OpenFOAM errors when a **mesh** patch is missing from a field but **silently
ignores a field entry that matches no mesh patch**, so
`inlet { type fixedValue; value uniform (0.05 0 0); }` was parsed and discarded on
every run this campaign ever did on that case.

So it was a closed slip-wall box. Slip imposes `U.n = 0`, and on the x-normal faces the
normal *is* x, so the uniform stream the case initialises with is incompatible with its
own boundaries. The pressure projection annihilated it on step 1:

| | closed box | repaired |
|---|---|---|
| first-step local continuity error | 1.00e-05 | **2.32e-20** |
| `max\|U-U0\|` at step 1 | 1.031e-01 | **2.159e-03** |
| `mean\|U-U0\|` | 5.011e-02 | **1.160e-05** |
| `maxMagU` | 0.05987 | **0.05207** = U0 |
| ambient mean Ux at t = 0.02 | -2.04e-03 | at U0 |
| droplet mean Ux | +6.14e-02 | — |
| whole-domain mean Ux | -7.3e-07 | — |

A domain mean of zero is what a closed box must have. `maxMagUPrime = max|U - (U0,0,0)|`
was therefore measuring the **annihilated free stream** at roughly 2*U0 from the first
step onward — not a spurious current, on any arm, in any study.

**Fixed** in commit 440107f: `blockMeshDict` and its template now split `inlet` (left),
`outlet` (right), `walls` (top+bottom, still free-slip). The repair gate is
`config/translatingFreeStreamGate2D` (200 steps, N=128), whose pre-registered criteria
are the middle column above; it passes. On the repaired mesh `max|U-U0|` settles around
5e-03 and `mean|U-U0|` drifts 1.2e-05 -> 7.6e-05 over 200 steps — a real parasitic
current roughly 50x below the artefact that was hiding it.

**Voided, not reused** (CLAUDE.md, "A wrong setup voids its data"):

- cluster study dirs renamed `studies/*_VOID_closedBox_20260902`;
- eight curated tables moved to
  `docs/method-comparison/method-comparison-article/data/tables/VOID_closedBox_20260902/`
  with a README — `alphaFTest_{donorPlane,averagedPlanes}`, `bestConfigTranslating2D`,
  `rhoBoundGate2D`, `rhoDdtGate2D`, `rhoLENTGate2D`, `translatingMap2D`,
  `wellBalancedTranslating2D`;
- the equal-density control that was mid-flight was **stopped by job id** rather than
  allowed to finish, although its isolation argument is formally boundary-independent.
  A setup wrong in one way is not assumed wrong in only that way.
- MARKED 2026-09-28: the studies behind `cases/default.parameter` lines 824-876
  (`MASS_FLUX_ALPHAF_TIME_LEVEL`, `MASS_FLUX_PROJECT`, the +5 to +8 % inflation) also ran on the closed
  box: `alphaFTimeLevelTranslating2D` (5cd2c98, 08:31), `massFluxComparison2D` (86f8333, 09:38) and
  `translatingClearOutlet2D` (65fc13c, 00:07), all on 2026-09-02 before the fix 440107f (17:25). Their
  numbers are void; the block carries a VOID marker and stays as history.

**Re-running now.** `config/translatingRepaired2D` and
`config/translatingRepairedEqualRho2D` — twin 8-arm matrices, `MASS_FLUX` (rhoLENT,
geometricFaceDensity) crossed with `MOMENTUM_DIV_SCHEME` (upwind, limitedLinearV 1,
vanLeerV, linearUpwind gradU), at density ratio 838.824 and at ratio 1 with the density
sum held at 999.39 so both sit at the same fraction of the capillary limit. 16 jobs,
ids 54460353-60 and 54460363-70, in `.my_jobs`.

### The source is the curvature estimator; translation and density ratio are amplifiers

`config/kickOriginGate2D` (8 arms, 200 steps, N=128, repaired mesh) decomposed the
first-step disturbance. Two results, both pre-registered:

**1. The step-1 kick does not depend on the translation speed.**

| U0 | `L1(U-U0)/U_ref` @ step 1 | @ step 200 |
|---|---|---|
| 0 | 2.3338e-04 | 1.3097e-03 |
| 0.0125 | 2.3305e-04 | 1.1620e-03 |
| 0.025 | 2.3271e-04 | 1.1752e-03 |
| 0.05 | 2.3198e-04 | 1.5238e-03 |

0.4% variation across a 4x change in U0. The mass-momentum consistency term
`U0 * [ddt(rho) + div(rhoPhi)]` is identically zero at U0 = 0 and would scale linearly,
so the kick is neither a translation nor a consistency effect. **The stationary droplet
carries the same kick.** The 1e-5 long quoted for it is its SETTLED level; comparing that
against a first-step transient was never a valid comparison.

(U_ref = 0.05 m/s throughout, so the U0 = 0 row is on the same scale.) The one-step
disturbance is already FOUR PERCENT of the translation speed.

**2. Exact curvature removes it by six orders.** With `constantCurvatureSurfaceTension`
at kappa = 1/R = 1000 the force `sigma*kappa*snGrad(alpha)` is an exact discrete
gradient, the pressure equation absorbs it entirely, and the kick falls
**2.15e-03 -> 1.69e-09**, a factor of 1.27e+06. The curvature error is
`kErrL2Band = 70.6` against kappa = 1000, i.e. **7%** at R/h = 12.8, identical in all
eight arms because it is a t = 0 property of the initial circle.

**The decomposition.** In `max|U|(T) = u0(h) * exp(G(h))`:

- **u0, the source** = curvature-estimator error. U0-independent (L1 2.3338e-04 against
  2.3198e-04 relative to U_ref, i.e. 0.6%, across a fourfold change in U0) but NOT density-ratio independent: at ratio 1
  with matched dynamic viscosity the same first step gives L1 5.769e-06, a factor of 40.5
  smaller. RETRACTED 2026-09-03 -- "density-ratio independent" was asserted from a matrix
  that only ever varied U0 at fixed ratio 838.8, and amplifierGate2D falsifies it. The
  same curvature error divided by the light-phase density is a larger velocity, so the
  density ratio acts on BOTH factors.
- **G, the amplifier** = grows with U0 (over the full horizon the U0 = 0 and
  U0 = 0.05 arms separate by a factor of 67 in L1) and with the density ratio (the repaired 16-arm matrix: both ratios sit at
  the same order for 8000 steps, then only the ratio-838.8 arms go unstable).

Translation does not create the parasitic current. It stops it from relaxing.

Corollary for the matrix: read at step 5000 (t = 0.0375), where every arm is healthy,
`L1(U-U0)/U_ref` is 7.8e-03..9.8e-03 at ratio 838.8 against 5.7e-03..6.3e-03 at ratio 1 --
a factor of 1.4-1.6, NOT the 18x the first curation reported (which was L_inf, read inside
the blow-ups). That table was read at the
common step 8427, which was set by the first arm to die, so every ratio-838.8 row was
sampled inside its own blow-up. Corrected; the light-phase amplification argument that
predicted a factor of 420 is dead.

Open confounder: the equal-density control holds the KINEMATIC viscosities fixed, so the
dynamic viscosity ratio moved 54.8 -> 15.3. A matched-mu control is still owed.

### ANCHORED: the translating droplet reproduces Popinet's own benchmark (2026-09-04)

The translating droplet is Popinet's test case, introduced in JCP 228 (2009) 5838-5866
Sec. 6.2.2 for exactly this coupling -- he notes he was "not aware of any study" combining a
stationary droplet with surface tension and the advection of a circular interface.
`cases/popinetTranslating2D` + `config/popinet2D_*` reproduce it as a standalone study.

HIS SETUP, read from the PDF in the repo root rather than recalled: D = 0.4 in the unit
square at 64x64 (R/h = 12.8), periodic in x with symmetry top/bottom, We = 0.4, and
La = sigma D/(rho nu^2) over {120, 1200, 12000, infinity}. **Both ratios are 1** -- Sec 6.2.1
says "rho the constant density" and La carries a single rho and nu. His air/water ratios
(850, 55.72) appear ONLY in the Sec 6.3 capillary wave. His face properties use the
volume-fraction mixture with a face fraction that is "a simple average of the cell-centred
values", i.e. our `alg_lin`, which our own 36-arm ladder independently chose.

RESULT, in his convention (maximum over TIME of the spatial norm, velocity relative to U):

| N | R/h | L2 (his RMS) | Linf (his Max) | shape |
|---|---|---|---|---|
| 64 | 12.8 | 4.4e-03 | **4.86e-02** | 8.15e-04 |
| 128 | 25.6 | 2.5e-03 | 3.36e-02 | 2.08e-04 |
| 256 | 51.2 | 1.3e-03 | 2.47e-02 | 7.57e-05 |
| order p (R) | | **0.88 (0.999)** | **0.49 (0.999)** | 1.71 (0.996) |

At his own resolution we get **4.86% of U against his "of the order of 5%"**, and RMS
4.4e-03 against his figure's ~3e-03 peak. Both of his convergence statements reproduce:
"less than first-order for the maximum error and close to first-order for the RMS" -- we
measure 0.49 and 0.88, each with R = 0.999. Shape converges at 1.71, better than his
"roughly first order".

**This is the empirical basis for not reporting L_inf.** The half-order maximum against
near-first-order RMS reproduces across two unrelated discretisations, so it is a property of
the benchmark, not of our scheme.

Laplace sweep at N=64, Linf/U: 2.93e-02 (La=120), 3.96e-02 (1200), 4.86e-02 (12000),
5.88e-02 (inviscid). A factor of two across two decades of La plus the inviscid limit,
monotone -- viscosity DAMPS here, and the inviscid case is worst. He calls that "weakly
dependent on the Laplace number"; the factor is worth quoting rather than the adjective.
Note this is the constant-property case; with a viscosity jump the balance differs (the
viscosity gate finds removal of viscosity lowers L1 but raises L2).

Deviations that cannot be removed, stated in the config: no cyclic support in the SL
transport, so inlet/outlet replaces periodicity and the box is 2x1 to leave the droplet 57
cells clear of the outlet over a full t/T_U; and his adaptive quadtree VOF with
height-function curvature against this uniform-mesh level set, which is the point of the
comparison. Symmetry top/bottom is exact -- slip imposes U.n = 0.

Curated by `workflow/scripts/make_popinet_table.py` into
`docs/semi-lagrangian-level-set/sl-level-set-article/data/tables/popinetTranslating.csv`;
written up in the article as "Comparison with the reference translating-droplet benchmark".

RE-RUN IN SI UNITS 2026-09-08 (D = 1 mm, rho = 1000, nu = 1e-6, sigma = 0.012 N/m,
U = 0.0693 m/s -- see "the Popinet cases run in SI units" below). The whole ladder and the
Laplace sweep were re-run: N = 128 and N = 256 and the four sweep arms on the cluster
(54500576 / 54500577 / 54500578), N = 64 on the laptop. All 28 curated entries reproduce the
numbers above to at most 0.051 %, the step counts match (1563 / 4420 / 12501), and the fitted
orders are unchanged: L2 0.91 (R = 0.999), Linf 0.49 (R = 0.999), shape 1.71 (R = 0.996). The
shape column is now normalised by R, so the table reads 4.08e-3 / 1.04e-3 / 3.78e-4 for the
same measurement. The table is therefore regenerable from the committed SI configs.

### DECIDED: the instability does not survive a perfect capillary force

`config/amplifierGate{,EqualRho}2D`, 8 arms, 8000 steps, N=128, 2x2x2 over
{reconstructed, exact kappa=1/R} x {U0 = 0, 0.05} x {ratio 838.8, ratio 1 at MATCHED
dynamic viscosity}. All complete. Velocity errors are the volume-weighted L1 norm RELATIVE to the translation
speed, `L1(U-U0)/U_ref` with U_ref = 0.05 m/s held fixed so the U0 = 0 control sits on the
same scale as the rest of its column. **L_inf is not reported**: on a parasitic current the
maximum is a single-cell extremum set by the sub-cell interface position, it does not
converge under refinement, and a verdict built on it had to be retracted (2026-09-03).

| ratio | kappa | U0 | step 1 | step 1000 | step 5000 | step 8000 |
|---|---|---|---|---|---|---|
| 838.8 | exact | 0 | 1.08e-08 | 3.54e-11 | 1.32e-10 | 1.46e-11 |
| 838.8 | exact | 0.05 | 4.15e-09 | 5.09e-06 | 2.04e-05 | 3.00e-05 |
| 838.8 | reconstructed | 0 | 2.33e-04 | 1.77e-04 | 6.96e-05 | 4.45e-04 |
| 838.8 | reconstructed | 0.05 | 2.32e-04 | 4.32e-03 | 7.85e-03 | **2.98e-02** |
| 1 | exact | 0 | 4.13e-11 | 1.33e-13 | 1.54e-13 | 1.39e-12 |
| 1 | exact | 0.05 | 7.04e-11 | 4.74e-11 | 6.04e-11 | **7.77e-11** |
| 1 | reconstructed | 0 | 5.77e-06 | 3.05e-04 | 9.63e-05 | 1.86e-05 |
| 1 | reconstructed | 0.05 | 5.76e-06 | 2.04e-03 | 6.39e-03 | 5.72e-03 |

**The exact-kappa arms stay bounded at every combination.** The growth seen over 200 steps
in kickOriginGate2D was a transient; over the full horizon it plateaus at 3e-05 of the
translation speed at ratio 838.8 and sits at round-off, flat, at ratio 1. The
reconstructed-kappa arm at U0 = 0.05 reaches 3.0e-02 of U0, a factor of 1000 above it. The reconstructed-kappa arms at
U0 = 0.05 are the ones that destabilise (8427-9987 steps in the repaired matrix).

**Verdict: the curvature estimator is the whole story, and the variational capillary force
(article Section "Outlook: a variational capillary force") is the right target.** No
amplifier independent of the source needs attacking first.

With exact kappa the volume error (4.32e-03), shape error (6.9e-06) and travelled fraction
(0.9975) are IDENTICAL to three digits at both density ratios -- that residual is pure
semi-Lagrangian transport error, which cannot see rho. And the net propulsion is gone:
travel 0.9975 instead of 1.0257. The drift the animation shows is a curvature-error product.

The matched-mu control is now also closed: NU1/NU2 rescaled so mu1 = 9.982e-04 and
mu2 = 1.8207e-05 match the ratio-838.8 arms exactly, so only rho differs.

### What SURVIVES the retraction

These did not run on `translatingDroplet2D` and are unaffected:

- **`rhoLENT` is safe on the stationary droplet.** `config/rhoLENTStationary2D`, all 6
  arms complete, control reproducing the shared ladder to five digits; neutral-to-better
  (+1.0% / -22% / +0.1% at N=32/64/128), volume and shape matching to three digits.
  `rhoLENT` remains the shared `MASS_FLUX` default.
- **`geometricFaceDensity` carries a mass residual of 0.04-0.56 relative on the
  STATIONARY droplet** and does no harm there. That measurement holds the residual fixed
  and varies only `U0`, and is the reason to expect a `U0 x [ddt(rho) + div(rhoPhi)]`
  momentum source at all. It is now the *motivation* for the repaired matrix rather than
  a result about it.
- **The 2D stationary ladders on the shared configuration.** Unabsorbed capillary
  residual over the second half: `cellCentreInverse` wins at every rung, 4.60x / 3.81x /
  1.55x / 1.49x at N=32/64/128/256.
- **The kinematic transport gates** (prescribed velocity, no momentum solve, different
  case) — unaffected by pressure boundary conditions.

### The curvature chain is exonerated, four times over

RETRACTED 2026-09-27. Three of the four studies below (`wellBalancedTranslating2D`,
`bestConfigTranslating2D`, `rhoDdtGate2D`) ran on the closed box and are VOID (list above).
The conclusion also contradicts the amplifierGate2D verdict above: the curvature estimator is
the source. Do not cite this subsection.

`kinematicTranslation2D` (transport 2nd–3rd order, bounded-α error exactly 0);
`wellBalancedTranslating2D` (**exact constant curvature still diverged**);
`bestConfigTranslating2D` (the required extension does not help, hurts coarse rungs);
`rhoDdtGate2D` (density ddt is not the mechanism).

### Leading open defect

RETRACTED 2026-09-27: the +5 to +8 % inflation below comes from `translatingClearOutlet2D`,
which ran before the fix 440107f (closed box). It is not a measurement of the repaired case.

The droplet **inflates** monotonically, +5% to +8% over the horizon, and at matched
times the gain does **not** converge under refinement. Untouched by the mass-flux
model — α comes from ψ, so this is semi-Lagrangian transport under the computed
velocity field.

### New, runtime-selectable, default-off (nothing existing moves)

CORRECTED 2026-09-27: `boundRho` defaults to true since 28a1383 (2026-09-02), and with
`MASS_FLUX rhoLENT` (82ca995, the same day) it is active in every study that does not override it.

`massFlux { boundRho true; }` (clip ρ to `[rho2, rho1]`; the clip is **reported**),
`massFlux { massResidualDiagnostic true; }` (mass residual for every model),
`DROPLET_OFFSET_X` (droplet start placement). All three gated for bit-identity and on
4 MPI ranks before any cluster use.

`levelSet { semiLagrangian { valueBound ...; } }` — the bound on the reconstructed value,
runtime-selected: `none` | `stencilBounds` (the falsified monotone clip) | `lipschitzCone`
(the distance-cone bound). The default is the sentinel `fromClipSwitch`, which follows the
legacy `clipToStencilBounds`, so nothing existing moves. Its three cone entries
(`lipschitzMode`, `lipschitzConstant`, `onInadmissible`) are read by `lipschitzCone` only.
Tokens `SL_VALUE_BOUND`, `SL_CONE_L_MODE`, `SL_CONE_L`, `SL_CONE_INADMISSIBLE`. Gated for
bit-identity on 8 arms over 1563 steps at np = 4, plus an exact-field unit gate.

---

## 1. What is being worked on

**Since 2026-09-04: static local mesh refinement around the interface.** The 3D
ladders are expensive because the whole 6R box carries the interface's cell size
(572k / 1.46M / 3.6M polyhedra at R/h = 13.8 / 18.9 / 25.6). The method reads and
writes the interface only in a narrow band, so the band is refined and the far field
stays coarse -- as a PRE-PROCESSING step, the solver untouched:
`workflow/scripts/leiaRefineHexMesh.py` (blockMesh + N passes of [0/ := 0.org;
leiaSetFields; topoSet seed 0 < alpha < 1 + face dilations; refineHexMesh], then
leiaSetFields on the final mesh) and `leiaRefinePolyMesh.py` (cfMesh re-meshed around
the psi = 0 iso-surface). New mesh kinds `hexRefined | polyRefined`, tokens
`REFINE_LEVELS / REFINE_BAND_CELLS / REFINE_SOURCE`, gates and configs in the
"RUNNING: static local refinement" block of section 4. The question the campaign
below left open -- the parasitic-current source and its amplifier -- is unchanged;
refinement is what makes R/h >= 20 in 3D affordable, on hex first and then polyhedra.

**Question:** where do the parasitic currents in the stationary-droplet test come
from, in the combination `leiaSemiLagrangianLevelSetTwoPhaseFoam` (quadratic
semi-Lagrangian level set) + balanced CSF surface tension?

**Where it stands.** Two hypotheses have been tested and one of them is dead:

1. *The spurious variation of the delivered face curvature drives it* —
   **falsified**. A delivery that removes the across-support variation of
   `kappa_f` (one inverted value per cut cell) made the instability **faster**,
   not slower. Static accuracy turns out to be **anti-correlated** with coupled
   stability across every delivery measured.
2. *The gain drives it* — the gain being
   `G = ||d kappa_f|| / ||d psi||` on the CSF force support, i.e. how far the
   delivered face curvature moves per unit perturbation of `psi`, reported as
   `G h^2`. This is a **strong but incomplete** predictor: it orders the extremes
   correctly and the two deliveries with equal gain have equal growth rate, but it
   does not order every pair.

The gain is measurable offline in seconds on a static circle, which is the main
practical gain from this thread: a candidate delivery can now be rejected before
any coupled run.

3. *A varying-curvature gate was missing* — **now built, and it retracted a
   decision.** On a 2:1 signed-distance ellipse both one-value-per-cut-cell
   deliveries **collapse to first order** (1.02 and 1.03 against 1.98 for the
   per-face inversion), while on the circle they looked like 2.00 and 2.05. Forcing
   `kappa_f` constant across a cut cell gives each face a value centred on the cell
   rather than on itself — an O(h) offset wherever curvature varies along the
   interface. Structural; better averaging cannot fix it.

CORRECTED 2026-09-27: since c935883 (2026-09-01) the default is `cellCentreInverse`
(METHOD.md Sec. 4.1 and 8.1). The paragraph below is the state before that commit.

**Current production delivery, and the only one that passes:**
`curvatureExtension stabilizedFootPointFace` — the per-face parallel-surface
inversion. Order 1.98 on the varying-curvature gate, `G h^2` = 0.647.

**Retired:** `cutCellFootPointFace` and `cellMeanFootPointFace`. The cell-mean arm
had the lowest gain and the longest coupled survival (t_blow 0.1049 s), but that was
measured on a **circle**, whose constant curvature hides the first-order defect
exactly as the circle static gate did. Kept in the code and in both gates as the
two extreme points that established the gain-versus-accuracy dissociation.

---

## 2. Where the writing lives

| what | path |
|---|---|
| The program document, all measured results, section by section | [docs/plan-curvature-stabilization.md](docs/plan-curvature-stabilization.md) |
| ... section 9 | WP8.1 — the across-support driver split |
| ... section 10 | WP8.2 — cut-cell delivery falsifies it; gain is the predictor |
| ... section 11 | WP8.3 — what the inverse assumes; the residual law; the cell-mean delivery |
| Slide deck (derivation slides + verdict slide) | [docs/semi-lagrangian-level-set/sl-level-set-presentation/quadratic-semi-lagrangian-level-set.template.html](docs/semi-lagrangian-level-set/sl-level-set-presentation/quadratic-semi-lagrangian-level-set.template.html) |
| Article (flux-space residual section) | [docs/semi-lagrangian-level-set/sl-level-set-article/semiLagrangianLevelSet.tex](docs/semi-lagrangian-level-set/sl-level-set-article/semiLagrangianLevelSet.tex) |

Decks are built with `bash docs/build-decks.sh`; only the `*.template.html` is
tracked, the built `*.html` is not.

## 3. Where the numbers live

All curated, all committed, all regenerated by committed scripts:

| what | path |
|---|---|
| Face-curvature convergence, 3 gates | `docs/method-comparison/method-comparison-article/data/tables/face_curvature_orders{,_3d,_ellipse}.{csv,tex}` |
| Gain `G h^2`, 3 gates | `docs/method-comparison/method-comparison-article/data/tables/curvature_gain{,_3d,_ellipse}.{csv,tex}` |
| Convergence figures | `docs/method-comparison/method-comparison-article/data/figures/face_curvature_convergence{,_3d,_ellipse}.png` |

The three gates are the circle (`faceCurvatureDroplet2D`), the sphere
(`faceCurvatureSphere3D`) and the **2:1 signed-distance ellipse**
(`faceCurvatureEllipse2D`) — the last is the only one with non-constant exact
curvature, and it is the one that decides accuracy.

Regenerate with:

```
python3 workflow/scripts/make_face_curvature_fig.py studies/faceCurvatureDroplet2D
python3 workflow/scripts/make_curvature_gain_table.py studies/faceCurvatureDroplet2D
```

(and the same two with `studies/faceCurvatureSphere3D` for the 3D artifacts).

## 4. State of the measurements

**The gate that decides accuracy** — 2:1 ellipse, curvature 250–2000 1/m,
order fitted on N >= 128:

| delivery | order | L2 at N=512 [1/m] | `G h^2` | order on the circle |
|---|---|---|---|---|
| arithmetic | 0.97 | 13.66 | 0.647 | 1.13 |
| **per-face inverse** | **1.98** | **0.2785** | 0.647 | 2.04 |
| cut-cell inverse | 1.02 | 5.848 | 0.818 | 2.00 |
| cell-mean inverse | 1.03 | 5.851 | 0.395 | 2.05 |
| interface mean (control) | −0.01 | 506 | — | 2.03 |

**The foliation gate** (2026-08-14, plan sec. 17,
`config/faceCurvatureEllipsoidPsi2D.yaml`): same ellipse, psi as TRUE signed
distance (fit error only) vs the QUADRATIC form (fit exact, inverse's foliation
bias only; beta varies 2x along the interface). CORRECTED 2026-08-14: the gate
row `stableFootPoint` is a GATE-ONLY foot-point-native variant, NOT the solver
delivery; the new `solverStabFootFace` row calls the shipped
stabilizedFootPointFace header and is bit-equal to the foot-corrected plain
quadratic — so PRODUCTION IS SECOND ORDER while the foliation is parallel
(0.278, order 1.98 on this ellipse; 2.04 circle, ~1.95 sphere) and first order
only where the foliation is non-parallel (8.69, order 0.94: the d*D bias); and
`quadraticNewtonFoot` INVERTS — 2nd order, 0.187 at N=512, when the fit is
exact, because evaluating AT the interface point needs no parallel-surface
correction at all. Curated:
`docs/method-comparison/.../tables/face_curvature_orders_foliation.csv`.

**The foot-point-EVALUATED delivery** (2026-08-15,
`curvatureExtension footPointEvaluatedFace`, plan sec. 17.4): each adjacent cell
finds the foot point of the FACE CENTRE on its own quadratic's zero set and
evaluates that fit's curvature there; the face takes the linear interpolation of
the two. No parallel-surface conversion, so no foliation assumption. It is the
exact complement of production — where one is second order the other is first:

| psi (geometry) | production | footPointEvaluatedFace |
|---|---|---|
| circle, exact SDF (N=512) | 0.105, order 2.0 | 10.5, order ~1.0 |
| 2:1 ellipse, SDF (N=512) | 0.278, order 1.98 | 12.7, order ~1.0 |
| 2:1 ellipse, quadratic form (N=512) | 8.69, order 0.94 | **4.8e-4 (exact)** |
| oscillating geom, a/b=1.21 (N=256) | 6.24, order ~1.07 | **3.3e-4 (exact)** |

`G h^2` is EQUAL to production within 3% (0.657 vs 0.642, circle at N=512), so a
coupled difference is an accuracy difference, not an amplification one.

**COUPLED VERDICT (2026-08-15): the prediction is FALSIFIED and the delivery does
NOT promote.** On the OSCILLATING case -- the discriminating one, where its static
curvature is EXACT (3.3e-4 vs 6.24, four orders better than production) -- the
foot-evaluated delivery blows up EARLIER at every resolution:

| N | t_blow production | t_blow footEval | ratio | volume error at common t |
|---|---|---|---|---|
| 64 | 0.02132 | 0.00772 | **0.36** | 2.41e-2 vs 3.36e-3 |
| 128 | 0.01454 | 0.00613 | **0.42** | 1.28e-2 vs 2.51e-3 |
| 256 | 0.01258 | 0.00398 | **0.32** | 6.65e-3 vs 4.36e-4 |

Volume error is 5-15x worse at every N; SHAPE error is comparable and at N=128
slightly better (2.59e-5 vs 4.36e-5), so the two disagree -- read together, never
singly. On the stationary CONTROL there is no consistent ordering at all
(t_blow ratio 0.95 / 1.12 / 0.50 at N=64/128/256).

This is the THIRD delivery for which static accuracy is anti-correlated with
coupled stability, and the second pair the gain `G h^2` fails to order (equal
within 3%, blow-up 3x apart). Curated:
`docs/method-comparison/.../tables/foot_evaluated_face_coupled.csv`.

NOTE ON SCORING: r(A2h) was the intended order parameter, but these runs blow up
within 400-9400 steps, so its fit window is too short to be stable (ratios swing
from 0.07 to 16.9 on the control). t_blow is the robust discriminator here --
monotone across all three resolutions on the test case -- and is what the verdict
rests on.

**The time/coupling axis** (2026-08-13/14, plan sec. 16): r(N,dt) = r0 + c·dt
measured at N = 64/128/256; GAMG, decomposition (seed only), adaptivity (now
disabled by construction — fixed capillary deltaT is the case standard), the
frozen-force lag (psiOuterCorrectors, at any Picard depth) and the x_d kernel
(leiaTestDeparturePoint: order 3, correct constants at omega·dt = 0.52) are all
exonerated by direct experiment. Mode-resolved: r(maxU) ≈ 2·r(A2h);
the corrugation rate r(A2h) is the order parameter and is nearly
dt-independent at N=256.

SUPERSEDED 2026-09-28 marker: the filtered coupled results below (psiFilter biharmonicBand theta = 0.2
and 0.05, and the transport-order comparison read in filtered arms) predate the psi-filter seam bug;
see the INVALIDATION of 2026-08-19 (section 4) and docs/knowledge-base/retractions/psi-filter-seam-bug.md.

**THE COMBINATION WORKS (2026-08-18, 28 coupled arms). Curated:
`docs/method-comparison/.../tables/capillary_envelope_coupled.csv`.**

*cellCentreInverse + psiFilter biharmonicBand theta=0.2, 2D*: all of
N=64/128/256 reach t=0.1 and EVERY metric improves monotonically under
refinement --

    N        max|U|      volume      shape       min|grad psi|
    64       2.24e-3     4.96e-3     3.78e-5     0.9520
    128      4.15e-4     2.57e-5     5.24e-6     0.9955
    256      1.02e-4     7.33e-6     8.14e-8     0.9996
    order    +2.43,+2.02 +7.6,+1.8   +2.9,+6.0

This is the first configuration in the campaign in which a stationary droplet
with a LIVE surface-tension force survives at every resolution AND converges in
current, volume and shape simultaneously. At N=256 it beats production+filter
1.3x on current, 13x on VOLUME and 8.5x on SHAPE, with the profile essentially
undrifted (0.9996 vs 0.9931). Production+filter at the same theta is NOT
monotone (1.94e-4 -> 1.71e-3 -> 1.34e-4): it survives but does not converge.

*The theta=0.05 arm does not converge* for either delivery (production
5.6e-4/5.4e-3/3.4e-2; inverse 1.3e-2/4.9e-4/9.3e-3), so theta=0.2 is not merely
"more damping is better" -- theta=0.05 is below what the loop needs.

*3D, N=64 works and N=32 does not.* theta=0.2 at N=64 reaches t=0.1 (max|U|
5.89e-3, volume 1.77e-4, shape 4.41e-5, min|grad psi| 0.964) while BOTH filtered
N=32 arms die EARLIER than the unfiltered N=32 (0.0546/0.0548 vs 0.0613) -- and
the theta=0.2 one dies hardest (max|U| 22.5 vs 0.244). At N=32 in 3D the drop is
only R/h = 3.2, so the filter's band+1-ring support spans a large fraction of it
and its grid-scale injection is amplified rather than damped: the failure mode
recorded in the config header before the run. Working requirement so far:
**R/h >~ 6**.

*THE TRANSPORT-ORDER AXIS IS FLAT, which confirms the temporal-cap argument.*
Nine matched (N, theta) pairs of quadratic vs linearTaylor TRANSPORT with the
curvature fit pinned quadratic (GEOMETRY_FIT) agree to 3-4 significant digits in
every FILTERED arm -- e.g. N=256 theta=0.2: max|U| 1.335e-4 vs 1.341e-4, volume
9.65e-5 vs 9.73e-5, shape 6.94e-7 vs 6.99e-7. Only the unfiltered arms differ
at all, and mildly/inconsistently (N=128 linearTaylor dies later, N=256 earlier
-- within the 5-38% seed spread). This is the predicted consequence of the
coupled interface motion being capped at FIRST order in time by the Euler
momentum solve on a dt ~ h^1.5 capillary step (temporal error ~ h^1.5 dominating
the O(h^2) spatial error): in the coupled problem the transport order is not the
limiting factor. Combined with the kinematic arm, where linearTaylor's errors
GROW under refinement (volume 340% at N=256 on the reversed vortex — **number
suspect, see the 2026-08-26 gradU contamination notice below; np=4 kinematic
run**), the verdict is that dropping transport order buys NOTHING coupled and
costs everything kinematic -- the filter is the damping mechanism, not the
transport order.

SUPERSEDED 2026-09-28 marker: the filtered arms below (psiFilter biharmonicBand theta = 0.2 and 0.05)
predate the psi-filter seam bug; see the INVALIDATION of 2026-08-19 (section 4) and
docs/knowledge-base/retractions/psi-filter-seam-bug.md. The unfiltered cellCentreInverse arms are outside
that invalidation; every np > 1 coupled run before 2026-09-27 carries the parallel defects of section 11.14.

**THE CELL-CENTRE INVERSE AND THE FILTER (2026-08-18).** Two constructions the
user proposed now hold the best coupled results on record; curated:
`docs/method-comparison/.../tables/cell_centre_inverse_coupled.csv`.

*curvatureExtension cellCentreInverse* -- the parallel-surface inverse applied
per CELL (kappa_c, K_c at the centre, d_c = signedOffset, same dimension-
seamless algebra), the transformed cell field delivered by plain interpolation.
Its non-gradient force content converges at order +2.01 over the full CSF
support where every other cell curvature is +0.09 (leiaTestRemainderTerm.csv).
Coupled, UNFILTERED: at N=64 the lowest parasitic floor ever measured with a
live force (max|U| 8.05e-6, volume 7.2e-6, shape 7.2e-7 at t=0.1); outlives
production at every N in 2D (0.100/0.078/0.036 vs 0.100/0.063/0.033); in 3D it
beats production 2.6x at N=64 AND inverts the finer-blows-first trend between
N=32 and N=64 (0.0613 -> 0.0786; two points, seed sensitivity 5-38%). In 2D the
fine meshes still blow, and at N=256 plain arithmetic outlives it (0.049 vs
0.036): the floor improved, the growth survived.

*psiFilter biharmonicBand theta=0.2, production delivery* (capillaryEnvelope,
quadratic half): ALL of N=64/128/256 reach t=0.1, and at N=256 the run ends
healthier than N=64 (max|U| 1.3e-4, volume 9.7e-5, shape 6.9e-7, min|grad psi|
0.993) -- the h-trend inverted with a live force. theta=0.05 survives everywhere
but the residual current grows ~10x per refinement level.

*The kinematic price arm settles the linear-transport idea*: on the reversed 2D
vortex linearTaylor's errors GROW under refinement (volume 340% at N=256, shape
diverging) -- its interpolation diffusion is only useful where the flow is
near-quiescent, so the theta filter is the damping mechanism of choice, not the
transport order. (**Numbers suspect** — see the 2026-08-26 gradU contamination
notice below. The comparison is partly common-mode, both arms sharing the same
contaminated foot, so the verdict may survive; the numbers are not defensible
until re-run.)

### Mesh alignment is EXONERATED for the R/h = 25 departure (2026-08-26)

The 2x2 probe pair designed for the question "is R/h = 25 a degenerate
pole-on-face alignment?" completed (`studies/alignmentProbe2D/`, quarter horizon
t = 0.025 s, filter off, np 1):

| arm | geometry | maxU 17 ms | maxU end | r [1/s], 17-25 ms | vol end | shape end |
|---|---|---|---|---|---|---|
| rh25 original | N=150 centred, poles ON faces | 3.99e-4 | 2.59e-2 | 598 | 5.55e-5 | 1.65e-6 |
| rh26_centered | N=156 centred, SAME class | 4.93e-4 | 3.21e-2 | 550 | 2.66e-5 | 4.32e-6 |
| rh25_shifted | N=150, centre +(h/3, h/7), poles OFF faces | 1.42e-2 | 1.56e-1 | 308 | 3.85e-4 | 4.82e-5 |

**Both probes depart, so per the pre-registered read-out the departure is
fineness, not alignment.** The same-class control (N = 156) reproduces the
original's trajectory (departure ~17 ms, r 550 vs 598), so nothing is special
about 25; and the shifted arm — the one that HAD to stay mild for alignment to
be load-bearing — is strictly WORSE at every sampled time (50x higher current
already at 11 ms, 7x worse volume, 29x worse shape at the end): breaking the
symmetry removes error cancellation instead of removing the pump. The
symmetric, pole-aligned setup was the FAVOURABLE configuration. Consequences:
no bug hides in the alignment degeneracy; the "white points" are not tied to
pole placement; the fix search stays on the amplifier itself (semi-implicit
capillary coupling / variational pairing), not on mesh positioning. Caveat:
both probes carry two mid-run restarts (WSL reboots; identical handling in both
arms, and the same-class control shows no restart inflation, so the comparative
reading stands); metrics CSVs cover 10-25 ms, joined records preserved as
`leiaSemiLagrangianLevelSetTwoPhaseFoam.joined.csv` per case.

### gradU contamination CLOSED for the 2D vortex arm: published orders stand (2026-08-27)

Forensic chain on `uncachedConv2Dvortex` N=256 CFL 0.5 (raw July run preserved in
`studies/uncachedConv2Dvortex.preGradUfix-20260826`, all new runs on pinned
binaries, `studies/gradUserialCheck/`):

1. **Bug effect on the endpoint: <= 2x, no order change.** July-10 code
   (`230b1dc`, isolated worktree build) run SERIAL — bug-free by construction —
   on the exact July inputs gives shape 1.105e-06 / volume 3.95e-05 at t=2,
   against the curated buggy-parallel 7.851e-07 / 8.01e-05: the seam bias moved
   shape 1.4x (flatteringly) and volume 2x. The published second-order
   transport table is a method property, not a bug artifact. (One arm, np=4;
   np=8+ 3D arms have more seam area — re-runs stay worthwhile, not urgent.)
2. **The transport has not changed since July: psi at t=2 is BIT-IDENTICAL**
   (max|diff| = 0.0 over 65k cells) between the July-10 build and today's, same
   inputs, serial.
3. **Everything alarming in the first re-run was the measurement layer:**
   (a) LOGGING REGRESSION — the solver now writes metric rows only at write
   times and never logs the final step, so the aggregation scored t=1.99970
   instead of t=2; the reversal cancellation collapses shape 20x in that last
   dt, and the missing gap ~ dt ~ h manufactures a fake order ~1. Also
   `L_INF_E_PSI` now reads 0 (metric dead) and the errors-CSV `method` column
   echoes the inert Eulerian `ADVECTION` dict entry for SL runs.
   (b) RETRACTED (2026-08-27, same day): the "indicator change" was the SAME
   gate. In the gated run alpha and the narrow band were last computed at
   t = 1.9997 with a band FROZEN at t ~ 1.0018 (maximum deformation), and the
   endTime field write dumped that stale alpha as 2/alpha — the wrong-side 0/1
   snaps in ~300 cut cells were stale-band artifacts, not algorithm changes.
   With the fixed writer (per-step alpha + band), HEAD's alpha(t=2) is
   referee-exact against analytic circle fractions (mean 2.3e-3, max 1.05e-2,
   zero cells off by >0.1 — indistinguishable from the July build), and every
   logged metric row matches the July-code serial run TO ALL DIGITS (t=1.9997:
   3.6890740384e-05 / 1.66685002663e-05 in both). The detrixheAslam indicator,
   922eb41 and a903db4 are all exonerated (1-step referee runs at both commits:
   mean 2.1e-3, max 4.5e-3). The coupled two-phase campaign was NEVER exposed —
   its solver computes alpha and the band every step in its own loop.
   nDefCorr 2 vs 3 and the grad(psi) macro: bit-identical, exonerated.
   One true kinematic-solver defect chain remains fixed in 84906ee: the gate.

### INVALIDATION: parallel kinematic SL baselines predate the gradU coupled-patch fix (2026-08-26)

`velocityModel::setVelocity` wrote FACE-centre values into coupled (processor)
patches — where every coupled-patch operator expects NEIGHBOUR-CELL values —
biasing `fvc::grad(U)` by O(1) in every processor-adjacent cell, for the life of
the code (fixed `30e6ba9`). The default SL foot integrator consumes that
gradient in its dt²/2 term (`pointValueScheme.C:353`), and the kinematic solver
`leiaSemiLagrangeLevelSetFoam` feeds it the prescribed velocity — so **all 31
parallel kinematic SL studies are contaminated, 10 of them with git-tracked
curated tables** (uncachedConv*, sdCompare2D under the SL theme; six linearConv*
under the linear-SL theme). The transport ground-truth table in
`docs/plan-curvature-stabilization.md` sec. 0 is drawn from this set and carries
its own notice. **NOT affected:** anything serial, and every two-phase SL study —
`leiaSemiLagrangianLevelSetTwoPhaseFoam` has no `velocityModel` reference and
takes U from the momentum solve, so the entire coupled parasitic-current
campaign above stands. Full analysis, affected-study list and the magnitude
measurement (1D gate: 4.3e-2 at np=8 where serial was exact):
`docs/gradU-coupled-patch-contamination.md`. Sequencing agreed 2026-08-26: first
a discriminating re-run of `uncachedConv2Dvortex` on the fixed binary diffed
against the tracked table; the RK2 foot integrator (gradient-free by
construction) and any `PSI_OUTER_CORRECTORS` default change wait until the
baseline is re-established, so studies move once.

*Regression found and fixed en route*: since 4c4f7f1 the shared createFields.H
constructed a standalone TRANSPORT-type reconstruction and called
meanCurvatureClosestPoint on it whenever the force is reconstructedCurvature --
an instant NotImplemented abort for every non-quadratic transport (all nine
linearTaylor envelope arms died at startup). Guarded on `kappa` not yet being
registered (2625a19); Eulerian solver byte-identical.

IN FLIGHT: capillaryEnvelope rerun on the fixed binary (54249071; its quadratic
arms double as the regression check) and the COMBINATION
cellCentreInverse x theta={0.05,0.2} in 2D (54249072) and 3D (54249073).

**THE SOURCE, MEASURED (2026-08-17, plan sec. 18).** New spectral harnesses
(`interface_mode_trajectory.py`, `mode_rate_vs_drift.py`) perturb the interface
by cos(m·theta) and fit growth + frequency per mode on the shipped solver, U/p
reset, validated by omega matching the capillary dispersion within 1.5%.
Result: the instability is the **m=2 capillary mode**, damped at N=64
(−11 1/s), unstable at N=128 already on a NEAR-CLEAN profile (+19 1/s at
minGradPsiBand 0.994) — that is the N=64→128 switch. Profile drift AMPLIFIES
(×3 by minGrad 0.71) but does not trigger; m=6 is damped everywhere. The dt
series pins the nature: r_2 = 18.8/12.7/8.0/4.0 at dt/1/2/4/8, Richardson
intercept **r0 = +0.03 1/s ≈ 0** (clean state; +2.1 upper bound on the drifted
one, where the coupling coefficient c rises 4.3e6 → 6.6e6). The semi-discrete
loop is NEUTRAL — the raw delta-psi map is exactly gauge-neutral (power
iteration: lambda = 1) — and the instability is the **explicit capillary
coupling**, rate c·dt. Supersedes sec. 16.1's finite-r0 reading (that fit
integrated over growing drift). Consequences: the semi-implicit capillary
force is un-shelved as the principal lever; SDF maintenance is the c-reducer
with a measured budget; delivery work is floor-only (the production face error
is one function of face-normal/interface-normal misalignment — the m=4 pole
bias — largest exactly on the highest-|snGrad(alpha)| faces). Curated:
`docs/method-comparison/.../tables/mode_rate_vs_drift.csv`,
`mode_rate_dt_series.csv`.

Constant-curvature gates — exact circle (N=32–512) and exact sphere (N=32–128).
These cannot rank accuracy; they are kept for the gain and for regression:

| delivery | 2D `G h^2` | 3D `G h^2` | 2D L2 (N=512) | 3D L2 (N=128) |
|---|---|---|---|---|
| arithmetic | 0.638 | 0.823 | 11.35 | 0.4191 |
| per-face inverse | 0.639 | 0.826 | 0.1049 | 0.005254 |
| cut-cell inverse | 0.829 | 1.005 | 0.07608 | 0.005176 |
| **cell-mean inverse** | **0.402** | **0.534** | 0.08422 | **0.004093** |

Coupled stationary droplet, np 8, capillary time step:

| arm | max\|U\| at t=0 | t_blow [s] |
|---|---|---|
| arithmetic N=128 | 2.31e-3 | 0.0803 |
| per-face N=128 | 2.83e-4 | 0.0668 |
| cut-cell N=128 | 1.48e-5 | 0.0202 |
| cell-mean N=128 | 1.13e-5 | **0.1049 — longest of the four** |
| per-face N=256 | 4.71e-5 | 0.0348 |
| cut-cell N=256 | 2.96e-6 | 0.0145 |
| cell-mean N=256 | 3.26e-6 | 0.0493 |

Growth rate of `max|U|` over matched physical windows, N=128 [1/s]:

| window [s] | arithmetic | per-face | cell-mean |
|---|---|---|---|
| 0.020–0.035 | −11 | 56 | 31 |
| 0.035–0.050 | 21 | 134 | 72 |
| 0.050–0.066 | 180 | 238 | 100 |
| 0.066–0.080 | 280 | 9529 | 59 |
| 0.080–0.100 | 386412 | dead | 69 |

The cell-mean arm is the only one that does not enter a runaway acceleration: its
rate stays at 59–100 1/s from t = 0.05 to 0.10. Its delivered curvature variation is
flat at 4–9 1/m through t = 0.05 and then rises three orders **in step with
`minGradPsiBand` leaving 1** (0.998 → 0.858 at t = 0.08 → 0.256 at the end), which
is the non-parallelism residual of plan section 11.2. One run, so a correlation —
but a testable one.

**Not established:** the cell-mean arm is *not* stable — it blows up, just later. And both static gates have constant exact curvature, so
the averaging cost `O(h^2 d^2 kappa)` and the non-parallelism term of section 11.2
are both identically zero there. A varying-curvature static gate is still missing.

### Domain size is now an axis, and 6R is certified equivalent (2026-08-18)

The 3D ladder that has to carry the dimensional confirmation is pinned at its
coarse end by `R/h >= 10`, so with cell-count doubling it spans only a **factor 2
in h** — error ratio 4 end to end, and a 10% endpoint perturbation moves a fitted
order by ~0.14. Widening it on the 0.01 m box is unaffordable (uniform
`h = 2.5e-5` is 6.4e7 cells, ~50 000 core-h).

The droplet fills 0.1% of that box in 3D and `g = (0 0 0)`, so
`p_in - p_out = sigma*2/R` does **not** depend on the box size. Truncating the far
field at fixed h therefore cuts cells as `(L/0.01)^3` while leaving h, dt, the
step count and every metric alone — on a **uniform** mesh, so `w = 1/2` at every
face (where the potential-form identity is exact) and the exact absorption of a
uniform kappa error by the pressure solve both hold by construction. Measured,
three box sizes x two matched cell sizes, all six arms reaching t = 0.1 with the
predicted step counts (9207 at `h = 1e-4`, 26042 at `h = 5e-5`):

| h | L | max&#124;U&#124; | vs 10R | volume | shape | min&#124;grad psi&#124; |
|---|---|---|---|---|---|---|
| 1e-4 | 10R | 1.56067e-05 | — | 4.2177e-04 | 3.2808e-07 | 0.99568 |
| 1e-4 | **6R** | **1.55901e-05** | **-0.11%** | 4.2191e-04 | 3.2859e-07 | 0.995679 |
| 1e-4 | 4R | 1.92075e-04 | **+1130%** | 2.8629e-04 | 3.7515e-07 | 0.996438 |
| 5e-5 | 10R | 1.80287e-05 | — | 2.1758e-05 | 5.2553e-08 | 0.999292 |
| 5e-5 | **6R** | **1.80234e-05** | **-0.03%** | 2.1756e-05 | 5.2553e-08 | 0.999292 |
| 5e-5 | 4R | 2.91047e-04 | **+1514%** | 8.4839e-07 | 1.0848e-06 | 0.998045 |

6R reproduces the reference box to **0.16% on every metric at both cell sizes**,
h-refinement ratio 0.865 vs 0.865. **4R fails by 12–16x and fails UPWARD** — the
near walls inject rather than clip, so this is the reflected-pressure-mode
failure and not the flattering one (wall damping would have masqueraded as an
improvement). At 4R the Laplace jump is still exact (72.7508 vs 72.7505 Pa) and
`min|grad psi|` is intact while `max|U|` and shape blow up and the volume error
*drops* 96%: the interface and the jump are fine, the outer velocity field is
not, which places the parasitic recirculation's extent **beyond 1R**. Its ratio
0.660 vs 0.865 also shows confinement alters the h-trend itself, not just its
level.

Curated: `docs/method-comparison/method-comparison-article/data/tables/domain_size_control.csv`,
scored by `workflow/scripts/domain_size_control.py` (gates: max&#124;U&#124; and
min&#124;grad psi&#124; 5%, volume and shape 15%, refinement-ratio spread 10%, plus the
monotone-in-L direction test — which is why the control needed three box sizes and
not one pair).

Consequence: the 3D ladder runs at **L = 6R** for **379 core-h against 1776** for
the identical four cell sizes on the reference box — 4.7x, uniform mesh,
equivalence measured rather than argued, and the same cost as the octree-refined
alternative, which would have bought hanging-node faces and a constant-kappa gate
for nothing.

The plumbing: `DOMAIN_LENGTH` is a case token (`DOMAIN_HALF_LENGTH` derived for
the droplet centre) and **the capillary step now follows h, not the cell count** —
materialize evaluates it at `nRef = CAPILLARY_REF_LENGTH/h`. The N-based form gave
a truncated box a dt `(0.01/L)^1.5` too large; measured before the fix,
`L = 4e-3, N = 40` got 4.29e-5 instead of 1.0861e-5. Verified bit-identical for
every pre-existing token shape, and `blockMesh` polyMesh output byte-identical at
`DOMAIN_LENGTH = 0.01` in 2D and 3D.

### The wide ladders (2026-08-19): 2D completes, 3D destabilises at R/h ~ 16

SUPERSEDED 2026-09-28 marker: both ladders ran with psiFilter biharmonicBand theta = 0.2 and predate the
psi-filter seam bug; see the INVALIDATION of 2026-08-19 (section 4), the two-factor law of 2026-08-20
(section 4) and docs/knowledge-base/retractions/psi-filter-seam-bug.md.

`cellCentreInverse` + biharmonicBand theta = 0.2, curated in
`docs/method-comparison/method-comparison-article/data/tables/wide_ladder_coupled.csv`
via `workflow/scripts/make_wide_ladder_table.py`.

**2D (L = 10R, np 8), now four points — h halves each level:**

| N | R/h | max&#124;U&#124; | volume | shape | min&#124;grad psi&#124; |
|---|---|---|---|---|---|
| 64 | 6.4 | 2.2400e-03 | 4.9600e-03 | 3.7800e-05 | 0.952 |
| 128 | 12.8 | 4.1500e-04 | 2.5700e-05 | 5.2400e-06 | 0.996 |
| 256 | 25.6 | 1.0200e-04 | 7.3300e-06 | 8.1400e-08 | 0.9996 |
| **512** | **51.2** | **5.0993e-05** | **1.9658e-07** | **1.4690e-08** | **0.999883** |

Orders: max&#124;U&#124; **+2.43, +2.02, +1.01**; volume +7.59, +1.81, +5.22; shape
+2.85, +6.01, +2.47. Laplace jump 72.7405 against the exact 72.7400 Pa (7e-6).

The fourth point **falsified prediction (b)**: max&#124;U&#124; was predicted at ~2.5e-5
(order 2 continued) and came in at 5.10e-5, **order 1.01**. Volume and shape keep
falling (nothing rose, so the joint-convergence failure mode did not occur), but
the current is now first order. With three points this looked like clean second
order — this is precisely what the fourth point was for.

**3D (L = 6R, np 32), three of four points; N_L = 120 rerunning (54304158):**

| N_L | R/h | max&#124;U&#124; | volume | shape | min&#124;grad psi&#124; |
|---|---|---|---|---|---|
| 60 | 10.0 | 1.0035e-03 | 1.6314e-04 | 4.9531e-06 | 0.9936 |
| 76 | 12.7 | 1.0574e-03 | 1.0514e-04 | 1.8848e-06 | 0.9965 |
| 95 | 15.8 | **7.0362e-02** | 6.1514e-04 | 1.2074e-05 | **0.8586** |

All three reached t = 0.1. **The delivery itself is fine and second order in 3D:**
the WP8.1 delivered-curvature variation at t = 0 falls 3.184 -> 1.942 -> 1.252,
order **+2.09 / +1.97**, and t = 0 max&#124;U&#124; falls 2.12e-4 -> 7.82e-5 -> 4.09e-5
(order +3.58 over the span). The cellCentreInverse property transfers to the
coupled solver in both dimensions (2D t = 0 driver orders +2.12 / +2.14 / +1.83).

**What breaks is amplification, not delivery.** N_L = 60 and 76 follow an almost
identical trajectory (dip to ~1.2e-4 at t = 0.05, rise to ~1.0e-3 at t = 0.1 —
resolution-independent). N_L = 95 departs at t ~ 0.04 and grows exponentially at
**r ~ 79 1/s** (x2.2 per 0.01 s), passing 5e-3 at t = 0.068; min&#124;grad psi&#124;
only leaves 0.95 at t = 0.087, i.e. the profile degradation **follows** the current,
as established.

**The WP0 band mode spectrum is FLAT in every arm, including the unstable one:**
A2h/A4h/A8h stay at 1.00x of their t = 0 values for the whole run. The theta = 0.2
filter holds the normal-direction corrugation pinned even while max&#124;U&#124; grows
70x. What grows instead is the delivered curvature variation: acrossSupport
**182x** and alongInterface **143x** at N_L = 95, against 1.5x/0.9x at N_L = 60 and
4.4x/3.2x at N_L = 76.

So the 3D instability is **not** fed by normal-direction psi roughness — the only
thing the WP0 chain measures. Candidates it leaves open, both dimension-specific:
the two tangential directions along which psi can develop structure the
normal-chain diagnostic is blind to (2D has one, 3D has two), and the Gaussian
curvature term K of the parallel-surface inverse, which is identically zero in 2D
and active in 3D. Neither is measured yet.

**Confinement is ruled out as the cause.** The wall sits 2R = 2e-3 m from the
interface at every level (L is fixed), i.e. 20, 25 and 32 cells at N_L = 60, 76,
95 — the wall gets *further* in cell units under refinement, so a confinement
effect would improve, not degrade. The 2D control measured 6R equivalent to 10R at
0.03–0.11% at h = 1e-4 and 5e-5, bracketing N_L = 95's h = 6.32e-5, and N_L = 60
and 76 sit in the same box and are stable. The definitive 3D cross-check (N = 158
on the 10R box, same h) is available at ~598 core-h / 19 h if wanted.

**Answer to the question the 3D case was built for: dimension matters, sharply.**
The same configuration converges monotonically in 2D through R/h = 51.2 and
destabilises in 3D between R/h = 12.7 and 15.8.

### K is EXONERATED, and it is load-bearing (2026-08-19)

`stationaryDroplet3DwideNoK` — the same 3D ladder with the Gaussian-curvature
term of the parallel-surface inverse switched off, i.e. 3D run through the algebra
2D uses. K is identically zero in 2D, so the switch was validated as
**bit-identical in 2D** and different in 3D before use.

| N_L | R/h | K | reached | max&#124;U&#124; | volume | shape | min&#124;grad psi&#124; | driver t=0 |
|---|---|---|---|---|---|---|---|---|
| 60 | 10.0 | yes | 0.1 | 1.0035e-03 | 1.6314e-04 | 4.9531e-06 | 0.9936 | 3.184 |
| 76 | 12.7 | yes | 0.1 | 1.0574e-03 | 1.0514e-04 | 1.8848e-06 | 0.9965 | 1.942 |
| 95 | 15.8 | yes | 0.1 | 7.0362e-02 | 6.1514e-04 | 1.2074e-05 | 0.8586 | 1.252 |
| 60 | 10.0 | **no** | 0.1 | **3.0343e-01** | **5.5017e-02** | 2.1370e-05 | 0.7798 | **962.6** |
| 76 | 12.7 | **no** | **DIED 0.0955** | 9.2909e-01 | 8.4954e-02 | 1.5291e-03 | 0.0000 | **964.1** |
| 95 | 15.8 | **no** | **DIED 0.0772** | 1.2781e+00 | 2.0926e-02 | 7.2732e-04 | 0.6334 | **959.2** |

Both K-off failures are genuine divergences, not wall-clock kills: arm 00002
logged `task 21: Floating point exception (core dumped)`, arm 00001 a task failure
with rank 19 absent from the terminated list.

**Removing K does not stabilise anything — it destroys the delivery.** The t = 0
delivered non-gradient content goes from 3.184 -> 1.942 -> 1.252 at order **+2.03**
with K, to 962.6 / 964.1 / 959.2 at order **+0.01** without it: 770x larger in
absolute terms and ZEROTH order. Every coupled arm degrades — even the surviving
`R/h = 10` one is 300x worse in current and 340x worse in volume — and the two
finer ones diverge where the K-aware form reached t = 0.1.

The zeroth order is analytically expected, which is worth stating because it means
the measurement is understood and not merely observed. On a sphere kappa = 2/R and
K = 1/R^2, and the inverse reduces exactly:

    with K:     (2/R - 2d/R^2)/(1 - 2d/R + d^2/R^2) = (2/R)/(1 - d/R) = 2/(R - d)
    with K = 0: (2/R)/(1 - 2d/R)                                      = 2/(R - 2d)

so dropping K makes a relative curvature error of `d/(R - 2d) ~ d/R = O(h)`, and
the non-gradient content — which differences kappa across a face — is then `O(h)/h
= O(1)`. Zeroth order, as measured.

**Verdict: the 3D instability at R/h ~ 16 happens DESPITE a second-order K-aware
delivery, and the K term is not the amplifier.** Of the two dimension-specific
candidates, K is eliminated and the **tangential structure** is the one left: 2D
has one tangential direction, 3D has two, and the WP0 chain measures only the
normal direction, which is why it reads flat at 1.00x while the current grows 70x.
Nothing currently instrumented can see it — that diagnostic does not exist yet and
is the next thing to build.

### INVALIDATION: every filtered result predates a psi-filter seam bug (2026-08-19)

An interFoam-vs-leia coupling audit found, and measurement confirmed, that the psi
filter was **decomposition-dependent**. Two defects in `psiFilterEqn.H`:

1. `Lpsi = psi - fvc::average(fvc::interpolate(psi))` inherits its patch types from
   the SECOND operand, and `fvc::average` carries `calculated` patch fields, so on a
   processor patch `Lpsi` was **uncoupled**: the second application of `L`
   interpolated a stored face value instead of the neighbour cell's `L(psi)`,
   injecting a seam-localised perturbation every step into the field whose second
   derivative the curvature model differentiates.
2. The band dilation looped internal faces only, so the filtered **cell set** itself
   depended on the decomposition.

Measured, 3D `N_L = 60` on L = 6R, 20 steps, serial against np=4, **filter OFF as
the control**:

| metric (filter ON) | before | after fix | filter OFF |
|---|---|---|---|
| max&#124;U&#124; | 2.43e-04 | **1.72e-06** | 1.55e-06 |
| A2hL2Band | 8.38e-07 | **3.72e-10** | 4.09e-09 |
| volumeRelError | 1.92e-05 | **6.55e-07** | 3.64e-07 |

53–205× worse than the unfiltered control before; matching it after, with the
control bit-unchanged. Fixed in `f83a1ab`; `config/seamConsistency3D{serial,par4}.yaml`
make it a one-command regression.

**Consequence: the 2D ladder (np=8, 4714–106689 steps) and the 3D ladder (np=32,
9207–18344 steps) both ran with this defect.** The convergence orders, the
`R/h ~ 16` onset and the K verdict all rest on filtered runs. Those numbers are
**not method properties** until re-run. Re-runs are in flight (section 5).

### The 3D "instability under refinement" may not be an h effect at all

| N_L | R/h | dt [s] | steps | r [1/s] | **r·dt per step** | e-folds |
|---|---|---|---|---|---|---|
| 60 | 10.0 | 1.0861e-05 | 9207 | 40.47 | **4.395e-04** | 4.05 |
| 76 | 12.7 | 7.6186e-06 | 13126 | 52.32 | **3.986e-04** | 5.23 |
| 95 | 15.8 | 5.4514e-06 | 18344 | 90.55 | **4.936e-04** | 9.05 |

The rate rises 2.2× but the amplification **per step is constant to 24%**, because
`dt = CAPILLARY_DT_COEFF/nRef^1.5` shrinks with h. So `r ~ 1/dt`, and the e-folds
accumulated by t = 0.1 grow only because a finer mesh takes more steps to get there.
That is an operator-splitting / force-lag signature rather than a spatial-truncation
one, consistent with the delivered non-gradient content converging at +2.03
(R² 0.9997) while the response diverges, and with the earlier capillary-dt sweep
measuring ~90% of the growth rate as dt-proportional at N = 128.

`stationaryDroplet3DwideFixedDt` tests it: all three meshes at one fixed
dt = 5.45144e-6 (the finest arm's own value, so that arm cross-validates both
studies), 18344 steps each. If the two coarse meshes — stable at their native dt —
destabilise purely by taking more, smaller steps, the mechanism is the once-per-step
frozen capillary force and "finer is less stable" is an artefact of tying dt to h.
Note `psiOuterCorrectors` defaults **off**, so the three outer correctors currently
converge momentum and pressure against a force that cannot change. CORRECTED 2026-09-27:
`PSI_OUTER_CORRECTORS` defaults to yes since 5cbfaaa (2026-08-28).

### Two further defects found by the audit and fixed

- **93.5% of cells were being inverted having never been filled.**
  `applyCellCentreInverseCurvature` looped all cells; for an unfilled one (kappa
  exactly 0) the inverse returns `-2Kd/(1+Kd²)` — identically zero in 2D, but in 3D
  a curvature manufactured from nothing, peaking at 1/R around d ~ R. At 3D
  `N_L = 60`: 201888 of 216000 cells. `nNoFit` read 0 throughout because it counts
  non-finite offsets, which `signedOffset` never returns. A/B (serial): the coupled
  metrics move ~1e-7, so it was benign for the FORCE — alpha is 0/1 that far out —
  but the written kappa field was 93.5% spurious in 3D, and it stops being benign
  the moment the force support widens.
- **The t=0 Young–Laplace solve was unreferenced and under-converged.** Singular
  system (zeroGradient p_rgh everywhere, `needReference()` true) solved without
  `setReference` — it converged only because a closed-domain flux divergence sums to
  zero — and a bare `solve()` inherited `relTol 0.01`, leaving the initial pressure
  ~1% off and handing the first predictor an impulse of order 0.01·sigma·kappa. Both
  fixed. The third asymmetry, unit Laplacian coefficient vs pEqn's rAUf-weighted one,
  is recorded but unfixable without 1/A, which does not exist before the first UEqn.

**The pressure–velocity coupling itself is clean.** Read independently in both
codebases and diffed: UEqn structure, viscous stress (both carry `grad(U)` and
`grad(U)ᵗ`), capillary force in the momentum RHS and `phig` but never the matrix,
`rAUf` cancelling exactly, `p_rghEqn.flux() = rAUf*magSf*snGrad(p_rgh)`, the same
velocity update line, the same `ddtCorr` multiplier outside the cancellation. Ours is
tighter than interFoam's in one respect: it evaluates `GSigma` once into a `tmp` at
pimple scope, where interFoam re-evaluates it in both places. Also corrected: the
"kappa and the differenced indicator come from different discrete objects" issue is
**not** unique to us — interFoam builds kappa from `interpolate(grad(alpha))` while
differencing the same field with `snGrad(alpha)`.

---

### The two-factor law, and what it does to the score (2026-08-20)

`filterOffAmplifier3D` (4/4) and `upwindConvection2D` (8/8) both completed. Full
tables and derivations: `docs/plan-shannon-parasitic-currents.md` sec. 0d.

**The filter is not the source.** With the psi filter removed entirely, the two
fine 3D arms still grow: `A` = +7.68e-04 (R/h = 15.8) and +1.16e-03 per step
(R/h = 20.0), i.e. 3.5 and 7.6 e-folds over a quarter horizon. `A` changes sign
between `R/h` = 12.7 and 15.8 — the stability boundary belongs to the amplifier.

**Every endpoint factorises exactly** as `max|U|(T) = u_0(h)*exp(G(h))`, `u_0` the
one-step kick and `G = A*T/dt` the e-fold count at fixed physical time. Measured:

| | u_0 (should be h^2 force x h^1.5 step = h^3.5) | G |
|---|---|---|
| 3D, filter off | h^+4.22, h^+2.91, h^+3.30 | **h^−3.27** |
| 2D, BDF2/upwind | h^+3.62, h^+3.51, h^+3.69 | **h^−0.95, h^−0.56** |

So refinement shrinks the kick ~11x per doubling and grows the exponent acting on
it ~1.5–2.1x. Currents keep converging only while `G < 3.5/p`, `p` the exponent of
`G` in `h`: budget 4.7 in 2D (spent at `G` = 3.69, `N` = 512 — hence max&#124;U&#124; still
falling, 1.80e-05, the ladder's smallest) and 1.07 in 3D (spent between `R/h` =
12.7 and 15.8 — past it, refining 1.26x costs 26x). **2D and 3D differ in `p` by
~4.3x, not in the sign of `A`. `p` is the number a fix must change** — and it is
scoreable at a quarter horizon, 4x cheaper than `t_blow`.

**The filter's damping flips sign.** Against the θ = 0.2 arms at matched `u_0`
(2.120e-04 vs 2.118e-04 and 4.085e-05 vs 4.061e-05, so same starting state):
`R/h` = 15.8 → the filter is **5.86x better** (G 3.52 → 1.76, half the rate
removed); `R/h` = 10.0 → **1.61x worse** (G −0.21 → +0.27, damping turned into
growth). The biharmonic band filter carries its own weak source, which dominates
wherever there is no corrugation to remove. **θ must therefore be
resolution-dependent** — not as tuning, but because the source term has to vanish
with the content it accompanies. It also explains the non-monotone θ sweep.

**Convective scheme: inert.** `upwind` vs `linearUpwind gradU` agree to 4–5
significant figures across the whole 2D ladder (`u_0` to 5 digits, max&#124;U&#124; ≤0.8% at
`N` = 64 and ≤0.06% for `N >= 128`, volume/shape ≤0.01%). Closes the ∇U hypothesis
for the *stationary* droplet only — it stands for translating and oscillating.

**BDF2 vs Euler, matched window** (1179/3333/9428 steps): Δg = +11.1% / +2.9% /
**−3.0%**, sign-flipping, ±3% for `N >= 128`; volume and shape within 1.2%. The
momentum time discretisation is not the amplifier. BDF2 stays the default on
formal grounds (a second-order foot-point trace should not be fed a first-order
velocity) at no measurable cost. *Retracted:* an unmatched comparison of these
same arms made BDF2 look 3.1x worse at `N` = 512 — that was the horizon, since
`gAvg` is an endpoint estimator and the rate decays. **Never compare `gAvg`
across unequal step counts.**

**2D volume error converges at fourth order**: 3.059e-03 / 1.442e-04 / 8.933e-06
/ 4.978e-07 → orders 4.41 / 4.01 / 4.17; shape 1.219e-06 / 1.520e-07 / 5.846e-08
/ 1.296e-08 → 3.00 / 1.38 / 2.17.

### Two process failures to not repeat (2026-08-20)

1. **`squeue` returning nothing is not an empty queue.** Lichtenberg's primary
   controller `mssd0001` was DOWN (both backups UP) and `squeue` returned zero
   rows, which I read as "all drivers finished". They were all running.
   `scontrol ping` distinguishes the two; the filesystem always does — step count
   from `grep -c '^Time = ' log.*` and the log's mtime.
2. **I deleted a live case directory.** A cleanup loop tested completeness as
   "does the arm have its metrics CSV?", but for interFoam that file is written by
   `post_solve` and so exists *only after* the run ends — every in-progress
   interFoam arm classified as dead. `interFoamDroplet2D_00003` was removed at
   90404/106689 steps (~16 h lost; it was minutes from its wall limit anyway).
   The leia studies were untouched because their solver appends to the CSV every
   step. **Liveness comes from log mtime, never from a declared output, and
   destructive cleanup must not run while any driver may be alive.**

### The full-horizon stability gate, and a RETRACTION of the t_blow baseline (2026-08-31)

`config/fullHorizonStability2D`: `{semi-implicit off, increment} x {cellCentred,
projectedFlux}` at N = 128, filters off, run to the FULL horizon t = 0.1 s
(13,334 steps) on four concurrent Lichtenberg jobs (driver 54434376). Every
arm COMPLETED; none took a floating-point exception.

**RETRACTION FIRST. The 0.078 s blow-up time for `cellCentreInverse` at N = 128
quoted in this file does not reproduce on the current code.** The reproduction
control (off + cellCentred) reached t = 0.1 alive, with max|U| = 4.65e-3 m/s.
It is unmistakably unstable -- the fitted rate over the last fifth of the run is
**+118 1/s**, an e-fold every 8.5 ms, accelerating -- so the instability itself
is intact and reproduces qualitatively; extrapolating that rate puts the blow-up
near t ~ 0.146 s. What has moved is the ARRIVAL TIME, by about 1.9x, which is
well outside the 5-38% seed sensitivity this campaign has measured for t_blow.
Until the cause is found, **no result may be compared against the older t_blow
table** (the 0.100/0.078/0.036 and 0.100/0.063/0.033 rows above). Comparisons
WITHIN the new study are unaffected: all four arms ran on one commit, one set of
binaries, one mesh and one dt law, simultaneously.

| arm | max\|U\| t=0 | final max\|U\| | r, last 20% | volume rel err | shape L2 | min\|grad psi\| |
|---|---|---|---|---|---|---|
| off + cellCentred (control) | 6.61e-05 | **4.65e-03** | **+118.3 1/s** | 9.86e-05 | 3.59e-06 | 0.9170 |
| off + projectedFlux | 6.61e-05 | 3.34e-06 | -52.0 1/s | 1.14e-06 | 1.96e-07 | 0.9980 |
| increment + cellCentred | 4.21e-05 | 7.53e-06 | +10.5 1/s | 8.18e-07 | 2.00e-07 | 0.9981 |
| increment + projectedFlux | 4.21e-05 | 4.55e-06 | -45.3 1/s | 1.19e-06 | 1.96e-07 | 0.9980 |

(shape L2 starts at 1.91e-07 and min\|grad psi\| at 0.9981, so the three
non-control arms end the run essentially where they started after 13,334 steps.)

**The result the campaign was after, and it is not the one the plan predicted.**
The semi-implicit capillary force was the whole point of the A->B->C plan; the
arm that wins carries NONE of it. `off + projectedFlux` -- no artificial
viscosity anywhere, no coefficient to tune -- is the best arm in the matrix on
every metric. Tracing the semi-Lagrangian foot point with the discretely
divergence-free face flux instead of the cell-centred extension is what turns
growth into decay. That is a fix with no tuned constant, which is what the
no-filtering rule actually demands.

Two secondary findings, neither load-bearing:
- The increment form's deferred correction does NOT reach round-off at 3 outer
  correctors. Its lagged term norm contracts ~5x per outer pass but still stands
  at 0.07% of the term's own magnitude on the last pass, so the "zero artificial
  dissipation at outer-loop convergence" property the form was designed around
  is not achieved at this loop setting. The loop axis was dropped on an
  equivalence measured with the term OFF, where the loop genuinely is inert;
  with the term ON the loop is what makes that property true or false.
- `spuriousDispPerStepOverH` in `writeDropletMetrics.H` is computed as
  `divUBandL2*hCell*deltaT/max(hCell,VSMALL)` -- `hCell` cancels, so the metric
  is exactly `divUBandL2*deltaT` and has no h-dependence despite its name. It
  carries no information independent of `divUBandL2` and must not be quoted as
  a second diagnostic. NOT yet fixed (fixing it changes that column mid-campaign).

### ANSWERED: the projectedFlux win is the RECONSTRUCT OPERATOR, not solenoidality (2026-08-31)

`config/traceAmplifierDt2D` (driver 54435583, 12 arms, all COMPLETED with exactly
doubling step counts 13,334 / 26,667 / 53,334 / 106,668). Order parameter on the
fixed window [0.02, 0.1] s, `dr = [G_x - G_projectedFlux]/(T - t_ref)`:

| trace | dt | G | r [1/s] | dr [1/s] |
|---|---|---|---|---|
| cellCentred | 7.50e-06 | **+3.120** | +38.99 | **85.85** |
| cellCentred | 3.75e-06 | **+0.880** | +11.00 | 52.75 |
| cellCentred | 1.87e-06 | -1.529 | -19.12 | 20.31 |
| cellCentred | 9.37e-07 | -2.640 | -32.99 | 4.92 |
| projectedFlux | 7.50e-06 -> 9.37e-07 | -3.748 -> -3.033 | -46.85 -> -37.91 | 0 (ref) |
| reconstructedU | 7.50e-06 | -1.664 | -20.80 | **26.05** |
| reconstructedU | 3.75e-06 | -1.331 | -16.64 | 25.10 |
| reconstructedU | 1.87e-06 | -1.697 | -21.21 | 18.22 |
| reconstructedU | 9.37e-07 | -2.333 | -29.16 | 8.75 |

**The hypothesis that solenoidality is the mechanism is FALSIFIED at the step
that matters.** `reconstructedU` -- smoothed, NOT divergence-free -- already
removes 70% of the cellCentred amplifier (85.85 -> 26.05) with no solenoidality
whatsoever. rho = 0.303 at the base step.

The second control (`reconstructedMomentum`) was then found to be a NULL STEP,
and the 4-rank gate established it for free: with `levelSet.velocityExtension.type
= none` -- the default, and what every stationary-droplet study uses -- the
extension is the IDENTITY, so `Uext == U` bitwise and the arm came back
BYTE-IDENTICAL to `reconstructedU`. The split is therefore fully determined and
proved by bit-identity rather than inferred from a rate:

| mechanism | share of the cellCentred amplifier | how established |
|---|---|---|
| **reconstruct operator** | **70%** | dr 85.85 -> 26.05 |
| velocity extension | **0%** | null step, bit-identity |
| solenoidality | **30%** | dr 26.05 -> 0 |

**This is not a violation of the no-filtering rule, and the earlier framing of it
as one was wrong.** `fvc::reconstruct(linearInterpolate(U) & Sf)` carries NO
tunable coefficient: it restricts the traced velocity to the discrete face-flux
space -- the same space in which the pressure projection enforces the divergence
constraint. The rule targets constants that need re-fitting per resolution (the
theta = 0.2 band filter: 5.86x better at R/h = 15.8, 1.61x WORSE at R/h = 10.0).
A parameter-free operator is a discretisation choice. The statement the data
supports is: **advect the interface with a velocity that lives in the space the
pressure projection actually controls.**

Two method notes worth keeping:
- rho is only meaningful where `dr_cc` is large. It reads 0.897 at dt/4 and 1.78
  at dt/8, but `dr_cc -> 0` as dt -> 0 by construction (all traces converge to the
  same physics), so those are ratios of small numbers -- and rho > 1 means
  reconstructedU is WORSE than cellCentred, which no version of the hypothesis
  predicts. Scored at the coarsest step the same data reads 0.303, the opposite
  verdict. The curation script now refuses to label the weak rungs.
- `dr_cellCentred` does NOT scale as dt: ratios per halving are 1.63 / 2.60 /
  4.13 against a predicted 2.00, i.e. the local exponent climbs 0.70 -> 1.38 ->
  2.05. So `r = r0 + c*dt` with constant c does not describe this. The
  pre-registered corollary DID hold: `G_cellCentred` changes sign between dt/2
  and dt/4, so the control stops growing once the step is small enough.
- `projectedFlux`'s own rate drifts -46.85 -> -37.91 across the sweep, so
  subtracting it as "the shared physical damping" is only approximately valid;
  the three traces are converging toward a common intercept but have NOT
  converged (spread 85.8 -> 8.75). Self-validation is partial.

### RUNNING: does it survive refinement, and does it damp the physical mode? (2026-08-31)

Everything above is N = 128, one case, stationary. Two refinement ladders now on
the cluster, each carrying its OWN matched `cellCentred` baseline because the
t_blow retraction means no historical number is a valid reference:

| study | driver | arms |
|---|---|---|
| `projFluxStationary2D` | **54436905** | 8 -- N = 32/64/128/256 x {cellCentred, projectedFlux} |
| `projFluxOscillating2D` | **54436906** | 6 -- N = 32/64/128 x {cellCentred, projectedFlux} |

Stationary asks whether **G stops growing under refinement** or projectedFlux
merely lowers the floor (the "floor improved, the growth survived" outcome
already on record for cellCentreInverse). Oscillating is the **moving-interface
gate** required before promotion, and its discriminator is **period and decay
rate against Lamb**, not max|U|: the reconstruct operator keeps only face-normal
components, so if it damps the physical capillary mode this is the case that
shows it.

Both are NEW configs, not edits: `config/stationaryDroplet2D` carries
`export_slides: true` and would have overwritten the curated paper table.

**The 4-rank gate caught a silent no-op here too.** The oscillating case's
`fvSolution.template` had NO `traceVelocity` entry, so every arm would have run
at the solver default whatever the config said -- a two-arm comparison in which
the arms differ in nothing, completing cleanly and producing a plausible,
meaningless table. It surfaced only because materialization reported
`axes={} -> 1 variations`. Tokens ported; verified afterwards on 4 ranks that the
axis expands to 2, the arms differ, and the cellCentred arm is BYTE-IDENTICAL to
the pre-change run.

### DECIDED: hanging nodes do not break the balanced force -- the constant-curvature gate (2026-09-04)

The objection `stationaryDroplet3Dwide` raised against octree refinement (w = 1/2 broken
at 2:1 transition faces, so the potential-form identity and the exact absorption of a
uniform kappa no longer hold) was put to the measurement it asked for:
`constantCurvatureSurfaceTension` with kappa = 2/R = 2000 on the refined N_fine = 60
meshes (interface band 51 640 cells / 1 688 transition polyhedra; ball control 48 784)
and on the uniform N = 60 mesh (216 000), 921 steps to t = 0.01, np 4 (+ np 1 for the
band). Read out with `make_refined_equivalence_table.py` (`max_t` rows and t = T):

| arm | ranks | max_t mean\|u\| | max_t L2\|u\| | mean\|u\|(T) | L2\|u\|(T) | Laplace jump |
|---|---|---|---|---|---|---|
| refined, interface band | 4 | 3.1e-10 | 3.8e-10 | 2.2e-11 | 1.3e-10 | 145.470 |
| refined, ball control | 4 | 3.5e-10 | 4.0e-10 | 2.3e-11 | 1.8e-10 | 145.470 |
| refined, interface band | 1 | 4.6e-10 | 5.3e-10 | 2.0e-11 | 1.4e-10 | 145.470 |
| uniform N = 60 | 4 | 7.2e-10 | 8.2e-10 | 3.7e-12 | 6.0e-12 | 145.470 |

Same Laplace jump to the digit (exact 145.48 Pa, -6.9e-5 relative) on refined and
uniform meshes; the spurious velocity is at the pressure solver's round-off floor in
every arm -- the refined PEAKS are below the uniform peak, the refined ENDPOINTS
(1.3-1.8e-10 m/s) are above the uniform's decayed 6e-12 -- all five orders below the
parasitic currents the real curvature produces on these meshes (~1e-5 m/s). The
pre-registered falsification (refined > 1e-9 while uniform at round-off) did NOT occur.
**I mis-set the pass line**: 1e-12 at every step is below the solver's floor and no arm
reaches it, uniform included; the decision rests on refined-vs-uniform, which was the
falsifiable half. Volume, shape and kErrL2Band agree to 1.2 % (the shape difference is the
initial discretisation of the sphere on two meshes). Consequence: the hex route proceeds
to the production-force ladder (G3/G4); the octree rejection in
`config/stationaryDroplet3Dwide.yaml` and in section 4 below is AMENDED by this block --
equal cost was its other argument, and at 4.2x fewer cells that one is gone too.

**G1 on this gate is blind by construction** (every dynamic column is round-off, so np 1
vs np 4 differ in reduction order only; the Laplace jump and the geometric metrics agree).
The decomposition test with the PRODUCTION force ran on the laptop:
`stationaryDroplet3DrefinedGate4` (np 4) vs `stationaryDroplet3DrefinedGate1` (np 1),
same refined mesh, 921 steps each, both COMPLETED. **Not the 1e-10 I pre-registered**:
at t = 0.01 the two agree to 1.7e-4 (mean|u'|, 2.838e-6 m/s), 5.8e-5 (L2|u'|, 1.172e-5),
3.6e-4 (volume error 2.167e-6), 7.9e-4 (shape 5.50e-7 m), 1.6e-8 (Laplace jump
145.628 Pa), 1.9e-4 (kErrL2Band) relative, and to four digits in the maxima over time
(1.657e-5 / 5.655e-5 m/s). That tolerance was unattainable by construction -- the
pressure solve converges to a RELATIVE tolerance and GAMG's agglomeration depends on the
decomposition -- and this repository has already measured a 30x tighter pressure solve to
move exactly these metrics by 2.4e-4 relative (CLAUDE.md, cancellation-dominated
problem). So 1e-4 is the solver's decomposition dependence, PROBABLY; the yardstick that
turns that into a verdict is the same np 1 / np 4 pair on the UNIFORM N = 60 mesh, running
now to t = 0.003 (`stationaryDroplet3DuniformGate4/Gate1`): PASS = the uniform pair's
relative differences are of the same order as the refined pair's at t = 0.003; a refined
pair 10x or more apart is a defect at the transition polyhedra. Second mis-set threshold
of the day, same cause: I wrote round-off-level lines for quantities the linear solver
limits at its tolerance.

**DECIDED (uniform yardstick landed, 276 steps to t = 0.003, both pairs read at the same
instant).** Relative np 1 / np 4 difference, uniform vs refined: mean|u'| 2.5e-6 vs
1.3e-5 (refined 5.4x), L2|u'| 2.6e-5 vs 2.3e-5 (0.86x), volume 9.3e-5 vs 8.1e-5 (0.87x),
shape 1.2e-2 vs 3.0e-4 (refined 40x SMALLER), Laplace jump 6e-9 vs 1.6e-8 (2.6x),
kErrL2Band 1.6e-3 vs 4.2e-3 (2.6x), A2hL2Band 2.6e-7 vs 1.7e-7 (0.66x); maxima over time
identical to four digits in both. Same order everywhere, nothing near the 10x line, one
metric better by 40x: the 1e-4 is the linear solver's decomposition dependence, present
identically on the hanging-node-free mesh, and the transition polyhedra add nothing
detectable. G1 PASSED on the refined mesh with the production force. (Aside worth
keeping: the UNIFORM pair's 1.2 % shape difference is the metric's own decomposition
sensitivity -- zeroSetRadialL2 is crossing-count weighted -- not the flow's.)

### DECIDED: static refinement around the interface is equivalent to the uniform mesh at matched h (2026-09-04, evening)

The production-force ladder is complete, four rungs, refined vs uniform at matched fine
spacing, capillary dt and step count on the 6R box (`stationaryDroplet3Drefined` vs
`stationaryDroplet3Duniform` + `uniform120`; `make_refined_equivalence_table.py`):

| N_fine (R/h) | cells refined / uniform | steps | peak L1 / L2 | L1 / L2 at T | volume | shape | Laplace jump | kErrL2Band | A2h | core-h refined / uniform |
|---|---|---|---|---|---|---|---|---|---|---|
| 60 (10) | 51 640 / 216 000 | 2302 | -0.18 % / -0.01 % | +3.9 % / +0.13 % | -0.24 % | +0.91 % | +1e-4 | -0.13 % | 0 | 1.2 / 4.1 (3.4x) |
| 76 (12.7) | 91 944 / 438 976 | 3281 | -0.20 % / -0.02 % | +3.8 % / +0.33 % | -0.37 % | -0.37 % | -1e-4 | +0.15 % | 0 | 2.7 / 10.6 (4.0x) |
| 96 (16) | 169 000 / 884 736 | 4659 | -0.17 % / -0.02 % | -2.4 % / -0.21 % | -0.11 % | +0.93 % | +1e-4 | -0.36 % | 0 | 7.0 / 25.1 (3.6x) |
| 120 (20) | 289 808 / 1 728 000 | 6511 | -0.20 % / -0.08 % | -0.79 % / -0.54 % | +1.7 % | +0.13 % | 0 | +0.11 % | 0 | 14.1 / 97.3 (6.9x) |
| 120, two levels | 125 448 / 1 728 000 | 6511 | -0.4 % / -0.09 % | -0.9 % / -0.6 % | +1.8 % | +0.65 % | +2e-4 | -0.6 % | 0 | 7.3 / 97.3 (**13.4x**) |
| 120, ball control (vs the band arm) | 296 752 / 289 808 | 6511 | +0.04 % / +0.02 % | +0.61 % / +0.43 % | -2.0 % | -0.03 % | +6e-5 | -0.16 % | 0 | 17.7 / 14.1 |

Pre-registered tolerances (10 % velocity L1/L2, 5 % volume/shape/kappa/A2h, 1 % Laplace jump)
met at every rung. Fitted orders at t = T over the four rungs, refined vs uniform
(`refined_convergence_orders.tex`): shape **2.08 / 2.08** (R 1.000), Laplace jump 2.30 / 2.30
(0.998), kErrL2Band 1.80 / 1.80 (0.999), A2hL2Band 1.99 / 1.99 (1.000), volume 2.45 / 2.48
(R 0.76, non-monotone), parasitic velocity at T **-1.03 / -1.12 (L1), -0.79 / -0.80 (L2)** --
never more than 0.09 apart (pre-registered +-0.3). The negative velocity order is the
uniform ladder's own: the end-of-run currents grow with refinement (the campaign's open
defect), and the refined mesh reproduces it as faithfully as the convergent metrics; the PEAK
currents converge at 2.2 (L1) / 2.15 (L2) on both meshes. The two-level control matches the
one-level N = 120 arm to 0.2 % (peaks) and <= 0.8 % (T) at half its cost. **The ball control
LANDED** (whole droplet interior fine, 296 752 cells, 6511 steps): against the interface-band
arm, peaks +0.04 % (L1) / +0.02 % (L2); at T L1 +0.61 %, L2 +0.43 %, shape -0.03 %, Laplace
jump +6e-5, kErrL2Band -0.16 %, A2hL2Band 5e-7; volume error -2.0 % at T and +5.7 % at T/2 --
the one nominal tolerance excursion of the campaign, on a value of 4.6e-8 (an absolute
difference of 3e-9), stated as such. The INNER transition, six fine layers inside the
interface, is as inert as the outer one. **The octree rejection of `stationaryDroplet3Dwide`
is retracted in full**: its hanging-node argument fell to the constant-curvature gate, its
equal-cost argument to 3.4-13.4x.

Where the CPU went: refined ladder 25 core-h + two-level 7 core-h against 137 core-h for the
uniform twins, on the same commit (`b72c7ef` stamps; drivers on disk `24223a2`, identical for
hex).

**P2 -- the POLYHEDRAL refined mesh is equivalent to its uniform twin too** (cluster, np 8 vs
np 16, N_CELLS 84 both, 3813 matched steps to t = 0.025; `polyDroplet3Drefined_r13p8` vs
`polyDroplet3D_r13p8`, interface cells 7.937e-5 in both, 150 362 vs 572 039 cells): peaks
-0.07 % (L1) / -0.014 % (L2); at T L1|u'| -0.09 % (7.485e-6 vs 7.491e-6), L2|u'| -0.014 %
(3.147e-5 vs 3.148e-5), volume +0.14 %, shape -0.50 %, Laplace jump -2e-4, kErrL2Band
+0.74 %, A2hL2Band -0.13 %; core-hours 6.4 vs 17.7 (**2.7x**; the poly ratio is smaller
than hex because cfMesh grades ~2x wider than asked, 11.8 fine layers for 6, and because
its 'uniform' twin already carries a half-size boundary layer). Same octree level at the
interface, same dt, same steps, same answer -- the graded cfMesh mesh is one more mesh to
the solver.

### RUNNING: static local refinement around the interface (2026-09-04)

**Why.** R/h >= 10 on a uniform 3D mesh costs 216k (hex, N = 60) to 3.6M (poly,
R/h = 25.6) cells for a droplet that occupies 0.1 % of the box. The method touches the
interface only in a band: the phase indicator fills `0 < alpha < 1` cells (layer 1),
the capillary force acts on their faces (layer 2), each face curvature comes from a CPC
fit reading one cell-point-cell ring (layer 3), one semi-Lagrangian step and the
explicit viscous transpose term read one more (layer 4). **Four complete fine layers
each side is the stencil minimum; `REFINE_BAND_CELLS 6` is the margin.**

**Mechanism -- pre-processing only, solver untouched** (commit `ac77c4a`). Per pass:
`0/ := 0.org` -> `leiaSetFields` -> `topoSet` (seed = cells with `0 < alpha < 1`,
i.e. the `snGrad(alpha)` support, plus face dilations) -> `refineHexMesh refineCells
-overwrite` (hexRef8; `cellLevel`/`pointLevel` PERSIST, so 2:1 holds across passes --
OpenFOAM's plain `refineMesh` does not persist them and is never used). After the last
pass `0/ := 0.org` -> `leiaSetFields` on the FINAL mesh: **nothing mapped survives**
(a mapped alpha is a smeared alpha; verified `U`/`p_rgh` cmp-identical to `0.org`,
`leiaSetFields` idempotent on the final mesh). Poly: cfMesh has no in-place refiner and
v2512's only one (hexRef8) is hex-only, so `leiaRefinePolyMesh.py` re-meshes with the
psi = 0 iso-surface (STL) as a `surfaceMeshRefinement` surface -- not yet exercised.

**MEASURED, and it corrected the plan.** Face dilation is Manhattan growth: at N = 60,
3 / 4 / 5 dilations leave **4.6 / 5.8 / 7.0** complete fine layers at the worst point
(the sphere's diagonals), not the 6 / 8 / 10 an axis-aligned count predicts. The driver
therefore adds dilations until the psi it already has on the current mesh proves
`2|psi|/h - 1 >= REFINE_BAND_CELLS` for every unselected cell; psi verifies the width,
the criterion stays the alpha seed. Interface band at N_fine = 60: 5 dilations,
**51 640 cells against 216 000 uniform (4.2x)**, 6.97 layers, 1 688 transition
polyhedra, max non-orthogonality 25.2 deg. Ball control (whole interior fine): 3
dilations, 48 784 cells, 7.19 layers.

**Gates passed (laptop).** G-1 render: five re-rendered studies differ only in two
blockMeshDict comment lines, the new `curvature` entry (3D case) and the new tokens in
`case_params.json`. G-1 run: uniform N = 30, 65 steps, HEAD vs new templates --
**cmp-IDENTICAL** solver CSV. G0: both `refinedWB` arms PASS the band check, `N_CELLS`
pin exact (the capillary dt handle MUST be the fine spacing; the check fails otherwise).

**Running now.** The hanging-node question that `stationaryDroplet3Dwide` raised
(w = 1/2 broken at transition faces) is answered by the constant-curvature well-balanced
gate: `constantCurvatureSurfaceTension` with kappa = 2/R = 2000 on the refined mesh
(interface band, ball control), its serial twin (np 1 vs np 4) and the uniform N = 60
control. Pre-registered: refined arms at the uniform arm's round-off floor -> the
objection is answered; > 1e-9 m/s while uniform is at round-off -> it stands, stop hex,
go poly. Refined arms LANDED (laptop, np 4, 921 steps each): interface band max over
time mean|U'| 3.1e-10, L2 3.8e-10 m/s; ball control 3.5e-10 / 4.0e-10; Laplace jump
145.470 Pa against the exact 145.48. Round-off scale, above the pre-registered 1e-12 --
the uniform control's floor decides whether that is the pressure solver's floor or the
mesh. Laptop chain: `refinedWB` -> `refinedWBserial` -> `uniformWB` (profiles/local8).
**GC PASSED**: the same `refinedWB` ran as a `profiles/slurm` study (orchestrator
54477820, solves 54477827/28 in `.my_jobs`): the driver built both meshes in the serial
`case_pre` job with exactly the laptop's statistics, and the cluster solver CSVs are
cmp-IDENTICAL to the laptop's -- every one of 66 columns at every one of 921 steps
(`workflow/scripts/compare_metrics_csv.py`).

**P0 (polyhedral driver) smoke, laptop, `polySmoke3D` box at maxCellSize 1.5e-4.** The
loop runs end to end: iso-surface STL (4846 facets) from the coarse psi, cfMesh
`surfaceMeshRefinement` around it, re-initialised fields, band check PASS. Two things
MEASURED that the plan had assumed: (1) a `cellSize` request of half the base gave cells
TWO octree levels finer (2.98e-5 for 7.5e-5 asked) and 6x the cells -- cfMesh rounds a
size to its octree -- so the driver now requests whole levels
(`additionalRefinementLevels`, the meaning of REFINE_LEVELS): 190 243 -> 337 907 cells
(1.78x), interface cells at 5.95e-5 = one level below the 1.04e-4 base; (2) cfMesh
grades beyond the requested thickness: 11.8 complete fine layers for 6 asked. The size
profile vs distance (`sizeProfileOverHfine` in refinedBand.csv) is the honest picture
on polyhedra, where one octree level's dual cells scatter in size: median size in fine
cells, by distance from the interface in fine cells, `0-18: 1.00 | 18-24: 1.56 |
24-48: 2.0 | 48-72: 1.03` -- fine out to 18 for 7.6 requested, the base level beyond,
and fine AGAIN at the box edges and corners: cfMesh's feature refinement of the domain
boundary, present in every pMesh mesh including the uniform rungs (hex, for comparison:
`0-9: 1.00 | 9+: 2.00`, exactly the requested band). N_CELLS for a polyRefined study is
pinned from the built mesh (`N_CELLS_suggested`), as for the uniform rungs.

**P0 on the real box LANDED, and it CORRECTS the polyhedral ladder's quoted resolution.**
`polyDroplet3Drefined_r13p8` (maxCellSize 2.0e-4, one level): 88 929 -> 150 362 cells,
3.8x fewer than the twin's 572 039, interface cells at 7.937e-5 m, 5.9 complete fine
layers, `N_CELLS_suggested` 76 -- the band check failed the mesh rule on the config's 84,
as designed. The same tool on the uniform twin `polyDroplet3D_r13p8` finds ITS interface
cells at 7.937005e-5: IDENTICAL to seven digits (same octree level, same root cube). The
twin's N_CELLS 84 came from h_eff = (V/N)^(1/3) = 7.228e-5, an average pulled down by
cfMesh's boundary refinement -- its size profile reads `0-36: 1.00 | 36-72: 0.51-0.55`,
i.e. the polyhedral "uniform" meshes carry a half-size boundary layer. **Measured on all
three rungs, the interface cell size is EXACTLY 2^(-1/3) x maxCellSize** (the dual cell
holds half an octree box): 7.937e-5 / 5.556e-5 / 3.9685e-5 m, i.e. **R/h = 12.6 / 18.0 /
25.2 at the interface, not the 13.84 / 18.91 / 25.6 quoted from the average**; the h ratios
and hence the fitted orders are unchanged, the N_CELLS pins 84/114/156 (interface-honest
76/108/151) make the capillary dt 10 / 5.3 / 3.1 % conservative. Rung headers amended; the
rungs are kept as run. For a like-for-like P2 the refined arm runs at the twin's N_CELLS 84
(equal dt, equal 3813 steps) and DECLARES the deviation with the new inert token
`REFINE_ALLOW_PIN_MISMATCH` (the check still reports it). P1, the 4-rank smoke of the
graded polyhedral mesh (`polyDroplet3Drefined_r13p8_smoke4`, 458 steps), is running on the
laptop; the full study goes to the cluster on a PASS. **Its first attempt was a LAUNCH
FAILURE of my own making, not a result**: I had put `LD_PRELOAD=libjemalloc` (cfMesh's
glibc-2.39 workaround) in the study-global preamble, and the MPI solver segfaulted at
startup -- empty log, rc 139 -- exactly the trap CLAUDE.md records; the post-solve step
recorded it as "diverged". Voided; the second attempt lost its quotes in snakemake's
`--config` parsing (mesh rule failed before running anything); voided. Preload now a bare
path scoped to pMesh (`LEIA_PMESH_PRELOAD`). **P1 PASSED (third attempt, 458 steps, np 4):**
against the uniform twin at t = 0.003, mean|u'| 7.593e-6 vs 7.598e-6 (-0.07 %), L2|u'|
2.420e-5 vs 2.421e-5 (-0.02 %), volume +0.008 %, shape +0.30 %, Laplace jump +1.2e-8,
kErrL2Band +1.2 %, A2hL2Band +0.10 %, maxima over time within 0.09 % / 0.05 %. The full
study `polyDroplet3Drefined_r13p8` (np 8, 3813 steps, twin-matched N_CELLS 84) is
submitted to the cluster (orchestrator 54477977) -- **P2 PASSED, see the DECIDED block above.**

**First production-force pair LANDED (cluster, N_fine = 60, refined np 8 vs uniform np 32,
2302 steps each, t = 0.025).** Read with `make_refined_equivalence_table.py`:

| metric | t | refined | uniform | rel. diff | pre-registered |
|---|---|---|---|---|---|
| max_t mean\|u'\| | -- | 1.657e-5 | 1.660e-5 | -0.18 % | 10 % |
| max_t L2\|u'\| | -- | 5.655e-5 | 5.656e-5 | -0.013 % | 10 % |
| mean\|u'\| | 0.0125 / 0.025 | 9.10e-7 / 2.59e-7 | 9.10e-7 / 2.49e-7 | +0.011 % / +3.9 % | 10 % |
| L2\|u'\| | 0.0125 / 0.025 | 4.626e-6 / 1.155e-6 | 4.626e-6 / 1.154e-6 | -0.013 % / +0.13 % | 10 % |
| volume error | 0.0125 / 0.025 | 2.438e-6 / 6.19e-7 | 2.438e-6 / 6.21e-7 | +0.012 % / -0.24 % | 5 % |
| shape (zeroSetRadialL2, m) | 0.0125 / 0.025 | 5.45e-7 / 5.47e-7 | 5.41e-7 / 5.42e-7 | +0.81 % / +0.91 % | 5 % |
| Laplace jump rel. error | 0.025 | 1.010e-3 | 1.010e-3 | +1.4e-4 | 1 % |
| kErrL2Band | 0.025 | 2.200 | 2.203 | -0.13 % | 5 % |
| A2hL2Band | 0.025 | 8.073e-7 | 8.073e-7 | ~1e-6 | 5 % |
| core-hours | -- | 1.22 | 4.12 | 3.4x cheaper | recorded |

Every metric of the vector inside its tolerance; the two meshes are equivalent to the
level at which two DECOMPOSITIONS of the same mesh differ (1e-4, see G1 above -- refined
at np 8 against uniform at np 32 sits at exactly that level).

**N_fine = 76 pair LANDED (3281 matched steps): the same picture.** Maxima over time within
0.20 % (L1) and 0.019 % (L2); at t = 0.025 L1|u'| +3.8 %, L2|u'| +0.33 %, volume -0.37 %,
shape -0.37 %, Laplace jump -8.7e-5, kErrL2Band +0.15 %, A2hL2Band 2e-6; core-hours 2.66
vs 10.62 (4.0x cheaper; 91 944 vs 438 976 cells). The one metric that moves at T in both
rungs, L1|u'| by +3.8-3.9 %, is 2.2e-7 m/s against a peak of 1e-5 -- the decayed tail.

**N_fine = 96 pair LANDED (4659 matched steps): the same picture, and three rungs now fit.**
Maxima within 0.17 % (L1) and 0.024 % (L2); at t = 0.025 L1|u'| -2.4 %, L2|u'| -0.21 %,
volume -0.11 %, shape +0.93 %, Laplace jump +1.2e-4, kErrL2Band -0.36 %, A2h 4e-8;
core-hours 6.95 vs 25.09 (3.6x; 169 000 vs 884 736 cells). Provisional three-point orders
at t = 0.025, refined vs uniform: shape **2.05 vs 2.05** (R 0.9995 / 0.9999), Laplace jump
2.37 vs 2.37, kErrL2Band 1.75 vs 1.75, A2hL2Band 1.99 vs 1.99, volume 0.36 vs 0.36 (R 0.20,
non-monotone on both), and the parasitic velocity **-1.68 vs -1.81 (L1), -1.46 vs -1.47
(L2)** -- NEGATIVE on both meshes: at t = 0.025 the currents grow with refinement on the
uniform hex ladder too (the campaign's open defect), and the refined mesh reproduces it
order for order.

**uniform120 LANDED (1 728 000 cells, np 64, 6511 steps, 97.3 core-hours) and the TWO-LEVEL
control (30 -> 60 -> 120, 125 448 cells, 7.25 core-hours) reproduces it:** peaks within
0.38 % (L1) / 0.09 % (L2); at t = 0.025 L1|u'| -0.93 %, L2|u'| -0.62 %, volume +1.8 % (of
7.4e-8), shape +0.65 %, Laplace jump +2.4e-4, kErrL2Band -0.58 %, A2hL2Band 6e-6 --
**13.4x fewer core-hours** at R/h_fine = 20. The one-level N = 120 arm, the ball control,
r25p6 and the poly P2 study are still running; final orders when the one-level arm lands.

**Then (in order) -- SUBMITTED 2026-09-04 evening after the gate above, orchestrator ids
in `.my_jobs`.** G3/G4 on the cluster: `stationaryDroplet3Drefined` (fine N =
60/76/96/120, one level), controls `refinedL2` (two levels at 120) and `refinedBall`,
uniform twins `stationaryDroplet3Duniform` (60/76/96, RE-RUN on the current code -- the
wide ladder was filtered and predates alg_lin) and `uniform120` (1.73M cells, ~90
core-h, exactness over CPU hours). Pre-registered tolerances in the config headers:
volume, shape, kErrL2Band, A2hL2Band within 5 %, pLaplace within 1 %, L1/L2 of |U|
within 10 % with the same trend; orders within +-0.3 of the uniform ladder's. Then
P0-P2 for `polyDroplet3Drefined_r13p8`. Curation:
`make_refined_mesh_table.py`, `make_refined_equivalence_table.py`,
`make_refined_mesh_fig.py`.

**Polyhedral uniform ladder (the study this refinement work is for).** `polyDroplet3D_r13p8`
(572k cells, N_CELLS 84) COMPLETED its 3813 steps to t = 0.025 without blow-up:
mean|U'| 7.5e-6, L2|U'| 3.1e-5 m/s, volume error 2.6e-6, shape (zeroSetRadialL2)
4.9e-7 m = R/2060, Laplace jump 145.546 Pa against the exact 145.48 (+0.045 %),
kErrL2Band 1.68 of 2000 (0.08 %), min|grad psi| 0.997.

**`r18p9` LANDED (6028 steps to t = 0.025, no blow-up) -- and the finer polyhedral rung is
WORSE in velocity and curvature while shape converges.** At the interface these rungs are
R/h = 12.6 and 18.0 (measured, above). At t = 0.025: mean|u'| 7.5e-6 -> 3.5e-5 m/s
(4.7x larger), L2|u'| 3.1e-5 -> 1.18e-4 (3.7x), kErrL2Band 1.68 -> 4.0 (2.4x), volume
error 2.6e-6 -> 3.4e-6; shape 4.85e-7 -> 2.46e-7 (order 1.9) and A2hL2Band 4.6e-7 ->
2.3e-7 (order 2.0) DO converge; Laplace jump 145.55 -> 145.53, min|grad psi| 0.997 ->
0.998. The time series says why: on r13p8 L2|u'| sits at 2.0-2.6e-5 for the whole run and
its L1 peaks (8.7e-6 at t = 0.02) then decays; on r18p9 both norms fall to a minimum near
t = 0.005 (L2 9.6e-6) and then GROW exponentially to the end -- e-folding rate of L2|u'|
over t = 0.0125-0.025: **29 1/s at R/h = 12.6, 124 1/s at R/h = 18.0** -- with kErrL2Band
climbing 0.67 -> 4.0 alongside. This is the campaign's open defect (section 4: the hex
ladders' growth rate rising 40 -> 52 -> 91 1/s under refinement, 'the 3D instability under
refinement'), now measured on polyhedra with the production chain and no filter.

**`r25p6` LANDED (2026-09-05, 9650 steps to t = 0.025, no blow-up) -- the prediction of a
faster growth was WRONG in its detail: the finest rung grows, but less than the middle one.**
The uniform polyhedral ladder at t = 0.025, h = the measured interface cell size:

| rung | R/h | steps | peak L1 / L2 | L1 / L2 (T) | volume | shape (m) | Laplace jump rel. | kErrL2Band | A2hL2Band | min\|grad psi\| |
|---|---|---|---|---|---|---|---|---|---|---|
| r13p8 | 12.6 | 3813 | 9.1e-6 / 3.1e-5 | 7.5e-6 / 3.1e-5 | 2.6e-6 | 4.85e-7 | 4.6e-4 | 1.68 | 4.64e-7 | 0.997 |
| r18p9 | 18.0 | 6028 | 3.5e-5 / 1.18e-4 | 3.5e-5 / 1.18e-4 | 3.4e-6 | 2.46e-7 | 3.6e-4 | 4.01 | 2.33e-7 | 0.998 |
| r25p6 | 25.2 | 9650 | 1.7e-5 / 5.9e-5 | 1.1e-5 / 4.4e-5 | 2.1e-6 | 1.72e-7 | 1.5e-4 | 2.42 | 1.19e-7 | 0.999 |

Equal-time L2|u'| (kErrL2Band in brackets), r13p8 | r18p9 | r25p6: t = 0.005: 2.2e-5 (1.35) |
9.6e-6 (0.79) | 4.3e-6 (0.39); t = 0.010: 2.1e-5 (1.34) | 1.7e-5 (1.05) | 1.1e-5 (0.43);
t = 0.015: 2.4e-5 (1.38) | 3.5e-5 (1.47) | 2.2e-5 (0.53); t = 0.020: 2.9e-5 (1.52) | 6.8e-5
(2.29) | 3.6e-5 (1.06); t = 0.025: 3.1e-5 (1.68) | 1.18e-4 (4.01) | 4.4e-5 (2.42). L2|u'|
e-folding rate over t = 0.0125-0.025: **29 / 124 / 82 1/s**; over r25p6's last 5 ms before
t = 0.0217 it was 209 1/s, and its L1 then PEAKED (1.7e-5) and fell to 1.1e-5 at T -- the
growth is not monotone in time either. Three-point orders at T against the interface h:
shape **+1.50** (R 0.987), A2hL2Band **+1.97** (R 1.000), Laplace jump ~1.6, volume +0.33
(R 0.44), min|grad psi| improving; the parasitic velocity **-0.61 / -0.53** (R -0.26, not a
power law: the middle rung is the worst) and kErrL2Band -0.54. So on polyhedra, as on hex:
everything geometric converges at 1.5-2, the Laplace jump converges, and the parasitic
current at a fixed physical time does not, because a resolution-driven growth sets in after
an initial decay, at a rate that is not even monotone in h (29 -> 124 -> 82). Every rung sits
far below blow-up (|u'| <= 1e-4 m/s at t = 0.025). Compare rungs at EQUAL time only. The
campaign's open defect stands, now with three polyhedral points and the growth-rate line.

### RUNNING: Popinet's translating droplet in 3D on polyhedral meshes (2026-09-05)

The 2D reproduction (`popinet2D_La12000_N64/128/256`, anchored to Popinet's 5 % at
R/h = 12.8) is taken to three dimensions on cfMesh polyhedra: `cases/popinetTranslating3D`
(2 x 1 x 1 box, D = 0.4, U = 1, equal densities and viscosities, La = 12000, We = 0.4, T = D/U
= 0.4; STL with named solids so the mesh has exactly `inlet`/`outlet`/`walls`), configs
`popinet3D_La12000_poly_r12p8/r19p2/r25p6` (R/h at the INTERFACE, N_CELLS pinned 64/96/128 via
the measured dual factor 2^(-1/3); ~0.7M / 2.4M / 5.6M cells; ~9 / 56 / 205 core-hours
expected). Pre-registered read-out: max over time of L1 and L2 of |u - U0|/U0 (Popinet's
convention), volume, shape, Laplace jump, kErrL2Band at T; compare rungs at equal time; a
rung that grows to blow-up is a result.

**The 4-rank smoke (`popinet3D_La12000_poly_smoke4`) BLEW UP at step 3, and the ladder is
NOT submitted.** The mesh is right (658 683 polyhedra, patches exactly inlet/outlet/walls,
interface cells 1.5624e-2 -> N_CELLS 64 exact to 0.01 %, checkMesh OK). Steps 1-2 are
healthy (continuity 1e-14, Courant 0.11); at step 3, in the FIRST outer iteration and
before any velocity solve, the phase volume jumps +5 % (0.01665 -> 0.01751) -- the
level-set transport moved the interface ~12x the physical U dt in one SL update -- then
the momentum residual is 1, the capillary force from the corrupted alpha/kappa drives
|u| to 3e4 m/s, Courant 3417, FPE at step 8. Not a launch artefact (preload scoped, log
complete). Two controls, both on four ranks, 78 steps:
- `popinet3D_La12000_hex_smoke4` -- the SAME 3D case on the hexahedral twin (524 288
  cells): COMPLETED, phase volume constant to 1e-8, L1|u-U0|/U0 7.3e-5, L2 5.4e-4,
  Laplace jump 10.044 (exact 10), kErrL2Band 0.71. The 3D translating setup is sound.
- `popinet3D_La12000_poly_smoke4_ccTrace` -- the polyhedral case with the cell-centred
  trace velocity: blew up identically (volume 0.0167 -> 0.0294 -> 0.21). The trace velocity
  is exonerated; the defect is polyhedra + two-phase flow at O(1) velocity (the kinematic
  polyhedral tests and the stationary polyhedral droplet, both healthy, never exercised
  that combination: one has no flow coupling, the other |u| ~ 1e-5).
A per-step field dump with three outer correctors shows only the aftermath (368k cells with
|dpsi| >> U dt, worst |dpsi| ~ 5 at cells 0.01-0.03 from the SIDE WALLS at the droplet's
streamwise station). Running now: the same dump with ONE outer corrector (localises the
first corruption) and the case with `SL_FIT householderQR` (the reconstruction's own
warning names near-degenerate stencils on the near-wall polyhedra; a normal-equations
quadratic fit can return huge coefficients there while passing the rank check).

**ROOT CAUSE FOUND (2026-09-05, morning): ill-conditioned quadratic stencils on cfMesh's
boundary-layer size-transition polyhedra.** Chain of measurements, each one run:
- QR fit: blows up IDENTICALLY (step-3 phase volume 0.017512193 vs 0.017512208) -> the
  fit's conditioning-in-arithmetic is not it. One outer corrector: same +5 % from a single
  SL update. ONE rank: identical (96 / 16 039 / 20 770 bad cells at t1/t2/t3) -> not a
  decomposition defect. The far-field re-extension belongs to another reconstruction class
  and never runs here.
- Against the exact translated signed distance: t0 exact everywhere (1e-8); after ONE step
  every interior cell is within U dt but 96 cells are wrong by up to 1.4 h -- ALL of them
  cfMesh boundary-layer cells (size 6.0e-3 = one octree level below the 1.56e-2 interior)
  in the OUTERMOST layer where they meet the interior, 0.024 from a wall, at arbitrary
  streamwise positions; 1 of 98 touches a processor patch. The error then multiplies ~15x
  per step through the stencils (2.2e-2 -> 0.36 -> 3.9), crosses zero in the boundary
  layer, the phase indicator paints a spurious interface along the WALLS (that is the +5 %
  phase volume -- the droplet is a bystander), and the capillary force on it blows the flow
  up.
- Offline replication from the mesh files: the offenders have **10 point-neighbours for the
  9-coefficient quadratic** (healthy interior cells 14-16), weighted normal matrices with
  condition numbers **3e7-6e12** (healthy ~1e2), quadratic coefficients **3e2-3e8**
  (healthy <= 1.5) while the fitted gradient is right to three digits. Such a fit is exact
  at d = 0 and wrong by coefficient x (U dt)^2 at the foot: 1e8 x 1e-20 = nothing on the
  stationary droplet (|u| ~ 1e-5), 7.5e3 x 6.5e-8 = 5e-4 per step at U = 1 offline, and
  worse in the code's own stencil. The kinematic polyhedral gates never saw it because
  their velocity vanishes on the walls, exactly where these cells live. The degeneracy test
  (Cholesky pivot <= 1e-15 ABSOLUTE, on entries of order h^4 ~ 6e-8) cannot see a
  condition number of 1e12; it caught 1 cell of 660 000.

**FIX (library, `uncachedQuadraticWeightedLeastSquaresReconstruction::build`, this
morning):** the quadratic fit's admissibility is decided ONCE per mesh from geometry
alone -- assemble the weighted normal matrix from stencil positions, Jacobi-scale it to
unit diagonal, take its smallest Cholesky pivot (~ 1/sqrt(condition)); below
`quadraticPivotTol` (default 1e-2 -- in the measured gap between the pathological ~1e-3 and
the healthy >= 2.5e-2 stencils) the cell uses the LINEAR
fit, whose coefficients are the first three of the same buffer (every consumer already
honours the per-cell coefficient count). A rank decision, not a filter, no shape or mesh
assumed; `quadraticPivotTol 0` reproduces the former behaviour exactly (the control arm),
`writeFitOrder true` writes the per-cell order as `slFitOrder`. Tokens
`SL_QUAD_PIVOT_TOL` / `SL_WRITE_FIT_ORDER` (default.parameter; entries in the two 3D
templates). This is a change to the LIBRARY, not to the refinement work: a defect of the
polyhedral reconstruction that any translating polyhedral case would hit.

**Gates for the fix (running):** hex bit-identity (`stationaryDroplet3DbitIdentity`, 65
steps, cmp against the pre-fix CSV -- the scaled pivots on hex stencils are ~0.1, so the
fallback must never trigger there), the polyhedral 4-step dump (phase volume constant,
boundary-layer errors ~1e-4, `slFitOrder` counting the fallback cells and where), the
polyhedral 78-step smoke, and the uniform polyhedral stationary smoke `polySmoke3D` against
its committed export (the boundary-layer garbage was 1e-12 there; the result must be the
same to round-off, else the polyhedral rungs are re-run). The Popinet 3D ladder is
submitted only after all four.

**Census of the fallback cells (`slFitOrder`, one-step serial runs on the fixed code):**
- hexRefined N_fine = 60 (51 640 cells, 1 688 hanging-node polyhedra): **0** fallback cells;
  the smallest scaled pivot over the whole mesh is 0.64. Hanging-node hex transitions are
  well-conditioned; the hex ladder is untouched by the fix.
- polyRefined r13p8 (150 362 cells): **3 555 fallback cells (2.4 %), every one in cfMesh's
  wall boundary layer** (within 1.3-1.8e-4 of the box, sizes 5.6-7.5e-5), the nearest
  14 fine cells from the interface, none within the band. The graded octree transition
  AROUND the droplet is well-conditioned; the polyhedral refinement results stand.
So the answer to 'is it only cells near walls' is: in every mesh this repository has, yes
-- cfMesh's boundary layer is the only size transition that starves the point-neighbour
stencil -- but the condition is topological, and the fix decides per cell from geometry
so it does not depend on that staying true.

**First gate pass with `quadraticPivotTol 1e-3` (recorded, then superseded).** The
polyhedral four-step dump: 29 255 of 658 683 cells (4.4 %) demoted to linear, phase
volume constant to 3e-9 (was +5 % at step 3), first-step boundary-layer error 2.2e-4 (was
2.2e-2, now at the interior level) -- but by step 3 two cells had grown to 2.4e-2 again,
and the 78-step smoke DIVERGED at step 12 (later than the original step 8, same route).
Offline replication of those cells: quadratic scaled pivots 1.04e-3 and 1.05e-3 -- a hair
ABOVE the tolerance, the same 10-neighbour boundary-layer stencils as the demoted ones;
their linear fits are perfectly conditioned (pivot 1.0). Every healthy cell measured has
a pivot >= 2.5e-2 (hex: 0.64). The pathological class straddles 1e-3 and there is a clean
gap up to 2.5e-2, so the default is set to **1e-2**, the count of quadratic cells within a
factor 3 above the tolerance is printed (the gap must stay visible), and a linear fit
that fails the same test cascades to the constant reconstruction. Rebuilt; the four gates
run again on that code (pipeline queued behind the 1e-3 runs).

**`polySmoke3D` is not a round-off yardstick -- its pre-fix reference was itself contaminated.**
Re-run on the 1e-3 code against the pre-fix run: L1|u'| +0.26 %, L2 +7.4 %, volume -1.1 %,
Laplace jump -2.7 %. That study is a coarse near-blow-up smoke (R/h 8.4 at the interface,
currents 0.1 m/s, volume error 4 %): its foot displacements were 2e-6, large enough for the
former garbage coefficients (1e8 x 4e-12 ~ 4e-4 per step) to have shaped the reference. The
committed `polySmoke3D_errors.csv` is therefore superseded by the fixed-code export. The
regression yardstick for the polyhedral rungs is the QUIET one: `polyDroplet3D_r13p8`
(|u| ~ 1e-5, displacement 6e-11, former contamination ~4e-13) re-run for 200 steps on the
final code (`polyDroplet3D_r13p8_regress200`) and compared to the cluster CSV row by row;
PASS = round-off (1e-8 relative). Queued behind the final gates.

**Gates on the 1e-2 + cascade code:** hex bit-identity cmp-IDENTICAL (0 demoted cells,
smallest pivot 0.64); polyhedral four-step dump CLEAN -- no cell beyond 0.1 h at any step,
phase volume constant to 3e-9, 34 514 cells demoted (5.2 %), none to constant; the only
growing errors are the eight box-corner cells, exactly +U dt per step (never updated; a
bounded nuisance, not an amplifier). `polySmoke3D` re-exported. **But the 78-step smoke
diverged again, at step 16** (8 -> 12 -> 16 as the tolerance went 0 -> 1e-3 -> 1e-2). The
dump says why: 3 840 kept-quadratic cells lie within a factor 3 above the tolerance
(pivots 1e-2..3e-2, condition ~1e3-1e4); their coefficients (~1e3) put ~6.5e-5 per step
into ~1 % of the cells (the count above 0.01 h grows 5 098 -> 11 873 over four steps), and a
quadratic cell of condition c amplifies a neighbour's error by ~c (d/h)^2 per step: at
c ~ 1e4 and d/h = 0.016 that is a gain of ~2.6, which turns the linear accumulation
exponential after ~8 steps -- step 16. So the admissible condition is set by the CFL,
c < (h/d)^2, not by the pathological class alone: at the scheme's design point d/h ~ 0.5
only stencils about as good as a hexahedral one (pivot ~0.5-0.6) are unconditionally
safe. The threshold is therefore taken from the PIVOT DISTRIBUTION of the meshes we run
(`slFitPivot`, written next to `slFitOrder`): interior polyhedra measured so far 0.7-0.9,
boundary-layer / transition cells 1e-3..0.12, hex 0.64 -- and the band cells' pivots are
checked on every mesh so that no second order is lost where the interface is.

**Pivot census (five meshes, one-step serial runs with `writeFitOrder true`;
`workflow/scripts/sl_fit_pivot_census.py`, table `sl_fit_pivot_census.csv` in the SL
article data). Classes: band |psi| < 6h, near 6-12h, far interior, far-small (cfMesh
boundary-layer / grading-transition cells).**

| mesh | cells | min band | min near | min far interior | far-small: n, min | demoted at 0.3 | cells in [0.3,0.4) |
|---|---|---|---|---|---|---|---|
| hex uniform N=60 | 216 000 | 0.789 | 0.789 | 0.637 | none | 0 | 0 |
| hex refined N=60, L=1 (1 688 hanging-node cells) | 51 640 | 0.773 | 0.769 | 0.637 | none | 0 | 0 |
| poly refined R/h 13.8, L=1 | 150 362 | 0.935 | 0.736 | 0.000 (grading transition) | 1 879, 3.3e-2 | 9 860 (6.6 %) | 35 |
| poly uniform R/h 13.8 | 572 039 | 0.949 | 0.949 | 0.615 | 129 888, 0 | 40 317 (7.1 %) | 40 |
| poly uniform Popinet-3D N=64 (feature-edge mesh) | 661 903 | 0.949 | 0.949 | 0.451 | 149 927, 0 | 46 849 (7.1 %) | 15 |

Reading: on every mesh the band cells sit at >= 0.74 (polyhedral >= 0.94), hex never
falls below 0.64 (hanging-node cells included), the polyhedral interior never below 0.50.
The degenerate stencils -- cfMesh's wall boundary layer on the uniform boxes, and on the
graded mesh ALSO the coarse-fine grading transition around the droplet (my size-based
"interior" class puts those there; they are 12h and more from the interface) -- form a tail
from 0 up to ~0.3, and the 0.3-0.4 bin is nearly empty on all three polyhedral meshes
(35 / 40 / 15 cells of 150k / 572k / 662k). Stability requires the admitted scaled condition
number c to satisfy c (U dt / h)^2 < 1: 1e-2 (c ~ 1e4) diverged at step 16 with
U dt / h = 0.016, so pivots up to 3e-2 amplify; **0.3 admits c <~ 100, is stable for
U dt / h < 0.1, sits in the gap, costs no second order within 12h of any interface, and
leaves every hex mesh bit-identical.** DECIDED: `quadraticPivotTol` default **0.3**
(code and `SL_QUAD_PIVOT_TOL`); the marginal-class report is `[tol, 1.5 tol)`.

**RETRACTED as a fix gate: `polyDroplet3D_r13p8_regress200` vs the cluster CSV.** The run
completed (200 steps, np 8, 31 196 cells demoted on the 1e-2 code) but the comparison is
confounded three ways: the cluster twin was MESHED by the cluster's own cfMesh build (a
different mesh to round-off), decomposed on 32 ranks (the linear-solver partition
dependence measured earlier), and run on the pre-fix code. Measured: 0.1-0.6 % on volume,
shape, curvature and A2h, 1e-2 on max|u'| (L_inf, not a verdict metric), 8e-9 on the
Laplace jump -- unattributable, so it decides nothing. Directory kept as
`polyDroplet3D_r13p8_regress200_tol1e-2_20260905` (a valid 200-step np-8 run of the
uniform polyhedral rung on the 1e-2 code, nothing more). The same-mesh, same-decomposition
gate replaces it: `polyDroplet3Drefined_r13p8_smoke4` (np 4, 458 steps, pre-fix CSV of
2026-09-04) re-run on ITS OWN mesh and decomposition with the 0.3 binary.

**Gates on the 0.3 code:** hex bit-identity `stationaryDroplet3DbitIdentity` (65 steps):
**cmp-IDENTICAL** to the pre-fix CSV, 0 cells demoted, smallest pivot 0.64.
Same-mesh, same-decomposition polyhedral regression (`polyDroplet3Drefined_r13p8_smoke4`,
np 4, 458 steps) -- FIRST ATTEMPT VOID, and the reason is a trap worth its own line: the
copy was taken from the finished study's `0/`, which is NOT the initial state. The solver
writes its projected initial pressure into time 0 of the processor directories at startup
and `reconstructPar -withZero` copies it back; the re-run therefore started from a converged
p_rgh (first solve: initial residual 6e-7 in 6 iterations, against 1 in 27 on 2026-09-04)
and differed from the study CSV from step 1 in the density/clipping diagnostics (verdict
metrics at round-off: volume 4e-15 absolute, shape and curvature 1e-10 relative, Laplace
jump identical). Attribution: `quadraticPivotTol 0` (the pre-fix algorithm) and 0.3 are
BIT-IDENTICAL on this mesh -- serial one-step fields (psi, U, p_rgh, kappa, alpha, phi)
identical to the byte, 20 steps on 4 ranks cmp-identical, two independent 4-rank launches
cmp-identical -- so the fix is inert here and the parallel path deterministic; only the
copied initial pressure differed. Corrected gate (0/ rebuilt from U, alpha, psi + p_rgh
from 0.org, same decomposition byte for byte): **cmp-IDENTICAL over all 458
steps** -- the 0.3 code reproduces the 2026-09-04 pre-fix study CSV byte for byte, first
pressure solve included (initial residual 1, 27 iterations). Two false starts on the way,
both in the INITIAL STATE and neither in the code: the finished `0/` holds the solver's
projected p_rgh AND its recomputed alpha.water (both rewritten into time 0 at startup and
copied back by `reconstructPar -withZero`; `psi` and `U` were not touched), so a re-run
copied from it differed from step 1 at 1e-15..1e-11 absolute. Regenerating `0/` from
`0.org` + `leiaSetFields -alphaName alpha.water`, as the workflow does, closed the gap
exactly. Pristine HEAD (worktree build, separate user dir) vs today's tolerance-0 path:
cmp-identical over 20 steps, so recompilation changed nothing either.
**The fix is bit-inert on every mesh it was measured on: hex (0 demoted cells) and the
refined polyhedral droplet (6.6 % demoted, none within 12h of the interface).** The
committed polyhedral `_errors.csv` exports therefore stand as produced.

Popinet-3D polyhedral 78-step smoke `popinet3D_La12000_poly_smoke4` (N = 64, np 4, 47 626
cells demoted = 7.2 %, none to constant): **COMPLETED all 78 steps** -- the first
polyhedral translating run to survive (0 -> step 8, 1e-3 -> 12, 1e-2 -> 16, 0.3 -> done).
Its vector at t = 0.02 (5 % of T) next to the hexahedral twin at equal steps: max over
time of mean|u'| 9.7e-5 (hex 7.3e-5), L2|u'| 5.3e-4 (hex 5.4e-4), max|u'| 9.5e-2 (hex
1.3e-2; L_inf, not a verdict metric -- to be located when the ladder lands), volume error
9.4e-6 (hex 2.5e-6), shape 9.2e-5 (hex 7.0e-5), centroid error 3.0e-5 (hex 5.4e-5),
Laplace jump 10.052 (hex 10.044, exact 10), band curvature error 0.81 (hex 0.71). L1/L2
parity with hex at matched N; the ladder decides convergence.
`polySmoke3D` re-run on 0.3 (17 273 demoted): max_t mean|u'| 1.200e-2 / L2 1.236e-1,
volume 4.44e-2, Laplace 150.3, kErr 2174 -- the four tolerance variants of this coarse
near-blow-up case (pre-fix 1.19e-2 / 1.246e-1 / 4.40e-2 / 153.7 / 2266; 1e-3; 1e-2) scatter
by a few percent; it is a smoke, not a yardstick, and its export is the 0.3 run's.

### RESULT, and a VOID: the polyhedral Popinet-3D MESH was defective -- four box edges were not feature edges (2026-09-05, night)

The user's single-phase question settled it. OpenFOAM's own `simpleFoam` (laminar, steady,
the Popinet BCs: inlet U = 1, slip walls, pressure outlet) on the pMesh used for every
polyhedral Popinet run does NOT keep the uniform stream: after 40 SIMPLE iterations from the
exact uniform state, |U - U0| = 8.3 % in the eight concave inlet-corner cells (our solver's
constant 0.0945), 3 % in the wall layer, 1 % in the interior, pressure -0.19..+0.22 where 0
is exact; a converged 302-iteration solve lands on the same perturbed field. A uniform stream
is an exact discrete solution whenever every wall face is perpendicular to it, so the mesh
was checked face by face: **1 984 of the 40 960 wall faces (4.8 %) have normals tilted into
the flow, up to 8 deg at the box corners.** Cause: `box2x1x1.stl` puts the four side walls in
ONE solid, so the four edges between them were never feature edges and cfMesh's Voronoi dual
wrapped faces around them; the stationary box `box6mm-edges.stl` (one solid per plane) has 0
tilted faces -- the stationary polyhedral ladder is unaffected. An explicit `boundaryLayers`
block does not cure it (8.6 %, p +-0.18). The cure is the feature-edge surface:
`surfaceFeatureEdges box2x1x1.stl box2x1x1.fms -angle 45` (12 edges) -> pMesh gives 0
tilted faces on walls, inlet and outlet, and `simpleFoam` then holds the uniform stream to
**|U - U0| <= 5.7e-16, p within 1e-14** after the same 40 iterations (its normalised residual
sits at 0.4 only because the exact solution makes the normalisation degenerate).

**VOID (wrong setup): every polyhedral Popinet-3D result on the STL mesh** -- the two ladder
rungs, the 78-step smokes and their exports, the field dumps, the corrector sweep's
translating arms, the census row "poly uniform Popinet-3D N = 64", and the two `inflowOnly`
horizon attempts. Directories renamed `_VOID_tiltedWallFaces_20260905` (laptop and cluster),
the committed `popinet3D_La12000_poly_smoke4_errors.csv` removed. What SURVIVES as method
findings, because each was measured on hex or on the stationary box as well: the quadratic-fit
admissibility (pivot 0.3, bit-inert everywhere), the boundary-face effect on the SL stencil
(8-50 % transport fractions on hex too; `inflowOnly` exact at the outlet in 2D), and "the
non-orthogonal correction converges in one pass" (stationary r13p8). What must be
RE-MEASURED on the corrected mesh: whether the outlet checkerboard amplifier exists at all --
it lived in the slab next to the tilted faces. The case now ships `box2x1x1.fms`
(`SURFACE_FILE` default in `popinetTranslating3D_poly.parameter`, all poly configs switched);
the 4-rank smoke on the corrected mesh is the gate, then the r12p8 horizon on the cluster.

**Gate on the corrected mesh (2026-09-07, 8 ranks, 78 steps): PASSED, and the polyhedral case
is now the BETTER one.** 0 tilted faces on walls/inlet/outlet (43 368 / 5 289 / 5 289 faces);
max_t max|u'| **8.6e-3** (tilted mesh 9.5e-2, hex 1.3e-2) and it sits at the droplet surface
(0.19 from the centre, R = 0.2) instead of the box corners; mean|u'| **4.1e-5** (hex 7.3e-5),
L2|u'| **2.8e-4** (hex 5.4e-4); interface metrics unchanged (volume 9.4e-6, shape 9.2e-5,
Laplace 10.052, band curvature 0.81); no cell above 0.03 U. The boundary-face transport
fractions are the same as before (inlet 0.082, outlet 0.240, walls 1.002): that defect is
the stencil's, not the mesh's, and stays selectable. r12p8 and r19p2 resubmitted on the
corrected mesh (ids in `.my_jobs`); the outlet amplifier question is answered by whether
r12p8 passes step 865.

**Corrected-mesh rungs (2026-09-07): BOTH DIVERGED, at steps 1154 (r12p8) and 1308 (r19p2) --
the same final steps as on the tilted mesh (1151 / 1301), but by a DIFFERENT route.** The
quiet phase is now better than hex (r12p8 to step 217: max|u'| 9.7e-3, mean 1.1e-4, L2 4.1e-4;
hex to step 815: 4.2e-2 / 5.6e-4 / 1.6e-3), then at step 267 (t = 0.069) max|u'| jumps
8.7e-3 -> 1.6 -> 9.5 in three steps while L2 stays 6e-4: ONE cell. It is the smallest cell of
the mesh -- 0.153 h on the box edge y = z = 0 at x = 1.749, 280x below a regular cell, the one
concave cell and the one face with volume ratio < 0.01 that `checkMesh` flags -- a sliver the
Voronoi dual makes where an edge point sits badly. Its velocity spike throws the SL foot
several cells, psi there reaches +41 / -38 (t = 0.2, alternating along the edge over x =
1.70-1.76, 65 cells with |psi| > 3, 1 939 cells with |u'| > 0.1), a fake interface forms, and
the contamination spreads until the droplet is destroyed (volume error 1.4e-4 at step 600,
1e-3 at 800, 0.15 at 1000). The coincident final step is the droplet's death by contamination,
not a geometric event. So: tilted faces (STL) gave the outlet-slab checkerboard; the
feature-edge dual gives one sliver on an edge; both are boundary-geometry artefacts of
cfMesh's pMesh, not of the level set. The extruded `boundaryLayers` on the `.fms` does NOT remove it (smallest cell 1.367e-8 against
1.378e-8; the concave cell stays). Sensitivity to the cell size (feature-edge mesh, `checkMesh
-allGeometry`): maxCellSize 0.019685 / 0.0190 / 0.0195 / 0.0200 give a smallest cell of 1.4e-8 /
6.7e-8 / 9.5e-8 / 3.8e-8 (h^3 = 3.8e-6, i.e. 0.15-0.29 h) -- small edge cells are systematic in
pMesh's dual at feature edges, but only 0.019685 also carries the inverted boundary point and
the volume-ratio-0.0095 face at x = 1.75 on the edge y = z = 0, exactly the seed. 0.0195 has
neither flag (smallest cell 0.29 h, non-orthogonality 58.9 deg). RUNNING (2026-09-07 night):
smoke at 0.0195 on the laptop as the 4-rank gate, then the r12p8 horizon on the cluster
(`popinet3D_La12000_poly_*_mcs0195.yaml`, pre-registered in the config). If it too is seeded on
an edge cell, the polyhedral Popinet benchmark needs a different boundary mesh (e.g. OpenFOAM
`polyDualMesh` of a tet mesh, or a hex boundary layer with a polyhedral core), not a cell size.

**0.0195 mesh (no flagged defects, smallest cell 0.29 h): gate PASSED (max|u'| 7.9e-3, L1 4.1e-5,
L2 2.7e-4 -- below hex), horizon DIVERGED at step 1026.** And this time the ORDER is measured:
the outlet-corner flow is perfect in the quiet phase (|u'| 3e-8 at t = 0.02; the field maximum
sits at the droplet), max|u'| grows only 0.5 %/step from 1e-2, the **fake zero set appears at
step 508 (t = 0.130) and the first velocity spike at step 530** -- the level set fails first,
the flow follows. At t = 0.2: 1 544 far cells with psi < 0, edge/corner psi error up to 117,
velocities of 12-14 U in the outlet-corner cells (x = 1.998, 0.33-0.35 h), while this mesh's
smallest cells (0.29 h, on the edge near x = 0.5-0.67) are quiet -- so not "the smallest cell"
but the outlet's small boundary cells. Three pMesh variants, three seeds, one class: **the
semi-Lagrangian far-field transport develops a growing alternating mode in cfMesh's small,
asymmetric boundary cells near the outlet (onsets 865 / 267 / 508), independent of wall tilt,
slivers, corrector count and cell size; the geometry sets where and when.** Pre-registered
verdict of the 0.0195 test: the polyhedral Popinet benchmark cannot be rescued by a cell size.
**Kinematics-before-dynamics control (SIGMA 0, 2026-09-08): the transport ALONE fails.** The
velocity stays an exact uniform stream for all 1563 steps (max|u'| 2.3e-14, L2 3.4e-15 -- the
flow solver on the feature-edge pMesh is perfect), yet the passive level set develops the fake
zero set at **step 508, the same step as with surface tension**, and by T = 0.4 the far field
is destroyed (outlet-layer |psi - psi_exact| 6.7e4, interior 9e3, 61 335 far cells across
zero, "volume error" 379 %). The capillary coupling played no part in the onset; it only
turned the level-set failure into a velocity blow-up afterwards. This is the missing
kinematic gate -- uniform translation THROUGH inlet and outlet on a polyhedral mesh -- and it
fails; the 3D polyhedral kinematic gates passed because u = 0 on their walls. Mechanism, now
without alternatives: a point-value semi-Lagrangian update with a least-squares fit amplifies
a checkerboard error at ~ (U dt / h) x stencil asymmetry per step; on cfMesh's small,
one-sided boundary cells at the outlet (0.33 h, local U dt / h = 0.05) that is ~0.5-1 %/step,
on symmetric hex stencils it cancels. The remedy every quasi-monotone SL scheme uses is the
clip of the reconstructed value to the stencil's bounds -- `clipToStencilBounds`, which this
repository already carries (token `SL_CLIP`) with the note "REQUIRED on general polyhedra"
from the KINEMATIC solver, while all three two-phase templates hardcoded it `false` (now the
token, inert default). **Measured in 2D N = 64 hex before adopting anything: the clip is NOT
inert at the interface** -- L1/L2 |u'| -6 % / -5 %, volume error +30 %, shape +5 %, centroid
+12 % -- so a global clip is a method change, and the clean form is a band-aware clip (far
field only), to be implemented only if the clip stabilises the far field at all. RUNNING
(2026-09-08): the SIGMA-0 passive case with the global clip (`..._sigma0_clip`, the scheme
test: PASS = no zero-set jump to T = 0.4) and the quiet stationary rung with the clip
(`polyDroplet3D_r13p8_clip`, 200 steps: what the clip does to a polyhedral band).

### RESULT: the Popinet-3D polyhedral ladder DIVERGES late, from an inlet/outlet level-set transport defect that is NOT the fit fix (2026-09-05, evening)

Two rungs landed, both DIVERGED, both on the right binary (`curvature-v2512`, `slFitPivot`
present), both with the expected demotion count (7 % of cells, wall boundary layer):

| rung | cells | ranks | demoted | blow-up | zero-set jump | max\|u'\| before onset |
|---|---|---|---|---|---|---|
| r12p8 (N 64) | 658 683 | 32 | 47 626 | step 1151, t = 0.29 | step 865, t = 0.222: 1.4e-4 -> 0.28 in ONE step | 0.09451 constant from step 20 |
| r19p2 (N 96) | 2.4M | 64 | 111 898 | step 1301, t = 0.18 | step 1002, t = 0.140: 5.7e-5 -> 0.34 in ONE step | 0.08833 constant from step 20 |

**Signature, identical on both:** the zero-set error jumps four orders of magnitude in a
single step while every velocity norm is still quiet (L2|u'| 1.5e-3 / 7e-4, growing only
0.1-0.16 % per step; max|u'| a CONSTANT boundary-cell value since step 20) and the Laplace
jump still reads 10.06 -- a fake piece of zero level set appears far from the droplet, its
radial error of 0.7-0.9 places it near the OUTLET (x ~ 1.8), the curvature there is garbage
(kErrL2 310 two rows later), the surface tension acts on it, and the velocity explodes 30-60
steps later. The finer mesh blows EARLIER IN TIME but at a similar STEP count: a per-step
amplifier, not a physical instability. The interface itself was at x = 0.72 / 0.64, more than
a diameter from every boundary.

**Where the level set was wrong before the onset (r12p8 field at t = 0.2, `psi_check`,
|psi - psi_exact| against the translated sphere):** bulk interior median 2e-5 (the transport
is fine); the first regular cells behind the outlet boundary layer (x = 1.97) at **1.73**
(psi 2.80 against 1.07, i.e. +0.12 h PER STEP, seven times the translation speed and in the
wrong direction) -- grown from 1.5e-3 at t = 0.02, an e-folding every ~100 steps; inlet
layer lagging by 0.16; corners frozen at 0.2 (= U t, the never-updated corner cells of the
4-step dump). No far cell was within h of zero at t = 0.2; twenty steps later one was.

**The defect underneath, measured on the two 78-step smokes (hex AND poly) at t = 0.02,
measured / exact change of psi in the first cell layer:**

| layer | polyhedral | hexahedral |
|---|---|---|
| side walls (u.n = 0) | 1.002 | 1.002 |
| inlet | **0.082** | **0.198** |
| outlet | **0.240** | **0.491** |

uniform across each layer to three digits. Tangential transport is exact; NORMAL to an
inflow/outflow boundary the level set moves at 8-50 % of the exact rate. Cause, in the
code: the CPC/CFC stencil (`extendedCentredCellToCellStencil`) treats every physical
boundary FACE as a data point (`cellToCellStencil::validBoundaryFaces` excludes only coupled
and empty patches; `slReconstruction::buildCentreTail` stores their centres, `collectData`
their patch values). With `psi zeroGradient` on inlet/outlet/walls each boundary face brings
the cell's OWN value at h/2 -- 0.19 h in cfMesh's small boundary cells -- with a 1/d^2 weight
four to thirty times a neighbour's, and the fit's boundary-normal gradient collapses toward
zero. The smaller the boundary cell, the closer the face, the worse: 8 % on polyhedra, 20 %
on hex. The polyhedral mesh then AMPLIFIES the boundary-layer error in the size-transition
cells behind it (the hex twin over the full horizon is running locally as the control:
does the boundary defect alone blow up, or does it need the transition?). This defect is
invisible on every closed-box case (walls, u.n = 0) and every kinematic gate (u = 0 on the
walls), exactly like the fit defect before it -- and the 2D Popinet run completes T = 0.4
with the same BC because a 2D hex mesh has no size transition.

**The fit fix stands:** same demotion counts as the laptop smoke, bit-inert on the quiet
cases, and the divergence route is a different one (far-field transport at the outlet, not
garbage coefficients: the transition cells there are linear at 0.3).

**Actions.** r25p6 (54482121) cancelled by id 1 h 15 min in -- it would only have measured
this defect -- and its 96-core solver child 54482215, which the driver's cancellation had
ORPHANED (53 minutes), cancelled by id once found in the driver's `.err` (lesson in
CLUSTER.md and the guides). r19p2 had already diverged. The ladder is VOID until the
boundary treatment is fixed; the study directories stay on the cluster as the record.

**Controls and the fix, measured (same evening).**
- **Hex twin over the FULL horizon (`popinet3D_La12000_hex_r12p8`, local np 8, 1563 steps):
  COMPLETED, no zero-set jump.** max_t mean|u'| 7.4e-4, L2 2.0e-3 (the 2D N = 64 reference:
  1.9e-3 / 4.4e-3), max 4.4e-2; final volume 1.4e-3, shape 3.0e-4, centroid 4.5e-4, Laplace
  jump 10.055 (exact 10), band curvature error 0.72. So the boundary defect alone is a
  bounded, linear error on hex; the AMPLIFIER that turns it into a blow-up is polyhedral --
  the size-transition cells behind cfMesh's outlet boundary layer.
- **`stencilBoundaryFaces exclude` (no boundary face as data) is NOT the fix: 2D N = 64
  DIVERGED at step 716.** The outlet became exact (error 0.000 at x >= 1.6 through t = 0.2)
  but the inlet -- whose departure foot lies OUTSIDE the domain -- extrapolated from the
  interior and grew an alternating-sign mode (+-0.1 at t = 0.15, +-1.55 at t = 0.20). With the
  faces INCLUDED the inlet layer is pinned by its zeroGradient value (transport fraction 0.009
  in 2D) and stable, and the outlet carries a stationary +-0.015 mode. The correct rule is per
  boundary face by the sign of its flux: an inflow or no-flow face IS data (the boundary
  condition speaks there), an outflow face is NOT (the foot lies inside, upwind).
- **`stencilBoundaryFaces inflowOnly` (implemented in `slReconstruction`, decided once from
  the flux at the first step so the stencil stays static for the pivot decision): 2D N = 64
  COMPLETED 1563 steps, outlet transport fraction 0.962 -> 1.000, inlet 0.009 (BC-pinned,
  unchanged), every droplet metric IDENTICAL to `include` to all printed digits** (mean
  1.8615e-3, L2 4.4332e-3, volume 1.213e-3, shape 8.152e-4, Laplace 5.0212): the far field
  never touches the droplet. Default stays `include` (bit-identity `A5` cmp-IDENTICAL on the
  final base class); token `SL_STENCIL_BOUNDARY_FACES` in the three Popinet/3D templates.
- **First `inflowOnly` horizon attempt on the polyhedral r12p8 case (laptop, np 8): DIVERGED
  at step 637, fake zero set at step 464 -- EARLIER than the unmodified stencil (865).** The
  outlet was fixed (transport fraction 0.240 -> 1.000 at t = 0.05 and 0.10) but the WALL and
  edge cells blew up instead (wall-layer error +1.05, edges +-0.67 at t = 0.10). Cause, measured
  on the written flux: slip walls carry a ROUND-OFF flux of either sign (1e-20, against 4e-4 on
  the outlet) and my outflow test `phi_f > 0` had no tolerance -- 9 719 of 40 960 wall faces
  (23.7 %) were classified outflow at random, so those cells lost part of their wall faces and
  got asymmetric one-sided stencils. Fixed: outflow = flux above 1e-6 of the largest boundary
  flux (a collective, called uniformly). Re-running the horizon; the 2D horizon re-checked
  first.
- **Non-orthogonal correction is sufficient -- measured (2026-09-05, evening).** The
  polyhedral meshes are strongly non-orthogonal (`checkMesh`: Popinet-3D N = 64 max 54.4 deg,
  average 4.2, skewness 1.7, 8 concave corner cells; stationary r13p8 max 61.8 deg, average
  5.7, skewness 2.0) and `nNonOrthogonalCorrectors` had been HARDCODED to 1 in every template
  (hex is orthogonal, so it never showed). Tokenised (`N_NON_ORTHOGONAL_CORRECTORS`, the
  materialiser's existing name, default 1) and swept 1 / 3 / 6 on the cluster (np 32):
  - stationary r13p8, 200 steps, all three arms valid (12 / 24 / 42 p_rgh solves per step,
    verified in the logs): mean|u'| differs by 5e-6 relative between 1 and 6 correctors, L2 by
    3e-7, the Laplace jump by 3e-9, band curvature by 8e-9, shape by 1e-9, volume error by
    5e-4 of a 2e-6 quantity. The correction converges in the first pass; the polyhedral
    parasitic current is NOT a Laplacian-correction artefact.
  - translating smoke, re-run with the stale arms removed (54482746), all three arms valid:
    1 / 3 / 6 correctors give max|u'| 9.4568e-2, mean 9.7169e-5, L2 5.3311e-4, volume
    9.434e-6, shape 9.224e-5, Laplace 10.0523 IDENTICAL to every printed digit, at 100 / 109 /
    119 s. The constant boundary-cell velocity defect (the 8 concave inlet-corner cells) is
    not a correction artefact either. Non-orthogonality is corrected sufficiently on both
    polyhedral cases; the count stays 1.
  - VOID: arms 00000/00001 of the translating sweep carried the DEFAULT tokens (U = 0.05,
    sigma = 0.07274, N 32, dt 7.2e-4) -- their `case_params.json` says commit bdd3f98,
    18:48:37: they were rendered by the FIRST, mis-specified driver (54482448, cancelled) before
    the cancel landed, and the corrected driver found the outputs present and did not re-render
    them (snakemake reuses existing outputs). A different case, dead at step 0 in the metric
    writer; not results. Lesson: after cancelling a driver, delete its study directory before
    resubmitting. Re-run with the stale arms removed (54482459 -> resubmitted).
- **Second `inflowOnly` horizon attempt (flux tolerance in place): DIVERGED at step 1301, fake
  zero set at step 839 (t = 0.215) -- the same step as the unmodified stencil (865 / 1151).**
  The outlet's first layer is now transported exactly (median fraction 1.000 at every write),
  yet the growing mode is STILL at the outlet: the size-transition cells at x = 1.97 behind
  cfMesh's boundary layer (error 0.08 at t = 0.10 -> 0.13 at 0.15 -> 0.66 at 0.20, an e-fold
  every ~200 steps) and the layer itself, where adjacent cells carry OPPOSITE errors (-0.226
  and +0.225 at (1.986, 0.648, 0.451/0.470)): an alternating-sign mode a minority of cells
  carries while the median fraction reads 1.00. Boundary-face data (this fix) and the
  non-orthogonal correction (the 1/3/6 sweep) are both excluded as its cause. What remains is
  the semi-Lagrangian update itself on systematically ASYMMETRIC stencils: the least-squares
  gradient of a checkerboard error cancels on a symmetric (hex) stencil and does not on the
  one-sided, size-graded stencils of the transition slab, and the update feeds it back at a
  rate of order (U dt/h) x asymmetry per step -- 0.016 x ~0.3 = the observed 0.5 %/step. The hex
  twin has no such mode (horizon completed). The slab cannot be removed by dictionary: cfMesh's
  Voronoi generator (`pMesh`) adds an explicit layer only when a `boundaryLayers` block is
  present, and ours has none -- the half-size boundary cells (0.38-0.45 h) and the size
  transition behind them are intrinsic to the dual construction. Discriminators that remain:
  a polyhedral mesh from a different generator (OpenFOAM `polyDualMesh` of a tet mesh, or
  cfMesh `tetMesh` itself, both without a graded boundary slab) to test "coherent stencil
  asymmetry"; and at the scheme level an update that cannot amplify a checkerboard -- a
  reconstruction that interpolates every stencil centre, or the quasi-monotone clip
  (`clipToStencilBounds`, present, off) restricted to the far field. Neither has run.
  **Answer to "can the 3D polyhedral Popinet droplet run to T = 0.4": not on this mesh with
  this scheme -- the far field, not the droplet, fails at step ~840 regardless of the outlet
  treatment.** `stencilBoundaryFaces` stays selectable, default `include`.
- Script: `workflow/scripts/sl_boundary_transport_check.py` (the numbers above).

#### The submission record (superseded by the result above)

`popinet3D_La12000_poly_r12p8` (N 64, ~0.66M cells, np 32) -> orchestrator **54482104**;
`popinet3D_La12000_poly_r19p2` (N 96, ~2.4M, np 64) -> **54482105**; `popinet3D_La12000_poly_r25p6`
(N 128, ~5.6M, np 96) -> **54482121**, submitted through `run-study-r25p6.sbatch` (a local copy of
the wrapper whose snakemake line carries the profile's `set-resources` list with the serial mesh
job at 32 GB / 240 min and pre/post-processing raised in proportion: the 3.6M-cell polyhedral mesh
step measured 11.7 GB and 71 min against the profile's 16 GB / 120 min; the user's pinned profile
is untouched). All three in `.my_jobs` (the ledger was cleaned of the submit plugin's stdout
chatter, see CLUSTER.md). Binary: `curvature-v2512` rebuilt 2026-09-05 at commit 0c5b9db,
`slFitPivot` symbol present, solvers relinked. Pre-registered read-out (`make_popinet_table.py`,
to be extended to 3D poly): max over time of L1 and L2 of |u - U0|/U0, volume, shape, Laplace
jump and band curvature error at T = 0.4; PASS = the L1/L2 disturbance decreases along the
ladder and sits at parity with the hex twin at matched N (the 78-step smoke: 9.7e-5 / 5.3e-4
vs 7.3e-5 / 5.4e-4). The L_inf column is reported, not judged.

### DECIDED: the quasi-monotone clip stops the polyhedral far-field failure (2026-09-08)

Two pre-registered gates ran on the cluster (jobs 54496854 and 54496855). Both COMPLETED.

1. **sigma = 0 passive transport, polyhedral mesh at maxCellSize 0.0195, N = 64, full horizon
   (1563 steps), clip ON against the clip OFF control of 2026-09-07.** The velocity field is
   an exact uniform stream in both runs (max|u'| 2.3e-14 and 2.5e-14), so only the transport
   is under test.

   | | clip OFF | clip ON |
   |---|---|---|
   | fake zero set | step 508 (t = 0.130) | NONE |
   | zero-set error at T | 8.66e-01 (max 1.009) | 3.98e-04 (max 3.99e-04) |
   | volume error at T | 3.79 (379 %) | 1.08e-06 |

   The two runs agree to every printed digit until step ~500 (zero-set error 9.1462e-05 at
   step 100 and 1.3261e-04 at step 400 in BOTH). The clip does nothing while the level set
   stays smooth. It acts only where the semi-Lagrangian update creates a new extremum, which
   is the checkerboard mode of the one-sided boundary stencils.

2. **Stationary polyhedral droplet R/h = 13.8, 200 steps, clip ON against the control.** Every
   metric is identical to seven digits: mean, L2 and max |u'|, volume error, shape error,
   centroid error, Laplace jump, band curvature error and A2h. The clip never fires, because
   the interface moves 1e-10 per step. This rung proves inertness ONLY for a quiet interface.

**What this does not settle.** The 2D hexahedral translating droplet measured the clip as NOT
inert at the interface (N = 64: L1 -6 %, L2 -5 %, volume error +30 %, shape +5 %, centroid
+12 %). A global clip is therefore a method change, not a switch to flip. The clean form is a
BAND-AWARE clip: apply it outside the narrow band only, where the level set carries no
interface. The interface metrics are then untouched by construction, and the form stays
mesh-agnostic, compact-stencil and MPI-decomposable. It is not implemented yet. `SL_CLIP`
stays runtime-selectable and default false.

### DECIDED: the Popinet cases run in SI units, and the conversion is exact (2026-09-08)

Popinet writes the benchmark in dimensionless form (rho = sigma = U = 1, D = 0.4 of the box
height). This repository ran it that way. Every dictionary therefore held a 0.4 m droplet
travelling at 1 m/s in a 2 m box, which is not a physical configuration. The cases now run the
DIMENSIONAL twin at the same dimensionless groups:

| quantity | SI value | fixed by |
|---|---|---|
| D | 1.0e-3 m (R = 5e-4) | chosen |
| rho, both phases | 1000 kg/m^3 | chosen (density ratio 1) |
| nu, both phases | 1.0e-6 m^2/s | chosen (viscosity ratio 1) |
| sigma | 0.012 N/m | La = sigma D/(rho nu^2) = 12000 |
| U | 0.0692820323 m/s | We = rho U^2 D/sigma = 0.4 |
| box | 5 x 2.5 x 2.5 mm | height = D/0.4, length 2 heights |
| T_U = D/U | 0.01443375673 s | one diameter of travel |
| dt at N = 64 | 9.23685e-06 s | 0.2323 of the Brackbill limit |

Five dimensional quantities carry two groups, so three are free. D, rho and nu are the choice
(water at 20 C); sigma and U follow. Re = sqrt(La We) = 69.28 and Oh = 9.13e-3 are unchanged,
so every number Popinet reports still applies.

**The similarity gate (the evidence the conversion is exact).** The SI 2D case at N = 64 was
run against the preserved dimensionless run
(`studies/popinet2D_La12000_N64_DIMENSIONLESS_20260908`). Both take 1563 steps. Normalised by
U and R, every metric agrees:

| metric | SI | dimensionless | difference |
|---|---|---|---|
| max_t L1\|u'\|/U | 1.861459e-03 | 1.861462e-03 | 0.0002 % |
| max_t L2\|u'\|/U | 4.433300e-03 | 4.433248e-03 | 0.0012 % |
| max_t Linf\|u'\|/U | 4.861838e-02 | 4.861816e-02 | 0.0004 % |
| max_t shape/R | 4.075464e-03 | 4.076008e-03 | 0.0133 % |
| final volume error | 1.212290e-03 | 1.213101e-03 | 0.0668 % |
| final centroid error/R | 4.190834e-03 | 4.192087e-03 | 0.0299 % |
| final pLaplace/(rho U^2) | 5.021250e+00 | 5.021236e+00 | 0.0003 % |

The worst difference is 0.067 %, which is round-off. **This also clears the absolute
linear-solver tolerances at the new scale** (p_rgh 1e-9, U 1e-8, psi 1e-12): the SI pressure
is 4.8 times larger and the SI velocity is 14.4 times smaller than in Popinet's units, and
nothing moved. The published 2D table therefore stands unchanged, in dimensionless form.

What changed: `cases/popinetTranslating{2D,3D,3D_poly}.parameter`, the Popinet block of
`cases/default.parameter`, both `blockMeshDict.template`s (POPINET_XLEN is now an ASPECT
RATIO and the box length is `#eval{ POPINET_XLEN * ylen }`; the 2D empty direction scales with
the height), all 20 `config/popinet*.yaml`, and the box surface
(`box5x2p5x2p5mm.stl` + `.fms`, made by `make_box_stl.py` and `surfaceFeatureEdges -angle
45`). `workflow/scripts/popinet_si.py` owns the set and checks a config against it:

    python3 workflow/scripts/popinet_si.py check config/popinet*.yaml

Two curation defects the conversion exposed, both fixed: `make_popinet_table.py` divided by a
hardcoded `U = 1` and `TU = 0.4` (it now reads TRANSLATION_SPEED, DROPLET_RADIUS and END_TIME
from `case_params.json`, and normalises the shape error by R); `aggregate.py` reported
`h = 1/N_CELLS` for every hexahedral study (it now reports `DOMAIN_LENGTH/N_CELLS`, identical
on the unit-length kinematic cases, and the true cell size on a dimensional one -- the
stationary-droplet tables carried 1/120 where the cell is 5e-5 m).

**The 3D gates, on 4 ranks locally (the gate before the cluster).** Both smokes COMPLETED at
78 steps and reproduce their preserved dimensionless twins:

| gate | worst normalised difference | note |
|---|---|---|
| 3D hex, 78 steps | 0.056 % (endpoint volume error) | velocity norms 0.005 % |
| 3D polyhedral (cfMesh, 674 493 cells), 78 steps | 0.33 % (band curvature) | velocity norms 0.014 % |

cfMesh built the same mesh at the new scale: 674 493 cells at maxCellSize 4.875e-05 m against
674 493 at 0.0195, band 2778 cells in both, interface cell 0.991 h_N in both, band check PASS
with a 0.96 % pin error. The mesher is not bit-reproducible under a coordinate scaling, so the
0.33 % on the polyhedral rung is mesh noise, not a unit effect.

**Absolute thresholds in the library, audited by hand.** The gate exercises the whole solver
path, so a scale-sensitive constant would have shown. A grep confirms why none did: every
literal in `src/leiaLevelSet` that a length, a velocity or a time is compared against is
either relative (`footPointTolRel` 1e-6, `1e-8*rTrust`, `1e-10*Uscale`, `1e-8/cbrt(V)`), or it
guards a dimensionless quantity (`alphaTol` 1e-8 on alpha, `trajectoryNormalEpsilon` 1e-12 on
|grad psi|, which is 1 for a signed distance), or it belongs to a model this case does not
select (velocity extension, SDPLS source, volume correction, band renormalisation). The
linear-solver tolerances ARE absolute, and the similarity gate clears them at this scale.

### MEASURED: the amplification bound of the fit, and why a smaller step cannot help (2026-09-08)

The question was whether the polyhedral failure is a Courant-number effect: the near-wall
cells are small, so their local Courant number is higher, and perhaps they need their own
step limit. Two measurements answer it.

**1. The local Courant number, from OpenFOAM's own `CourantNo` function object**, on the SI
smoke meshes (both N = 64, same dt):

| mesh | class | cells | median Co | max Co | min h/h_band |
|---|---|---|---|---|---|
| hex | whole mesh | 524 288 | 0.0164 | 0.0166 | 1.000 |
| poly | band | 27 027 | 0.0230 | 0.0231 | 1.000 |
| poly | far-interior | 495 118 | 0.0230 | 0.0593 | 0.702 |
| poly | far-small (cfMesh slab and edges) | 152 348 | 0.0431 | 0.1507 | 0.274 |

So the intuition is right in DIRECTION: the small cells carry 6.5 times the bulk Courant
number, and 23 % of the mesh is in that class. It is wrong in MAGNITUDE: the largest local
Courant number on the mesh is 0.15, and the time step is not Courant-controlled at all
(`adjustTimeStep no`; the step comes from the capillary law).

**2. The amplification bound of the reconstruction** -- the cheap static test, now in the
library as `fitProbeDisplacement` (inert at its default, writes `slFitAmplification`; see
workflow/README.md "The amplification bound of the fit"). The update is linear in the stencil
values, so the Lebesgue constant of the fit at the departure displacement,
`Lambda_c = |1 - sum_j g_j| + sum_j |g_j|`, bounds what one step can do to any mode.
Measured at `d = -U dt`:

| mesh | class | median | p99.9 | max | share > 1.10 |
|---|---|---|---|---|---|
| hex | band | 1.0164 | 1.0164 | 1.0164 | 0 |
| hex | far-interior | 1.0164 | 1.0430 | 1.0527 | 0 |
| poly | band | 1.0205 | 1.0205 | 1.0205 | 0 |
| poly | far-interior | 1.0205 | 1.0687 | 1.0963 | 0 |
| poly | far-small | 1.0329 | 1.2348 | 1.2608 | 0.39 % |

The bound is 5 times larger on the polyhedral mesh (1.26 against 1.05), and its whole excess
sits in the small one-sided cells: the five worst cells are 0.32-0.33 h, and the median
excess falls monotonically with cell size (0.039 below 0.4 h, 0.021 at h). Those are exactly
the cells where the sigma = 0 control grew its fake zero set. No cell has a singular normal
matrix, so the bound is defined everywhere.

**The decisive consequence.** `Lambda - 1` is PROPORTIONAL to the displacement, hence to the
local Courant number. At `|d|/U dt = 0.25 / 0.5 / 1 / 2 / 4` the maximum reads

    hex   1.0133  1.0265  1.0527  1.1041  1.2030
    poly  1.0684  1.1347  1.2608  1.4871  1.8413

so over a fixed physical time the accumulated bound is
`Lambda^(T/dt) = exp((Lambda - 1) T/dt) = exp(c U T)`, which does not contain dt. **A smaller
time step buys proportionally more steps at proportionally smaller growth per step, so it
cannot remove the failure.** `config/popinet3D_poly_sigma0_dtSweep.yaml` tests that
prediction directly: the sigma = 0 control at dt, dt/2 and dt/4, pre-registered to fail at
the SAME physical time (steps 508 / 1016 / 2032) if the analysis holds, and falsified if the
failure moves later as dt falls.

**What the bound does not say.** Lambda > 1 is necessary for growth, not sufficient: the
hexahedral mesh reaches 1.05 and runs the horizon, and the realised growth on the polyhedral
mesh (0.5 % per step) is a fiftieth of its bound. The bound proves the converse cleanly,
though: a reconstruction whose Lambda is 1 everywhere cannot create or grow a new extremum.
That is what a quasi-monotone clip enforces, and it is why the clip removed the failure
completely while leaving the first 500 steps identical.

### CONFIRMED: the polyhedral failure is not a time-step effect (2026-09-09)

The pre-registered sweep `config/popinet3D_poly_sigma0_dtSweep.yaml` ran on Lichtenberg as
job **54503136**. All three arms COMPLETED at np 32. Each arm is the sigma = 0 passive
transport control on the SI polyhedral mesh at N = 64. The arms differ in `FIXED_DELTA_T`
only: dt, dt/2 and dt/4, with dt = 9.23685e-06 s.

The read-out is the first step at which the far field grows a false zero set. Two columns
mark that step together: `zeroSetRadialL2/R` passes 1e-2, and `maxGradPsiBand` leaves 1.016.

| arm | dt [s] | steps to failure | failure time [s] | growth rate of zeroSetRadialL2/R [1/s] | the same rate per step [%] |
|---|---|---|---|---|---|
| dt | 9.23685e-06 | 528 | 4.877e-03 | 132.78 | 0.1227 |
| dt/2 | 4.618425e-06 | 1009 | 4.660e-03 | 128.59 | 0.0594 |
| dt/4 | 2.3092125e-06 | 1974 | 4.558e-03 | 126.05 | 0.0291 |
| reference run, Popinet's units, dt | 9.23685e-06 | 509 | 4.702e-03 | 132.94 | 0.1229 |

Read the table in this order:

1. **The number of steps to failure doubles and quadruples as the step falls.** The measured
   ratios are 1 : 1.91 : 3.74. The pre-registration predicted the steps 508 / 1016 / 2032 and
   the measurement gives 528 / 1009 / 1974.
2. **The failure TIME does not move.** The three times agree to 6.5 %, and the smallest step
   fails EARLIER, not later.
3. **The growth rate per unit physical time does not move.** It stays between 126 and 133 per
   second across a factor 4 in the step. The rate per STEP falls by that same factor.
4. **The pre-failure trajectories are one function of time.** `zeroSetRadialL2/R` at matched
   physical times agrees to 0.3 % in all three arms, from t = 1e-4 s to t = 4.5e-3 s.

This is what the amplification bound predicts. Lambda - 1 is proportional to the departure
displacement, hence to dt, so the bound over a fixed physical time is
`Lambda^(T/dt) = exp((Lambda - 1) T/dt) = exp(c U T)`, which does not contain dt.

**The falsifier did not occur.** The failure did not move later, and it occurred in every arm.
The near-wall cells therefore do NOT need their own step limit. A local time-step constraint
cannot repair this failure, and a global one only pays more steps for the same growth. The fix
must change the update operator, not the step.

**The same data confirms the SI conversion once more.** The reference run in Popinet's units
and the SI arm at the same step give the same growth rate (132.94 against 132.78 per second)
and the same failure time to 4 %. Their metric levels differ by exactly the length scale 400.

**A trap this measurement exposed.** `zeroSetRadialL2`, `zeroSetRadialLinf`, `centroidError`
and the `m2*` columns are ABSOLUTE LENGTHS in metres. In SI they are 400 times smaller than in
Popinet's units. A fixed threshold against them reads every SI run as clean, which is how the
first pass over this sweep misread all three arms as passing. Divide by `DROPLET_RADIUS`
before any threshold, any curated table and any comparison across unit systems. The committed
curation scripts use relative gates or divide by R already, so none of them carries the defect.

### DECIDED: the amplification defect is POLYHEDRAL CELLS, not cfMesh and not boundary layers (2026-09-09)

**The question.** Every polyhedral conclusion in this campaign rested on ONE mesher: the
workflow's `mesh: poly` is pMesh, and there was no cartesianMesh and no snappyHexMesh path. So
"is it only pMesh that is so bad?" was untestable by construction.

**The measurement, and it needs no coupled run.** The amplification bound
`Lambda_c = |1 - sum_j g_j| + sum_j |g_j|` depends on the stencil GEOMETRY alone, so one mesh
pass per mesher answers it. All four arms use the SAME box (5 x 2.5 x 2.5 mm), the SAME
nominal cell size and the SAME probe displacement `d = -U dt = -6.39948e-07 m`, which makes
them directly comparable to the recorded hex 1.0527 and pMesh 1.2608.

| mesher | cells | Lambda median | Lambda p99.9 | Lambda max | cells > 1.10 | cells demoted | smallest pivot |
|---|---|---|---|---|---|---|---|
| blockMesh (hex) | 524 288 | 1.0164 | 1.0430 | 1.0527 | 0 | 0 | 0.637 |
| cartesianMesh (cfMesh HEX) | 281 216 | 1.0131 | 1.0499 | 1.0549 | 0 | 0 | 0.629 |
| snappyHexMesh + 3 wall layers | 617 984 | 1.0164 | 1.0430 | 1.0566 | 0 | 0 | 0.410 |
| pMesh (cfMesh POLYHEDRAL) | 674 493 | 1.0205 | 1.0815 | **1.2608** | **588** | **47 622** | 1.4e-05 |

The excess above 1 is 0.053 / 0.055 / 0.057 / **0.261**. The three hexahedral-family meshers
cluster within 0.004 of each other; pMesh is 4.6 to 4.9 times worse.

**cartesianMesh is the decisive arm.** It is cfMesh's own HEXAHEDRAL mesher reading the SAME
`meshDict`, the SAME `box5x2p5x2p5mm.fms` and the SAME `maxCellSize 4.875e-05` as pMesh. It
lands at 1.0549, indistinguishable from plain blockMesh, with zero cells above 1.10 and zero
demoted. So the defect is not cfMesh, not the surface-based workflow and not the size grading:
it is the POLYHEDRAL cells.

**A RETRACTION of my own hypothesis.** I argued the danger was cfMesh's boundary-layer grading,
and predicted snappyHexMesh with layers would inherit it. The cell-size histogram refutes it:
cartesianMesh has 8 cells below 0.8 h and NONE below 0.6 h, snappyHexMesh with three wall
layers has 1536 cells in [0.4, 0.6) h and none below 0.4 h, while pMesh has 27 191 cells below
0.4 h and its five worst amplifiers are all 0.32-0.33 h. Layer addition on a hexahedral mesh
costs only +0.004 in the excess. The 0.33 h one-sided cells come from pMesh's polyhedral
generation.

**quadraticPivotTol and Lambda are essentially UNCORRELATED, and that closes the QR question.**
On pMesh the top 0.1 % of Lambda -- 674 cells -- are ALL still quadratic, and the worst
amplifier (cell 14736, Lambda 1.2608, size 0.333 h) has pivot **0.757**, six times the 0.3
tolerance and perfectly well conditioned. Conversely the 47 622 cells the pivot test DID demote
to a linear fit reach only Lambda 1.0511; they are harmless. So the pivot test measures
conditioning, Lambda measures amplification, and they select different cells.

That explains the 2026-09-05 result directly: `SL_FIT householderQR` blew up IDENTICALLY to the
normal equations (step-3 phase volume 0.017512193 against 0.017512208) because the amplifying
cells were never badly conditioned. There was nothing for better arithmetic to fix.

**Consequence for a truncated-SVD fit.** A classical truncated SVD keyed on the singular
spectrum would leave these cells untouched -- at pivot 0.76 there is no small singular value to
drop. Rank reduction still LOWERS Lambda (it shrinks the pseudo-inverse in the directions that
make `||g||_1` large, and the rank-1 limit is the weighted mean with every `g_j >= 0`,
`sum g = 1`, `Lambda = 1` exactly), and the headroom is 100 % of the top amplifiers. But the
TRIGGER must be Lambda, not the singular values: choose per cell the highest rank whose
`Lambda <= 1`. `Lambda <= 1` is the non-amplification condition, not a fitted coefficient.

**A trap this measurement produced, and it is the repository's own family.** The first
snappyHexMesh arm was VACUOUS and looked like a pass. `minVol 1e-13`, the OpenFOAM tutorial
default, is an ABSOLUTE volume in cubic metres sized for a metre-scale mesh; at h = 3.9e-05 m a
cell holds 5.9e-14 m^3, below it. snappyHexMesh flagged all 1 593 344 faces illegal, removed
every extrusion, reported "Added 0 out of 98304 cells (0%)" and EXITED 0 -- and the probe read
the untouched background blockMesh, reproducing its Lambda to eight digits (1.0527251). Only the
layer-addition line and the cell count reveal it. Verify the ARTEFACT, never the exit code, and
never a threshold that carries a length.

**Tools, all committed and regenerable.** `workflow/scripts/fit_amplification_probe.sh` builds
one mesh with any of the four meshers and runs the one-step probe;
`workflow/scripts/sl_fit_amplification_census.py` tabulates Lambda by cell class, by fit order
and by cell size, and writes
`docs/method-comparison/method-comparison-article/data/tables/sl_fit_amplification.csv`.
`cases/popinetTranslating3D/system/snappyHexMeshDict` is the layer-addition dictionary.

**What this means for the campaign.** A hexahedral-family unstructured workflow -- cfMesh
`cartesianMesh` or snappyHexMesh with boundary layers -- is clear of this defect. The clip
therefore leaves the critical path, and the open work for a spreading-droplet demonstration is
the two capabilities that do not exist yet: a wetting model (no `contactAngle` anywhere in
`src/`, `applications/`, `cases/`, `config/`) and, if dynamic refinement is wanted, cache
invalidation in `slReconstruction` on topology change (`haveCentres_`, `radius_`, `centreTail_`,
`keep_` and `phi_` are all sized or filled once, and `mesh.update()` is already called).

### G4 FALSIFIES THE CANDIDATE: the bound and the extremum exemption are in direct conflict (2026-09-09)

**The gate ran and its pre-registered falsifier occurred.** `popinet3D_poly_sigma0_clipGate`,
four arms, np 32, all COMPLETED at 650 steps on the polyhedral mesh, sigma = 0 so only the
transport is under test. Every arm ran the `curvature-v2512` binary (the `Exec` line is
checked). Job ids 54506624-27 and 54506640-43, in `.my_jobs`.

| arm | clip / keepExtrema | failure step | failure time [s] | zeroSet/R at T | volume err at T |
|---|---|---|---|---|---|
| 00000 | false / false | **527** | 4.8771e-03 | 3.4268e-01 | 1.0112e-04 |
| 00001 | false / true | **527** | 4.8771e-03 | 3.4268e-01 | 1.0112e-04 |
| 00002 | true / false | **NONE** | -- | 8.9732e-04 | 3.9322e-06 |
| 00003 | true / true | **506** | 4.6831e-03 | 1.2678e-01 | 2.2880e-05 |

Failure = the first step at which `zeroSetRadialL2/DROPLET_RADIUS` exceeds 1e-3, the fake zero
set in the far field.

**The controls hold, so the verdict is readable.** Arm 00000 reproduces the recorded failure
at step 528 to one step, which also proves the amplification diagnostic and the whole clip
code bit-inert on a POLYHEDRAL mesh. Arms 00000 and 00001 are BIT-IDENTICAL, so
`clipKeepExtrema` is unread when the clip is off. Arm 00002 re-establishes in SI that the
global clip removes the defect: no failure in 650 steps, the zero-set error suppressed by a
factor 380 and the volume error by 26.

**And the candidate fails at essentially the same step as no clip at all.** 506 against 527 is
4 %, inside the 5-38 % scatter this campaign documents for genuine instabilities. The extremum
exemption returns the growth the bound removed.

**Why, and it is not repairable by a better extremum test.** The exemption withheld 59.2 % of
the clip's firings on this mesh -- 2 680 917 cell-steps against 6 578 187 over 1950 corrector
calls. So **59 % of the cells the clip must bound on a polyhedral mesh ARE THEMSELVES stencil
extrema of psi.** That is the mechanism stated in the gate's own falsifier text: a growing
checkerboard has extrema at its own peaks, and any rule that exempts "a cell that is its
stencil's extremum" hands the defect exactly the cells it needs to grow in. The spurious
extremum and the genuine one are not separated by BEING an extremum.

The two requirements are therefore in direct conflict under this formulation:

| | hexahedral interface | polyhedral far field |
|---|---|---|
| clip, no exemption | +30.4 % volume error | defect REMOVED |
| clip + exemption | +1.03 % volume error | defect RETURNS at step 506 |

**RETRACTION of my own next step.** The repair I proposed and the author agreed to -- exempt a
cell whose own quadratic has a stationary point INSIDE the cell -- is now doubtful for a
measured reason, and it should not be built as stated. A checkerboard peak's own fit also has
a stationary point inside its cell, so that test would very likely withhold the same 59 % and
fail G4 the same way. The stationary-point test is a better DETECTOR of an extremum; the
measurement says the problem is not detecting extrema.

**What actually separates them is SCALE, and that is where to look next.** The level set's
genuine extrema are the medial axis of the signed distance -- the apex of the distance cone at
the droplet centre, the box corner farthest from the interface. They are wide: the apex sits
12.8 cells from the interface and the curvature of psi there is of order 1/R. A spurious
extremum is one cell wide, wavelength 2h. Two properties follow that a threshold-free rule
could use, and neither is tested yet:
- At a genuine extremum of a signed distance `|grad psi|` falls toward 0, because the field is
  smooth and stationary there. At a checkerboard peak `|grad psi|` is of order 1 or larger,
  because the oscillation steepens the gradient. `|grad psi| = 1` is the normalisation the
  signed distance already carries, so this is a statement about a dimensionless number, not a
  tuned length.
- A genuine extremum survives widening the stencil by one layer; a mesh-scale oscillation does
  not. The layer count is discrete geometry, not a fitted coefficient.

**The other honest option, and it must be stated.** Arm 00002 shows the global clip works on
polyhedra, and the hexahedral firing probe shows its whole cost on hex comes from SIX cells.
So a rule that names those six cells correctly would satisfy both requirements at once. The
above two properties are candidates for naming them. Until one is measured, the state is: the
clip removes the polyhedral defect and costs +30.4 % volume error on the hexahedral
translating droplet, and no formulation yet does both.

One caveat on arm 00002 that must not be lost: its zero-set error is still GROWING slowly --
4.46e-04 at step 1, 7.38e-04 at 500, 8.97e-04 at 649 -- and 8.97e-04 sits just below the 1e-3
threshold. The global clip suppresses the growth by a factor 380; it does not stop it. A longer
horizon may still cross. That is a measurement to make before the clip is called a fix, and it
is cheap: extend END_TIME on arm 00002 alone.

### RETRACTED AND REPLACED: the clip's damage is not the narrow band, it is the level set's own extrema (2026-09-09)

**What was believed.** The quasi-monotone clip stops the polyhedral far-field failure but is
not inert at the interface: on Popinet's 2D hexahedral translating droplet at N = 64 it costs
+30 % volume error, +12 % centroid and +5 % shape. The stated remedy was a BAND-AWARE clip --
apply it outside the sign-change narrow band only, where the level set carries no interface,
so the interface metrics are untouched by construction. That is section 2 of
[ROADMAP-poly3D.md](ROADMAP-poly3D.md), requirement 3, and it is now RETRACTED.

**What the measurement says.** The band-aware clip is implemented, runtime-selectable and
gated (`clipRegion outsideBand`, token `SL_CLIP_REGION`). It withholds the clip from 144 band
cells exactly as designed. It removes NONE of the damage. Every interface metric moved by
exactly what the global clip moved it, to every printed digit:

| | L1\|u'\| | L2\|u'\| | volume err | shape L2/R | centroid/R | kappa L2 band |
|---|---|---|---|---|---|---|
| baseline, clip off | 9.0723e-05 | 2.0419e-04 | 1.2123e-03 | 4.0755e-03 | 4.1908e-03 | 1.7498e+02 |
| clip, region all | +8.9 % | +3.3 % | +30.4 % | +4.9 % | +12.5 % | -3.1 % |
| clip, region outsideBand | +8.9 % | +3.3 % | +30.4 % | +4.9 % | +12.5 % | -3.1 % |

**The mechanism, located rather than argued.** The solver now writes `slClipFired`, so the
firing cells can be found. `config/popinet2D_clipFiringProbe.yaml` did that. The mesh has
exactly SIX cells where psi is the extremum of its own stencil -- the four box corners, which
are local maxima of the distance field, and the two cells at the droplet centre, which are the
apex of the distance cone and a local minimum. EVERY cell the clip fired in was one of those
six. Nothing else fired, at any step, and the `all` and `outsideBand` arms fired in the same
cells. The band was never where the damage came from.

A quasi-monotone bound CANNOT represent an extremum. Where psi_c is already the stencil
minimum, `lo` IS psi_c, so every reconstructed value below it is pulled back up to psi_c and
the extremum is flattened -- at every step, for the whole run. The fit undershoots at the apex
because a smooth quadratic cannot follow a non-differentiable minimum. So the clip fires on a
UNIFORM HEXAHEDRAL mesh, which the roadmap assumed it would not.

**The rule that follows, and it is classical.** Exempt a cell that is ALREADY its stencil's
extremum: the standard exemption of a monotonicity-preserving limiter at a smooth extremum.
It carries NO coefficient -- the test is `psi_c == lo` or `psi_c == hi`, exact in floating
point because lo and hi are taken over a stencil that contains psi_c. A flat stencil is not an
extremum, so the clip keeps enforcing exactness on a constant field. What stays bounded is the
SPURIOUS extremum, the one the fit creates in a cell that was not an extremum, which is the
polyhedral defect the clip exists for.

Measured, same case, same horizon (`config/popinet2D_clipRegionGate.yaml`, 8 arms, all
COMPLETED at 1563 steps): the exemption cuts the damage by a factor 30 and the clip's activity
from over 600 cell-steps to THREE.

| | L1\|u'\| | L2\|u'\| | volume err | shape L2/R | centroid/R | kappa L2 band | clip activity |
|---|---|---|---|---|---|---|---|
| clip, no exemption | +8.9 % | +3.3 % | +30.4 % | +4.9 % | +12.5 % | -3.1 % | 44 per step |
| clip + exemption | +0.3 % | +0.2 % | +1.03 % | +0.2 % | +0.4 % | +0.1 % | 3 cell-steps in total |

The band rule and the extremum rule are ORTHOGONAL and the matrix separates them: `all` and
`outsideBand` are identical in both rows, so on hex the band exclusion removes exactly zero
firings and earns nothing. Whether it earns its place must be argued on the polyhedral mesh or
the entry should be dropped rather than kept as a second knob.

**Inertness, gated.** All four clip-off arms of the 8-arm matrix are bit-identical to each
other, so both new tokens are inert. The G1 and G2 baselines were re-run at HEAD BEFORE any
clip code existed and came back bit-identical to the studies of 2026-09-08 -- which also
proves commit `7bf52eb`, the amplification diagnostic, bit-inert at its default
`fitProbeDisplacement (0 0 0)`. G0 shows the rendered case differing by the two token lines
only.

**The residual, characterised exactly, and NOT yet fixed.** The candidate is not bit-identical
on hex, so the roadmap's requirement 1 is not met. The residual is ONE cell: the droplet-centre
apex. The apex minimum is shared by a symmetric PAIR of cells, equal to the last digit at
t = 0. The exact equality test holds while that tie is exact and fails the moment a
rounding-level perturbation breaks it -- the survivor sits at
`(psi_c - lo)/(hi - lo) = 0.004`, a hair off the minimum, so it is clipped, and being clipped
pushes it further off. THREE cell-steps of clipping in the first steps then amplify to +1.03 %
volume error by step 1562: the candidate is identical to the baseline to ELEVEN digits through
step 100, its first byte difference is at step 20, and it grows from there. That amplification
of a far-field perturbation is the campaign's own central finding, arriving from a new
direction.

**A diagnosis that was tested and did NOT hold.** The full-horizon probe found the
pre-exemption survivors in a strip at `i = 126`, the single cell layer just inside the OUTLET,
every one a near-minimum at `(psi_c - lo)/(hi - lo) ~ 0.006`. `slReconstruction.H` records
that `stencilBoundaryFaces include` makes the outlet carry a stationary alternating error, and
`inflowOnly` is the gated remedy for it. It works on the FIRINGS and not on the DAMAGE:
`config/popinet2D_clipStencilGate.yaml` removed those eighteen firings -- the cumulative
counter goes to zero after the first steps -- and left the volume error at +1.027 %, against
+1.0 % with `include`. The `inflowOnly` baseline's own final metrics match the `include`
baseline to nine digits. So the outlet layer is not the residual, and that hypothesis is
retracted too.

**A process lesson, and it cost an hour.** A write-time SAMPLE of the per-step firing count is
not evidence. The `inflowOnly` arm reported 0 bounded cells at every one of its three write
times while its metric CSV had already left the baseline at step 20 -- the clip fires in a
burst in the first steps and then stops, and every write time sampled the quiet part. The
solver now accumulates the count every step and prints the total, the number of steps that
fired and the FIRST step that fired, and it writes `slClipFiredEver` so a firing between two
write times can still be located. Read the cumulative counter, never the per-step one.

**What is next, in one line: G4, and nothing else.**
`config/popinet3D_poly_sigma0_clipGate.yaml` asks whether the clip still REMOVES the
polyhedral far-field failure once the extrema are exempt. It can falsify the whole approach: a
growing checkerboard has extrema at its own peaks, so the exemption may hand the defect
exactly the cells it needs to grow in. Four arms, 650 steps, np 32, sigma = 0, at the first dt
of the sweep whose clip-off control failed at step 528. Do NOT build the apex detector before
that gate has run.

The apex detector, if G4 passes and requirement 1 still has to be met: exempt a cell whose OWN
quadratic has a stationary point INSIDE the cell. The gradient and the Hessian already exist
in the fit (the curvature path computes them), the test is whether the stationary point lies
within the cell, and the cell's own size is geometry rather than a tuned number. It is
coefficient-free, per cell, compact-stencil, and it is one implementation for 2D and 3D.

### The capillary time step on polyhedral meshes -- audited (2026-09-08)

The step follows `dt = CAPILLARY_DT_COEFF/nRef^1.5`, which reproduces 0.2323 of the Brackbill
limit `sqrt((rho1+rho2) h^3/(2 pi sigma))` at the spacing `h = DOMAIN_LENGTH/N_CELLS`. On a
polyhedral mesh `N_CELLS` is a PIN, so the question is which cell it describes. Measured with
`leia_refine.band_check` on the built meshes:

| case | interface cell | dt/Brackbill there | smallest cell anywhere | dt/Brackbill there |
|---|---|---|---|---|
| Popinet 3D poly, maxCellSize 0.0195, N = 64 | 0.991 h_N (all band cells equal) | 0.236 | 0.292 h_N (box edge) | 1.476 |
| stationary poly r13p8, N_CELLS 84 | 1.111 h_N | 0.198 | 0.247 h_N (boundary slab) | 1.889 |

Reading, in order:

1. **At the interface both cases are inside the limit**, at the intended safety factor. The
   capillary limit is a condition on cells that CARRY the capillary force, and the band cells
   of both meshes are uniform to a fraction of a percent.
2. **The far-field slivers are 1.5 to 1.9 times ABOVE the local limit.** They carry no surface
   tension, so no capillary wave is under-resolved there. It matters only for a case whose
   interface can reach a wall or a box edge; such a case must pin the step to the smallest
   BAND cell, not to the interface cell.
3. **The stationary polyhedral rung runs 16 % below its own law**: `N_CELLS = 84` describes
   h = 7.143e-05 m while cfMesh made 7.937e-05 m (the band check reports `pinRelError` 0.100,
   suggested pin 76). It is conservative, not wrong, but that rung is not dt-matched to its
   hexahedral twin. Re-pin to 76 before any dt-matched comparison.
4. The advective and viscous numbers are far from their limits everywhere: Co = 0.0165 and
   nu dt/h^2 = 0.0062 at the interface, Co = 0.056 in the smallest cell.

## 5. Lichtenberg — what is running

Login: `ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de`
Repo on the parallel file system: `/work/scratch/tm83tomy/leia`
Account `special00004`. Every job **must** set `--mem-per-cpu`.

| job | what | limit | output |
|---|---|---|---|
| `55048916` `leia-gate2D` `long` | **methodGate2D, FIXED** (2026-09-27 02:10, commit 1150e68, stamps g1150e68): the coupled-face density fix, the droplet-metric fix and `translatingSeamNp1` (section 11.14), all seven candidates, 56 arms. Artefacts checked before sbatch. The pre-fix run `55044205` and the translating re-run drivers `55047550`-`55047554` were stopped by id at 02:07, stragglers only; their studies are preserved as `methodGate2D_*_pre-20260927-*` and `methodGate2D_summary_pre-20260927-020856` (section 11.15). | 7 d (orchestrator) | `/work/scratch/tm83tomy/leia/studies/methodGate2D_*` |
| `54354379` `leia-curv` `long` | **interFoamDroplet2D** — re-running the `N` = 512 arm only (the other three are complete at the full 0.1 s horizon with `interFoam.csv` present). 106689 steps at the measured 1.52 steps/s = ~19.5 h. Replaces the arm lost to the cleanup bug above. | 28 h | `studies/interFoamDroplet2D/` |
| DONE | **filterOffAmplifier3D** 4/4, **upwindConvection2D** 8/8, **upwindConvection3D** 4/4, **filterThetaScaling3D** 6/6 — all analysed, section 4. | — | `studies/*/` |
| DONE | **stationaryDroplet3Dwide**, **cellCentreInverseFiltered512**, **domainSizeControl10R/6R/4R**, **psiOuterCorrectorsGain3D**, **ddtOrderGain3D** | — | `studies/*/` |
| `54477820` `leia-curv` `long` | **stationaryDroplet3DrefinedWB** GC (2026-09-04): the static-refinement mesh rule as a serial `case_pre` job + the constant-curvature well-balanced gate on the refined mesh, np 4, two arms x 921 steps. From `/work/scratch/tm83tomy/leia-curvature`. | 7 d (orchestrator) | `studies/stationaryDroplet3DrefinedWB/` |
| `54477891`-`54477895` `leia-curv` | **static-refinement ladder** (2026-09-04 evening, submitted after the hanging-node gate passed): orchestrators for `stationaryDroplet3Drefined` (fine N = 60/76/96/120, np 8), `stationaryDroplet3DrefinedL2`, `stationaryDroplet3DrefinedBall` (controls at 120), `stationaryDroplet3Duniform` (60/76/96, np 32) and `stationaryDroplet3Duniform120` (1.73M cells, np 64, ~90 core-h). Read with `make_refined_equivalence_table.py` when ALL arms of a pair are complete -- never before. | 7 d (orchestrators) | `studies/stationaryDroplet3D{refined*,uniform*}/` |
| DONE | **polyDroplet3D_r13p8 / r18p9 / r25p6** all complete to t = 0.025 (3813 / 6028 / 9650 steps; section 4) and the **static-refinement ladder + controls + polyDroplet3Drefined_r13p8** all complete (section 4, DECIDED). | — | `studies/polyDroplet3D_*`, `studies/stationaryDroplet3D{refined*,uniform*}` |
| (superseded) | **polyDroplet3D_r18p9** (1.46M cells, np 32) at t = 0.0171 / 0.025 and **polyDroplet3D_r25p6** (3.6M, np 64) at t = 0.0054 / 0.025; **polyDroplet3D_r13p8** DONE (3813 steps, section 4). | 23 h | `studies/polyDroplet3D_*/` |

Not from this work, do not cancel: the SDPLS session's jobs in
`/work/scratch/tm83tomy/leia` (`of-bo-cht-*`, `23fbd13d-*`, `leia-studies` on
`long`). **Curvature work runs only from `/work/scratch/tm83tomy/leia-curvature`
with `$HOME/OpenFOAM/curvature-v2512` binaries and job name `leia-curv`;** never
pull, stash, `Allwmake` or edit `profiles/*` in theirs.

> **First launch of these two (jobs 54140311/312) was thrown away.** Both timed
> out at 4 h having advanced 111 of 4714 steps — not physics: snakemake's
> jobstep wrapper was confining all 8 ranks to one CPU. Fixed in
> `profiles/slurm` (`--cpu-bind=none`, commit `aad3284`); measured 0.0077 ->
> 86 steps/s. Check `wall/CPU` (ClockTime/ExecutionTime) on any cluster study:
> `~np` means confined, `~1` means healthy.

Score the two footEval studies on **r(A2h)** — the corrugation growth rate, the
order parameter — not on t_blow, whose e-fold count varies 5.4–13.3 across the
matrix. Report **volume and shape error together**; the N=64 local smoke already
showed them disagreeing in sign (footEval 3.3x better on volume, 1.4x worse on
shape, on the stationary control).

Check what is yours at any time:

```
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "squeue -u tm83tomy"
```

Watch the parasitic-current trace grow (`TIME,maxMagU` is the first two columns):

```
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "tail -1 /work/scratch/tm83tomy/leia/studies/stationaryDropletFootEvalFace/stationaryDroplet2D_00000/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv | cut -d, -f1,2"
```

A finished run either **blows up** — a floating-point exception with `maxMagU`
past 1e50 and the time step collapsed, which is a *result*, not a crash — or
reaches `endTime`. Both leave the full CSV.

**Other jobs on this account are not from this thread.** A separate study
orchestrator (`leia-studies`, and the snakemake-spawned hash-named jobs) runs the
transport/SDPLS studies. Do not cancel those.

## 6. Lichtenberg — how to run things

Pull the newest code first, then rebuild what you touched:

```
cd /work/scratch/tm83tomy/leia && git pull --rebase
source $HOME/OpenFOAM/OpenFOAM-v2512/etc/bashrc && ./Allwmake
```

`./Allwmake` builds the library, all solvers and all test apps. To rebuild one
target only, e.g. `wmake applications/solvers/leiaSemiLagrangianLevelSetTwoPhaseFoam`.

**Gotcha that has bitten twice:** sourcing the OpenFOAM `bashrc` returns 1 on its
last internal call, so any script with `set -e` dies silently at that line. Wrap
it as `set +eu; source ...; set -e` — the same thing `workflow/Snakefile`'s `sh()`
helper does.

**Static gates + gain (serial, minutes, no MPI).** These are the cheap screening
runs — a new delivery should be scored here before any coupled run:

```
cd /work/scratch/tm83tomy/leia
snakemake --workflow-profile profiles/local --nolock \
  --configfile config/faceCurvatureDroplet2D.yaml --config export_slides=False
snakemake --workflow-profile profiles/local --nolock \
  --configfile config/faceCurvatureSphere3D.yaml --config export_slides=False
```

Both apps run per case automatically: `leiaTestMeanCurvature` writes
`leiaTestFaceCurvature.csv` (accuracy) and `leiaTestCurvatureNoiseGain` writes
`leiaTestCurvatureNoiseGain.csv` (gain), side by side in each case directory.

**Coupled droplet runs (MPI).** Prepare on the login node, then submit the solve
as a standalone `sbatch` — this is the pattern that works:

```
snakemake --workflow-profile profiles/local --nolock \
  --configfile config/stationaryDropletCellMean.yaml --until decompose --cores 4
```

then submit; a ready-made script is on the cluster at
`/work/scratch/tm83tomy/leia/submit_cellmean.sh` (edit the config name, the job
name and the time limit at the top). Keep 2D runs at **8 ranks** with time limits
sized to the measured pace (~0.03 s of physical time per wall-clock hour at N=128
on 8 ranks) — do not pad to 12 h or 48 h.

**Do not** delete `processor*/` subdirectories with a filter like
`! -name 0`: that removes `processor*/constant` and with it the decomposed mesh.
Use `decomposePar -force` to rebuild if it happens.

**Bring results back** (raw output travels by rsync, never by git):

```
make pull-study STUDY=stationaryDropletCellMean
```

Available configs for this thread: `config/stationaryDropletStableFoot.yaml`
(per-face), `config/stationaryDropletCutCell.yaml` (cut-cell),
`config/stationaryDropletCellMean.yaml` (cell-mean),
`config/faceCurvatureDroplet2D.yaml` and `config/faceCurvatureSphere3D.yaml`
(static gates). `workflow/README.md` documents every study.

## 7. Next, in order

*(2026-08-14: items 1 and the psi-transform half of item 3 are DONE and measured
— symmetric face averaging lost the order (plan sec. 14), and the non-parallel
foliation is now gated directly by `config/faceCurvatureEllipsoidPsi2D.yaml`
(plan sec. 17). The time/coupling axis is closed: capillary-dt sweeps, GAMG/
decomposition/adaptivity exonerations, the psiOuterCorrectors falsification and
the x_d kernel verification are plan sec. 16. THE order parameter is now the
corrugation growth rate r(A2h) ~ 14–160 1/s (N = 64–256), nearly dt-independent
at N=256 — every successful lever so far bought prefactor only. Leads: the
closestPointNewton evaluation inverts to 2nd order with a 46x smaller constant
than the production delivery under the broken foliation, when the fit is exact
(sec. 17.3, noise gain unmeasured); production itself is CONFIRMED second order
wherever the foliation is parallel — sec. 17.1 corrected; and item 2 below
remains untouched.)*

1. **Done — superseded.** (Symmetric face averaging: measured order 1.10, plan
   sec. 14. The gain–order trade-off on the delivery axis is closed.)
2. **Fix the signed-distance assumption where it actually survives.** It is not in
   the curvature — it is in the phase indicator, which locates the interface with a
   *linear* least-squares fit and a first-order `psi/|grad psi|` offset
   (`applications/solvers/leiaSemiLagrangianLevelSetTwoPhaseFoam/faceAreaFraction.H:154-161`
   and `src/leiaLevelSet/phaseIndicator/geometricPhaseIndicator.C:130-140`), so it
   sits in `snGrad(alpha)`, the other factor of the CSF force. The Hessian-corrected
   root already exists as `offsetDistance` and costs zero extra derivatives. It
   moves `alpha`, so it must be re-gated on transport and volume conservation.
3. **Done — see section 4.** The varying-curvature gate now exists
   (`config/faceCurvatureEllipse2D.yaml`, `cases/ellipseDroplet2D`) and is what
   retracted the cell-mean adoption. Two follow-ons remain worth doing: a 3D
   companion (a torus — exact signed distance with non-constant mean curvature) to
   confirm the same ranking in 3D, and a ψ-transform arm
   (ψ → ψ·(1 + b cos mθ), zero set held fixed) which is the only way to exercise
   the non-parallel-foliation regime, since every signed-distance gate has D = 0.
4. **Test the mechanism on data already owned, no new runs.** ψ is written at
   t = 0, 0.02, …, 0.10 in the cell-mean N=128 case. Compute
   D = Δ_Γ(ln\|∇ψ\|) − \|∇_Γ ln\|∇ψ\|\|² there and check whether d·D accounts for the
   band curvature error going 70 → 187 → 1100 1/m as `minGradPsiBand` falls. Noise
   is irrelevant for a diagnostic, so the wide stencil that could never go in the
   solver is fine here.
5. Still open from the program document: T1.3 (frozen-band event characterization)
   and T2 (offline anisotropic-fit study).

**Acceptance criterion** for any future curvature delivery, checked in the same
table: `G h^2 <= 0.65` **and** fitted `E_L2` order `>= 1.9` **on the ellipse gate,
not on the circle**. A candidate that meets
only the second is, on the recorded evidence, a regression.

## 8. Repository sync

Hub is GitHub `leia-openfoam/leia`, branch `development`. Code moves by git; raw
simulation output (`studies/`, `runs/`) moves by rsync and is git-ignored, along
with `.snakemake/`, built deck `*.html` and article PDFs.

At the time of writing: laptop, GitHub and Lichtenberg are all on the same commit.

The laptop working tree also carries uncommitted regenerated study tables and
figures from a **different** thread (the linear/nSL semi-Lagrangian studies) and a
cluster stash `stash@{0}` with the same. Those are deliberately not committed
here — they belong to whoever is running those studies.

## 9. SDPLS thread — sync state (2026-09-22)

The source-term line (SDPLS) is developed in a separate session from the curvature work
of sections 0-8. This section records the state of its three repositories and the actions
of 2026-09-22. Nothing in sections 0-8 was edited for it.

### 9.1 Where the three repositories stand

| location | at the start of 2026-09-22 | after this sitting |
|---|---|---|
| laptop `development` | 32a0d9b | the commits of 9.2, pushed |
| GitHub `origin/development` | 32a0d9b | same as the laptop |
| cluster `/work/scratch/tm83tomy/leia` (the SDPLS session's clone) | b3aa65e (2026-08-19), 221 commits behind | b16fc41 (fast-forwarded 2026-09-22 16:16), then the record commit of 9.5 |
| cluster `/work/scratch/tm83tomy/leia-curvature` (curvature session) | 81d04e7 | 32a0d9b (fast-forwarded 2026-09-22 11:20) |

The SDPLS code (`src/leiaLevelSet/sdplsSource/**`) has not changed since 4923800 (2026-08-26).
The SDPLS clone lacks five code commits of 2026-08-20 to 2026-08-26 (8d8467e, ef7341b, dc4d835,
e6ee5e1, 4923800), the configs `sdpls1Dstretch`, `sdplsRdivCoefficientError2Dvortex`,
`sdplsRdivProductRule2Dvortex` with `cases/1Dstretch`, and the article, deck and table commits
of 2026-08-20 to 2026-08-28 (a50d235, e346d50, 92a81ee). Its article is the 112 KB version;
upstream is 206 KB.

### 9.2 What this sitting changed on the laptop

- 246c96e: seventeen per-study result tables versioned under
  `docs/sdpls-level-set/sdpls-article/data/tables/` (13 copied byte for byte from the cluster
  clone, where they were untracked; 4 inputs of the generated convergence tables from the
  laptop's `studies/` tree), and one Reproducibility paragraph in `sdplsLevelSet.tex` that
  names them. PDF rebuilt (52 pages).
- 169172e: the negative-results deck caught up with the article: stacks 3 and 4 retracted in
  place (reversed-sign branch), five stacks added, 10 stacks, 26 slides, every number traced
  to an article line (245 numbers, 0 misses). Visual check in a browser pending.
- 7825401: the SDPLS planning briefs and the combined-source note (not implemented).
- the `workflow/README.md` SDPLS section; this section; the CLUSTER.md note of 9.3; the
  `run-studies.sbatch` hook of 9.4.

Laptop gate (before any commit): the six cases `1Dstretch_00000..00002` and `00009..00011` of
`studies/sdpls1Dstretch` (serial, run on this laptop at 093e3a4-dirty on 2026-08-26) were re-run
with the current binary (`libleiaLevelSet.so` of 2026-09-10, up to date with HEAD). Both
`leiaLevelSetFoam.csv` and `gradPsiError.csv` reproduce byte for byte: 12 comparisons with
`compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`, 12 PASS.

### 9.3 Findings about the SDPLS clone, measured 2026-09-22

- **Four modified tracked tables** (`sdpls_convergence*.csv`, `convergence_orders*.tex`) are
  not data. The clone's `studies/sdplsConv3Dshear/sdplsConv3Dshear_errors.csv` carries an EMPTY
  `oscillation` column (an older `aggregate.py`), so `make_convergence_table.py` did not blank
  the t = T gradient columns of the 3D shear rows. Repair: re-aggregate that study in place
  (CLUSTER.md, "Aggregate in place"), regenerate, expect `git diff` empty.
- **Thirteen untracked tables** in `docs/sdpls-level-set/sdpls-article/data/tables/` are now
  tracked upstream with identical bytes (246c96e). Before the pull they are moved aside; after
  it they are compared with `cmp` and deleted.
- **Binary provenance.** `$HOME/OpenFOAM/tm83tomy-v2512/platforms/*/lib/libleiaLevelSet.so` was
  rebuilt on 2026-09-09 at 11:00:40 from the curvature clone (that clone pulled 0046961 at
  11:00:20); it contains the `compositeFlux` and `exponentialImplicit` symbols of 2026-08-26,
  while the SDPLS clone at b3aa65e has object files and build logs of 2026-08-19. Any SDPLS run
  launched from that clone after 2026-09-09 ran a library about 200 commits ahead of its own
  source. `sacct` for 2026-09-15 to 2026-09-22 shows no leia job; before trusting an SDPLS
  result of that period run
  `sacct -u tm83tomy -S 2026-09-09 -X --format=JobID,JobName%30,State,WorkDir%60 | grep '/leia$'`.
- **Modification-time sweep.** Between 10:59 and 11:12 on 2026-09-22 every file and directory
  under `/work/scratch/tm83tomy` received a fresh mtime, content unchanged where checked. File
  ages on that scratch mean nothing for that day: `foam_log_state.sh` `age=`, and Snakemake's
  `--rerun-triggers mtime`. Dry-run every study before launching it (9.5).

### 9.4 The pin, decided 2026-09-22

The SDPLS session pins its binaries to `$HOME/OpenFOAM/sdpls-v2512`. `run-studies.sbatch`
sources `$PWD/.leia_env` after `etc/bashrc` when that file exists, and does nothing otherwise.
The clone-local `/work/scratch/tm83tomy/leia/.leia_env` (unversioned; listed in
`.git/info/exclude`) exports `WM_PROJECT_USER_DIR=$HOME/OpenFOAM/sdpls-v2512` and the
`FOAM_USER_APPBIN`, `FOAM_USER_LIBBIN`, `PATH`, `LD_LIBRARY_PATH` overlay of SLURM.md 1.1. The
default dir `tm83tomy-v2512` is rebuilt from the pulled clone as a consistent fallback.

**MEASURED 2026-09-22 16:28 (job 54823248): the driver-side hook alone does NOT reach the
ranks.** A job submitted from the pinned driver shell, whose script runs the committed
profile's `env_preamble` (`module purge; module load ...; source etc/bashrc`), resolves
`leiaLevelSetFoam` and `FOAM_USER_LIBBIN` to `tm83tomy-v2512`: the preamble's `etc/bashrc`
resets `WM_PROJECT_USER_DIR` and puts the default dirs first again. So the SDPLS session's
solves run the DEFAULT dir today, which is consistent because 9.5 rebuilt it from b16fc41. The
pin becomes effective only when the job side sources the overlay too: one inert clause
`; [ -f "$PWD/.leia_env" ] && . "$PWD/.leia_env"` at the end of `profiles/slurm/config.yaml`
line 132. That line is the one the curvature clone edits locally, so committing the clause
makes that clone's next `git pull --ff-only` abort until its edit is stashed and re-applied
(or replaced by its own clone-local `.leia_env`). DECISION PENDING: commit the clause, with
that coordination, or stay on the default dir. After every launch, whichever way:
`grep -m1 '^Exec' studies/<study>/<case>/log.leiaLevelSetFoam` tells which dir ran.

### 9.5 Cluster procedure and verdicts (executed 2026-09-22 16:15-16:30 by this session, authorized)

Logs: `/work/scratch/tm83tomy/leia-sync-20260922/log/` (one file per step). Gate scratch:
`/work/scratch/tm83tomy/leia-gate-20260922/` (kept, small). Rollback anchor in the clone:
branch `sdpls-pre-pull-20260922` = b3aa65e. Job ids appended to `.my_jobs`: 54822859,
54823068, 54823248 (all `leia-sdpls-gate`, all COMPLETED). No SDPLS job ran between
2026-09-09 and 2026-09-22 (`sacct`), so no result was produced with the mismatched pair.

1. **Fast-forward** b3aa65e -> b16fc41 (228 commits). The 13 untracked tables were moved
   aside, compared with `cmp` after the pull (13 of 13 identical) and the aside copies
   removed. The clone has no modified tracked file left.
2. **The four regenerated tables.** Cause confirmed: `studies/sdplsConv3Dshear/
   sdplsConv3Dshear_errors.csv` had an empty `oscillation` column. Re-aggregated in place
   (`aggregate.build_database` over 36 cases; copies `*.pre-reaggregate-20260922` kept): the
   column is `on`, and the studies copy now carries four columns more than the tracked docs
   copy (`surfaceTensionForce`, `psiDdt`, `gradientErrorMax`, `gradientErrorMaxHalf`), every
   shared column identical. `make_convergence_table.py --method sdpls` then reproduced the
   committed tables exactly: `git diff` of the tables dir is EMPTY. Trap: the login shell's
   `python3` is miniconda 3.14 without numpy; the workflow's interpreter is the snakemake
   shebang `/shared/spapps_2026_01/gcc-11.5.0/python-3.11.14-*/bin/python3`.
3. **Builds** from the pulled clone: `sdpls-v2512` in 2 min 5 s (0 errors, 22 binaries,
   `compositeFlux` present), `tm83tomy-v2512` relinked in 8 s from the same objects;
   `curvature-v2512` untouched (2026-09-10 13:52).
4. **Gate job 54822859** (mpsd0001, 39 s, np = 4, both cases 129 steps, `Exec` names
   `sdpls-v2512` because the gate script sourced the overlay itself):
   - noSource control (`sdplsConv2Dvortex/2Dvortex_00000`, reference a2175d1-dirty of
     2026-08-12): `leiaLevelSetFoam.csv` identical at tolerance 0; `gradPsiError.csv`
     identical except the three strain-diagnostic columns `NARROW_MIN_R`, `NARROW_MEAN_R`,
     `NARROW_MAX_R`. `leiaSetFields.csv` identical.
   - R arm (`sdplsExpSource2Dvortex/2Dvortex_00000`, reference 40ecf59 of 2026-08-19):
     FAIL as pre-registered: 7 solver columns and 17 gradient columns differ, band gradient
     error L1 up to 1.2e-1 relative.
   - Attribution, not a regression of this sync: 30e6ba9 and 808d384 (2026-08-26,
     "setVelocity wrote FACE values into COUPLED patches: every parallel SDPLS run was
     wrong"; "The extension flux was the raw flux at every processor face") lie between the
     two references and the laptop reference 093e3a4 (2026-08-26), whose SERIAL 1D gate
     passed byte for byte (9.2). The control's signature -- transport identical, strain
     diagnostic changed -- is what a corrected `fvc::grad(U)` at processor patches produces.
     The 2026-08-19 parallel run is the defective one; the article already suspends those
     results (Section 7).
5. **Serial confirmation job 54823068** (np = 1, new binary, 9 s), serial against np = 4 of
   the SAME binary: noSource, every metric within 5.8e-6 (most below 1e-7). R arm: band
   gradient error L1 1.2e-3 and L2 2.4e-4, volume error 5.0e-4, shape 5.5e-6, whole-domain
   gradient extremes 0.94 (`MIN_MAG_GRAD_PSI`, serial 1.3e-3 against 2.2e-2 at t = 0.74) and
   0.19 (`MAX`). Against the OLD np = 4 reference the band L1 differs by 1.2e-1.
   **CORRECTED the same day (first written as "a residual decomposition dependence of the R
   path remains"; that reading was wrong).** Two measurements settle it. (a) Growth in time:
   at step 1 the serial-vs-np4 difference is 1.1e-10 in the R arm and 1.3e-10 in the
   sourceless arm, the same size and equal to the psi solver tolerance (PBiCGStab, DILU,
   1e-10); the sourceless arm stays at 1e-8 to 1e-9 for all 129 steps, the R arm grows to
   1e-7 at t = 0.17, 5.6e-3 (L2) at t = 0.42 and 3.6e-2 at t = 0.74. A seam operator would
   show at step 1; this is amplification of solver-level noise. (b) The single-variable test,
   job 54827753 (serial, same binary, same decomposition, only the psi tolerance changed from
   1e-10 to 1e-14): the R arm differs from its own tolerance-1e-10 run by 0.95 in
   `MIN_MAG_GRAD_PSI` (same step 107), 3.1e-2 in L2, 2.9e-2 in L1 and 5.7e-4 in volume, the
   same amounts as serial against np = 4; the sourceless arm by at most 4.1e-6. So the
   transport is seam-consistent, the R source path carries no remaining decomposition
   dependence, and the R arm at N = 32, T = 1 (non-reversed) amplifies solver-tolerance noise
   by seven orders over 130 steps, mostly where the far-field `|grad psi|` collapses toward
   zero (its minimum reaches 1e-3). Every `gradPsiErrorCSV` statistic is collective, so these
   are solution differences of that sensitive far field; the band metrics move 1e-3 and the
   shape 5e-6. Consequence for the SDPLS session: a seam gate on the R arm must tighten the
   psi tolerance (1e-14) or read the band metrics at a short horizon, otherwise solver noise
   masquerades as a seam defect; and the narrow-band parallel fixes of 2026-08-15 (4a73c71,
   6d144e9) are not involved, because this case's R path does not read the band
   (`GRAD_PSI fvc`, `MOLLIFIER none`) and the fixes are in both binaries compared.
6. **Pin probe job 54823248**: see 9.4. The ranks of a workflow-submitted job run the default
   dir. Consistent today; decision pending.
7. **Dry run** with the Makefile's flags (`--rerun-triggers mtime`): `sdplsConv2Dvortex` would
   re-run 6 of 42 cases, `sdplsExpSource2Dvortex` 2 of 14, because the 2026-09-22 mtime
   sweep gave some inputs a later second than their outputs, and `_solve` deletes the CSV
   first. Without `--rerun-triggers mtime` every case would re-run (params and code
   triggers). Before re-launching ANY existing SDPLS study on the cluster: `snakemake
   --workflow-profile profiles/slurm --configfile config/<study>.yaml --touch` (marks the
   outputs up to date without running), or preserve the study dir with a dated suffix.

### 9.6 Phone-runnable checks

```
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "squeue -u tm83tomy -n leia-studies"
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "tail -3 /work/scratch/tm83tomy/leia/.my_jobs"
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "cd /work/scratch/tm83tomy/leia && git status -sb | head -1"
ssh tm83tomy@lcluster5.hrz.tu-darmstadt.de "grep -m1 '^Exec' /work/scratch/tm83tomy/leia/studies/<study>/<case>/log.leiaLevelSetFoam"
```

### 9.7 Not done, on purpose

- GitHub `main` is 440 commits behind `development` (one own commit, a `.gitignore` update).
- The briefs of 7825401 are not implemented (`interfaceDefects`, `sdplsCombined`).
- `benchVortexEulerT2/T8_errors.csv` tracked under the method-comparison theme are the
  2026-07-30 curation (15 rows, no commit column); the 2026-08-12 runs (30 rows, 6228f44-dirty)
  are not versioned. That theme's call.
- The deck's visual check in a browser.

## 10. Build policy migration: per-clone binaries, stamps, the library split (2026-09-22 ->)

Plan: `docs/plan-library-split-and-build-policy.md` (63ce3ed). Decisions in its section 0.
This section is the running record of its execution; one entry per work package.

### 10.1 WP1 -- `etc/leia-env.sh`: every clone runs its own binaries

**What changed (laptop, one commit).** `etc/leia-env.sh`, sourced AFTER OpenFOAM's
`etc/bashrc`, sets `WM_PROJECT_USER_DIR` to the clone root, so binaries install into
and run from `<clone>/platforms/<WM_OPTIONS>/{bin,lib}` (git-ignored), and it removes
every OpenFOAM USER dir from `PATH` and `LD_LIBRARY_PATH` while keeping OpenFOAM's own
installation and ThirdParty. Sourced by: `Allwmake`, `Allwclean`, the Snakefile shell
helper `sh()` (after the profile's or config's `env_preamble`, so every job, local or
SLURM), `run-studies.sbatch`, `run-sink-decay.sbatch`, `workflow/Snakefile.pressure-compatibility`,
and the seven probe and arm scripts under `workflow/scripts/` that launch a leia binary.
`run-studies.sbatch` now runs the clone it was submitted FROM (`cd $SLURM_SUBMIT_DIR`);
the job name is overridden on the command line (`sbatch -J leia-curv run-studies.sbatch`).
Not changed: `profiles/slurm/config.yaml` (the helper follows its preamble), the study
configs (their `[ -f $HOME/.leia_env ]` clauses become inert when that file is retired),
the legacy OpenFOAM-v2212 `cases/*/Allrun_*.sbatch`.

**MEASURED while building it.** The first path filter of the environment file removed
every entry matching `/OpenFOAM/<name>-v2512/platforms/`, which also matched OpenFOAM's
own `OpenFOAM-v2512` and `ThirdParty-v2512`. The link of every solver then failed with
undefined `Foam::UPstream::mpi_*` and `Foam::vtk::*` references: GNU ld resolves the
transitive dependencies of shared libraries through `LD_LIBRARY_PATH`. The filter now
keeps everything under `$WM_PROJECT_DIR` and `$WM_THIRD_PARTY_DIR`.

**Laptop gates, all PASS (2026-09-22 evening).**
1. Build: 22 binaries and 4 libraries in `<clone>/platforms/linux64GccDPInt32Opt/`;
   `which leiaLevelSetFoam` and `ldd` resolve to the clone; the account default
   `tmaric-v2512` is no longer on `PATH`; sourcing twice is idempotent (one entry).
2. Relocation: `sdpls1Dstretch` cases 00001 and 00010 re-run with the relocated binary
   reproduce the published `leiaLevelSetFoam.csv` and `gradPsiError.csv` at tolerance 0.
3. Through the workflow: `snakemake --workflow-profile profiles/local --configfile
   config/sdpls1Dstretch.yaml --config studies_dir=$PWD/tmp/gate-wp1 --until solve`
   (stopped before the report rule, so no data table is rewritten): the rendered job
   shell sources the environment file directly after the preamble; all 12 cases
   reproduce both CSVs at tolerance 0 (24 comparisons); `git status docs/` unchanged.

**Cluster (both clones), 2026-09-22 22:09-22:22, all PASS.** Logs under
`/work/scratch/tm83tomy/leia-sync-20260922/log/wp1_*`.
- Preconditions: no job of either clone running or pending.
- Curvature clone: its two private overlays (`profiles/slurm/config.yaml` line 132 and
  `run-studies.sbatch`: job name `leia-curv`, its own `cd`, the `curvature-v2512`
  exports) are in `stash@{0}` there, recoverable; then fast-forward to 019ed08; build
  2 min 2 s into `/work/scratch/tm83tomy/leia-curvature/platforms/`, 22 binaries,
  `which` and `ldd` resolve there. Probe job 54840842 (profile preamble, then the hook,
  as every workflow job does): `WM_PROJECT_USER_DIR` and `which
  leiaSemiLagrangianLevelSetTwoPhaseFoam` name the curvature clone. The curvature session
  submits with `sbatch -J leia-curv run-studies.sbatch` from its clone root from now on.
- SDPLS clone: the superseded clone-local `.leia_env` removed; fast-forward to 019ed08;
  build 8 s into `/work/scratch/tm83tomy/leia/platforms/`, 22 binaries.
  - Job 54840841 (np = 4, preamble then hook, `srun` as the profile does): `Exec`
    names `/work/scratch/tm83tomy/leia/platforms/linux64GccDPInt32Opt/bin/leiaLevelSetFoam
    -parallel`; both CSVs identical at tolerance 0 to the 16:22 gate output of the same
    code (`leia-gate-20260922/exp_00000`).
  - Job 54840840, the real launcher chain: `sbatch --export=ALL,STUDY=sdpls1Dstretch
    run-studies.sbatch` from the clone root, 5 min 1 s, 63 of 63 steps, 12 cases; all
    12 cases reproduce the laptop's published `leiaLevelSetFoam.csv` and
    `gradPsiError.csv` with max relative difference 0.0 (gcc 11.5 against gcc 13.3;
    this serial 1D case is bit-reproducible across the two machines). The report rule
    rewrote `docs/.../sdpls1Dstretch_errors.csv` with the new run's provenance columns
    only; restored with `git checkout`, the clone has 0 modified tracked files. The four
    regenerated theme tables stayed identical. `studies/sdpls1Dstretch` now exists on
    the cluster (12 cases, small).
- Old install dirs and `$HOME/.leia_env` untouched until WP6; `sdpls-v2512` and the
  default dir were last written 16:19 and 16:20, `curvature-v2512` 2026-09-10.

**Follow-up, MEASURED 2026-09-23 (WP3 gate).** The strip also removed the only `pMesh` a cluster
job could find: cfMesh lives in the dedicated install `$HOME/OpenFOAM/cfmesh/platforms/<opt>/`
(25 binaries and `libmeshLibrary.so`, 2026-09-01) and was on PATH only through the retired
`curvature-v2512` overlay; the first polyhedral mesh rule after WP1 failed with `pMesh: command
not found`. `etc/leia-env.sh` now appends `$LEIA_CFMESH_DIR` (default `$HOME/OpenFOAM/cfmesh`)
AFTER the clone's own directories. The laptop received the same layout from the cfMesh files of
`tmaric-v2512` (24 binaries plus the library, copied 2026-09-23), so `pMesh` resolves there too.

### 10.2 WP2 -- a version stamp in every library, printed in every banner and case

**What changed (laptop, one commit, 2026-09-23).** `etc/leia-stamp.sh <dir> <library>`
writes `<dir>/leiaStamp_<library>.C` (git-ignored) with one static registrar object
carrying `git describe --always`, plus `-dirty` when `src`, `applications`, `workflow`,
`cases` or `config` has uncommitted or untracked changes -- the same rule as the
`gitCommit` column of `materialize.py`. It rewrites the file only when the stamp changed,
so wmake recompiles exactly then; `Allwmake` calls it before `wmake src/leiaLevelSet`.
`src/leiaLevelSet/leiaVersionRegistry.{H,C}` collects the registered pairs; the five
solvers call `leia::reportVersions(Info)` and `leia::writeVersions(runTime)` right after
`createTime.H`, which prints `leia library <lib> : <stamp>` in the banner and writes the
same lines to `<case>/leia.version` (master rank, `runTime.globalPath()`).
`aggregate.py` reads that file into the column `libStamps` of `<study>_database.csv` and
`<study>_errors.csv`, next to `gitCommit`. A pulled-but-not-rebuilt clone then shows a
stamp that differs from `gitCommit` in every table and every log.

**Laptop gates, all PASS.** Build 1 min 6 s (the library recompiled for the new units);
the stamp file is generated and ignored; the stamp string is in the `.so`. Published case
`sdpls1Dstretch/1Dstretch_00001` re-run with the stamped binary: banner line present,
`leia.version` present, both CSVs identical at tolerance 0. `leiaTestSdplsSource`: 89
passed, 0 failed. Workflow run of `sdpls1Dstretch` up to the `aggregate` rule into a
scratch tree: `libStamps` present in the database and the errors table with the value
`libleiaLevelSet shared-method-config-2026-09-01-135-gf05d03c-dirty`, all 12 cases at
tolerance 0 against the published study, no data table touched. Note: on this laptop
the stamp reads `-dirty` as long as the curvature thread's two untracked scripts sit
under `workflow/`, exactly as `gitCommit` does; the stamp follows the same rule on
purpose. The mismatch test (clean binary, dirtied source, no rebuild) runs on the SDPLS
cluster clone, whose code paths are clean: see the cluster entry below.

**Cluster (both clones), 2026-09-23 11:09-11:13, all PASS.** Logs under
`/work/scratch/tm83tomy/leia-sync-20260922/log/wp2_*`. No job of either clone was running.
Both clones fast-forwarded to cc79df4; `Allwmake` generated the stamp and rebuilt in about
50 s each; both `.so` files carry `shared-method-config-2026-09-01-136-gcc79df4` -- no
`-dirty`, because both clones have clean code paths.
- SDPLS clone, np = 4 (job 54871894): `Exec` names the clone's `platforms/`; the banner
  prints `leia library libleiaLevelSet : shared-method-config-2026-09-01-136-gcc79df4`;
  `leia.version` lies in the case root only (not in the processor directories); both CSVs
  identical at tolerance 0 to the 2026-09-22 16:22 gate output of the same physics code.
- Curvature clone, serial (job 54871895): `which` resolves its own `platforms/`; the same
  banner line and case file; the 1D case `1Dstretch_00001` reproduces the SDPLS clone's run of
  2026-09-22 at tolerance 0 -- two clones, one commit, identical binaries in effect.
- Mismatch test in the SDPLS clone: an untracked probe file under `workflow/` makes
  `materialize._git_commit()` read `cc79df4-dirty` while the built binary's banner still reads
  `...-gcc79df4`; the stamp script would write `-dirty` on the next build. A pulled or
  edited clone that was not rebuilt is therefore visible in every log and, through
  `libStamps`, in every table. Probe removed; code paths clean again.


### 10.3 WP3 -- `libleiaLevelSet` split into `libleiaCore` and seven method libraries

**What changed (branch `wp3-library-split`, one commit, 2026-09-23 evening).** One `Make/`
per part under `src/leiaLevelSet/`: `libleiaCore` (`profile`, `narrowBand`, `phaseIndicator`,
`velocityModel`, the version registry), `libleiaSdplsSource`, `libleiaSemiLagrangian`,
`libleiaVelocityExtension` (links SemiLagrangian), `libleiaRedistancer`, `libleiaVolumeCorrection`,
`libleiaSurfaceTension` (with `fvOptions/semiImplicitCapillaryForce`, moved by `git mv` under
`surfaceTensionForce/`; no line of code changed), `libleiaAdvection` (links SdplsSource,
SemiLagrangian, VelocityExtension). `schemes/levelSetBlended` stays uncompiled, as it was in the
monolith. Every library links with `--no-undefined` and carries its own version stamp; `Allwmake`
builds the eight in dependency order, removes a stale `libleiaLevelSet.so` and the monolith's
leftover objects, and runs `etc/leia-check-deps.py` first, which prints the header includes
between the parts and refuses one that the link graph does not cover. Each solver links every
library it can select a model from (`README.md`, Build: the library table and the link matrix);
the 12 test applications and 2 utilities that linked the monolith link what their headers use.
Documents in the same commit: `CLAUDE.md`/`AGENTS.md` (build bullet), `README.md`,
`workflow/README.md` (Install), `CLUSTER.md` (stamp paragraph), `docs/IMPROVEMENTS.md` (the
ownership table names the library of every owned source; the index is now versioned), the
comments of `cases/sdplsSourceUnit/Allrun.sh`, `profiles/local8/config.yaml` and
`psiConservationCSV.H`. Not edited: `METHOD.md` line 35 still names `libleiaLevelSet` (thread C's
file; the owner decides).

**Laptop: build only.** The user's instruction of 2026-09-23 evening: no case runs on the laptop,
every rung runs on Lichtenberg. Build in a separate worktree (`/home/tmaric/OpenFOAM/repos/leia-wp3`,
its own `platforms/`, the main clone's binaries untouched): 2 min 10 s with 16 compile jobs; 8
libraries and 22 binaries; no link error at the first attempt, so the dependency table of the
plan's section 1 is complete; `etc/leia-check-deps.py` prints exactly its 9 edges and PASS; `ldd`
of the 22 binaries shows the link matrix and no `libleiaLevelSet`; every `.so` carries the stamp
`shared-method-config-2026-09-01-137-g5614bdc-dirty` (dirty: the uncommitted split itself).

**Gate (Lichtenberg, every rung, tolerance 0) -- pending.** Baselines run with the pre-split
binaries of the SDPLS clone (`cc79df4`, HEAD 5614bdc) into
`/work/scratch/tm83tomy/leia-wp3-20260923/baseline` (drivers 54887761, 54887767, 54887768, poly
arms 54887764-66); the split runs from its own clone `/work/scratch/tm83tomy/leia-wp3split` into
`.../split`; the polyhedral rung reuses the baseline meshes (`advect_bound_arm.sh`). The verdicts
follow in the next commit of this section.

**Gate (Lichtenberg, every rung, tolerance 0) -- PASS, 2026-09-23 19:22-22:23.** Scratch tree
`/work/scratch/tm83tomy/leia-wp3-20260923/{baseline,split}` (logs in `log/`, scripts `wp3_*.sbatch`,
`wp3_compare.py`); no case ran on the laptop (the user's instruction of that evening). Baseline:
the pre-split binaries of the SDPLS clone (`cc79df4`, HEAD 5614bdc), stamp
`shared-method-config-2026-09-01-136-gcc79df4`. Split: a third, temporary clone
`/work/scratch/tm83tomy/leia-wp3split` on branch `wp3-library-split` at a235d0a, built in 175 s,
stamp `...-138-ga235d0a` in all eight libraries. Both sets ran through the same driver into two
trees; every CSV in every case root was compared pairwise with `compare_metrics_csv.py --tol 0
--skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`. Rungs, all PASS:

| rung | cases (steps) | CSV pairs |
|---|---|---|
| unit `leiaTestSdplsSource` | 89 passed, 0 failed, in both trees | -- |
| exact 1D `sdpls1Dstretch`, serial | 12 (82/111/171/295) | 36 |
| seam `seamConsistency3Dserial`, `...par4` (np 4) | 2 + 2 (20) | 8 + 8 |
| coupled SL two-phase `stationaryDroplet3DbitIdentity`, serial | 1 (65) | 4 |
| `leiaLevelSetFoam` np 4: `sdplsExpSource2Dvortex` N 32 | 2 (both schemes) | 6 |
| coupled Eulerian two-phase `sdplsPsiBudgetDroplet2D` N 32, np 8 | 2 completed (1667) + 1 identical abort | 9 |
| `leiaRedistancedLevelSetFoam` np 4: `bulkVortexGRL` N 32, T 0.5, four redistancers | 4 (74) | 12 |
| hex 2D `advConv2Dtranslation`, np 8, 3 bounds x N 32-256 | 12 | 36 |
| hex 2D `advConv2Dvortex`, np 8, 3 bounds x N 32-256 | 12 (153/255/463/883) | 36 |
| hex 3D `advConv3DshearHex`, np 48, 3 bounds x N 32/64/128 | 9 (374/703/1362) | 27 |
| poly 3D `advConv3DshearPoly`, np 48, shared mesh per resolution: 49 911, 347 073, 2 389 233 cells | 3 bounds x 3 meshes (967/1989/3945) | 27 |
| loading: `ldd` of the 22 binaries in the split clone | the link matrix of `README.md`, no `libleiaLevelSet` | -- |

CORRECTED 2026-09-29: the `advConv2Dtranslation` row ran the REVERSED translation (11.19);
its 36 pairs are void, and the equivalence of the hex 2D rung rests on the vortex row.

209 CSV pairs compared, 0 differences. The polyhedral rung built each mesh ONCE (plain
`pMesh` jobs 54889779/82/85, digests 7e22acf1fbc9, 133ef0399684, 73ac6afbe5c8) and
`advect_bound_arm.sh` copied it into both trees' arms, so the cfMesh non-reproducibility never
enters the comparison. The split solvers print one stamp line per loaded library
(`leiaSemiLagrangeLevelSetFoam`: Core and SemiLagrangian; `leiaLevelSetFoam`: seven).

**Two findings about the current code, not about the split (both trees behave the same).**
1. `leiaLevelSetTwoPhaseFoam` writes its metrics to `leiaLevelSetFoam.csv`
   (`errorCalculation.H` line 37), but the workflow's solve rule waits for `<solver>.csv`, so every
   study of that solver ends in `MissingOutputException` after a completed run; `psiConservation.csv`,
   `capillaryFluxResidual.csv` and `leiaLevelSetFoam.csv` are written and were compared here.
2. The `Rdiv` arm of `sdplsPsiBudgetDroplet2D` aborts at step 1 in the coupled solver:
   `FOAM FATAL IO ERROR: Entry 'velocityModel' not found in dictionary "system/fvSolution"`
   (`sdplsRdiv.C` line 444, since ef7341b: the divergence form reads the prescribed velocity model,
   which a coupled case has not). The workflow records it as a diverged result. Both are for the
   SDPLS thread to decide; nothing in this work package changes them. **Both fixed 2026-09-24,
   on the user's instruction: see 10.4.**

**Three traps met on the way, all recorded.** (a) A command-line `--config` replaces the slurm
profile's `config:` list (CLUSTER.md, SLURM.md): the first baseline pass ran `mpirun` in one-task
steps and was voided (jobs cancelled by id, tree removed). (b) `pMesh` was on no job's PATH after
WP1 (10.1 follow-up above). (c) `foam_log_state.sh` printed "0 0" for a zero-step log (fixed,
4940440). The `advConv3DshearPoly` study lists each arm twice (`N_CELLS` 32 and 64 from
`cases/3Dshear_poly.parameter`); the gate meshed the N 32 case of each resolution.

**Merge and production clones (2026-09-23 23:20-23:37).** `development` fast-forwarded to 88e9480 on the laptop
(the split a235d0a plus four follow-up commits: the helper fix, the `--config` note, the
cfMesh environment line, the 10.1 follow-up) and pushed, then c6944e6 (`/agent-input/` in
`.gitignore`); both cluster clones pulled and rebuilt into their own `platforms/` (eight
libraries, no monolith, 22 binaries, `leia-check-deps` PASS, `pMesh` resolved; stamps
`...-142-g88e9480` in the SDPLS clone and `...-143-gc6944e6` in the curvature clone, the
commit each clone was built from), and each ran the probe set (unit, the 12 serial 1D
cases, the two np 4 cases) against the baseline tree: 42 CSV pairs each (12 serial 1D cases and the two np 4 cases, three CSVs per case)
identical at tolerance 0, unit 89 of 89 in both, no binary loads `libleiaLevelSet`
(drivers 54898114 and 54898205, trees `final-leia` and `final-leia-curvature`). The temporary split clone
was removed. Laptop: the main clone rebuilt after the merge; the worktree and the branch removed.

The scratch tree `/work/scratch/tm83tomy/leia-wp3-20260923` (baseline, split and probe results,
logs, driver scripts) stays as the gate's evidence until 2026-09-30; the temporary clone
`leia-wp3split` was removed on 2026-09-23. Next in the plan: WP4 (touch every finished study once,
then the launch guard) and WP6 (retire the old install folders after the first real runs).

### 10.4 WP4 -- study safety: touched once, guarded every time; two SDPLS fixes

**What changed (development, 2026-09-24 morning, three commits).**
1. `workflow/Snakefile`: the solve rule waits for `SOLVER_CSV`, the file the solver writes;
   for `leiaLevelSetTwoPhaseFoam` that is `leiaLevelSetFoam.csv`, for every other solver
   `<solver>.csv` as before. The dry-run DAG of every other study is unchanged by construction.
2. `src/leiaLevelSet/sdplsSource/sdplsRdiv.C`: the exact-reference diagnostic reads the
   `velocityModel` dictionary with `subOrEmptyDict`; a coupled case (no prescribed velocity
   model) now takes the documented skip instead of `FOAM FATAL IO ERROR` at the first assembly.
   Kinematic cases read the same dictionary as before.
3. `workflow/scripts/guard_finished_cases.py` (new, stdlib only) runs before every `snakemake`
   the Makefile starts (`GUARD` in `studies-one` and the seven study loops): it repeats the
   launch's dry run, and if a listed `solve` job targets a case whose log is COMPLETED or
   DIVERGED it prints the cases and exits 2. `LEIA_ALLOW_RERUN=1` turns that into a warning
   (preserve the directory first). Documents: `workflow/README.md` (Run and SDPLS sections),
   `SLURM.md` 4.2, `CLUSTER.md` ("Study safety").

**Laptop.** `Allwmake` rebuilds `libleiaSdplsSource` only (3 min 21 s in total); dry runs of
`sdplsPsiBudgetDroplet2D` (solve output `leiaLevelSetFoam.csv`, 45 jobs on an empty tree) and
`sdpls1Dstretch` (output unchanged) parse; the guard on `sdpls1Dstretch` against the laptop's
finished study: 0 solve jobs listed, exit 0. No case ran on the laptop.

**Cluster -- pending.** Both clones pull and rebuild; the guard is measured on
`sdplsConv2Dvortex` before the touch pass (expected: 6 of 42 cases refused) and after (exit 0);
`snakemake --touch` marks every study directory with a config up to date (measured 2026-09-24
on a scratch copy with one CSV removed: touch creates no file); the probe set (unit, 1D with
its Rdiv arms, np 4) is compared with the WP3 baseline tree at tolerance 0; and the N 32 arms of
`sdplsPsiBudgetDroplet2D` run through the fixed solve rule, the Rdiv arm included. Verdicts
follow in the next commit of this section.

**Cluster, 2026-09-24 08:39-08:58, all PASS** (logs `/work/scratch/tm83tomy/leia-wp3-20260923/log/wp4_*`,
`drv-54909721`, `drv-54909722`, `drv-54909812`). Both clones fast-forwarded to 8c36b90 and rebuilt
(only `libleiaSdplsSource` recompiled, 35 s; stamp `shared-method-config-2026-09-01-147-g8c36b90`).
- Guard, before the touch pass, SDPLS clone, `sdplsConv2Dvortex`: 6 of the 6 listed `solve` jobs
  targeted finished cases (`2Dvortex_00036` to `00041`, COMPLETED, 700 steps, CSV present); exit 2.
  That is the 2026-09-22 hazard, refused. After the touch pass: 0 `solve` jobs listed, exit 0.
- Touch pass (`snakemake ... --touch`, one dry run before and after each study): SDPLS clone 43
  studies touched, 3 already up to date, 0 dry-run failures; curvature clone 98 touched, 1 up to
  date, 0 failures. `git status docs/` is empty in the SDPLS clone; the curvature clone's 27 lines
  (5 modified and 22 untracked tables, every mtime 2026-09-22 10:59) are the curvature session's
  own state from before the pass (the 5 modified tables are the same 5 it has modified on the
  laptop). Code paths clean in both. Studies that still list jobs after the touch, all for
  outputs that never existed: 18 in the SDPLS clone, 6 in the curvature clone -- mostly
  `reconstruct`, `aggregate`, `report` of pipelines that never ran to the end, plus `solve` jobs
  over cases without a CSV (`benchVortexGRLfrozen` 2, `benchVortexVET2` 2,
  `oscillatingDropletFootEvalFace` 6, `stationaryDropletFootEvalFace` 5, `stationaryDropletRenorm`
  1; curvature clone `advConv3DshearHex` 1, `filterThetaScaling3D` 1). The guard permits those
  unless the case log says COMPLETED or DIVERGED.
- Probe sets in both clones (unit, the 12 serial 1D cases with their Rdiv arms, the two np 4
  cases): 42 CSV pairs each identical to the WP3 baseline at tolerance 0, unit 89 of 89; the 1D
  Rdiv arms print `sdplsRdiv exactRef: SKIPPED (... velocityModel 'uniaxialStrain' ...)` as before.
- Coupled Eulerian study `sdplsPsiBudgetDroplet2D`, N 32 arms through the fixed solve rule, np 8:
  all three cases COMPLETED with 1667 steps and no `MissingOutputException`; `noSource` and `R`
  identical to the WP3 baseline (8 CSV pairs); `Rdiv`, which aborted at step 1 before, runs to the
  end and prints `sdplsRdiv exactRef: SKIPPED (implicitSurface 'implicitSphere', velocityModel
  'none', parRun true)`; `aggregate.build_database` over the three cases gives 3 rows with 160
  populated columns each and the eight stamps in `libStamps`. What the Rdiv arm's numbers mean is
  for the SDPLS thread to read; this gate shows only that the arm runs and aggregates.
- The first attempt at that gate targeted the old CSV name through my scratch target selector
  (nothing ran); the second attempt, with the mapped name, is the one recorded above.

WP4 is closed. Open in the plan: WP6 (rename `$HOME/OpenFOAM/tm83tomy-v2512`, `curvature-v2512`,
`sdpls-v2512` and `$HOME/.leia_env` with a dated suffix after the first real runs from the new
folders; delete a week later; the laptop's `tmaric-v2512` keeps only its cfMesh copy, now also in
`$HOME/OpenFOAM/cfmesh`).

### 10.5 WP6 -- the old install folders retired (2026-09-24), deletion due 2026-10-01

**Condition met first.** Since WP1 every case that ran from either clone -- the WP2 probes, the
full WP3 gate (both trees), the WP4 gates and probes -- printed the clone's `platforms/` path
in its `Exec` line and the clone's stamps in its banner; the launcher chain itself
(`sbatch run-studies.sbatch` -> `make studies-one` -> guard -> snakemake) ran from each clone
today (jobs 54916369, 54916370: guard 0 solve jobs, "Nothing to be done", `ALL-STUDIES-DONE`).

**What was retired, Lichtenberg, 2026-09-24 12:27 (log `wp6_retire.log`).**
- `$HOME/OpenFOAM/tm83tomy-v2512` STAYS: its `platforms/linux64GccDPInt32Opt/lib` also holds
  `libweiFunctionObjects.so`, a library of another project on the shared account (its jobs
  `openfoam-bayesopt-cht/...` were running). Only the leia files moved, into
  `platforms/linux64GccDPInt32Opt/retired-leia-2026-09-24/{bin,lib}` (22 binaries, 4 libraries).
- `curvature-v2512` -> `curvature-v2512.retired-2026-09-24` (25 MB; its cfMesh copy is a duplicate
  of `$HOME/OpenFOAM/cfmesh`), `sdpls-v2512` -> `sdpls-v2512.retired-2026-09-24` (18 MB),
  `~/.leia_env` -> `~/.leia_env.retired-2026-09-24` (the `[ -f $HOME/.leia_env ]` clauses in the
  study configs are inert now). A plain OpenFOAM shell finds no `leiaLevelSetFoam` any more; with a
  clone's `etc/leia-env.sh` it finds the clone's, and `pMesh` in `$HOME/OpenFOAM/cfmesh`.
- Laptop, the same rule: `$HOME/OpenFOAM/tmaric-v2512` stays (36 binaries and 18 libraries of
  other projects, plus cfMesh and `run/`); its 22 leia binaries and 4 leia libraries moved into
  `platforms/linux64GccDPInt32Opt/retired-leia-2026-09-24/`. A plain shell finds no leia binary.
- Found on the way: `run-sink-decay.sbatch` sourced `$HOME/OpenFOAM/curvature-v2512/etc/bashrc`,
  a file that never existed, so it sourced nothing and stopped at `etc/leia-env.sh`; it now
  sources OpenFOAM's `etc/bashrc` (this commit).

**Verification after the retirement.** Probe drivers 54916367 (SDPLS clone) and
54916368 (curvature clone), 12:27-12:36: unit 89 of 89, `ldd` shows no monolith, the 12 serial 1D
cases and the two np 4 cases give 42 CSV pairs each identical to the WP3 baseline at tolerance 0;
every `Exec` line names the clone's `platforms/`, every banner its seven stamps, and no retired
folder is on any job's PATH. The launcher chain (jobs 54916369, 54916370) passed the guard and
found nothing to do on the two up-to-date studies. My chain-job output files were removed from
the clone roots (my ids only).

**Deletion.** On or after 2026-10-01, if both sessions have run a study from the new folders by
then, delete `curvature-v2512.retired-2026-09-24`, `sdpls-v2512.retired-2026-09-24`,
`~/.leia_env.retired-2026-09-24`, the two `retired-leia-2026-09-24` subfolders (cluster and
laptop); record the date here. Until then they are the rollback of this work package.

### 10.6 OpenFOAM-v2606 on the laptop; the davof workspace; the TwoPhaseFlow hook (2026-09-28)

**Why.** The DAVOF (dual area/volume-of-fluid) work will be developed in leia and benchmarked
against TwoPhaseFlow's plicRDF/isoAdvector through the `interFlow` reference arm. The newest
OpenFOAM on the laptop is v2606 (`$HOME/OpenFOAM/OpenFOAM-v2606`, Opt only), and TwoPhaseFlow's
upstream master was ported to it on 2026-08-19. Decision: v2606 is the standard from today,
everywhere in the repository (the cluster files too; Lichtenberg has only v2512 and needs a
v2606 source build before its studies run again).

**What changed (three commits before this one).**
- `etc/leia-env.sh`: the strip rule no longer hard-codes `-v2512`. The account default that
  `etc/bashrc` put first on the paths is captured before `WM_PROJECT_USER_DIR` is overridden and
  removed by its exact prefix, for whatever version is sourced (fallback: the bashrc's own
  formula); the `<name>-vNNNN/platforms` pattern stays for retired user dirs. New: a version
  stamp, `platforms/<WM_OPTIONS>/.openfoam-version`, written by `Allwmake`, removed by
  `Allwclean` (before sourcing), refused by `leia-env.sh` on mismatch, because v2512 and v2606
  share `WM_OPTIONS=linux64GccDPInt32Opt` and the loader cannot tell the two apart. cfMesh:
  `$HOME/OpenFOAM/cfmesh-$WM_PROJECT_VERSION` when it exists, else `$HOME/OpenFOAM/cfmesh`, with
  a warning if a stamped cfMesh belongs to another version. TwoPhaseFlow: `$LEIA_TPF_DIR`
  (default the `TwoPhaseFlow` clone next to this one) appended after leia's own directories, the
  same shape as the cfMesh hook, so the `interFlow` arm needs no study-config reference.
- One `sed` over 363 files: `OpenFOAM-v2512/etc/bashrc` -> `OpenFOAM-v2606/etc/bashrc` in 349
  study configs, `config/config.yaml`, the slurm and local8 profiles, both sbatch drivers, and
  the workflow scripts (`local-mesh-wrappers/pMesh` included).
- Docs: README, AGENTS/CLAUDE (byte-identical), requirements, Makefile, CLUSTER, SLURM, METHOD.

**The davof workspace, `$HOME/OpenFOAM/repos/davof/`.** Fresh clones, both building into their
own `platforms/`: `leia` (this branch) and `TwoPhaseFlow` on a local branch `davof` = the fork's
`feature/parasitic-currents` (the `Foam::twoPhaseFlow` inline-namespace fix for the
libgeometricVoF collision, 5aa7e9a) merged with upstream `ba10702`; no conflicts. TwoPhaseFlow got
an `etc/davof-env.sh` of the same shape as ours (account default stripped, clone-local install,
version stamp), sourced by its `Allwmake`/`Allwclean`; no `Make/files` or `Make/options` changed.
Not pushed. An untracked `davof/env.sh` sources OpenFOAM, then TwoPhaseFlow, then leia.
`$HOME/OpenFOAM/cfmesh-v2606` was built from OpenFOAM-v2606's own `plugins/cfmesh` with
`./Allwmake -prefix=<dir>/platforms/<WM_OPTIONS>` (25 binaries, `libmeshLibrary.so`, stamped);
the SourceForge-based `$HOME/OpenFOAM/cfmesh` stays the v2512 build.

**MEASURED, laptop, 2026-09-28.**
- leia on v2606: `./Allwmake` clean without any source change; `leia-check-deps: PASS`, eight
  stamps written, 22 binaries and 11 libraries in `platforms/linux64GccDPInt32Opt`, stamp `v2606`.
- Bit-identity across OpenFOAM versions: `cases/2Dtranslation` (367 steps) run with the v2512
  build of `repos/leia` (c431677) and with this v2606 build; `compare_metrics_csv.py --tol 0`
  on `leiaSemiLagrangeLevelSetFoam.csv`: 368 rows, 12 columns, max relative difference 0 in
  every column, PASS. Same result at 1e-12 and 1e-8, as it must be.
- The environment: after `etc/leia-env.sh` under v2606, zero `tmaric-v2606` entries on PATH and
  LD_LIBRARY_PATH (that directory holds a stale `libVoF.so`, `libalphaFieldFunctions.so` and
  `setAlphaField` of an unrelated build), eight OpenFOAM-v2606 entries kept, leia's directories
  first, then OpenFOAM and ThirdParty, then `cfmesh-v2606`, then the TwoPhaseFlow clone. Sourcing
  twice adds nothing. Under a v2512 shell both env files refuse with the stamp message (rc 1).
- TwoPhaseFlow on v2606: builds clean (7 executables, 9 libraries). Collision checks on
  `libVoF.so`: 41 defined symbols under `Foam::twoPhaseFlow::reconstructionSchemes`, 0 under
  `Foam::reconstructionSchemes`, 0 strong symbols shared with `libgeometricVoF.so`;
  `run/parasiticCurrents/stationaryDroplet2D` (function objects loaded) exits 0 after 20 steps,
  0 "Duplicate entry"; `interFlow -lib geometricVoF` on the same case also exits 0 with 0
  duplicates. `ldd interFlow` resolves `libVoF`/`libsurfaceForces` in the clone and
  `libalphaFieldFunctions` in OpenFOAM-v2606, nothing in `tmaric-v2606`.
- The interFlow arm through the real launch path: a temporary study (copy of
  `config/interFlowDroplet2D.yaml`; N 64, RDF, np 4, END_TIME 0.002) via
  `make studies-one`: 10 of 10 Snakemake steps, `interFlow -parallel` 94 steps to `End`, 0
  "Duplicate entry", `interFlow.csv` written by the post-solve script. The only `interFlow` on
  a v2606 path is the davof clone's (`command -v` in the driver shell). The report step's
  `make_convergence_table.py` prints "no sdpls studies found" and rc 1 for this arm, as before
  (the report rule tolerates it). Study, config and the copied errors table were deleted.
- Account defaults untouched: `ls -la --time-style=full-iso` of `tmaric-v2606` and
  `tmaric-v2512` `platforms/*/{bin,lib}` before and after are identical, and `find -newer` the
  before-listing finds 0 files (`davof/logs/acct-default-*-{before,after}.txt`).

**Open.** Lichtenberg: build OpenFOAM-v2606 there before the next cluster study (every preamble
now sources v2606). The cfMesh codebases differ (community plugin on v2606, SourceForge on
v2512), so polyhedral meshes may differ slightly between the two; measure before comparing
poly results across the versions. The `feature/eulerian-rholent` branch edits `Allwmake` and
`etc/leia-env.sh` too; its merge onto this `leia-env.sh` is manual.

### 10.7 DAVOF static gate 1: the Gauss-identity normal on a sphere, measured (2026-09-28)

**Why.** The DFG proposal's reviewers asked for a preliminary result: initialise the cell
volume fractions `alpha_c` and the face liquid-area fractions `alpha_f` of a sphere, recover
the interface area normal of every cell from the DAVOF identity `m_c = -sum_f alpha_f S_f^out`
(`|m_c|` the interface area in the cell, the direction the normal out of the liquid), and show
its convergence next to the best PLIC reconstructions (TwoPhaseFlow's plicRDF, gradAlpha,
isoAlpha). Expectation before the run: DAVOF second order, the PLIC schemes first.

**What exists now (commits 98bb59f, 9cfcd4b, this one).** `src/leiaLevelSet/davof`
(`libleiaDavof`, `davofState.H`): the DAVOF state with three sources of `(alpha_c, alpha_f)`:
`exactSphere` (closed-form circle-polygon face fractions, quadrature cell fractions, both
exact), `linearInterpolant` (the exact signed distance at the cell centre, the face centres
and the points, linear on the Detrixhe-Aslam tets and on the face fans with the same vertex
values: ONE C0 piecewise-linear surface, for which the identity is exact), and
`planePhaseIndicator` (leia's production plane-DA state). `applications/test/leiaTestDavofNormal`
scores `e_c = |m_c/|m_c| - n_exact(xS_c)|` at the reconstructed patch centroid over the
interface cells (`|m_c| > wispTol V_c^(2/3)`, wispTol 1e-3) in L1 (mean), L2 (rms), Linf,
area-weighted variants, the total area `sum_c |m_c|` against `4 pi R^2`, the tet/face
consistency and the closure, and runs OpenFOAM's geometricVoF plicRDF / gradAlpha / isoAlpha
(the algorithms TwoPhaseFlow uses) on the IDENTICAL alpha as the like-for-like cross-check.
Study `config/davof/sphereNormal3D.yaml` (R = 1 mm in a 4R box, centre off every symmetry
plane and grid line, hex N = 20/40/80/160, R/h = 5..40, serial, 12 cases in ~12 min),
`make studies-one STUDY=davof/sphereNormal3D`; the plane gate `cases/davof/planeNormal3D/Allrun`;
results in `docs/davof/davof-article/data/{tables,figures}` (the tpf rows merged with
`make_davof_normal_table.py --tpf-results`). The TwoPhaseFlow arm (davof clone, branch `davof`,
commits 5fdca12 and ac879d1, not pushed): `reconstructionError` gained six appended columns
(`LNormalDiff1/2/Inf`, `areaSum`, `areaExact`, `nInterface`; the first twelve byte-identical)
and `run/benchmark/reconstruction/sphereNormal3D` is the same ladder through its own
framework (genCases/runAll/getResults + pytest/oftest in `~/OpenFOAM/repos/davof/tpf-venv`).

**Pre-registered prediction 1 (config header, before run 1): FALSIFIED for the normal, held
for the area and the identity.** With the `linearInterpolant` state the DAVOF normal converges
at order ONE, not two: p(L2) = 1.01 (pairwise 1.05 / 1.01 / 0.99), p(L1) = 1.02, L2 at N = 160
2.43e-3; the area error is second order, p(A) = 2.00 (1.13e-4 at N = 160); the identity is exact,
MAX_CONSISTENCY = |m_c - sum of the tet patches|/h^2 <= 4.2e-14, closure |sum_c m_c|/A ~ 1e-15.
Mechanism: the face crossings of a linear interpolant of the exact distance are O(h^2)
accurate, so the face fractions carry O(h) errors as fractions, and the direction of a sum of
O(h^2) vectors weighted by O(h)-accurate fractions is O(h) accurate; the magnitude (area) is
not affected at leading order. The same holds for the plane-DA state (p(L2) = 1.13, p(A) =
2.00, L2 at N = 160 4.50e-3, Linf 0.058, larger by the C0 mismatch of neighbouring planes).

**Pre-registered prediction 2 (config header, before run 2): HELD.** With the exact face and
cell fractions (`exactSphere`) the DAVOF normal is second order: p(L2) = 1.98 (pairwise
2.16 / 2.03 / 1.73), p(L1) = 2.05 (2.14 / 2.05 / 1.96), area-weighted p(L1) = 2.01, p(L2) = 1.98,
p(A) = 2.00; L2 falls 6.96e-3 -> 1.56e-3 -> 3.83e-4 -> 1.15e-4 over N = 20/40/80/160, the area
error to 5.1e-5. Linf (p = 1.22, 5.5e-3 at N = 160) is set by the smallest corner clips just
above the wisp threshold and is reported, not gated. Interface cells 472 / 1863 / 7418 / 29739,
wisps 8 / 34 / 122 / 432. The DAVOF normal costs 0.02..3.0 s serial per rung.

**The cross-check on the identical alpha (OpenFOAM geometricVoF in the leia app).** plicRDF:
p(L2) = 1.06 on every state (exact 1.08 / 1.11 / 0.99 pairwise), L2 at N = 160 3.87e-3 -- on the
exact alpha 34x the DAVOF error, on the linear-interpolant alpha 1.6x. gradAlpha (the
centred-gradient normal): p(L2) = 0.07, L2 = 0.066 at every rung, 0.124 even on the exact
plane of the plane gate: the discrete gradient of a sharp indicator does not converge to the
normal (Pilliod & Puckett, JCP 199, 2004). isoAlpha: p(L2) = 0.52, 0.021 at N = 160. The
TwoPhaseFlow arm agrees to within a few percent on its own alpha and error measure: plicRDF
cutCellIso p(L2) = 1.08 (1.09 / 1.14 / 1.00), 3.97e-3 at N = 160, cutCellImpFunc 1.06, 4.01e-3;
gradAlpha 0.07, 0.066; isoAlpha 0.55 / 0.51, 0.0216 / 0.0214; pytest (N <= 80): 7 passed, the
order assertion is 0.9 for plicRDF (measured 1.07) and none for gradAlpha (0.11; the
pre-registered 0.9 for it was wrong and the test now says so). The "plicRDF is second order"
expectation from its paper is NOT reproduced in this metric on this ladder by either code.

**Gates and inertness.** Plane gate at tolerance 1e-12 for BOTH leia states (they are exact
for a plane): linearInterpolant normal 5.3e-14, consistency 2.1e-15, alpha vs the exact plane
cut 2.1e-15; planePhaseIndicator 9.5e-13, 3.4e-14, 2.7e-14 (the least-squares fit's
conditioning); plicRDF on that exact plane alpha 1.9e-4, gradAlpha/isoAlpha ~0.1. Parallel:
np 4 vs serial on the N = 40 sphere, all three sources, every norm within 5.5e-11 relative,
round-off quantities within 7.3e-13 absolute. The Snakefile edit (a `case:` may name a
sub-folder; per-case directories use the basename): the dry-run job listings of all 352
configs are identical before and after (sorted; Snakemake's job order is not deterministic);
the report rule's behaviour for every existing solver is unchanged (only the new app is
exempted from the generic plots). The plane-DA alpha of `leiaSetFields` is reproduced bit
for bit (MAX_ALPHA_DIFF_DA = 0): its narrow band is built in createFields.H on a uniform psi,
so it initialises EVERY cell from a plane, and cells 0.5..0.9 h away still clip a corner --
a fact worth knowing about the production initialiser.

**What it means for the proposal.** The identity is exact and its normal is as accurate as
the face fractions are as fractions: O(h^2) face fractions give a second-order normal that
beats plicRDF by more than an order of magnitude at equal input; O(h) face fractions (any
linearised initialisation, and any transport that only locates the interface to O(h^2)) give
a first-order normal, still 1.6x better than plicRDF on the same input. WP1's face update
therefore has to deliver `alpha_f` to O(h^2) as a fraction, i.e. the face crossing to third
order or the face liquid area by an exact-geometry evaluation, and that is the next gate: the
one-step face-fraction update the reviewers asked for. The total area is second order for
every state.

**Incidents.** Two `pkill -f` patterns matched their own `wsl.exe ... bash -c` command line
and killed it (exit 15) before the kill lines ran; the TwoPhaseFlow ladder was then started
four times over and its 4.1e6-cell cutCellImpFunc cases (~8 GB each) exited with rc 1 out of
memory. Stopped from a script whose invocation matches no pattern (`scratch/stop-tpf.sh`),
restarted once; `runAll.sh` now runs coarse to fine (an alphabetical glob starts with N160).
`pgrep -x` cannot match `reconstructInterface` (names > 15 characters). PyFoam needs a
FoamFile header in `simulationParameter` (added; OpenFOAM merges it on `#include`).

**Open.** Push `development` after review. The polyhedral (cfMesh) ladder of the same gate
(`mesh: poly`), the one-step face-fraction update test, and a wispTol sweep are one config
each away. `leiaSetFields`' every-cell plane initialisation deserves its own note in the
phase-indicator docs.

### 10.8 DAVOF static gate 1b: the explicit plane position, measured (2026-09-29)

**Why.** The 2020 area-of-fluid draft (`research/articles/2020-article-area-of-fluid`) holds the
explicit position formula the proposal alludes to. Re-derived from the Gauss theorem for x on the
liquid sub-volume, corrected in the draft (sign; one degree of freedom, the signed distance p_k of
the plane from the cell centroid, not a "centroid" vector; the face-centroid form is EXACT on
planar faces because (x - x_k).n_f is constant there; a remark on the d-fold amplification of a
volume defect) and added to the proposal as eq:avof-position; verified symbolically and in exact
rational arithmetic (`verification/aof_identities_sympy.py`: corner cuts of the cube and the
square, 157 rational planes through a cube in every configuration, zero residual, the 2020 sign
returns -p_k, a defect dV moves the plane by 3 dV/|A|). Implemented as
`davofState::planePosition()`:

    p_c = ( 3 alpha_c V_c - sum_f alpha_f (x_f - x_c).S_f^out ) / |m_c|,   plane {x : (x - x_c).n_c = p_c},

then the plane is cut through the cell on the Detrixhe-Aslam tets (exact for a plane): the
polygon centroid `xPlane.davof`, area `APlane.davof`, cut fraction `alphaPlane.davof`. Position
error per model: E_POS_L1/L2/LINF, the distance [m] of the polygon centroid (the geometricVoF
models' `centre_`) from the exact surface over the interface cells; realizability diagnostics
MAX_VOL_DIFF_PLANE = max |alphaPlane - alpha|, MAX_AREA_DIFF_PLANE = max |A n - m_c|/h^2; the
plane gate checks E_POS_LINF/h and both diagnostics at 1e-12 for both leia states.

**Pre-registered prediction 3 (config header): HELD.** p(E_POS_L2): exactSphere 2.00 (pairwise
2.00 / 2.00 / 2.00), linearInterpolant 2.03 (2.07 / 2.03 / 1.99), planePhaseIndicator 2.00;
E_POS_L2 at N = 160: 4.35e-8 m (1.7e-3 h), 1.69e-8 m, 2.02e-7 m; L2/h falls linearly (1.4e-2 ->
1.7e-3 for the exact state). Every plane-based position is second order, plicRDF, isoAlpha and
gradAlpha included (2.00 / 1.99 / 1.95 on the exact alpha; TwoPhaseFlow's own LCentre1: plicRDF
2.00). On the exact alpha the explicit position coincides with plicRDF's volume-matched one to
0.02 % (4.350e-8 vs 4.349e-8 m): the identity lands on the volume-matching plane when the state is
consistent to leading order. On the linear-interpolant alpha the explicit position is 4.7x more
accurate than the volume-matched plane of the same alpha (1.69e-8 vs 7.94e-8 m); on the
plane-indicator state, where the two planes of a face disagree, the volume-matched plane is
slightly better (1.74e-7 vs 2.02e-7 m). DAVOF's foot point x_c + p_c n_c: L2 4.6e-8 m at N = 160
for the exact state, the same order.

**One diagnostic prediction was WRONG.** MAX_VOL_DIFF_PLANE for the curved exact state was
pre-registered as O(h^2); measured 5.9e-2, 3.3e-2, 1.7e-2, 8.6e-3, i.e. O(h): the fraction cut by
a plane at the patch's mean offset differs from the exact fraction by (sagitta x patch area)/V_c =
O(h^2/R x h^2 / h^3) = O(h/R). The area diagnostic is O(h) as predicted, noisy in the max
(0.18, 0.099, 0.087, 0.056). Both are round-off on the plane gate (1.9e-15 / 1.5e-14 and 6.0e-14 /
9.6e-14 for the two states); E_POS_LINF there 1.0e-16 m and 8.9e-17 m.

**Where things are.** leia commit (this one): davofState.{H,C} (planePosition, four fields),
leiaTestDavofNormal (position norms, foot point, realizability, gate), make_davof_normal_table.py
(E_POS_* metrics, figure, tex column; TwoPhaseFlow's LCentre1/LCentreInf merged as E_POS_L1/LINF),
config header, README/docs, theme data (`davof_normal_e_pos_l2_sphereNormal3D.png` and the
tables). Article: `sections/area-of-fluid-method-interface-recon.tex` corrected in place (comments
mark every change), `sections/results.tex` written with the plane and sphere tables,
`verification/aof_identities_sympy.py` added. Proposal: eq:avof-position with the two properties
(fraction accuracy decides the order; 3-fold sensitivity to inconsistency) inserted after
eq:avof-normal. Not touched in the proposal, still flagged from the 2026-09-28 review: the face
update's denominator (|S_f| where the pre-image area belongs) and the curvature factor (H vs 2H).

**Next (agreed 2026-09-29).** Proposal: the order tables and TikZ schematics of both tests in the
preliminary-work section. leia: TwoPhaseFlow's PLIC VTK writer as a leia library, the plane and
sphere interfaces of gradAlpha, plicRDF and DAVOF at three resolutions rendered to PDF by a
Snakemake/Python job and included in the proposal automatically.

### 10.9 The PLIC surfaces as VTK, the proposal's tables and figures (2026-09-29)

**What.** `libleiaDavofInterface` (`src/leiaLevelSet/davofInterface`, ported from TwoPhaseFlow's
`src/postProcessing/interface`, Henning Scheufler, DLR): `plicInterfaceSurface(mesh, normalOut,
pointOnPlane)` cuts the plane of every interface cell through the cell with OpenFOAM's
`cutCellPLIC` into one polygon of a `meshedSurface` (`meshCells()` maps polygons to cells) and
writes ASCII legacy VTK polydata with per-polygon CELL_DATA from cell fields; the
`sampledSurface` `type davofInterface` (fields `normal m.davof`, `centre xPlane.davof`, optional
`wispTol`) is the function-object form for the `surfaces` FO of a solver. Decoupled from the
reconstructionSchemes registry on purpose: the caller names the fields, so the DAVOF plane and
a geometricVoF scheme (-normal_, centre_) are drawn by the same code. `leiaTestDavofNormal`
writes `postProcessing/davofInterface/<time>/plic.{davof,plicRDF,gradAlpha,isoAlpha}.vtk` with
`cellId`, `eNormal`, `ePos`. `workflow/scripts/render_davof_interfaces.py` (report rule, after
the table) parses the VTK itself and draws models x resolutions (the coarsest three) coloured by
the error on one log scale, orthographic projection with a painter's sort (mplot3d is broken on
this host: apt + pip matplotlib), head-on for a planar surface; `figures/davof_plic_<study>.{pdf,png}`.
`config/davof/planeNormal3DLadder.yaml` (the gate's plane at N = 8/16/32, seconds) gives the
plane renderings. `make_davof_normal_table.py` writes the compact
`tables/davof_normal_proposal_<study>.tex`; `export_davof_proposal.py --dest`
(`make davof-proposal DEST=...`) copies table and figures into the proposal, which `\input`s
and `\includegraphics` them (`figures/davof/`), so a study rerun plus the export updates the
proposal's preliminary-results section without editing it.

**Proposal (2026-DFG-AVOF, uncommitted there).** A paragraph "Preliminary results for the DAVOF
core (static gates, 2026)" before "Technical positioning": the two gates, the compact order table
(Table davof-prelim), TikZ schematics of both gates (the cut cell with alpha_f, the area normal
and p_k; the sphere in its box with the interface cells and a zoomed cell with the exact arc,
the recovered plane, e_k and d_k), the three findings, and the PLIC figure (plane and sphere,
DAVOF / plicRDF / gradAlpha x three resolutions). Builds clean with xelatex (Windows TeX Live
2025; WSL lacks Arial), 0 unresolved references.

**MEASURED, the plane ladder (N = 8/16/32, linear interpolant).** DAVOF normal L2 = 1e-14 at every
N (round-off; the fitted "order" is meaningless), plicRDF 1.3e-4, gradAlpha 8.8e-2, isoAlpha
7.7e-2 at N = 32: the comparators do not recover a plane from exact plane fractions. The sphere
study was rerun (run 4, identical metrics, now with the VTK surfaces).

**Incidents.** A sed replacement wrote a literal `\n` into the Allwmake loop (fixed by a
script); the report rule tolerates a failing table/render step (rc recorded in the log, the
study passes) -- watch for "FAILED (rc=1)" lines; the plane ladder's first run recorded no
DAVOF tokens because its fvSolution was not a template (case_params.json records only the
tokens the templates reference) -- fvSolution.template now, DOMAIN_LENGTH in the .parameter.

### 10.10 The order is the fraction order: quadratic faces, the arm renamed, the proposal's equations (2026-09-29)

**Why.** Tomislav's reading of the first runs: the initialisation should be the exact signed
distance at the cell centre, the face centres and the corner points in the Detrixhe-Aslam
formulas, and that should give a second-order normal without iteration. That IS the arm the study
had called `linearInterpolant` (a misleading name: nothing is interpolated from elsewhere; "linear"
is what the DA formulas assume inside each simplex), and it measured first order. Renamed
`detrixheAslam` (alias kept). The mechanism, now written down: the DA formulas integrate the chord
surface, whose crossings are O(h^2) off a curved interface; per face that is an O(h) error AS A
FRACTION although the integrated volume and area are second order; the Gauss sum's direction
inherits the per-face order. Hence two estimates that define WP1 (now equations in the proposal):
|dn| <= sum_f |d alpha_f| |S_f| / |A| = O(h^q) for |d alpha_f| = O(h^q), and |d alpha_f| = O(d_Sigma/h)
with d_Sigma the position error of the discrete interface used to clip the face: any per-cell
plane gives q = 1, O(h^3) gives q = 2.

**New arm `quadraticFaces`** (`davofQuadraticFaceGeometry.H`): the exact signed distance also at
the edge midpoints of every fan triangle, the quadratic Lagrange interpolant cut exactly (edge
roots in the numerically stable form; the sliver between chord and conic arc by 12-point
Gauss-Legendre, analytic integrand); cell fractions stay DA. Triangles with other than two
boundary crossings or an arc that is not a graph over its chord keep the DA value and are counted
(N_FACE_FALLBACK).

**MEASURED, pre-registered prediction 4: HELD.** quadraticFaces p(E_L2_N) = 1.95, p(E_L1_N) = 2.05,
E_L2_N within 4 % of exactSphere at every rung (1.19e-4 vs 1.15e-4 at N = 160), p(A) = 2.00,
p(E_POS_L2) = 2.01; fallbacks 4 / 2 / 0 / 4 faces on the four meshes (the "none at R/h >= 10"
clause missed by a handful). Plane gate exact for all three leia states (E_POS_LINF 9e-17 m). A
first version of the edge-root formula failed the plane gate at 1e-6: for a plane the quadratic
degenerates to a line and the textbook root formula cancels; the stable form fixed it. So: a
second-order normal from exact signed distances alone, non-iteratively, for any implicit surface,
with one polynomial degree more in the face cut. The transport must preserve exactly that
fraction accuracy, which is the WP1 question as now stated.

**Proposal (2026-DFG-AVOF, committed there).** After the face update: the two estimates as
displayed equations (eq:normal-propagation, eq:clipping-law); the Consistency Hypothesis restated
on the normal and position orders with q, the realizability defect a diagnostic relative to the
exact state's O(h) floor; Stage 1 names the two q = 2 candidates (curvature-carrying clipping
surface, sliver correction) and the self-consistency argument (a first-order curvature suffices,
second-order normals provide it), stability of the loop as Stage 4; success criteria split
(position >= 1.8 unconditionally, normal >= 1.8 with q = 2, the q = 1 outcome a stated result);
"compatible with, but not dependent on" replaced by the designed coupling with the iso-surface
fallback; "no stencil" replaced by "cell-local recovery, one ring for the curvature in the
update"; Table 1 caption names the cell set and the wisp threshold; Table 1 is nine rows (exact,
quadratic faces, Detrixhe-Aslam x DAVOF, plicRDF, gradAlpha), isoAlpha and the plane indicator
quoted in the text. Page budget kept at 17 by dropping the WP2 convergence plot (its numbers are
Table 2's), the repeated sentences in WP2, WP3 and the timeline, and shorter captions.

**Open (agreed).** The remaining question Tomislav wants to discuss next: the q = 2 update itself
(which candidate, and whether to show a one-step result before submission). Then the 25 September
items outside WP1.

### 10.11 DAVOF static gate 2: the curvature of the DAVOF state on an ellipsoid, measured (2026-09-29)

**What.** The curvature of the DAVOF state as run-time-selectable models inside
`libleiaDavof` (`src/leiaLevelSet/davof/curvature`, `fvSolution davof.curvature`,
nothing in the level-set libraries): `quadricFit` fits, per interface cell, a
quadric graph in the frame of `n_c = m_c/|m_c|` about the plane-polygon centroid
to the Hermite data of the point-neighbour ring (OpenFOAM's `CPCCellToCellStencil`,
gathered for the interface cells only, parallel-aware), two slope rows per
neighbour from its normal and one position row from its centroid weighted by
`positionWeight` (0 = the normals decide the second derivatives, the headline
model `normalsOnly`; 1 = the naive Hermite fit, `hermite`). Convention
`kappa = kappa_1 + kappa_2 = div(n)`; also `K`, `kappa1`, `kappa2`. Delivery
(`davofCurvatureDelivery.H`) with the parallel-surface closed form of the
level-set solver, because the interface centroid is neither the cell centre nor
a face centre: the contour-referenced cell field on the force band by the forward
map `kappa(d) = (kappa + 2dK)/(1 + d kappa + d^2 K)` at the cell centre's offset
(the stable quadratic root of the normal-projected SL note), the face field by
`interpolate(kappaCell)` and `parallelSurfaceInverse(kappa_f, d_f, K_f)` (copied
verbatim from `stabilizedFootPointFaceCurvature.H`), next to the models' own foot
value; packed models cross coupled patches by `syncTools::swapBoundaryFaceList`.
`leiaTestDavofNormal` scores every model against the exact geometry
(`signedDistanceEllipsoid`: total curvature at the closest point, the Gaussian
curvature from the axes; `implicitSphere` 2/R; `implicitPlane` 0), writes
`leiaTestDavofCurvature.csv` and the headline columns into the wide and the
models CSV; `-expectExact` gates `E_KAPPA_LINF h` at round-off. New study
`config/davof/ellipsoidNormal3D.yaml` (half-axes 1.0/0.8/0.6 mm, the sphere
gate's centre, N = 20..160, states quadraticFaces / detrixheAslam /
planePhaseIndicator, the geometricVoF cross-check), PREDICTION 5 in its header.
`make_davof_normal_table.py` carries the curvature metrics, the series
`davof:curv:<model>` and the compact proposal table with `p(kappa)` and the
relative error (the p(A) column dropped).

**Measured (the config header has the full record).**

| state | p(n) L2 / L1 | p(x) | p(kappa) L2, pairwise | rel. L2(kappa) at N = 160 | p(K) / cell / face |
|---|---|---|---|---|---|
| quadraticFaces | 1.78 / 1.96 | 2.00 | 1.55 (1.91, 1.54, 1.21) | 4.55e-3 | 1.59 / 1.36 / 1.63 |
| detrixheAslam | 1.00 / 1.05 | 2.04 | 1.31 (1.88, 1.34, 0.70) | 6.75e-3 | 1.23 / 1.25 / 1.38 |
| planePhaseIndicator | 1.12 / 1.14 | 2.01 | 1.28 (1.93, 1.36, 0.53) | 8.60e-3 | 1.28 / 1.18 / 1.35 |

plicRDF on the identical alpha: 1.10 (5.36e-3 at N = 160, 18x the quadratic-face
DAVOF error 3.01e-4), position 2.00; gradAlpha 0.10; isoAlpha 0.65. Area order
2.00 for every state. `hermite` within 3 % of `normalsOnly` everywhere.

**Against PREDICTION 5.** HELD: quadraticFaces normal second order in L1 and
position second order; curvature at least first order with the relative error
inside the predicted 2e-3..8e-3 at N = 160; K, cell and face deliveries at the
same orders; plane gate at round-off; np-4 = serial. MISSED by 0.02: the L2
order of the quadratic-face normal (1.78 against the 1.8 threshold) -- 47 of
18642 interface cells (0.25 %) carry e > 2e-3 and set the rms (1.72e-4 without
them); the L1 order is 1.96. ABOVE the predicted band: the curvature order
(1.55 against 1.0 +- 0.3, pre-asymptotic, the finest pair 1.21). FALSIFIED (two):
(a) the curvature of the q = 1 states converges (1.31 and 1.28, criterion
"> 0.5"), 1.5x less accurately than q = 2 at N = 160 and slowing at the finest
pair (0.70 against 1.21) -- the chord state's O(h) normal error is smooth along
the interface, so its surface gradient is O(h)/R, not O(1); the curvature
separates the fraction orders LESS sharply than the normal does (1.00 against
1.78), the opposite of the pre-registered claim; (b) the naive Hermite fit shows
no point-fit floor: in the joint least squares the two slope rows per neighbour
(leverage U) outweigh the one position row (leverage U^2/2), so the centroids
barely move the second derivatives; a floor would need positions alone.

**Operational.** With the geometricVoF cross-check a case needs 1.2 GB at
N = 80 and about 9 GB at N = 160 (0.62 GB at N = 80 without it): the ellipsoid
study runs ONE case at a time (`scratch/run-study-ellipsoid.sh`, `--jobs 1`);
the first run with three concurrent N = 160 cases was OOM-killed, and the ring
data were then still gathered for all 4.1e6 cells (6 GB) -- now the stencil
lists of non-interface cells are cleared before the map is built. WSL shuts the
distro down when no session is open, which killed a detached (`nohup &`) run
mid-ladder: long runs go through an attached session. The Snakefile edit is one
line (the curvature CSV in the `_preprocess` rm list; `git diff`), the sphere
study re-renders its tables unchanged apart from the new column layout.
Commits: the library and app, the study and docs, this record.

## 11. Halo-limited extension and gradient-control sources (2026-09-26 ->)

Plan: `docs/plan-halo-limited-gradient-control.md` (approved 2026-09-26). Branch
`feature/gradient-controlled-level-set`, laptop worktree `~/OpenFOAM/repos/leia-gcls`; the
never-edited reference worktree `~/OpenFOAM/repos/leia-gcls-base` holds the pre-change binaries
for every bit-identity gate: before each gated step it is checked out (detached) at the last commit
before that step and rebuilt (c431677 for B3; 0c7079c for Phase C). Theme: `docs/gradient-controlled-level-set/`.
Decisions of 2026-09-26: the SL line first; 3D h ratio >= 1.3; the dossiers stay out of git; ONE
2D and ONE 3D gate study test every method (no per-method study configs).

### 11.1 Phase A: rules, plan, docs theme (2026-09-26)

- CLAUDE.md and AGENTS.md: the section "Extension without modification" (byte-identical).
- `docs/plan-combined-source-terms.md` (WP2, WP3) and `docs/combined-source-terms/improvement-sdpls-combined.md`
  are SUBSUMED: the combined source is `gradientControl` with law `linearQ` and strain weight `full`.
- The theme skeleton builds (`make article-gcls`, the deck exports).

### 11.2 Phase B1: workflow repairs, and a retraction (2026-09-26)

**RETRACTED: every 2D advection order in METHOD.md section 8.3.7 was 3/2 of the true value.**
`advection_convergence_table.py` used h_eff = nCells^(-1/3) for every case, so a 2D case with
N^2 cells had h_eff = N^(-2/3). The corrected orders (h = 1/N) are in METHOD.md 8.3.7: the
translation `none` arm goes 3.80, 2.10, -0.54 (was 5.70, 3.15, -0.82), the vortex `none` arm
2.76, 3.23, 2.09 (was 4.15, 4.85, 3.14). The conclusions of 8.3.7 do not change. OPEN: regenerate
the curated `advConv2D*_convergence.csv` on Lichtenberg (the studies are only there).

Other repairs, one commit:
- `aggregate.py`: the token copy sat inside the `leia.version` branch since WP2 (cc79df4), so a
  case without a stamp lost N_CELLS, END_TIME and h, and had no completeness check. MEASURED on
  three existing studies, old against new aggregator: every changed column goes from blank to its
  value, except one diverged run (`alphaFTest_averagedPlanes`, DIVERGED at step 4634), whose
  mid-run row is no longer published as final. The method label of eight `sdpls1Dstretch` arms
  changes from `euler+div:...` to `euler+SDPLS:R/...`: the old label hid which arms had a source.
  No physical value changed.
- `aggregate.py`: completeness now follows OpenFOAM's stopping rule (t_last >= END_TIME - dt/2)
  instead of 0.99 END_TIME; `seamConsistency3Dpar4` (t_last = 98.7 % of END_TIME) is complete.
- The solve rule writes `<case>/.leia_launch` (np, SLURM job id, host, start, end, exit code,
  classifier line); `aggregate.py` reports `nRanks` (from the log header), `wallClockSolve`,
  `steps`, `logState`, `slurmJobId`. `foam_log_state.sh` prints an additive `nprocs=` field.
- DEFERRED, D-c (dims of the `*Droplet2D` cases recorded as 3): the only readers are the 2D field
  plots of `plots.py` and `marker_ref.py`; a fix would switch them on for every droplet study, and
  the gates take the dimension from the gate definition.

### 11.3 Phase B3: the droplet band gradient uses the unlimited metric scheme (2026-09-26)

`writeDropletMetrics.H` computed `minGradPsiBand`, `maxGradPsiBand`, `gradPsiL2ErrorBand` and
`gradPsiRatioBand` with `fvc::grad(psi)`, the advection scheme `cellLimited leastSquares 1`; it now
uses `gradPsiMetric` (unlimited `leastSquares`), as the templates require. Gate (laptop, np 4,
`stationaryDroplet2D` N = 64, 30 steps, reference binaries of c431677 against the new binary): all
four CSVs identical at tolerance 0, the four columns included. The limiter acts only at a local
extremum of psi, and a smooth band has none; the fix changes the columns only where the band
profile is corrupted.

### 11.4 Phase B4: the oscillating droplet's level-set surface is a token (2026-09-26)

`cases/oscillatingDroplet2D` initialised psi with `implicitEllipsoid`, which is ALGEBRAIC:
psi = sum (x_i - c_i)^2/a_i^2 - 1, so |grad psi| = 2/a_i is 1.8e3 to 2.2e3 at the interface. Its
gradient columns, and every band criterion in psi units, had no meaning in any oscillating-droplet
study. New token `DROPLET_SURFACE` (default `implicitEllipsoid`, bit-identical); the method gates
pin `signedDistanceEllipse`. Gate: `oscillatingLadder2Dshared` rendered before and after; only three
comment lines differ. OPEN, for the author: void the past `oscillatingDroplet2D` studies
(`_VOID_algebraicPsi_<date>`) or keep them with this caveat.

### 11.5 Phase B5 and B6: the method gates exist, and the 3D oscillating droplet (2026-09-26)

- `config/gates/methodGate{2D,3D}.yaml`, `config/candidates/baseline{,Eulerian}.yaml`,
  `workflow/scripts/render_gate_configs.py`, `workflow/Snakefile.gate`,
  `workflow/scripts/make_gate_summary.py`, `workflow/scripts/richardson.py`, Makefile targets
  `gate` and `studies-one-file`; CLAUDE.md and AGENTS.md section "Method gates".
- `richardson.py --self-test`: 64 checks PASS (orders p = 1, 2, 3 recovered to 1e-8 on the four
  integer gate ladders, extrapolated value to 1e-10, the three convergence types).
- 2D smoke, laptop, baseline (`SMOKE=1`, N 32/45/64, about 20 steps): all 14 cases COMPLETED at
  np 4; exact1D q error 1.6e-6 (PASS); seam np 1 and np 8 against np 4: column-scaled
  difference <= 1.9e-12 (PASS).
- 3D smoke, laptop, baseline (N 20/26, np 4): all 11 cases COMPLETED; seam np 8 against np 4:
  1.1e-12 (PASS). New case `cases/oscillatingDroplet3D` (mode-2 prolate spheroid, a = 1.1 R,
  b = c = R/sqrt(1.1), `signedDistanceEllipsoid`): initial volume error -3.23 % at N = 26,
  against -3.22 % for the sphere at the same N; initial mode-2 coefficient 7.4e-5 m (sphere
  2e-8 m), decreasing over the 20 steps.
- FOUND by the gate: every extension model with a linear solve died at step 1 in the eight
  droplet templates ("Entry 'UextFinal' not found"): their solver entry was `Uext`, not
  `"Uext.*"`. Fixed (inert for `velocityExtension none`, which never solves for Uext).
- FOUND by the gate's no-effect check: `VELOCITY_EXTENSION closestPoint` on the SL line gives
  CSVs identical to the baseline in every arm: the default `projectedFlux` trace ignores the
  extension. This is the second break named in CLAUDE.md "Extension without modification";
  step C4 of the plan removes it.
- FOUND: `writeDropletMetrics.H` sums the zero-set crossings over internal faces only, so the
  droplet shape columns miss the crossings on processor faces in a parallel run. Open. (CLOSED by b1798c3, 2026-09-27)

### 11.6 The pre-print's case figures (2026-09-26)

`docs/gradient-controlled-level-set/gcls-level-set-article/figures/make_case_figures.py` writes one
TikZ figure per gate arm (exact 1D, 2D and 3D shear, the three 2D and three 3D droplets) with the
geometry, the initial condition and the boundary conditions taken from the case files. The 2D shear
streamlines are contours of the stream function; the 3D panels use an orthographic view (x right,
y into the page, z up) with computed hidden edges, and the camera keeps every front edge clear of
the droplet. Iterated on rendered pages: all half-width panels are at most 8.0 cm at scale 1 (two
per row in the 16.5 cm text width), labels on lines have white backgrounds. Section "Test cases"
of the article holds the three figures and the parameter table.

### 11.7 Phase C: the extension points are open, bit-identical (2026-09-26)

One commit, steps C1 to C5 of the plan. After it, a new source law, extension or trace flux needs
no solver edit.
- C1 `sdplsSource`: the selector tested the literal names `Rdiv` and `RdivStrictSp`; a virtual trait
  `usesDiscretization()` replaces them. `setTransportFlux()` gives a model the flux that advects
  psi; `eulerianAdvection`, `leiaRedistancedLevelSetFoam` and `leiaLevelSetTwoPhaseFoam` set it.
  The accessor `transportFlux()` stops with a fatal error when no flux was set.
- C2 new family `slSource` (base `none`, in `libleiaSemiLagrangian`, dictionary
  `levelSet.semiLagrangian.source`). `slAdvection::advect` calls it after the scheme step with the
  scheme's effective dt, and only when the model is active.
- C3 `leiaLevelSetTwoPhaseFoam` constructs a `velocityExtension` (`velocityExtensionFieldsEuler.H`)
  and transports psi with its flux in `div` and `Sp`. With `none` the flux is a copy of `phi`
  with the name `phi`, so the `div(phi,psi)` scheme still applies.
- C4 `leiaSemiLagrangianLevelSetTwoPhaseFoam`: `levelSet.semiLagrangian.traceFlux physical |
  extension` (default `physical`). `extension` traces reconstruct(phiExt). The solver warns when
  an extension is selected with `projectedFlux` and `physical`: that combination was the no-op
  that the gate found in 11.5.
- C5 `leiaSemiLagrangeLevelSetFoam`: the same `traceFlux` word and a `velocityExtension` root. For
  the reversed flow the root extends the t^n field (oscillation factor of t^n) for the old trace
  level and the t^(n+1) field for the new one.
- `Allwmake` refreshes the root lnInclude of `src/leiaLevelSet` before the libraries. MEASURED: a
  header in a new sub-directory (`semiLagrangian/source/slSource.H`) was not in it, and the
  solvers did not compile.

Gate, laptop: the reference worktree at 0c7079c (the state before Phase C, rebuilt) against the
new binaries. Each study runs up to `aggregate` in both trees; then every rendered dictionary,
every top-level CSV (tolerance 0, the two clock columns skipped) and every file of every written
time directory is compared byte for byte (`bitid2.sh`, `bitid_compare.py`).

| study (laptop sizes) | solver | covers | cases | result |
|---|---|---|---|---|
| `sdpls1Dstretch` (committed, serial, noSource/R/Rdiv, N 32-256) | `leiaLevelSetFoam` eulerian | C1 | 12 | identical |
| 1Dstretch np 4, N 32/64, `ADVECTION semiLagrangian` | `leiaLevelSetFoam` | C2 | 2 | identical |
| 1Dstretch np 4, N 32/64 | `leiaSemiLagrangeLevelSetFoam` | C2, C5 | 2 | identical |
| 2Dvortex np 4, R/beta | `leiaRedistancedLevelSetFoam` | C1 | 2 | identical |
| 2Dvortex np 4, noSource/R/Rdiv, N 32/64 | `leiaLevelSetFoam` eulerian | C1 | 6 | identical |
| stationaryDroplet2D np 4, noSource/R/Rdiv, N 32, 40 steps | `leiaLevelSetTwoPhaseFoam` | C1, C3 | 3 | identical |
| 2Dvortex np 4, reversed, cellCentred/projectedFlux, N 32/64 | `leiaSemiLagrangeLevelSetFoam` | C2, C5 | 4 | identical |
| 3Dshear np 4, N 24, T = 0.6 | `leiaSemiLagrangeLevelSetFoam` | C2, C5 | 1 | identical |
| stationaryDroplet2D np 4, N 64, 30 steps, projectedFlux/cellCentred x none/closestPoint | SL two-phase | C2, C4 | 4 | identical |
| translatingDroplet2D np 4, N 64, 100 steps | SL two-phase | C2, C4 | 1 | identical |
| stationaryDroplet3D np 4, N 30, 65 steps | SL two-phase | C2, C4 | 1 | identical |
| regression set, hex 2D: 2Dvortex and 2Dtranslation, N 32/64/128, np 4 | `leiaSemiLagrangeLevelSetFoam` | C2 | 6 | identical |
| regression set, hex 3D: 3Dshear N 16/24/32, T = 3, np 4 | same | C2 | 3 | identical |
| regression set, poly 3D: 3Dshear, 18 082 / 40 001 / 74 234 cells, T = 3, np 4, shared meshes | same | C2 | 6 | identical |

CORRECTED 2026-09-29: the 2Dtranslation arms of the hex 2D regression row ran the REVERSED
translation (11.19); they are void, and the row rests on its 2Dvortex arms.

53 cases, 0 differences. `leiaTestSdplsSource`: 89 passed in both trees, the same output. The
regression set ran the default arm at laptop sizes, not at the cluster sizes of the committed
`advConv*` studies: with `slSource none` the new call is skipped, so no arithmetic changes. The
polyhedral rung used `advect_bound_arm.sh` on one mesh per resolution (the same point digest in
both runs), so the mesher cannot enter the comparison.

### 11.8 Phase C6: the tokens of the new families, inert (2026-09-26)

- `cases/default.parameter`: `HL_RADIUS_CELLS 1`, `HL_M 2`, `HL_BETA 1`, `HL_DIRECTION levelSet`,
  `HL_SAMPLER stencilFit`, `SL_TRACE_FLUX physical`, `SL_SOURCE none`, `SL_SOURCE_BAND_CELLS 3`,
  `GC_LAW none`, `GC_STRAIN_WEIGHT none`, `GC_MU 1`, `GC_EPS 0.02`, `GC_SAT_C 1`, `SW_C_KAPPA 1.25`,
  `SW_DELTA_S 0.08`, `SW_P 5`, `SW_GAMMA 1.4722194895832` (artanh 0.9; the dossier's rounded 1.4722
  gives tanh = 0.89999), `SW_EPS_D 0`, `OMEGA_BETA 1`, `OMEGA_M 2`. The comment that listed
  `meshWaveExt` as a valid extension type now says `meshWave` (the registered name).
- The ten gate templates (1Dstretch, 2Dvortex, 2Dtranslation, 3Dshear, the three 2D and the three 3D
  droplets): the haloLimited entries at the end of `velocityExtension`, `traceFlux` after
  `traceVelocity`, the `source` block with its `law` at the end of `semiLagrangian`, and the `law`
  block in `sdplsSource`.
- `3Dshear` had no `velocityExtension` block, no `Uext` solver entries and no extension schemes, so
  no extension could be selected in the 3D shear arm. It has them now (copied from 2Dvortex).
- `1Dstretch` had no `traceVelocity` entry: its SL runs traced with the solver default
  `cellCentred`. The template carries the token; `cases/1Dstretch.parameter` keeps `cellCentred`,
  and both gates set the production trace `projectedFlux` as a line token of the SL line.

Gates:
1. Render diff: every committed config that uses one of the ten cases (250 configs), rendered in
   the reference tree (0c7079c) and in the new tree. Every change is an expected inert insertion or
   the `meshWave` comment: 250 of 250 PASS, 2 899 changed files, 126 487 added lines, 650 comment
   lines, no deleted or changed line. The classifier fails on two injected changes (a changed
   relTol, `traceFlux extension`). Thirteen configs first failed to render in one tree: a race of
   concurrent snakemake instances in the migration of `.snakemake`; they pass when rendered one at a
   time.
2. Bit identity, the Phase C set again on the new templates, new binaries (with D1 to D3 compiled
   in, not selected) against the reference: 53 of 53 cases, every CSV and every written field identical; every
   rendered dictionary differs from the reference only by the inert insertions. The polyhedral
   rung runs both binaries on the same C6 dictionaries (one mesh per resolution); the hex 3D
   rung covers the new 3Dshear dictionaries against the old ones.

### 11.9 Phases D1 to D3: the laws and the two source models (2026-09-26)

- D1 `libleiaGradientControl` (new library; `etc/leia-check-deps.py`, `Allwmake`, every solver's
  `EXE_LIBS`): the family `gradientControlLaw` (`none`, `linearQ`, `linearZ`, `cubicQ`, `cubicZ`,
  `twoThirdsZReg`, `saturatedLinearZ`, `softWall`) and its strategy `strainWeight` (`none`,
  `full`, `omega`). F = w(q) a + G(q, sigma). Every coefficient that a law reads is required;
  `softWall` refuses an even exponent. `boundedGradient` of the plan is not a class: the
  bounded-gradient equation with target 1 is `linearQ`, and a second name for the same law would
  break the one-name rule.
- D2 `sdplsGradientControl` (`sdplsSource` type `gradientControl`): F is the `nonLinearPart()`,
  so the discretization and mollifier strategies apply unchanged. It warns when a velocity
  extension and a strain weight both cancel the strain.
- D3 `slGradientControlSource` (`semiLagrangian.source` type `gradientControl`): psi <- psi
  exp(dt F) in the band |psi|/q <= bandCells h, F = 0 outside; |dt F| clamped at 30, counted and
  written (`slSourceF`, `slSourceClamp`). DEVIATION from the plan: q and n come from
  fvc::grad(psi, "gradPsiSource"), not from the geometry fit, because only the uncached quadratic
  fit provides fit derivatives; the case selects the scheme. The scheme keys come to the gate
  templates in the next commit, with their own render check.

Unit gates (laptop):
- `leiaTestGradientControlLaw` (new, no mesh): 109 passed. G(1) = 0 exactly for every law, the
  sign of G, dG/dq against a central difference, the equal q/z slopes, the soft-wall table of the
  dossier (3 to 10 percent, within 5e-4) and Theta* = 0.9, the strain weights, the SDPLS
  cancellation, RK4 against the logistic, z-logistic and implicit cubic solutions (RK4 order 4).
  Two injected law defects (a wrong linearZ slope, a flipped soft-wall sign) fail it.
- `leiaTestSdplsSource` (extended): 189 passed (89 before). gradientControl with law none and
  weight full equals R bit for bit; linearQ with mu 1 equals beta 1 (difference 0); every law and
  weight applies F psi at the exact affine values to 1e-10.
- `leiaTestSlSource` (new, `cases/slSourceUnit`, serial and np 4 with the band across the
  processor boundary x = 0): 49 passed on both. psi = psi^0 exp(dt F) in the band (240 cells) to
  1e-12, psi unchanged outside bit for bit, no sign change, the clamp at |dt F| = 50, the cell
  size, and current processor-patch values. A mutant without the halo update passes in serial
  and fails on 4 ranks.

### 11.10 Phase D4: the halo-limited extension, and the scheme keys (2026-09-26)

- `velocityExtension` type `haloLimited` (`velocityExtension/haloLimited/`) with four new strategy
  families, each runtime-selectable: `extensionTravel` (`capped`: S_R(d) = d [1 +
  (d/R)^(2m)]^(-1/(2m))), `extensionWeight` (`fractionReached`: w = (S_R/d)^beta),
  `extensionDirection` (`levelSet`: d = psi/sqrt(Q2), e = grad(psi)/sqrt(Q2), with the flat
  regularizer Q2 = q^2 + (1 - 4q^2)^3/4 for q < 0.5, zero above) and `extensionSampler`
  (`stencilFit`: the uncached quadratic value fit of the semi-Lagrangian line, one velocity
  component at a time). A linear sampler is not offered: at first order the extension is a
  weighted SDPLS source (dossier).
- Flux in the correction form phiExt = phi + w [u_h(Y) - u_h(x)].S_f, the mean of the two
  cells' models on a face; physical patches keep phi; on a coupled face both sides average their
  corrections in one orientation, so they carry exactly opposite values. R = radiusCells
  min(h_owner, h_neighbour), 0 < radiusCells <= 1, h from 1/deltaCoeffs over internal and coupled
  faces (no dependence on the decomposition). Written fields: hlWeight, hlDistance, hlReach,
  hlCorrection.
- The scheme keys of the new models in the ten gate templates: `gradPsiSource leastSquares`,
  `gradUSource Gauss linear` (D3), `gradPsiExtension leastSquares` (D4). Render diff against the
  reference with the C6 rules plus these three lines: 250 of 250 configs PASS.

Unit gate `leiaTestHaloLimited` (`cases/haloLimitedUnit`, serial and np 4, the planar interface
x = 0.01 next to the processor boundary x = 0, 240 coupled faces): 18 passed on both. S(0) = 0,
S'(0) = 1, S odd, |S| <= R up to |d| = 1e6 R, 1 - w = (beta/2m)(d/R)^(2m); for an affine velocity
the face correction equals -w S_R(d_f) (du/dx).S_f and Uext = U - w S_R du/dx to 1e-16 (the
quadratic models are exact); a uniform velocity leaves phi and U bit-identical; for the
divergence-free quadratic velocity of the dossier the correction equals w [u(Y) - u(x)].S_f with
the exact u to 2e-16; the correction field is exactly antisymmetric on the coupled faces. Two
floating-point defects found by the test and fixed: |S| exceeded R by one rounding step for
t > 1 (S is now sign(d) R (1 + t^(-2m))^(-1/(2m)) there), and (1 - w) U + w U was not U bit for
bit (Uext = U + w (u_h(Y) - U) now).

Final-state bit identity (all templates of C6 and D4, binaries with D1 to D4 compiled in and not
selected, against the reference 0c7079c): the Phase C set, 53 of 53 cases, every CSV and every
written field identical; the rendered dictionaries differ only by the inert insertions.

### 11.11 The 2D gate smoke with the six candidates, laptop (2026-09-26)

`SMOKE=1`, N 32/45/64, np 4, about 20 to 55 steps per case; baseline and S1, HL0, HL1q, HL1z,
HL2, FP0 on commit 952e593 (clean stamps): 49 studies, every case COMPLETED, no rule error. This is
the 4-rank check of CLAUDE.md before the cluster, not a measurement.
- The sources act (HL2 shear: max |dt F| up to 0.06 per step, no clamp) and every sample point
  stays inside R (max |Y - x|/R = 0.99999999).
- Seam check (np 1 and np 8 against np 4, column-scaled tolerance 1e-10): PASS for S1, HL0,
  HL1q, HL1z and HL2; FAIL for FP0 (E_VOL_ALPHA_REL differs by 1.4e-2 at np 1), as its candidate
  file predicted (closestPoint trusts halo Taylor data and falls back to a steady solve).
- The smoke verdicts are not results: N = 32 and 45 are below R/h = 10, and the horizons are 20
  to 55 steps. OBSERVATION for the gate to test: every extension candidate lowers the shear
  gradient band error at N = 64 (HL0 0.53, HL1q/HL1z 0.50, HL2 0.47, FP0 0.05 of the baseline) and
  raises the shear volume error about six times (HL0 6.8e-4 against 1.1e-4) with a lower order
  (0.54 against 1.27). S1 misses its target (0.83 > 0.8) and also raises the volume error.
- PRE-REGISTERED FOLLOW-UP (not run): with R = 1 h the extension velocity changes over one cell
  in the normal direction, so the trace error near |d| = R can be first order. Prediction: HL0
  with R = 2 h halves the finest-rung shear volume error of HL0 and keeps its gradient gain.
  It needs the cap radiusCells <= 1 raised (the local quadratic model is then extrapolated beyond
  its stencil). Falsified if the volume error does not fall by half.
- The 3D gate smoke (N 20/26, np 4; the seam arm at np 8), same candidates and binaries: 42
  studies, every case COMPLETED, no rule error; seam PASS for S1 and every HL candidate, FAIL for
  FP0 (as predicted). This is the 4-rank check for a later 3D launch, not a measurement.
- CORRECTED after this smoke: the gate summary scored `maxMagU` (the maximum of |U| over the cells,
  an L_inf norm) and gave it an order, against the rule that no L_inf norm is reported. It now
  scores `meanMagUPrime` (L1) and `l2MagUPrime` (L2) at T; the bounds check has no order. The
  smoke summaries were regenerated; the running cluster gate uses the old script, so its
  summaries are regenerated with the fixed script when every arm is done.
- The kinematic SL solver evaluated the extension three times per step (t^(n+1), t^n, t^(n+1));
  it now evaluates t^n first and t^(n+1) second. The HL0 shear smoke is bit-identical before and
  after (3 rungs, both CSVs at tolerance 0).

### 11.12 The 2D method gate runs on Lichtenberg (2026-09-26)

- New clone `/work/scratch/tm83tomy/leia-gcls` (branch `feature/gradient-controlled-level-set`,
  commit 4015404), its own binaries (`etc/leia-env.sh`); the other sessions' clones are not
  touched. Verified before the launch: the clone's solver on PATH, the stamps g4015404 without
  `-dirty`, the symbols of haloLimited, slGradientControlSource and softWall in the libraries,
  and a dry run of 70 jobs (49 arms, 7 exact1D checks, 7 summaries, 6 comparisons).
- Orchestrator `55042210` (`leia-gate2D`, partition `long`), `make gate GATE=methodGate2D
  CANDIDATES=S1+HL0+HL1q+HL1z+HL2+FP0 PROFILE=profiles/slurm` (baseline added). Ledger: the
  clone's `.my_jobs`; the child job ids are appended from the orchestrator's `.err`.
- Read-out when every arm is done: `studies/methodGate2D_summary/<candidate>/{summary,orders,
  vsBaseline}.csv` and `verdict.txt`; pull with `make pull-study STUDY=methodGate2D_summary`.
  The 3D gate runs only after a 2D PASS.
- FAILED FIRST LAUNCH: all 28 exact1D cases COMPLETED (4 rungs x 7 candidates), then every
  exact1d_check died on `import yaml`: the gate rules called the first python3 on PATH, which on
  Lichtenberg is miniconda without yaml (the laptop's has it, so the smoke passed). The gate
  stopped with nothing else to run (55042210 COMPLETED, rc 2). Fixed in f7067d9: the helpers run on
  snakemake's own interpreter, as the report rule of workflow/Snakefile already did. The clone
  pulled f7067d9 (only workflow, docs and STATUS changed since 4015404, so the binaries stay) and
  the gate was relaunched as `55043312`; the seven finished exact1D arms are not re-run.
- MOVED 2026-09-26 23:00, on the user's instruction to run in `/work/scratch/tm83tomy/leia` and not
  in `$HOME`. Checked first: every job of the account had WorkDir `/work/scratch/tm83tomy/leia-gcls`,
  and no file in `$HOME` had changed since the setup; `/work/scratch/tm83tomy/leia` was on `development`
  at c431677, idle since 2026-09-22, with no tracked change (67 untracked logs and folders). The
  `leia-gcls` gate (orchestrator `55043312`, 30 live children) was cancelled by id from its ledger
  (209 child ids). `/work/scratch/tm83tomy/leia` now has the branch `feature/gradient-controlled-level-set`
  checked out and its binaries are rebuilt from it; its untracked files and its `studies/` stay. To
  give the clone back to the development line: `git switch development && ./Allwmake`.
  Relaunched there as `55044205` (WorkDir `/work/scratch/tm83tomy/leia`); ledger: that clone's `.my_jobs`,
  lines tagged `[gcls session]`.
- 23:32: 21 of 49 arms done, no rule error; six exact1D checks PASS (baseline 2.5e-6, the same value
  as in `leia-gcls`). HL2's exact1D arm is complete but its check waits: the outer workflow runs at
  most 16 local jobs and 16 long `run_arm` jobs hold every slot, so HL2's other arms start late.
  Fixed for the next run in 778c06f (the checks and the summaries have priority); the running gate
  keeps the old order.
- Conda on the cluster: the base env (`~/miniconda3`, Python 3.14) has neither yaml nor numpy, and it
  is the first `python3` on PATH in the jobs. The gate helpers do not use it: they run on snakemake's
  own interpreter (module Python 3.11.14, yaml and numpy from `~/.local`).
- NOTE for the harvest: the report rule of every non-smoke arm copies its `<study>_errors.csv`
  into the theme's `data/tables`. Commit only the gate summary tables from there.

### 11.13 The best SL two-phase settings, the record corrected, the translating arm re-run (2026-09-27)

Request (user, 2026-09-27, before an 8-hour absence): find the best measured settings of the SL (the SL findings of 11.13 to 11.15 are summarised for the separate SL session in `docs/knowledge-base/sessions/sl-session-handover.md`, and the SL article now carries them; 2026-09-28)
method for the coupling to the two-phase Navier-Stokes equations (mass and momentum consistency
at high density ratio, the surface-tension force), apply them, and re-run the multiphase studies
on Lichtenberg.

What was done:

1. A read-only audit of METHOD.md, this file, `cases/default.parameter`, the case files and the
   study configs.
2. Both gates carry the best coupling explicitly (8a9b85a, the `twoPhaseCoupling` block). A render
   check proves that the block changes no case file of the stationary and oscillating arms: the
   generated case directories of `baseline` and `HL1z` are byte-identical before and after. The
   translating arm differs only in `endTime`.
3. The record is corrected: METHOD.md sections 4.1, 4.3, 6, 8.1 and 10, three comments in
   `cases/default.parameter` (the token set is unchanged, 144 of 144), and five places in this
   file, each marked CORRECTED or RETRACTED 2026-09-27.

Findings:

1. The closed-box VOID (section 0) removes most of the translating evidence:
   `matchedBDF2Translating2D` (the ddt pairing table), `massFluxComparison2D` (the rhoLENT
   translating numbers), `rhoDdtGate2D` and `volumeCorrectionTranslating2D` (the need for
   boundRho), `bestConfigTranslating2D` (the only none-against-cellCentreInverse comparison),
   `translatingClearOutlet2D`, and most likely `translatingLadder2D` (committed e8a6660 on the
   morning of the fix, no record of a run after 440107f, and its N = 128 tokens diverged after
   the fix in `translatingRepaired2D`).
2. No `cases/<case>.parameter` sets `CURVATURE_EXTENSION`. The global default is
   `cellCentreInverse` (c935883). The Popinet `none` is in each Popinet config, at density ratio 1.
3. `MASS_FLUX_BOUND_RHO` is active with rhoLENT, and its only measured basis is VOID.
4. METHOD.md sections 4.1 and 10 still described the configuration of 2026-07-31.

The best configuration as it stands (the `twoPhaseCoupling` block of both gates):

| token | value | evidence | status |
|---|---|---|---|
| `MASS_FLUX` | rhoLENT | `rhoLENTStationary2D`: residual +1.0 / -22 / +0.1 % at N = 32 / 64 / 128 | stationary only; no translating benefit shown after the fix |
| `MASS_FLUX_ALPHAF_SOURCE` | donorPlane | the author's instruction (2026-09-01) | no measurement |
| `MASS_FLUX_BOUND_RHO` | true | none valid | OPEN |
| `MOMENTUM_DDT_SCHEME`, `RHO_DDT_SCHEME` | backward, backward | the BDF2 rule; the matching argument | the pairing tables are VOID |
| `MOMENTUM_DIV_SCHEME` | upwind | inert on the 3D stationary droplet; the longest-lived arm of `translatingRepaired2D` (9987 steps) | every translating arm diverges |
| `VISCOSITY_FACE_MODEL` | alg_lin (2D) | the viscosity-contrast ladder at mu1/mu2 = 1000 | 3D templates have no token (OPEN) |
| `N_OUTER_CORRECTORS`, `PSI_OUTER_CORRECTORS` | 3, yes | 3 frozen equal 12 re-advected to 3-4 digits | measured |
| `CAPILLARY_FORCE_CENTRING` | endStep | the linear analysis; a 20-step smoke | no coupled measurement |
| `SURFACE_TENSION_FORCE`, `FACE_CURVATURE_SOURCE` | reconstructedCurvature, model | non-gradient force content at order +2.01 | constant curvature only |
| `CURVATURE_EXTENSION` | cellCentreInverse | the 2D stationary ladders: residual 4.60 / 3.81 / 1.55 / 1.49x lower at N = 32-256 | translating undecided; oscillating at N = 128 only |
| `CURVATURE_INVERSE_GAUSSIAN` | yes | h^1.95 against h^1.02 on the 3D sphere | measured |
| `CAPILLARY_DT_COEFF` | 0.010861 | 0.2323 of the Brackbill limit at every rung | measured |
| `PSI_FILTER`, `VOLUME_CORRECTION` | none, noVolumeCorrection | the repository rules | — |

The translating arm. The 0.1 s runs of `55044205` diverged in every candidate. The time of the
last CSV row, per rung (N = 100 / 142 / 200):

| candidate | N = 100 | N = 142 | N = 200 |
|---|---|---|---|
| baseline | 0.0904 | 0.0942 | 0.0772 |
| S1 | 0.0574 | 0.0433 | 0.0593 |
| HL0 | 0.0870 | 0.0734 | 0.0619 |
| HL1q | 0.0996 | 0.0724 | 0.0648 |
| HL1z | 0.0917 | 0.0718 | 0.0618 |
| HL2 | 0.0467 | 0.0365 | running (0.0185 at 01:00) |
| FP0 | 0.0511 | running (0.0432) | running (0.0264) |

1. These are valid results at the pre-registered horizon of 0.1 s, not a wrong setup. They show
   that the late instability is not a property of the baseline alone. S1 and HL2 diverge before
   0.05 s at one rung or more. The directories stay, renamed
   `methodGate2D_<candidate>_translating_endTime0p1_20260927`.
2. The gate's translating arm ends at 0.05 s with `cellCentreInverse`. The `none` of 8a9b85a is
   reverted, because its evidence is VOID. The arm then differs from the 0.1 s runs only in
   `endTime`, so each re-run must reproduce the first 0.05 s of its 0.1 s run byte for byte
   (`compare_metrics_csv.py`, the two timing columns skipped).
3. Stated as a change after seeing data: the horizon was pre-registered as 0.1 s and was changed
   to 0.05 s after the baseline diverged. The verdict at 0.05 s answers one question: does a
   candidate degrade the translating droplet while the production method is stable? The late
   instability stays open. Not tried after the fix: `cellCentreInverse` against `none` on a
   matched setup, a longer box, the RK2 foot integrator, midpoint force centring, and the
   semi-implicit capillary force.

### 11.14 Two parallel defects of the coupled SL solver; the Eulerian rhoLENT port (2026-09-27)

Found while preparing the Eulerian port, which reuses the SL mass-flux code. Every number below
is from the laptop, the gate's baseline translating case (N = 100, R/h = 10, END_TIME as stated),
binaries of the named commits.

**Defect 1, the solution: the face density on a coupled face (fixed in 28d13f0).**
`computeFaceAreaFractions` filled every boundary face from its local cell. On a processor face
each rank used its own cell's plane, whatever the flux direction, so the two sides disagreed on
alpha_f and rho_f*phi, and mass was not conserved across the seam where the interface crossed it.

1. Measured, N = 64, np 4, one step: 4 processor faces with alpha_f different on the two sides,
   rho_f up to 90 % apart; phi equal on both sides. After the fix: 0 faces differ.
2. np 4 against serial (column-scaled maximum difference, velocity metrics): 1e-5 to 5e-4 by
   t = 0.033 before the fix; 1e-8 to 1e-10 through step 5000 after it.
3. The per-rank mass residual (1e-10 to 1e-13) did not see the defect: each rank's auxiliary
   density balances its own flux.

**The late translating instability is not a decomposition artefact.** To t = 0.1:

| run | diverged at step | t [s] |
|---|---|---|
| serial | 7139 | 0.0775 |
| np 4, before the fix (the cluster baseline: the same step) | 8331 | 0.0904 |
| np 4, with the fix | 8000 | 0.0868 |

The runs agree until the growth starts near t = 0.06-0.065; from there any difference is
amplified.

**Defect 2, the diagnostics: internal-face loops in writeDropletMetrics.H (fixed in b1798c3).**
The zero-set sample, the curvature/gradient band and the face statistics used internal faces
only; on several ranks the processor faces were missing. np 4 against serial, to t = 0.05, with
defect 1 already fixed:

| column | before | after |
|---|---|---|
| zeroSetRadialL2 (gate: shape) | 3.42e-02 | 1.20e-07 |
| gradPsiL2ErrorBand (gate: gradient band) | 3.82e-02 | 1.24e-08 |
| kErrL2Band (gate: curvature) | 7.59e-02 | 2.11e-08 |
| m2Amplitude (gate: oscillating shape) | 6.31e-01 | 1.92e-07 |

Serial runs are unchanged by both fixes: bit-identical to the previous binary over 4604 steps,
every column (`compare_metrics_csv.py --tol 0`).

**Consequence.** Every SL two-phase result on more than one rank before 2026-09-27 carries both
defects: a decomposition error of about 1e-4 in the solution before any instability, and a
decomposition bias of several percent in the shape, gradient-band, curvature and mode-2 columns.
OPEN, author decision: which earlier parallel studies to re-run or void. The running 2D gate
(`55044205` and the five translating re-runs) uses the pre-fix binaries; it completes as the
pre-fix record, then the whole gate re-runs with the fixes (PRESERVE=1), and the two are
compared for verdict changes.

**The gate now checks the coupled solver's decomposition (aaae627).** `translatingSeamNp1` runs
the coarsest translating rung in serial and compares the error-vector columns of the droplet CSV
with the np 4 run at tol 1e-5 (3.5e-7 at most after the fixes). A reference that did not complete
is NOT_COMPARABLE, not a FAIL. The seam option now works on any arm.

**The Eulerian two-phase solver gets the SL mass flux (c094bd8).** It kept rho, rhoPhi and muf at
their t = 0 values for the whole run. The SL mass-flux code is now shared, moved verbatim into
`createMassFluxFields.H`, `updateFaceDensity.H` and `updateMassFlux.H` (the SL files reconstruct
byte for byte). The Eulerian solver reads the same `levelSet.massFlux` dictionary with the same
defaults, rebuilds the face density from the new interface, solves the rhoLENT auxiliary density
on every outer corrector, resets rho after the PIMPLE loop, and logs the density-bound numbers.
`PSI_OUTER_CORRECTORS yes` rebuilds its interface on every outer corrector. Laptop, np 4, 1000
steps (t = 0.0109 s):

| run | travelled fraction | L2 \|U-U0\| [m/s] | L1 \|U-U0\| [m/s] |
|---|---|---|---|
| Eulerian, new, ratio 840 | 1.00012 | 4.85e-4 | 2.54e-4 |
| Eulerian, previous binary, ratio 840 | 0.420 | 1.55e-1 | 3.05e-2 |
| Eulerian, new, ratio 1 | 1.00078 | 1.04e-4 | 3.59e-5 |
| Eulerian, previous binary, ratio 1 | 1.00339 | 2.18e-4 | 9.10e-5 |

np 4 against serial (new): U, alpha, psi and p_rgh equal to 1e-8 relative. Stationary droplet,
np 4: displacement 2.5e-13 m, L2 |U| 8.0e-5 m/s. Relative mass residual at ratio 840: 1.2e-10.
The previous Eulerian binary moves the heavy droplet at 42 % of the stream: every Eulerian
two-phase result with a moving interface and a density contrast before this commit is wrong
physics (the OPEN decision on the frozen-rho studies, plan item D-m). Two steps remain before
the Eulerian line can join the coupled gate arms:

1. The curvature pipeline. The Eulerian production curvature is the older one
   (`meanCurvatureClosestPoint` plus the `stabilizedFootPointFace` delivery,
   `reconstructedCurvatureFields.H`); it does not read `curvatureExtension`, so it cannot run
   `cellCentreInverse`, the SL best. It needs the same curvature-extension dispatch.
2. The droplet CSV (plan F2). `writeDropletMetrics.H` needs two small adapters: the CSV name
   (hard-coded to the SL solver) and the fit object of one research diagnostic
   (`slAdv->reconstruction()`); everything else it reads exists in the Eulerian solver now.

Also noted, not fixed: `rhoClipFraction` counts round-off clips in pure cells (37-48 % of the
cells at a clip L1 of 1e-12), so as an error metric it measures round-off; the research
diagnostics `A4h*`, `A8h*` and `driver*` still use internal faces only.

**A setup defect of the 3D translating case (fixed 2026-09-27).** `cases/translatingDroplet3D`
had no `dropletReferenceVelocity` entry, so the metrics writer used (0 0 0): the disturbance
metrics (`maxMagUPrime`, `meanMagUPrime`, `l2MagUPrime`) reported the translation itself and the
zero-set and centroid errors reported the displacement. Seen in the 3D gate smoke:
`meanMagUPrime = 0.0500 = U0`. The solution does not read the entry. The 2D translating case and
both Popinet cases have it. Now the 3D template renders `dropletReferenceVelocity (0.05 0 0)`.
VOID for these columns: `traceTranslating3Dhex` and `traceTranslating3Dpoly_r10p0/r12p7/r15p8`
(no conclusion in STATUS.md, METHOD.md or the docs cites them). The 3D gate has not run.

**The late translating instability: four one-change discriminators (laptop, 2026-09-27).** The
gate's baseline translating case, N = 100 (R/h = 10), np 4, to t = 0.1 s, binaries with both
parallel fixes. One entry changed per run. The read-out is the divergence time against the
decomposition scatter of the unchanged case (serial 0.0775 s, np 4 0.0868 s with the fixes,
0.0904 s without). A shift inside that scatter is not a result. ONE resolution only: these are
indicators for the choice of the next ladder, not results.

| change | result | t [s] | reading |
|---|---|---|---|
| none (the reference, np 4) | DIVERGED step 8000 | 0.0868 | — |
| `curvatureExtension none` | DIVERGED step 6404 | 0.0695 | 20 % earlier: cellCentreInverse delays the instability |
| `footIntegrator rk2` | DIVERGED step 7759 | 0.0842 | inside the scatter: no effect |
| `capillaryForceCentring midpoint` | DIVERGED step 5467 | 0.0593 | 32 % earlier: worse |
| density ratio 1 (499.695 both) | COMPLETED | 0.1 | the instability needs the density contrast |

Consistent with section 0 and `translatingRepaired2D` (`none` at N = 128 diverged at
t = 0.063-0.075 s, ratio 1 completed). The divergence onset (growth from t = 0.06 s) is when the
droplet centre is at 5.5 mm and its leading edge 3.5 mm (35 cells) from the outlet. Not yet
tested: a longer box (the distance to the outlet), and the semi-implicit capillary force.

### 11.15 The pre-fix verdicts, the outlet, and the fixed 2D gate (2026-09-27)

**The pre-fix 2D gate** (`55044205` plus the five translating re-runs, pre-fix binaries, summaries
in `methodGate2D_summary_pre-20260927-020856`): every candidate's verdict is FAIL. The kinematic
shear arm alone fails all of them. The coupled-solver defects of 11.14 do not touch the kinematic
solver, whose seam checks pass at 1e-12:

| candidate | shear shape error at N = 136 | ratio to baseline (6.19e-4) | shape order (baseline 3.07) |
|---|---|---|---|
| HL0 (halo-limited extension, no source) | 8.49e-3 | 14 | 1.39 |
| S1 (soft wall, no extension) | 0.254 | 410 | 0.06 |
| HL1q (extension, linear q law) | 0.107 | 170 | 0.02 |
| HL1z (extension, linear z law) | 1.65 | 2700 | — |

The extension and the sources degrade the transport of the interface itself. The coupled arms
add divergences where the baseline completes (for example HL1q and HL1z at stationary N = 142).
The fixed gate re-runs the kinematic arms with unchanged kinematic code; they must reproduce the
pre-fix ones byte for byte.

**The translating re-runs to 0.05 s** (pre-fix binaries): the baseline completes all three rungs,
so criterion 1 can hold. All 15 re-runs reproduce the first 0.05 s of their 0.1 s runs byte for
byte (`compare_metrics_csv.py --tol 0`, the pre-registered check of 11.13), S1 at N = 142 to the
identical divergence row (6741).

**The late translating instability: the outlet triggers the fast divergence; a slower interior growth remains** (laptop, N = 100, fixed binaries). CORRECTED 2026-09-27 03:40: this heading first said "the late translating instability is the outlet". I was wrong: the 20 mm box to t = 0.25 s diverges too, later (see the end of this paragraph). The same
case in a box twice as long in x (20 mm, the same h, the outlet 10 mm further away) COMPLETES
t = 0.1 s, and its spurious current decays:

| t [s] | 0.02 | 0.05 | 0.06 | 0.065 | 0.07 | 0.08 |
|---|---|---|---|---|---|---|
| L2 \|U-U0\|, 10 mm box (np 4) | 1.04e-3 | 1.95e-3 | 1.79e-3 | 4.90e-2 | 7.56e-2 | 1.35e-1 |
| L2 \|U-U0\|, 20 mm box (np 8) | 7.39e-4 | 1.38e-3 | 1.22e-3 | 1.09e-3 | 9.10e-4 | 6.73e-4 |

(The 20 mm box has twice the volume, so its volume-weighted L2 norm is about 1/sqrt(2) of the
10 mm value at equal local levels; the early ratio is 0.71.) In the 10 mm box the growth starts
when the leading edge is 3.5 mm (35 cells) from the outlet. This is the geometric event that the
section "Is the interface still inside the domain?" of CLAUDE.md warns about; it needs the density
contrast (ratio 1 completes). The gate's 0.05 s horizon ends before it. OPEN, author decision:
a longer translating box for the gates and ladders (a new length token with the current box as
its default).

Confirmed at N = 142 (R/h = 14.2, np 8, fixed binaries): the 10 mm box DIVERGES at step 14198
(t = 0.0911 s, volume error 0.48 at the last row); the 20 mm box COMPLETES t = 0.1 s (volume error
2.2e-3). L2 |U-U0|:

| t [s] | 0.02 | 0.05 | 0.06 | 0.07 | 0.08 | 0.09 | 0.1 |
|---|---|---|---|---|---|---|---|
| 10 mm box | 6.80e-4 | 1.26e-3 | 9.66e-4 | 7.04e-2 | 1.29e-1 | 6.46e-1 | — |
| 20 mm box | 4.81e-4 | 8.95e-4 | 6.85e-4 | 4.28e-4 | 9.64e-4 | 1.56e-3 | 1.80e-3 |

A slower growth remains in the 20 mm box at N = 142 after t = 0.07 s: 4.3e-4 to 1.8e-3 in 0.03 s
(about 46 1/s), with the droplet more than 11 mm from the outlet. That is an interior growth,
about 70 times slower than the outlet-driven one; at N = 100 the 20 mm box decays over the same
window. It is the question a long-box ladder (three rungs, 0.1 s or longer) must answer next.

The long-box ladder to t = 0.1 s (laptop, fixed binaries; np 8, 8, 16 at N = 100, 142, 200): all
three rungs COMPLETE. At t = 0.1 s:

| metric | N = 100 | N = 142 | N = 200 | pairwise orders |
|---|---|---|---|---|
| zeroSetRadialL2 [m] | 1.38e-4 | 7.08e-5 | 3.99e-5 | 1.90, 1.68 |
| centroidError [m] | 1.95e-4 | 1.00e-4 | 5.62e-5 | 1.89, 1.69 |
| phaseVolumeRelError | 1.30e-2 | 2.19e-3 | 2.20e-3 | 5.1, 0.0 |
| gradPsiL2ErrorBand | 7.70e-2 | 7.80e-2 | 4.53e-2 | -0.04, 1.58 |
| l2MagUPrime [m/s] | 5.14e-4 | 1.80e-3 | 7.36e-4 | -3.6, 2.6 |
| kErrL2Band [1/m] (exact 1000) | 15.4 | 21.6 | 20.2 | -1.0, 0.2 |

Shape and centroid converge near order 1.7-1.9. The spurious current stays bounded at every rung
but is not monotone in h (the N = 142 bump after t = 0.07 s); the curvature error does not converge
(1.5-2.2 %).

**The 20 mm box to t = 0.25 s, N = 100: DIVERGED at step 19590 (t = 0.2127 s).** L2 |U-U0| (and the
droplet centroid x):

| t [s] | 0.10 | 0.12 | 0.14 | 0.16 | 0.18 | 0.21 |
|---|---|---|---|---|---|---|
| L2 \|U-U0\| | 5.1e-4 | 7.7e-4 | 1.4e-3 | 3.4e-3 | 8.5e-2 | 5.9e-1 |
| centroid x [mm] | 7.7 | 8.7 | 9.8 | 10.9 | 13.4 | 14.7 |

The growth starts near t = 0.10 s at about 30 1/s, with the droplet more than 8 mm from the outlet,
and turns explosive after t = 0.16 s (the centroid then runs ahead of U0 t: the droplet breaks up).
So there are TWO phenomena: (1) a fast growth that the outlet triggers in the 10 mm box (a factor 27
in 0.005 s at t = 0.06 s, N = 100), and (2) a slower interior growth that the long box only
postpones. The gate's 0.05 s horizon ends before both. N = 142 in the 20 mm box: DIVERGED at step
34187 (t = 0.2194 s), the same pattern.

**A geometric signature (04:10).** The time at which L2 |U-U0| first exceeds 10 times its t = 0.03 s
level, and where the droplet is then:

| run | t [s] | centroid x [mm] | box centre [mm] | centroid - centre [mm] |
|---|---|---|---|---|
| 10 mm box, N = 100, serial | 0.0630 | 5.76 | 5.0 | +0.76 |
| 10 mm box, N = 100, np 4 | 0.0630 | 5.76 | 5.0 | +0.76 |
| 10 mm box, N = 142, np 8 | 0.0656 | 5.72 | 5.0 | +0.72 |
| 20 mm box, N = 100, np 4 | 0.1608 | 10.98 | 10.0 | +0.98 |
| 20 mm box, N = 142, np 8 | 0.1611 | 11.04 | 10.0 | +1.04 |

In every run the explosive growth starts when the droplet's TRAILING edge (centroid - R, R = 1 mm)
crosses the middle of the box, within 0.3 mm, in serial and in parallel, at both resolutions and
both box lengths. The jump time reproduces to 0.2 % between N = 100 and 142 in the 20 mm box: a
geometric event (CLAUDE.md, "Is the interface still inside the domain?"), not a growth that starts
at t = 0. No case file places anything at x = L/2 (the inlet fixes U and alpha, the outlet fixes
p_rgh, psi is zeroGradient everywhere). So the position in the box and the elapsed time are
confounded in these runs. The discriminator, with its prediction written before the result: the
20 mm box, N = 100, droplet starting at x = 5 mm instead of 2.5 mm. If the event is tied to the box
centre, the jump comes with the centroid near 11 mm, at t near 0.12 s; if it is tied to time or
travel, near t = 0.16 s with the centroid near 13 mm.

RESULT (04:40): the jump came at t = 0.1372 s with the centroid at 12.15 mm (7.15 mm travelled);
the run diverged at t = 0.1917 s. NEITHER prediction holds, so the box-centre coincidence of the
table above is NOT supported. Up to t = 0.12 s the two runs have IDENTICAL spurious-current
histories (7.4e-4, 8.0e-4, 1.2e-3, 6.7e-4, 5.1e-4, 7.7e-4 at t = 0.02 ... 0.12 s): the slow phase is a
function of time only, as translation invariance requires. The explosive phase then comes
earlier for the droplet that is further downstream (its leading edge 6.9 mm from the outlet at the
jump, against 8.0 mm for the later jump of the droplet started at 2.5 mm). The reading that fits
every run so far: a slow interior growth in time, and an amplification that grows as the droplet
approaches the outlet; the jump happens when the two together cross a threshold. In the 10 mm box
the outlet is close from the start, so the jump comes at t = 0.063 s. Not yet tested: a far longer
box (the interior growth alone), an outlet condition other than fixed p_rgh with zeroGradient U.

**The fixed 2D gate:** orchestrator `55048916` (section 5). While it runs, the cluster clone stays at 1150e68 (no pull: new cases would record a commit the binaries do not carry); its STATUS.md is refreshed from GitHub without a pull (`git show origin/<branch>:STATUS.md > STATUS.md`; STATUS.md is outside the paths that mark a case dirty). Before the next pull there: `git checkout -- STATUS.md`.

**Two corrections of the gate's scoring, made after the fixed gate started (so its orchestrator
still scores the old way; the summaries and verdicts are recomputed with the corrected script
after it finishes):**

1. `rhoClipFraction` is reported, not scored (4bff922): it counts round-off clips.
2. The oscillating arm no longer scores `meanMagUPrime` and `l2MagUPrime` (this commit). There
   |U - U_ref| is the physical oscillation, not a spurious current, and a candidate that damps
   the oscillation more scored as better. Plan section 5.4 pre-registered the oscillating arm's
   entry as the damping rate; the implementation had deviated from it. The two norms are now
   reported as `oscL2MagU` and `oscMeanMagU`. The login node `lcluster5` stopped
answering at about 02:00; `lcluster3` and `lcluster4` answered and were used.

**Fixed gate, first checks (02:52):** the kinematic arms (exact1D, shear, seamNp1, seamNp8) of the
fixed gate reproduce the pre-fix gate byte for byte: 177 CSV pairs identical at tolerance 0, as
predicted (the fixes do not touch the kinematic solver). The baseline's `translatingSeamNp1`
(serial) against its np 4 run, the error-vector columns of the droplet CSV: at most 3.47e-7
(`meanMagUPrime`), 1.2e-7 (`zeroSetRadialL2`), 2.1e-8 (`kErrL2Band`), the same numbers as on the
laptop to every printed digit; the check passes at its tolerance 1e-5. The baseline translating
arm completes all three rungs.

**Fixed against pre-fix baseline (the whole vector, the value at T; 03:40).** Most entries agree to
0.4 % or better; the kinematic shear arm to 0.0 %. The seam defects mattered where the processor
boundaries cross the droplet:

| arm, N | metric | pre-fix | fixed | change |
|---|---|---|---|---|
| stationary 100 | shapeError | 3.90e-4 | 4.27e-4 | +9.4 % |
| stationary 100 | meanMagUPrime | 1.48e-8 | 1.35e-8 | -8.7 % |
| oscillating 100 | l2MagUPrime (the physical oscillation) | 2.41e-3 | 1.22e-3 | -50 % |
| oscillating 200 | gradientBandError | 3.41 | 5.13 | +51 % |
| oscillating 200 | volumeError | 8.18e-3 | 3.04e-3 | -63 % |

The baseline's oscillating arm is unhealthy at N = 200: the gradient band error is 5.1 (0.10 and
0.14 at N = 100 and 142), so |grad psi| in the band is far from 1 by t = 0.1 s at the finest rung.
The oscillating arm's orders and verdicts must be read with that in mind.

**Mid-gate pull (04:37), and why it was safe.** The no-pull rule protects case provenance: a case
materialized after a pull records a commit the binaries do not carry. Checked first: every one of
the 56 arms had materialized its cases, and every case records 1150e68 (0 exceptions). Between
1150e68 and the pulled 35a8878 only `workflow/scripts/make_gate_summary.py` changed in `src`,
`applications`, `workflow`, `cases` and `config`. So the orchestrator's remaining summaries and
comparisons now use the corrected scoring (4bff922, 4ef98db), and the baseline summary was
recomputed with it (the oscillating rows carry `oscL2MagU`; `l2MagUPrime` is empty there).

**Finish estimates (04:36).** HL0, HL1q and HL1z within about 1 h; S1 by about 08:20; HL2 by about
11:00. FP0's stationary and oscillating N = 200 run at 0.19 and 0.14 steps/s and need 29 h and
41 h: they will time out at the 10 h job limit. FP0's verdict does not depend on them: its shear
arm (bit-identical to the pre-fix gate) fails at 34 times the baseline's shape error, and its own
seam check fails (closestPoint is decomposition-dependent, 0.45).

**The interior growth without the outlet: a 40 mm box (N = 100, laptop, np 8, to t = 0.3 s).** The
outlet stays more than 17 mm from the droplet. The run COMPLETES, but it degrades:

| t [s] | 0.10 | 0.14 | 0.18 | 0.22 | 0.26 | 0.30 |
|---|---|---|---|---|---|---|
| L2 \|U-U0\| (40 mm box; 1/sqrt(2) of the 20 mm scale) | 3.6e-4 | 1.0e-3 | 2.2e-3 | 4.4e-3 | 6.9e-3 | 8.3e-3 |
| phaseVolumeRelError | 1e-2 | 4e-3 | 1e-2 | 4e-2 | 8e-2 | 1e-1 |
| centroid x - (x0 + U0 t) [mm] | 0.2 | 0.3 | 0.6 | 1.3 | 2.5 | 3.9 |

The spurious current grows from t = 0.10 s at a slowing rate (about 26 1/s at first, 5 1/s at the
end), the droplet volume drifts by 10 % (CORRECTED 2026-09-29: 15 %, 1.5e-1 at t = 0.3 s in the second table below and 0.147 in the archived history; the table above rounds it) and the droplet runs 3.9 mm ahead of the stream. So the
interior degradation is real and needs no outlet; the outlet only turns it into an explosive
divergence. For the method this is the open defect of the translating droplet at the water/air
density ratio.

The same 40 mm box at N = 142 (np 16, to t = 0.3 s) COMPLETES with a smaller degradation:

| t [s] | 0.10 | 0.18 | 0.22 | 0.26 | 0.30 |
|---|---|---|---|---|---|
| L2 \|U-U0\|, N = 100 | 3.6e-4 | 2.2e-3 | 4.4e-3 | 6.9e-3 | 8.3e-3 |
| L2 \|U-U0\|, N = 142 | 1.3e-3 | 1.1e-3 | 1.6e-3 | 2.4e-3 | 3.6e-3 |
| volume error, N = 100 | 1.3e-2 | 1.2e-2 | 3.6e-2 | 8.1e-2 | 1.5e-1 |
| volume error, N = 142 | 2.2e-3 | 9.1e-3 | 1.9e-3 | 9.6e-3 | 2.8e-2 |
| centroid lead [mm], N = 100 | 0.19 | 0.63 | 1.32 | 2.48 | 3.86 |
| centroid lead [mm], N = 142 | 0.10 | 0.58 | 0.82 | 1.21 | 1.82 |

At t = 0.3 s the degradation is 2.3x (spurious current), 5.4x (volume) and 2.1x (lead) smaller at
N = 142 than at N = 100: it shrinks with h, as a discretization error does, not as a
resolution-independent instability. TWO rungs only: no order is stated. The third rung (N = 200,
160 000 cells, 78 000 steps) belongs on the cluster. With the outlet more than 17 mm away the
translating droplet is usable over 0.3 s at N = 142; near the outlet it is not.

**Fixed-gate verdicts so far (05:32).** HL1q: FAIL. HL1z: FAIL (43 FAIL lines). Both fail on every
arm: the shear arm (as before the fix), the stationary arm at N = 200 (HL1q shape error 3.8 R and
volume error 76 %; HL1z 3.7 R and 84 %: these runs COMPLETE, but with the droplet destroyed, so
the completion count alone would mislead), the translating and the oscillating arm. Waiting: HL0
and S1 (oscillating finest rungs), HL2, FP0.

**The baseline's oscillating arm goes unstable at the finest rung (fixed gate, 06:20).** The band
gradient error `gradPsiL2ErrorBand` (L2 of |grad psi| - 1 in the band) over time:

| t [s] | 0.01 | 0.03 | 0.05 | 0.07 | 0.08 | 0.09 | 0.10 |
|---|---|---|---|---|---|---|---|
| N = 142 | 0.036 | 0.066 | 0.076 | 0.099 | 0.111 | 0.123 | 0.140 |
| N = 200 | 0.054 | 0.087 | 0.159 | 0.386 | 0.581 | 1.24 | 5.13 |

At N = 142 the drift grows about linearly; at N = 200 it grows exponentially after t = 0.05 s, and
at t = 0.10 s the velocity norm jumps tenfold (8.1e-2). The run COMPLETES the 0.1 s horizon on the
edge of a divergence, so its values at T (period 8.06 ms against 10.0 and 9.82 ms at the coarser
rungs; the Celik classification of period and damping: divergent) cannot carry a verdict. This
drift of |grad psi| without redistancing is exactly the defect the gradient-control candidates
exist to remove; the candidates fail for other reasons (the shear transport). OPEN, author
decision: the oscillating arm's horizon (as for the translating arm), and a baseline check that
reads the gradient drift over time, not only at T.

**HL0 (halo-limited extension alone): FAIL, and it destroys the level set in the coupled arms
(fixed gate, 06:45).** HL0 is the dossier's core idea (protect |grad psi| by the extension, no
source). Values at T (baseline in brackets):

| arm | N = 100 | N = 142 | N = 200 |
|---|---|---|---|
| oscillating, gradient band error | 7.5 (0.10) | 2.2e6 (0.14) | 2.0e7 (5.1) |
| oscillating, volume error | 0.74 (7.6e-3) | 10.4 (7.3e-3) | 6.7 (3.0e-3) |
| translating, shape error / R | — | — | 0.196 (3.1e-3) |
| shear (kinematic), shape error | — | — | 8.5e-3 at N = 136 (6.2e-4), order 1.39 (3.07) |

The oscillating runs COMPLETE with garbage fields. The stationary arm is the exception: only
volume-error regressions at the 1e-7 level. The ladder of CLAUDE.md places the defect: the exact
unit gates of D4 pass (zero normal strain to 1e-12 on affine U, uniform U bit for bit), and the
first rung above them, KINEMATIC transport (shear, no force), already fails at order 1.39. So the
defect is in the kinematic path of the extension, before any coupling. First suspect, named as a
risk in the plan (section 9): the `stencilFit` sampler (a least-squares fit of U; exact only for
affine U). Next step, the cheapest discriminator: the shear arm with HL0 at two samplers or radii,
and HL0 on the exact-velocity 1D and 2D kinematic cases with the flux correction written out.

**S1 and HL2: FAIL (fixed gate, 12:14).** S1 (soft wall, no extension): 19 FAIL lines; the
translating N = 142 rung diverges before 0.05 s, and its `translatingSeamNp1` check FAILS: serial
and np 4 differ by 76 % in `l2MagUPrime` (the baseline: 3.5e-7). The soft-wall source makes the
coupled solution sensitive to round-off, so its result depends on the decomposition; this is
the mesh-noise-floor diagnostic of CLAUDE.md, applied to the decomposition. HL2 (extension plus
soft wall): 15 FAIL lines; all three translating rungs diverge; its seam check is NOT_COMPARABLE
(the np 4 reference diverged). Every candidate of the first campaign now FAILS the 2D gate: S1,
HL0, HL1q, HL1z, HL2, and FP0 (its shear arm and seam check). The 3D gate therefore does not run.
Remaining: FP0's oscillating arm and stationary N = 200, which time out at the 10 h limit.

**The fixed 2D gate is complete (orchestrator `55048916`, 12:57, rc 2: FP0's three TIMEOUT
solves, 10 h limit).** Every summary and verdict recomputed with the corrected script (13:00,
HEAD c718abb, no source change since the build 1150e68). Verdicts: every candidate FAILS.

| candidate | verdict | target ratio | regressions | orders | seam | completion |
|---|---|---|---|---|---|---|
| FP0 | FAIL | 0.939 | 3 | 8 | 5 | 5 |
| HL0 | FAIL | 0.828 | 16 | 13 | 0 | 0 |
| HL1q | FAIL | 0.204 | 22 | 18 | 0 | 0 |
| HL1z | FAIL | 6.490 | 23 | 19 | 0 | 0 |
| HL2 | FAIL | 0.754 | 7 | 5 | 0 | 3 |
| S1 | FAIL | 0.707 | 12 | 5 | 1 | 1 |

Coupled seam check (`translatingSeamNp1`, tol 1e-5): baseline 3.5e-7, HL0 4.7e-6, HL1q 4.9e-7, HL1z
5.3e-7 PASS; S1 0.76 FAIL; FP0 1.11 FAIL; HL2 NOT_COMPARABLE. The trade-off the gradient-control
sources show on the shear arm: HL1q lowers the band gradient error of the baseline (1.62, order
0.05: in a shear flow |grad psi| changes physically without redistancing) five-fold, and raises
the shape error 173-fold. Tables committed: `docs/gradient-controlled-level-set/gcls-level-set-
article/data/tables/methodGate2D_*` (the verdicts, one LaTeX table per arm, and the summary,
orders, vsBaseline and seam CSVs of every candidate; regenerate with `make_gate_summary.py
--docs` and `make_gate_tables.py`). The 3D gate does not run: no 2D pass.

### 11.16 The pre-print is written; its data are archived per software version (2026-09-27)

`docs/gradient-controlled-level-set/gcls-level-set-article/gclsLevelSet.tex` is now a numerical
paper (21 pages): for each method the continuum model, the OpenFOAM discretisation and the gate
results, then a discussion that names, for each failure, the discrete mechanism it points to and
the experiment that can decide it (the source step moves the discrete zero set where F differs
between the two cells across the interface; the halo-limited extension loses order through the
face-to-cell reconstruction of the corrected flux; the sampler fits across the interface in the
coupled arms). Every number comes from ONE folder of secondary data,
`gcls-level-set-article/data/archive/shared-method-config-2026-09-01-192-g1150e68/` (116 files,
13 MB: the fixed gate, the pre-fix gate, the laptop runs; `README.md`, `MANIFEST.csv` with
SHA-256). `figures/make_archive.py` writes the archive from the raw output;
`figures/make_result_figures.py` writes the five result figures and eight tables from it; the gate
tables come from `make_gate_tables.py` on the archived summaries. A new pre-print version gets a
new folder; an older folder is never overwritten. The raw laptop runs are preserved in the
git-ignored `runs/gcls-laptop-20260927` (1.5 GB, 539 files), with a copy on Lichtenberg in
`/work/scratch/tm83tomy/leia/runs/`. `.gitignore` now exempts `docs/**/data/figures/*.pdf` and
`docs/**/data/archive/**/*.csv` (curated results).

### 11.17 Gate blind spots found on 2026-09-28 (OPEN repairs)

Two blind spots of the method gates, found while the record was corrected on 2026-09-28. Both
repairs are OPEN. The measurements are in the technical report
`docs/gradient-controlled-level-set/gcls-technical-report/`; the gates are described in
`docs/knowledge-base/concepts/method-gates.md`.

- (a) **The exact-1D closed form is vacuous for every candidate.** `workflow/scripts/make_gate_summary.py`
  lines 190-198 set `q_exact` to `None` for every candidate that is not plain (any of
  `VELOCITY_EXTENSION`, `SL_SOURCE` or `SDPLS_SOURCE` set), so `qError` is `None` and the criterion
  "target" is vacuous for the candidates. Repair: integrate the closed form of each candidate per
  band cell, dq/dt = q (F - alpha K(d/R)) and dd/dt = alpha d (1 - c^2), and compare `qBandMean`
  with it.
- (b) **The band-gradient metric is blind to the cell-scale mode.** `gradPsiMetric leastSquares` is
  centred, so the mode (-1)^(i+j) d, which destroyed the stationary droplet under HL1q and HL1z,
  does not change it. Repair: an L2 of the second difference of psi, or the min and max of a
  one-sided q, and a curvature column in the kinematic arms.

### 11.18 The knowledge base, the technical report and the paper split (2026-09-28/29)

The user's request of 2026-09-28: separate the semi-Lagrangian topic from the source-term topic,
build a cross-linked knowledge base in `docs/` from the slides and pre-prints that records the
reasoning and the decisions, and assess the first gradient-control campaign critically in a
technical report. Plan: `docs/plan-knowledge-base-2026-09-28.md` (approved
2026-09-28). Commits d1e3414 to the final commit of 2026-09-29 on `feature/gradient-controlled-level-set`.

1. **The knowledge base** `docs/knowledge-base/` (an Obsidian vault, built by Quartz v5):
   131 notes (7 hubs, 17 models, 55 concepts, 16 decisions, 13 retractions, 8 cases, 12 studies,
   3 sessions), the decision log and the retraction log. Start at `index.md`; the living handover
   is `sessions/current.md`; the handover to the SL session is `sessions/sl-session-handover.md`.
   Tools in `.quartz/`: `check_kb.py` (frontmatter, wikilinks, log coverage; the CI gate),
   `check_links.py` (every pinned GitHub link against the history), `build_graph.py` (the data of
   the 3D graph page `graph3d/graph.htm`), `missing_notes.py`, `build.sh` (`make kb`,
   `make kb-serve`, `make kb-graph`). The workflow `.github/workflows/knowledge-base.yml`
   replaces the dead `docs.yml`.
2. **Publishing is blocked by one setting (RESOLVED 2026-09-29: `main` carries the vault since the merge of 11.20, and its run published the site).** The `github-pages`
   environment allows deployments from `main` only (GitHub API, 2026-09-29). The workflow builds
   and checks the site on this branch; to publish from it, add the branch under Settings >
   Environments > github-pages > Deployment branches, or merge into `main`.
3. **The technical report** `docs/gradient-controlled-level-set/gcls-technical-report/`
   (`make report-gcls`, 11 pages, summary first, every claim marked MEASURED, DERIVED or
   HYPOTHESIS). CORRECTED, the pre-print's reading of the failures: the linear laws read no
   velocity, so the coupled loop cannot be the primary mechanism for HL1q/HL1z; the source step
   with a centred gradient of q is linearly unstable at a rate of order mu (DERIVED); the
   measured growth rates on the stationary droplet at N = 200 are about 290 1/s (curvature
   error) and 320 to 350 1/s (spurious current) over 10 to 20 ms against mu = 270 1/s. I was
   wrong to quote 245 and 276 1/s from the first reading of the histories; the archive gives the
   numbers above. The halo-limited extension at R = h relocates the normal strain into a shell
   at d = 1 to 2h (K = 1.27 at 1.5R); the exact-1D band means 0.46 to 0.59 measure it. The
   crossing shift is O(h) and cannot explain the O(1) shape errors. The experiment ladder E0.1
   to E3 is pre-registered in the report and in `concepts/gradient-control-next-experiments`.
4. **The paper split.** The four SL-baseline findings of the gcls pre-print moved into the SL
   article (the subsection "Consistency under domain decomposition", the subsection
   "Mass-momentum-consistent flux (rhoLENT)" with the Eulerian port, the paragraphs "The late
   instability: the outlet and the interior growth", the oscillating drift in the Limitations),
   with their tables and figures (`git mv`); `make_result_figures.py` writes them into the SL
   article's `data/`. The gcls abstract, contributions, discussion and conclusions follow the
   report. Both articles build without undefined references (52 and 19 pages).
5. **CLAUDE.md and AGENTS.md** (byte-identical): "The knowledge base is the point of
   reference" and "How we work: supervisor and expert developer".
6. **Record corrections** (the 13 audit flags of the plan): this file's date, SUPERSEDED
   markers at the filtered 2026-08-18/19 blocks, the VOID list of section 0 (the morning studies
   of 2026-09-02), 11.17; METHOD.md CORRECTED notes (lines 35, 353, 377, 756);
   `cases/default.parameter` (the clip, the pre-fix residual, the VOID block); the gate configs
   (the VOID `rhoDdtGate2D` basis, the pre-fix residual); `HL0.yaml` (the read-out conflated the
   interface with the band); `baselineEulerian.yaml`; the banner default of the SL solver
   (`geo_lin`); `workflow/README.md` (eight method libraries); `docs/IMPROVEMENTS.md`, the nPSL
   note, the library-split plan.
7. **Link integrity.** The note writers read the tree of d1e3414 and pinned many links to
   8867581, where the same line numbers show other text. `check_links.py` moved 65 pins on
   decisive evidence; a reviewer decided the 159 ambiguous ones by hand (125 OK, 14 moved to the other commit, 19 re-anchored, one pointed at the wrong file).
8. **The writers read the record against itself** and found inconsistencies that nobody had
   corrected; they are listed, with the corrections still to make at the source, in
   `docs/knowledge-base/sessions/sl-session-handover.md` (items 1 to 15). The two most important:
   the production curvature `cellCentreInverse` was never scored on the varying-curvature ellipse
   gate (the acceptance criterion of section 7 is not demonstrated for it; scored on 2026-09-29,
   11.19: the orders pass; the gain equals the per-face inverse's, and the per-rung form of the
   limit fails for every second-order delivery), and a row of the SL
   article's viscous-term table comes from the frozen-muf run of 4267d7b (re-run or retract: an
   author decision). Corrected at the source today: CLAUDE.md and AGENTS.md (a second clone would
   have loaded the library ~200 commits ahead; no job ran with it, 9.5), CLUSTER.md (the banner
   lists one stamp line per loaded library, up to nine), the 40 mm volume change of 11.15 (15 %).
   Open and not changed, and the most consequential: `2Dtranslation` is a REVERSED translation (no
   `oscillation` entry, the default is on, `tau` = `endTime`), so the circle moves at most 0.16 and
   returns at T, and the ladder of METHOD 8.3.7 read its errors at T (DERIVED from
   `velocityModel.C` lines 49-50; author decision: a wrong setup or a reversed-flow gate); the
   published polyhedral orders 3.28 and 1.46 ran with `SL_CLIP true` (the production default
   diverges at step 198 on the coarsest polyhedral 3D shear rung). Also open:
   `foam_log_state.sh` tests launch failures before death signatures on a
   zero-step log, the Snakefile the other way round; `make_archive.py` does not refuse an existing
   archive folder ("never overwritten" is a convention); the Phase C bit-identity scripts are not
   committed; every method-gate arm renders a hex mesh, so the polyhedral rung exists only in the
   regression set.
9. **Process: the spend limit stopped every agent three times**, each time before the end of a
   5-hour window of the individual limit (the windows that ended 2026-09-28 16:10 and 21:10 and
   2026-09-29 02:10). Since the second stop
   the work is restart-safe: the manifest `.quartz/manifest.md` fixes every slug and owner,
   `missing_notes.py` lists what is missing, each writer saves a source digest
   (`.quartz/digests/`, git-ignored) before drafting and every note at once, and the tree is
   committed after each batch (the incremental commits of 2026-09-28 and 2026-09-29).

### 11.19 The one-way 2Dtranslation, the production curvature on the ellipse and ellipsoid (2026-09-29)

The author's requests of 2026-09-29: `cases/2Dtranslation` must translate the droplet left to
right only; the production curvature `cellCentreInverse` must be tested on the signed-distance
ellipse and ellipsoid, after a check of what exists; two findings go to the SL session (its
hand-over note); then the merges into `development` and `main`. All runs below: laptop,
`leia-gcls` binaries (v2512), branch `feature/gradient-controlled-level-set`, commits f94e2a4a
to the last commit of this section.

1. **`2Dtranslation` was a REVERSED flow (retraction; every earlier number of the case is
   VOID).** Commit cd97e6da (2026-09-01) made the case from `2Dvortex` and dropped the line
   `oscillation @!OSCILLATION!@;`. `velocityModel.C:49` defaults `oscillation` to TRUE and `:50`
   defaults `tau` to endTime, so U(t) = cos(pi t/T) (1 0 0): the circle came back to its start at
   T, and the error metrics compared T with the initial fields (no `psiEnd`). The recorded data
   show it: U = (0.034 0 0) at t = 0.2446 and (-0.99991 0 0) at t = 0.4979; the centroid moves
   0.2500, 0.4082, 0.2502. Void: `kinematicTranslation2D`, `coneBoundMesh2Dtranslation` and its
   four arms (METHOD 8.3.4), `advConv2Dtranslation` (8.3.7), the 2Dtranslation rows of the
   regression and bit-identity gates (8.3.8, 10.3, 11.7, the C5 gate of the halo-limited plan).
   The trees are renamed `*_VOID_reversedTranslation_20260929` (laptop and Lichtenberg), the three
   curated tables are in `data/tables/VOID_reversedTranslation_20260929/` with a README.
   I was wrong in the METHOD statements "the unbounded translation saturates at N = 256" and
   "the cone bound is better at the coarsest rung": both were read from the reversed flow.

2. **The fix.** `OSCILLATION off` in `cases/2Dtranslation.parameter`. A new token
   `END_REFERENCE none|translate` (inert default `none` in `cases/default.parameter`): with
   `translate`, `workflow/scripts/write_end_reference.py` writes `psiEnd`/`alphaEnd` (the circle
   moved by U T, made by the same `leiaSetFields` from the pristine `0.org` inputs) before
   `decomposePar`; the Snakefile runs it from the template's content, `advect_bound_arm.sh` and
   `Allrun.sh` call it too. The three kinematic solvers print which error reference they use
   (the silent fallback to the initial fields hid the reversal for four weeks); inert,
   bit-identical CSVs on `2Dvortex` N = 32 np 4 for the SL and the Eulerian solver.
   `aggregate.py` keeps `shapeError` for a one-way row with an end reference. psi is
   zeroGradient on all four patches (item 3).

3. **Fixed psi values on a patch make the SL update unstable (MEASURED; a finding about the SL
   scheme, for the SL session).** The approved plan put the exact psi on all four patches; that
   was my recommendation, and I was wrong. The SL fit reads every physical patch value as a
   stencil datum (`SL_STENCIL_BOUNDARY_FACES include`, the default). Serial probe of four
   boundary variants (`workflow/scripts/translation_bc_probe.sh` and `_scan.py`),
   `E_GEOM_ALPHA_REL` at T:

   | psi on left (inflow) / right (outflow) / top, bottom | N = 128, CFL 0.5 | N = 256, CFL 0.5 | N = 128, CFL 1 |
   |---|---|---|---|
   | exact / exact / exact | 1.72e-03 | **1.98e-02** (outflow edge 4.5e+05) | **1.79** |
   | exact / zeroGradient / exact | 1.61e-03 | 4.44e-04 | **1.79** |
   | exact / zeroGradient / zeroGradient | 1.61e-03 | 4.44e-04 | **1.79** |
   | zeroGradient everywhere (committed) | 1.61e-03 | 4.44e-04 | 2.15e-03 |

   (a) The exact value on the OUTFLOW patch: the outflow-edge error grows by a factor of about
   1.1 per step (N = 64 to 256, CFL 0.5), reaches 4.5e5 at T at N = 256 and makes 96 false
   zero-set cells. It corrupted the `none` N = 256 rung of the first re-run (`E_GEOM_ALPHA_REL`
   order -3.53); those trees are `*_VOID_outflowDirichlet_20260929`. (b) The exact value on the
   INFLOW patch at CFL 1, where the departure point of the first cell column lies outside the
   domain: 2246 false zero-set cells in the inflow region; those trees are
   `*_VOID_inflowDirichlet_20260929`. With zeroGradient everywhere both are stable: outflow edge
   1.7e-03 at N = 256 (CFL 0.5), 8.8e-04 at N = 128 (CFL 1). No production case gives psi a
   fixed value, so no production run is affected; CLAUDE.md has the corollary. Consequence for
   this case: the inflow region x < t keeps psi0(0, y) >= 0.10 (no zero crossing, the interface
   metrics are unaffected), and the GLOBAL gradient metrics measure that frozen region.

4. **The repair gate** (`config/translationRepairGate2D{serial,par4}.yaml`, pre-registered; four
   runs, the first three void: a non-pristine end reference, then the exact outflow and the exact
   inflow value). RE-RUN 3 passes every line on both indicator arms: U = (1 0 0) at
   every write; 108 steps (the reversed case took 86); centroid at T (0.74972, 0.50000);
   `E_VOL_ALPHA_REL` at t = 0 1.65e-14; `E_GEOM_ALPHA_REL` 2.000000 at t = 0 (disjoint circles)
   and 7.210e-03 at T; every patch face equals its boundary cell; np 4 against serial 2.7e-12
   column-scaled; outflow edge 5.92e-03 at t = 0.2486 and 6.90e-03 at T; no false zero set.

5. **The translation studies, re-run** (all 34 runs COMPLETED, no false zero-set cell at any
   write time). `advConv2Dtranslation` (np 8) is the new preserved baseline of the hex 2D
   regression rung:

   | N | `none` E_GEOM | order | `stencilBounds` | `lipschitzCone` | order | cone / none |
   |---|---|---|---|---|---|---|
   | 32 | 5.364e-02 | — | 5.591e-02 | 1.323e-01 | — | 2.5 |
   | 64 | 7.210e-03 | 2.90 | 7.210e-03 | 1.019e-01 | 0.38 | 14.1 |
   | 128 | 1.609e-03 | 2.16 | 1.614e-03 | 9.664e-02 | 0.08 | 60.1 |
   | 256 | 4.442e-04 | 1.86 | 4.472e-04 | 7.535e-02 | 0.36 | 169.6 |

   `E_VOL_ALPHA_REL` of `none`: 2.156e-02, 4.557e-03, 5.798e-04, 2.359e-05 (orders 2.24, 2.97,
   4.62); of the cone: 7.7e-02 to 9.1e-02, no convergence. `E_BOUND_ALPHA` = 0 everywhere. The
   one-way errors are about 20 times the reversed ones (7.21e-03 against 3.41e-04 at N = 64),
   because nothing cancels at T. The four cone-bound arms on one N = 64 mesh (np 4, digest
   fd13ce29ac8e): `none` 7.21e-03, cone unity 1.02e-01 (14.1x), cone stencil 6.82e-02 (9.5x),
   `stencilBounds` 7.21e-03. The cone arm depends on the psi boundary value 0.1 away from the
   interface: 3.03e-02 with the exact outflow value, 1.02e-01 with zeroGradient (probe, N = 64);
   the mechanism is not measured.

   `kinematicTranslation2D` (18 arms, np 4), `E_GEOM_ALPHA_REL` at T, N = 32 / 64 / 128:

   | CFL | E_GEOM_ALPHA_REL | orders | E_VOL_ALPHA_REL | orders |
   |---|---|---|---|---|
   | 0.25 | 6.24e-02 / 8.62e-03 / 1.75e-03 | 2.86, 2.30 | 2.94e-02 / 7.81e-03 / 1.06e-03 | 1.91, 2.88 |
   | 0.5 | 5.36e-02 / 7.21e-03 / 1.61e-03 | 2.90, 2.16 | 2.16e-02 / 4.56e-03 / 5.80e-04 | 2.24, 2.97 |
   | 1 | 4.47e-02 / 2.42e-02 / 2.15e-03 | 0.88, 3.49 | 2.07e-03 / 1.79e-03 / 6.83e-06 | 0.21, 8.04 |

   The pre-registered read-out, on the geometric alpha error (never L_inf): second order at fixed
   CFL PASSES at CFL 0.25 and 0.5; at CFL 1 the orders are irregular (OPEN). The mechanism
   prediction (the error collapses at CFL 1) is FALSIFIED again: at CFL 1 the shape error is 3.4
   times worse at N = 64 and 1.34 times worse at N = 128 than at CFL 0.5; only the volume error
   falls, 85 times at N = 128, on one rung. The null control passes: projectedFlux and
   cellCentred agree to 5.0e-12 column-scaled in every column of every row.

6. **`cellCentreInverse` on the signed-distance ellipse and ellipsoid (MEASURED; the first
   scoring of the shipped delivery on varying curvature).** What existed: the ellipse gate of
   2026-08-12 to 08-15 (per-face inverse 1.98, cut-cell 1.02, cell mean 1.03, arithmetic 0.97)
   ran BEFORE `cellCentreInverse` existed (9bb4f9d5, 2026-08-18); the sphere ladder h^1.95
   against h^1.02 scored the per-face inverse; the ellipsoid gate ran on 2026-08-26 and was never
   curated; the static gates scored cCI only as a remainder term. What the author remembered is
   most likely those gates. Added (e089939f): the rows `solverCellCentreInverse` and
   `solverCellCentreInverseNoK` in `leiaTestMeanCurvature` and the models `cellCentreInverse` and
   `cellCentreInverseNoK` in `leiaTestCurvatureNoiseGain`, both calling the shipped function and
   the arithmetic face interpolation. Inert: every old row byte-identical on the circle (N = 128),
   the sphere (N = 32) and the ellipse (N = 128). The two EXISTING studies re-ran; no new study.
   Active-face L2 error [1/m]:

   | gate | N | cCI with K | cCI without K | per-face inverse |
   |---|---|---|---|---|
   | ellipse, signed distance | 64 / 128 / 256 / 512 | 11.2 / 3.28 / 0.831 / 0.208; orders 1.77, 1.98, 2.00 | identical | 14.2 / 4.32 / 1.12 / 0.279 |
   | ellipsoid, signed distance | 32 / 50 / 80 / 128 | 0.698 / 0.166 / 0.0571 / 0.0231; fit 50-128: 2.10 | 1.82 / 1.30 / 0.825 / 0.508; fit 1.00 | 0.643 / 0.193 / 0.0689 / 0.0286; fit 2.03 |
   | ellipsoid, implicit psi | 32 / 50 / 80 / 128 | 1.08 / 0.727 / 0.475 / 0.309; fit 0.91 | 1.84 / 1.48 / 1.10 / 0.685 | 1.19 / 0.728 / 0.468 / 0.308 |

   The pre-registered read-out (the two config headers): the orders PASS on both signed-distance
   gates; the K-off control is identical in 2D and first order in 3D (the Gaussian term carries
   the order); not falsified. The gain: G h^2 (linear regime) is 0.618 / 0.651 / 0.673 / 0.647
   at N = 64 to 512. The criterion of section 7 as PCS 12 applied it (the finest rung and the
   fitted order; the per-face inverse "passes" with 0.647 and 1.98) is MET with the same numbers.
   The stricter per-rung form that I pre-registered FAILS at N = 128 (0.6514) and 256 (0.673);
   the per-face inverse fails it at N = 256 (0.673; 0.6499 at N = 128 is below the limit by
   1e-4), the arithmetic delivery too (0.670 at N = 256), and only
   the first-order cell-mean (0.416) and symmetric face-mean (0.467) stay below 0.65. Correction
   of the same day: I first wrote "every delivery fails it at N = 256"; the knowledge-base
   writer found the two first-order exceptions. Ellipsoid, signed distance, N = 128: cCI
   0.838, per-face 0.836, arithmetic 0.834. The implicit psi is first order for every delivery
   (its foliation is not parallel); its gain per unit psi (0.060) is not comparable with the
   signed distance. Curated by hand (the finalize rule runs the same scripts):
   `face_curvature_ladder_ellipse.csv`, `face_curvature_orders_ellipse.*`, `curvature_gain_ellipse.*`,
   the `_ellipsoid3d_<surface>` tables and figures, `face_curvature_orders_ellipsoid3d_foliation.*`.
   `make_face_curvature_fig.py` and `make_curvature_gain_table.py` now write one set per
   `PSI_SURFACE` (they mixed the two psi of the ellipsoid gate in one fit), label the production
   rows, name the right geometry in the title and write the per-rung ladder. METHOD 4.1, 4.3, 8.1.

7. **Traps, for any session.**
   - `leiaSetFields` is not idempotent on a non-pristine `0/`: a second call on its own output
     wrote 0/1 indicator values at the new circle (`alphaEnd` off by 0.46 in a cell, 1.6 %
     volume). `write_end_reference.py` rebuilds `0/` from `0.org` for its call.
   - A verification study through the full workflow runs the finalize rule, which overwrote
     curated figures (`alpha_field_2Dvortex_hex.png`, three velocity-extension figures; restored
     with `git checkout`). Run verification studies with `--until solve`.
   - The per-value relative test of `compare_metrics_csv.py` fails on round-off columns
     (`E_BOUND_ALPHA` <= 1.6e-14, the t = 0 volume rows); read the column-scaled difference.

8. **Open.** (a) The SL treatment of Dirichlet psi data and of a departure point outside the
   domain (item 3; the SL session). (b) The CFL-1 orders of `kinematicTranslation2D` (0.88,
   3.49). (c) The cone bound's dependence on a boundary value 0.1 away (the bound is falsified
   anyway). (d) `3Dtranslation` keeps its own `init_End` with a hardcoded centre and symlinks
   that `materialize.py` breaks; no study runs it. (e) The circle and sphere face-curvature
   tables have no cCI rows yet: their studies were not re-run (the sphere inertness rung, N = 32:
   K-on 0.079, K-off 1.87).

### 11.20 The merges of 2026-09-29: development, main, the pruned branches

The author's request of 2026-09-29: merge everything into `development`, then into `main`, with
`feature/eulerian-rholent`, and prune the obsolete feature branches (plan steps E to G).

1. **`development` = 4f12ae71**, the merge of `feature/gradient-controlled-level-set` (537a6011,
   which contains `feature/eulerian-rholent`) onto the OpenFOAM-v2606 move (185e356a). The two
   predicted conflicts are resolved: STATUS.md keeps 10.6, then section 11; METHOD.md line 35
   keeps both notes (the eight libraries, v2606). The merge adds to the feature exactly
   development's own change: the same 375 files and the same line counts. The next commit,
   1d568a87, puts v2606 in the three places that the feature added with v2512 (the banner of the
   `oscillatingDroplet3D` fvOptions template, the launch recipe of the halo-limited plan 5.6, the
   default of `translation_bc_probe.sh`), makes the clone recipe of CLUSTER.md check out
   `development`, pins the two branch links of `concepts/method-gates` to a commit, and rewrites
   `sessions/current`.
2. **`main` = d89e3f56**: `git --no-replace-objects merge -s ours --no-ff origin/main` on 1d568a87,
   pushed as a fast-forward, no force. Its tree is development's (`git diff --quiet HEAD^1 HEAD`),
   and the old `main` 8f7b89fe (the history before the filter-repo rewrite of 2026-07-09) is its
   second parent. `development` does not take this commit. The local `refs/replace/*` map 8f7b89fe
   to its rewritten twin, so every command of this step ran with `--no-replace-objects`; with the
   replace refs active, git sees the old `main` as an ancestor of `development`. Later merges from
   `development` into `main` are normal merges with a recent base; this section reaches `main` by
   the first of them.
3. **GitHub Actions on `main`.** Knowledge base: build and deploy succeeded (run 36559552822, 11:27
   UTC); https://leia-openfoam.github.io/leia/ now serves the vault instead of the old Doxygen
   pages, so 11.18 item 2 is resolved. Build Tests (`.github/workflows/build.yml`, Docker image
   `tmaric/openfoam-v2206_ubuntu-focal`) FAILED in its compile step (run 36559552814): the code
   needs v2606, and the README badge is red. OPEN, author decision: a v2606 image or the
   retirement of the workflow.
4. **Branches.** Deleted on GitHub: `feature/eulerian-rholent` and `feature/velocity-extension`;
   both are contained in `main` (`git --no-replace-objects merge-base --is-ancestor`). KEPT:
   `feature/gradient-controlled-level-set`, because the Lichtenberg clones
   `/work/scratch/tm83tomy/leia` (40c39d7) and `leia-gcls` (f7067d9) track it and cannot move to
   `development` until OpenFOAM-v2606 is built on Lichtenberg (10.6); `leia-curvature` is on
   `development` (c431677). After that switch, delete it with
   `git push origin --delete feature/gradient-controlled-level-set`. The seven old branches of
   other authors stay (author decision, 2026-09-29). No tag was pushed. The laptop keeps its local
   branches; `leia-gcls-base` has `feature/eulerian-rholent` checked out, with no upstream.
5. **Not touched:** the laptop clone `~/OpenFOAM/repos/leia` of another session (`development` at
   c4316771, 101 commits behind, 51 uncommitted entries) and the Lichtenberg clones. The pull of
   the laptop clone, for its owner:
   1. Move aside the 8 untracked CSVs in
      `docs/semi-lagrangian-level-set/sl-level-set-presentation/data/tables/` that are
      byte-identical to development's (`npslConv2Dvortex`, `nslConv2Dvortex`,
      `nslConv3Ddeformation`, `nslKinematicGate`, `sl_fit_pivot_census`, `veSmoke`,
      `veSmokemeshWaveExt`, `veSmokesteadyUpwind`, each `*_errors.csv` or `.csv`).
   2. `git stash`.
   3. `git pull --ff-only`.
   4. `git stash pop`, then resolve `.gitignore`, `popinetTranslating.csv` and
      `stationaryDroplet3DbitIdentity_errors.csv`, which development also changed.
6. **To read this file on Lichtenberg** without a change to any working tree:

   ```bash
   cd /work/scratch/tm83tomy/leia-curvature && git fetch -q origin && git show origin/development:STATUS.md | less
   ```

### 11.21 CI on OpenFOAM-v2606; Lichtenberg on OpenFOAM-v2606 (2026-09-30)

The author's requests of 2026-09-30: a new Docker image, because CI must work; OpenFOAM-v2606 on
Lichtenberg, built in `$HOME/OpenFOAM` if needed; the input for the SL session delivered to it.

1. **The CI image.** `ghcr.io/leia-openfoam/openfoam-v2606_ubuntu-noble` (`:latest` and `:<sha>`),
   built and pushed by `.github/workflows/ci-image.yml` from `.github/docker/openfoam-v2606/Dockerfile`:
   Ubuntu 24.04, the openfoam.com package `openfoam2606-dev` (its dependencies bring the compiler and
   the OpenMPI development files), `openmpi-bin`, git, python3, bc, procps, make. The package is
   private to the organisation and linked to the repository; the build job pulls it with its token.
   Why our own image: the laptop has no Docker, and OpenCFD's newest development image is 2512
   (2606 exists only as the runtime image `opencfd/openfoam-run`, without compilers). The first image
   run pushed the image and failed its check on `foamVersion`, which the packages do not install
   (exit 127); the check now prints `WM_PROJECT_VERSION` and the second run passed.
2. **Build Tests** (`.github/workflows/build.yml`), on pushes to `main`, `development` and
   `releases/**`, on pull requests to `main` and `development`, and by hand. Its one step is
   `.github/scripts/ci-build-and-smoke.sh`, which runs the same way on a workstation
   (`.github/scripts/ci-build-and-smoke.sh $HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc`):
   1. `./Allwmake`;
   2. `etc/leia-check-build.py` (new): every `EXE`/`LIB` target of every `src/**/Make/files` and
      `applications/**/Make/files` exists, because `wmake all` does not always fail on one broken
      application;
   3. `cases/2Dtranslation/Allrun.sh` (serial, N = 128, CFL 0.5), classified by `foam_log_state.sh`;
   4. its numbers: `E_GEOM_ALPHA_REL` = 2 at t = 0 (the exact end reference is in use), below 3e-3 at
      T; `E_VOL_ALPHA_REL` below 1e-12 at t = 0 and 1e-3 at T; `E_BOUND_ALPHA` = 0.
   MEASURED, laptop (OpenFOAM-v2606 source build, fbc5916b): 26 executables and 14 libraries, 0
   missing; 168 steps; `E_GEOM_ALPHA_REL` 2.000000 -> 1.6090e-03 and `E_VOL_ALPHA_REL` 2.27e-14 ->
   5.7984e-04, the `kinematicTranslation2D` values at N = 128, CFL 0.5 (11.19). GitHub: run
   36706765044 on `development` f010ed1a PASSED in 8 minutes (the build step 7.5 minutes). A failure
   writes an error annotation with the tail of its log, and a pass a notice with the numbers: the
   public check-runs API returns annotations without login, while the job logs need admin rights.
3. **Two traps, fixed in the script.** Sourcing OpenFOAM's `etc/bashrc` passes the script's own
   arguments to it, and it sources every readable file among them: a path to the bashrc in `$1`
   recursed until bash segfaulted (exit 139); the script runs `set --` first.
   `cases/2Dtranslation/Allrun.sh` has mode 644 in git (exit 126); the script runs `bash ./Allrun.sh`.
4. **Knowledge base.** Its deploy job runs on `main` only; on `development` the build job is the
   check, and the run ends green (it ended red at every development push before).
5. **Lichtenberg on OpenFOAM-v2606** (`$HOME/OpenFOAM/OpenFOAM-v2606`, `ThirdParty-v2606`,
   `cfmesh-v2606`; the recipe is in CLUSTER.md; every job id is in `$HOME/OpenFOAM/.my_jobs` and
   `/work/scratch/tm83tomy/leia-dev/.my_jobs`).
   1. Pass 1, job 55179573 (48 cores, 40:49, exit code 0): OpenFOAM plus ThirdParty, then cfMesh
      from the release's `plugins/cfmesh` (25 executables, `libmeshLibrary`, stamp `v2606`; `pMesh`,
      `cartesianMesh`, `tetMesh` present). But only 151 applications and 113 libraries: `icoFoam`,
      `interFoam`, `simpleFoam`, `potentialFoam`, `pimpleFoam`, `pisoFoam`, `scalarTransportFoam` and
      `setFields` were missing, and `foamInstallationTest` reported 1 critical error. Cause: the job
      sourced `etc/bashrc` before ThirdParty built FFTW, so FFTW's `lib/` was not on the loader path;
      the link of `noise` against `librandomProcesses.so` (which needs `libfftw3.so.3`) failed and
      make stopped before the standard solvers. The exit code 0 of the job was no evidence.
   2. The two leia jobs behind it (55179650 running for 3 minutes, 55179651 not started) were
      cancelled by id, and the partial leia build removed.
   3. Pass 2, job 55179978 (6:57): `etc/bashrc` sourced with FFTW present. 270 applications and 129
      libraries (v2512: 270 and 128); every standard solver present; `foamInstallationTest`
      "Critical systems ok"; `librandomProcesses.so` resolves `libfftw3.so.3` in ThirdParty-v2606.
   4. A new clone for the development line, `/work/scratch/tm83tomy/leia-dev` (development
      f010ed1; the other three clones are untouched), built by job 55179979 (32 cores, 1:16) with
      `.github/scripts/ci-build-and-smoke.sh`: PASS, 26 executables and 14 libraries, 0 missing,
      stamp `v2606`; 168 steps; `E_GEOM_ALPHA_REL` 2.000000 -> 1.6090e-03 and `E_VOL_ALPHA_REL`
      2.27e-14 -> 5.7984e-04, the laptop's values to every printed digit; `pMesh` and
      `cartesianMesh` resolve from `cfmesh-v2606`.
   5. The workflow end to end: `sbatch -J leia-dev-smoke --export=ALL,STUDY=translationRepairGate2Dpar4
      run-studies.sbatch` (driver 55179980, 8 child jobs 55180038 to 55180053 through
      `profiles/slurm`): rc 0; both arms COMPLETED, 108 steps, 4 ranks, the binary of the clone's own
      `platforms/`. Against the laptop's RE-RUN 3 (11.19 item 4: v2512, 4 ranks), every metric column
      is bit-identical except the four volume sums, which differ by at most 2.7e-12 column-scaled
      (1.1e-10 relative at one early row), the order of the parallel sum. End values on both:
      `E_GEOM_ALPHA_REL` 7.2095e-03, `E_VOL_ALPHA_REL` 4.5568e-03.
   So Lichtenberg runs the development line on OpenFOAM-v2606 through the committed profile. The
   study's two curated tables were removed from the clone.
6. **The SL session.** The full input (the tasks T1 to T3 and the results of 2026-09-29) is queued
   for "SLLS: Polyhedral stationary and translating" (a Remote Control session on another machine,
   offline on 2026-09-29 and 2026-09-30); delivery waits until that machine reconnects.
7. **Open.** The clones `leia` (the SDPLS session), `leia-gcls` and `leia-curvature` on Lichtenberg
   still run v2512 binaries; their owners move them (CLUSTER.md, "Where leia lives"); after that,
   `feature/gradient-controlled-level-set` can be deleted on GitHub. TwoPhaseFlow is not built on
   Lichtenberg for v2606 (the `interFlow` arm). A parallel smoke run and the seam check are not in
   the CI yet. The actions `checkout@v4`, `upload-artifact@v4` and the Docker actions target
   Node.js 20; GitHub runs them on Node.js 24 with a warning.

### 11.22 `leiaRedistancedLevelSetFoam` retired; the semi-Lagrangian pair is not equivalent yet (2026-09-30)

The author's question of 2026-09-30: `leiaLevelSetFoam` can run with no source term, no velocity
extension and a redistancer, so why a second solver? Then the request: retire it, and run the same
test on the semi-Lagrangian pair. Laptop, OpenFOAM-v2606 source build, a worktree of `development`
06e15ecf, 4 ranks everywhere.

1. **Why it was redundant (DERIVED, then MEASURED).** `leiaRedistancedLevelSetFoam` assembled
   `ddt(psi) + div(phi psi) - psi div(phi) = S_SDPLS(psi)` inline, with the deferred-correction
   loop, then called the gated redistancer. `leiaLevelSetFoam` hands the same step to its
   `eulerian` advection model, which builds the same equation with the extension flux; with
   `velocityExtension none` that flux is the prescribed one. Then it calls the same redistancer and
   a volume correction whose default does nothing. The committed case dictionaries already select
   these models, so only the executable changes. `leiaLevelSetFoam` dates from 2021 (a0d38c2e);
   the redistanced solver came in 2a53364b (2026-07-30), whose message says only that it "exercises
   the redistancer line on its own". I was wrong in my answer of the same day: I wrote that both
   solvers came in that one commit. That commit added the redistanced solver and changed
   `leiaLevelSetFoam`.
2. **The retirement gate (pre-registered: bit-identical in every metric column at every step, and
   the final fields byte-identical).** Three scratch studies through the workflow up to the solve
   rule, before (the old solver, the unchanged tree) and after (`leiaLevelSetFoam`, the changed tree
   with the old solver deleted and its binary removed): 2Dvortex N = 32, T = 0.5 with
   `noRedistancing`, `PDE`, `planeFootWave`, `anchoredEikonal`; 2Dvortex N = 32 with the SDPLS
   sources `R` and `beta`, each with `strictNegativeSpLinearImplicit` and `explicit`; 3Dshear hex
   N = 24, T = 0.75 with `PDE` and `planeFootWave`. PASS: in all 10 arms the solver CSV (14 columns)
   and `gradPsiError.csv` are identical in every column at every step (74 steps in 2D, 85 in 3D;
   `compare_metrics_csv.py --tol 0`, timing columns skipped), and the final psi and alpha files are
   byte-identical on all four ranks. Control: in the same gate, `PDE` and `planeFootWave` differ
   from each other in 7 columns, so the identity is not trivial. The aggregated errors table has the
   same values, with the solver column now `leiaLevelSetFoam` and the redistancer and trigger filled;
   `make_grl_fig.py` finds the new rows. An earlier test of the same day (the v2512 build of
   `leia-gcls`, `bulkVortexGRL` rendered at N = 32, `PDE` and `planeFootWave`) had given the same
   result.
3. **What changed.** The solver folder is deleted. The nine study configs that ran it select
   `leiaLevelSetFoam` with an explicit `theme: geometrically-redistanced-levelset` (the theme used to
   follow from the solver name). `aggregate.py` fills `redistancer` and `redistTrigger` for
   `leiaLevelSetFoam` rows too (the only reader is `make_grl_fig.py`); `make_grl_fig.py` accepts both
   solver names, because the curated tables keep `leiaRedistancedLevelSetFoam` in the rows that it
   produced; `paths.py` keeps its theme entry for those archived studies. Comments in the case
   templates, `cases/default.parameter` (token set unchanged, checked), three library files, the
   README, the Makefile, `workflow/README.md` and the two redistancing decks name `leiaLevelSetFoam`.
   The curated data tables, the plan documents and the older STATUS sections keep the old name: they
   record what ran. 25 executables and 14 libraries now; `etc/leia-check-build.py` finds none
   missing.
4. **Two traps, fixed.** (a) `git rm` leaves the untracked object folder `Make/<WM_OPTIONS>/` of the
   deleted solver in every clone that built it, and `wmake all` then stops on the missing
   `Make/files`: `Allwmake` rc 2 while every target exists. `Allwmake` now removes that folder (only
   when no `Make/files` is left) and the stale binary. (b) `make_grl_fig.py` crashed in its order
   table (division by zero when two rows of one group share h) on the committed tables alone, before
   this change, so the curation of every redistancing study failed there. A guard skips the order
   for equal h.
5. **The semi-Lagrangian pair: NOT equivalent (MEASURED).** `leiaSemiLagrangeLevelSetFoam` against
   `leiaLevelSetFoam` with `levelSet.advection.type semiLagrangian`, identical starting copies, the
   rest of the case dictionary unchanged: 2Dvortex N = 32, T = 0.5 (74 steps); 2Dtranslation N = 64,
   T = 0.5 (108 steps); 3Dshear hex N = 24, T = 0.75 (85 steps); each with `SL_TRACE_VELOCITY`
   `cellCentred` and `projectedFlux`, and the phase indicators `geometric` and `detrixheAslam`
   (12 arms, 24 runs, all COMPLETED).
   1. `cellCentred`: psi is byte-identical at T in all 6 arms, and every gradient metric is identical
      at every step. The transport is the same.
   2. `projectedFlux`, the production default: psi differs in every cell of 2Dvortex and 3Dshear (by
      up to 2.2e-05 and 6.9e-05 at T), and in one cell by 1e-15 in 2Dtranslation (a uniform
      velocity, where the two trace velocities agree to round-off). The `semiLagrangian` advection
      model has no trace-velocity option: it always traces with the cell velocity, and it has no
      flux-extension trace either.
   3. The alpha metrics differ even with `cellCentred`: `E_VOL_ALPHA` at 21 to 65 of the steps, the
      relative volume error by up to 5.6e-04 (2Dvortex), 7.5e-04 (2Dtranslation) and 7.7e-04
      (3Dshear); `E_GEOM_ALPHA` at 21 to 63 steps, the same order. That is not small against the
      error itself: at step 53 of 2Dvortex the SL solver has a relative volume error of 6.5e-04
      where `leiaLevelSetFoam` has 9.2e-05 (7.1x); at T of 3Dshear 2.14e-03 against 1.86e-03
      (+15 %); at T of the two 2D cases the two agree. The final alpha differs in 2 of 1024, 10 of
      4096 and 3 of 13824 cells, by up to 0.024, 0.082 and 0.058. Cause: both phase indicators read
      the `NarrowBand` field, and the SL solver computes alpha BEFORE `narrowBand->calc()` (with the
      band of psi^n), `leiaLevelSetFoam` after it (the band of psi^{n+1}). The order dates from the
      first SL versions (July 2026, ec160a46 and 4044f472) and carries no comment. The two-phase SL
      solver has had the consistent order since it was written (2a53364b; `slAlphaEqn.H` L167-L172:
      "previously it lagged one step, giving cells that had just entered the band a sign-based 0/1
      alpha for one step"); the kinematic SL solver kept the lag. OPEN, author decision: the
      per-step volume and shape errors of every SL kinematic study carry this stale-band effect,
      measured here only at N = 24 to 64, with an unknown order in h; a fix changes their metrics
      CSVs and needs the advection regression set at three resolutions.
   4. `L_INF_E_PSI` differs in every arm, also where psi is identical: the Eulerian
      `advectionErrors.H` of `leiaLevelSetFoam` still has the mis-parenthesised sign test
      `sign(psi == sign(psi0))`, which the SL copy fixed on 2026-08-27 (84906ee4). L_inf is never
      reported, so no reported number is affected. OPEN: port the fix.
   So `leiaSemiLagrangeLevelSetFoam` stays. To retire it: port the trace-velocity options into
   `semiLagrangianAdvection`, decide the phase-indicator order, port the sign-test fix, then repeat
   this test.

### 11.23 The kinematic SL solver computes the narrow band before alpha; it stays (2026-10-01)

The author's decisions of 2026-10-01: (a) fix the stale band of 11.22 item 5.3; (b) the kinematic
SL solver stays: "we need one kinematic solver for each flow solver if we use reversed prescribed
analytic velocity". A kinematic solver runs the interface step of its flow solver with a prescribed
velocity, so a reversed-flow test verifies the flow solver only if the two run the same interface
code. I withdraw the proposal of 11.22 to retire `leiaSemiLagrangeLevelSetFoam`: the
`semiLagrangian` model of `leiaLevelSetFoam` does not run the interface step of the SL two-phase
solver (no `projectedFlux` trace). Laptop, OpenFOAM-v2606, np 4, a worktree of `development`
1962df1f.

1. **The change (6f63418a).** `leiaSemiLagrangeLevelSetFoam` calls `narrowBand->calc()` after the
   advection in every step, then computes alpha on the report steps with the band of psi^{n+1}:
   the order of the SL two-phase solver (`slAlphaEqn.H` L167-L172). Before, it computed alpha with
   the band of psi^n and refreshed the band only on the report steps. Both phase indicators give a
   sign-based 0/1 alpha outside the band (`detrixheAslamPhaseIndicator.C` L151-L182). The Eulerian
   pair already has the consistent order (`alphaEqn.H` L52-L92 of `leiaLevelSetTwoPhaseFoam`,
   `leiaLevelSetFoam.C` L174-L181).
2. **Where the band reaches (code reading).** The default trajectory (`trajectoryVelocity input`)
   does not read the band; only `normalClosestPoint` does (`pointValueScheme.C` L205-L218), and only
   a two-phase study runs it (`config/transISTTrajectoryGate.yaml`). Every study that reports at
   write times only (`REPORT_WRITE_ONLY true`, the `benchVortex*` method comparison) runs
   `leiaLevelSetFoam`, which refreshes the band in every step. So the defect reached only the alpha
   metrics of `leiaSemiLagrangeLevelSetFoam`, by one step.
3. **The gate.** Each rung was pre-registered in a scratch config header before it ran
   (`slBandGate{2Dvortex,3DshearHex,3DshearPoly}.yaml` first, then
   `slBandGate{3DshearPolyClip,2DvortexPublished}.yaml`, each written after the earlier results and
   before its own run). One prepared and decomposed case per rung (the workflow up to `decompose`),
   two identical copies: the pre-fix solver (the source of 1962df1f, compiled under another name
   against the same libraries) and the fixed solver. The rungs:
   - 2Dvortex hex N = 32, 64, 128, 256, T = 2, CFL 0.5, the `none` arm of `config/advConv2Dvortex.yaml`;
   - 3Dshear hex N = 32, 48, 64, T = 3, CFL 0.3 (`advConv3DshearHex`);
   - 3Dshear poly MAX_CELL_SIZE 0.04, 0.03, 0.0225 (49,910 / 105,193 / 245,554 cells), CFL 0.3,
     `SL_CLIP false` (`advConv3DshearPoly`, the production default);
   - 3Dshear poly in the published configuration (`config/uncachedConv3DshearPoly.yaml`:
     `SL_CLIP true`, `SL_STENCIL face`, CFL 0.5), MAX_CELL_SIZE 0.03125, 0.0235, 0.0176
     (105,158 / 216,747 / 473,103 cells);
   - the published 2D table itself (`config/uncachedConv2Dvortex.yaml`): N = 32 to 256 in steps of
     sqrt(2), CFL 0.5 and 1.0.
   All 54 runs COMPLETED; pre and post have the same step count in every pair. The 3D rungs are
   under-resolved for orders (R = 0.15, R/h = 4.8 to 11.7; the method gates ask R/h >= 10 at the
   first rung): their orders bound the change on these meshes, they are no convergence result.
4. **P1, the transport is unchanged: PASS for psi.** psi is byte-identical at every written time on
   every rank in all 27 pairs, and every column of `gradPsiError.csv` is identical at every step.
   The read-out also listed `L_INF_E_PSI` as a psi column. That was wrong: the column zeroes the psi
   error in the cells where alpha is 0 or 1 (`advectionErrors.H` L21-L40), so it depends on alpha.
   It changes in 6 of the 13 pairs of the first four rungs. L_inf is never reported.
5. **P2, the fix acts: yes, except in the published polyhedral configuration.** The alpha columns
   differ at 58 of 154 to 845 of 884 steps (2Dvortex N = 32 to 256), 334 of 375 to 684 of 704
   (3Dshear hex) and 427 of 968 to 1192 of 1730 (3Dshear poly, production). In the published
   polyhedral configuration they are identical at every step (0 of 790, 1008, 1317); I have not
   found why. At T, the cells whose alpha differs lie within one cell of the exact interface on hex
   (2D N = 128: 5 cells at |psi0| = 0.61 to 0.69 h; 3D N = 32: 4 cells at 0.62 to 0.88 h), and 29 h
   away from it in the production polyhedral arm: a false zero set of the far-field defect (item 8).
6. **The size, per step, on the production ladders (CFL 0.5 in 2D, 0.3 in 3D).** The shape error
   moves little: the median relative change per step is at most 0.01 %, the maximum 1.7 % (2D) and
   0.19 % (3D hex). The volume error moves much more, and in
   2D the effect grows with N: the median relative change per step is 0.52 / 1.82 / 4.51 / 6.22 % at
   N = 32 / 64 / 128 / 256 (3D hex 0.27 / 0.19 / 0.10 %; poly production 0.00 %). Whether a read-out
   instant is hit depends on whether a cell enters the band in the last step before it.
   DERIVED: near T/2 the velocity factor cos(pi t/T) is near zero, so few cells enter the band
   there, and the T/2 read-out is protected; the T read-out is not.
7. **P3, the size at the read-out instants, and the decision.** Pre-registered threshold: an order
   change above 0.1, or a change of a finest-rung error above 5 %, means the curated table must be
   regenerated.
   - The production ladders: 2Dvortex E_GEOM at T -1.66 % at N = 128, unchanged elsewhere;
     E_VOL_ALPHA_REL at T/2 unchanged at every N, at T +4.80 % at N = 128 (2.233e-04 to 2.341e-04);
     consecutive-rung orders change by at most 0.068. 3Dshear hex: every change at most 0.35 %,
     orders by at most 0.011. Both poly configurations: unchanged to the printed digits.
   - **The published 2D table (`uncachedConv2Dvortex_errors.csv`): the threshold is MET.** The
     pre-fix runs reproduce the published numbers (fitted orders within 0.008, `volumeError` within
     0.8 %, `shapeError` within 1 % at N = 32). Fitted orders as in `make_convergence_table.py`:
     | CFL | | shapeOrder | volumeOrder | volumeHalfOrder |
     |---|---|---|---|---|
     | 0.5 | published | 2.843 | 3.303 | 1.766 |
     | 0.5 | pre / post | 2.839 / 2.841 | 3.299 / 3.294 | 1.763 / 1.763 |
     | 1.0 | published | 2.378 | 3.542 | 1.819 |
     | 1.0 | pre / post | 2.374 / **2.465** | 3.540 / **3.193** | 1.811 / 1.814 |
     At CFL 1.0 the shape error at T falls by 10.5, 14.8, 23.3, 11.0 and 15.5 % at N = 64, 90, 128,
     181 and 256 (the stale band inflated it), and the volume error at T moves by -10.5 % to +511 %
     (N = 128: 5.368e-05 to 3.282e-04). At CFL 0.5 the finest-rung errors are unchanged and the
     fitted orders move by at most 0.005. DERIVED: at CFL 1 the interface crosses up to one cell per
     step, so a cell that enters the band is more often cut by the interface.
   So the CFL 1.0 row of the SL article's 2D convergence table is RETRACTED as published (shape
   order 2.378, volume order 3.542); the measured values with the fixed solver are 2.465 and 3.193
   (laptop, v2606). The table is not regenerated yet: author decision (it belongs to the SL article
   of the SL session). 19 curated tables carry rows of this solver; 8 of them have arms at CFL 0.8
   or 1.0 (`uncachedConv2Dvortex`, `npslConv2Dvortex`, `nslConv2Dvortex`, `sdCompare2D`,
   `linearConv2Dvortex`, `linearConv2DvortexClip`, `linearConv3Dshear`, `kinematicTranslation2D`);
   none of them is re-measured.
8. **Two observations, not caused by the fix (pre and post agree).** (a) The production
   configuration fails on the polyhedral 3D shear rung: `E_VOL_ALPHA_REL` at T is 7.6, 11.6 and 18.7
   and grows with refinement. This agrees with the record (`value_bound_advection_3DshearPoly.csv`,
   2026-09-10: the `none` arm DIVERGED at step 186, 38.3) and with item T2 of the SL hand-over: the
   published polyhedral numbers need `SL_CLIP true`. (b) Some volume errors on these ladders are not
   monotone in h (2Dvortex at T/2: 5.21e-03 at N = 64, 9.49e-03 at N = 128; 3Dshear hex at T:
   2.77e-03 at N = 48, 3.31e-03 at N = 64). Recorded only.
9. **P4, the pair of 11.22 (`cellCentred`): now identical.** With the fix, the kinematic SL solver
   equals `leiaLevelSetFoam` `semiLagrangian` in every column except `L_INF_E_PSI` (the sign-test
   defect of the Eulerian writer, still open), and the final psi and alpha files are byte-identical:
   2Dvortex N = 32 and 3Dshear hex N = 24, two phase indicators each.
10. **CI.** `.github/scripts/ci-build-and-smoke.sh` on the fixed tree passes. The smoke numbers at T
    changed: `E_GEOM_ALPHA_REL` 1.6090e-03 to 1.5892e-03, `E_VOL_ALPHA_REL` 5.7984e-04 to
    5.6281e-04 (2Dtranslation N = 128, serial).
11. **Open.** (a) Regenerate the curated tables of item 7, the 2D ones on the laptop and the 3D ones
    on Lichtenberg, and correct the article and deck text that quotes them: author decision, and
    the SL article belongs to the SL session. (b) The `L_INF_E_PSI` sign test in `leiaLevelSetFoam`.
    (c) A shared library function for the interface step of each kinematic and flow solver pair,
    so that the two cannot drift again (a refactor with a bit-identity gate).

### 11.24 `L_INF_E_PSI`: the sign test fixed in the shared error writer; one writer for four solvers (2026-10-01)

The author's instruction of 2026-10-01: fix the `L_INF_E_PSI` defect of 11.22 item 5.4 first, then the
Helmholtz projection of the prescribed flux on polyhedral meshes (11.25). Laptop, OpenFOAM-v2606, np 4.

1. **The defect, wider than 11.22 said.** `applications/solvers/leiaLevelSetFoam/advectionErrors.H`
   tested `sign(psi == sign(psi0))`: the comparison is evaluated first and `sign(0) = 1`, so the
   guard was always true and the psi error was zeroed in every bulk cell, also where the sign had
   switched. The file serves THREE solvers: `leiaLevelSetFoam`, and both two-phase solvers
   (`leiaLevelSetTwoPhaseFoam/advectionErrors.H` is a git symlink to it, and
   `leiaSemiLagrangianLevelSetTwoPhaseFoam` includes that directory). 11.22 named only
   `leiaLevelSetFoam`; that was incomplete. The kinematic SL solver had its own copy, fixed on
   2026-08-27 (84906ee4); the two copies differed only in this line and in comments.
2. **The fix (60d3558e).** The test is `sign(psi) == sign(psi0)`, and the kinematic SL solver's copy
   is now a symlink to the same file: four solvers compile one writer, so the copies cannot drift
   again. The comments that cite line numbers of the file are updated (+8 lines).
3. **The gate**, pre-registered in the scratch config headers (`linfGate*.yaml`). Before = 44dff788,
   after = 60d3558e, both built; one prepared, decomposed case per arm, two identical copies, np 4.
   Arms: `leiaLevelSetFoam` 2Dvortex N = 32, T = 0.5 (`noRedistancing`, `PDE`) and 3Dshear N = 24,
   T = 0.75; `leiaSemiLagrangeLevelSetFoam` 2Dvortex N = 32 and 3Dshear N = 24;
   `leiaLevelSetTwoPhaseFoam` stationaryDroplet2D N = 32, 50 steps;
   `leiaSemiLagrangianLevelSetTwoPhaseFoam` translatingDroplet2D N = 32, 100 steps, and a 500-step
   arm added after the first result (its read-out written before its run). All COMPLETED.
   - P1 PASS: every column of every CSV is identical at every step except `L_INF_E_PSI`, and the
     final fields are byte-identical (the kinematic arms at T; the 500-step droplet at its write
     time 0.02 s, 72 files; the short two-phase arms write no time after 0).
   - P2: `L_INF_E_PSI` is never lower after the fix. It is higher at 14 and 17 of 75 steps (2D,
     the two redistancer arms), 28 of 86 (3D) and 145 of 501 (the 500-step droplet). The 100-step
     droplet did not change: it moved 2.9e-04 m, less than one cell (h = 3.1e-04 m), so no bulk
     cell switched sign. My prediction of a rise there was wrong for that horizon. The stationary
     droplet did not change either.
   - P3 PASS: the kinematic SL solver is identical in every column.
   - P4 PASS: the `cellCentred` pair of 11.22 (`leiaSemiLagrangeLevelSetFoam` against
     `leiaLevelSetFoam` `semiLagrangian`) is now identical in every column, `L_INF_E_PSI` included:
     2Dvortex N = 32 and 3Dshear N = 24, two phase indicators each.
4. **Reach.** No script reads `L_INF_E_PSI`, and L_inf is never reported: the raw CSVs of the three
   solvers carry the zeroed column, and no curated number changes. 11.23 item 11(b) is done.

### 11.25 The prescribed flux on polyhedral meshes: Helmholtz projection; two defects of `correctFlux` fixed (2026-10-01 to 02)

The author's instruction of 2026-10-01: on polyhedral meshes the face flux U(x_f) & S_f has a large
divergence, and the SL `projectedFlux` trace reconstructs its cell velocity from that flux, so the
flux must be projected to divergence-free with a Helmholtz projection, on polyhedral meshes only.
The same day the author stopped the large laptop runs (the RAM was full); the transport gate moved
to Lichtenberg (`/work/scratch/tm83tomy/leia-fluxproj`, branch `feature/flux-projection`).

1. **The divergence (G0, MEASURED).** A new log line at every start (`fluxDivergenceReport`): on the
   cfMesh 3D shear meshes the prescribed flux has max|div(phi)| = 2.3 to 4.0 1/s (the velocity
   gradient scale is about 2 pi), mean |div| 0.0016 to 0.019 1/s (falling about as h^1.3), and up to
   6 % of a cell's face flux uncancelled. The maximum does not fall with refinement: 3.97 / 3.98 /
   3.99 / 4.00 1/s at 105,158 to 4,832,366 cells. On uniform hex meshes it is round-off (1.8e-14 to
   2.7e-13 1/s): for this field the three face differences of a hex cell are 2, -1 and -1 times
   sin(2 pi x) sin(2 pi y) sin(2 pi z) sin(pi h), and they cancel exactly.
2. **Two defects of the existing `correctFlux`, fixed.**
   (a) The pure-Neumann problem was pinned with `setReference(0, 0)` on every rank: N ranks solved a
   problem with N pinned cells, so the projected flux kept a divergence at N - 1 cells and depended
   on the decomposition. Now the master rank alone pins its cell 0 (the serial choice in serial).
   (b) The projection cannot change a boundary flux (zeroGradient p), so a nonzero net boundary flux
   makes the Neumann problem incompatible, and the pinned cell absorbed all of it. The 3D shear top
   and bottom patches carry 0.136 m3/s each, but on cfMesh meshes their face-centre sums differ by
   -4.8e-05 to -2.8e-07 m3/s (on hex they cancel to 7e-49). After the projection the pinned cell kept
   |div| = 5 to 56 1/s, and the mean |div| equalled imbalance / volume to four digits. Now the
   outflow of the non-coupled patches is scaled first so that the net boundary flux vanishes, as
   `adjustPhi` does (factor 1.00002 to 1.00035 on the laptop meshes).
   With both fixes the projected flux has max|div| <= 2.8e-09 1/s on every mesh, laptop and cluster,
   and serial against np 4 agrees to 1.0e-15 m3/s (2.3e-12 of the largest face flux, the 0.03 mesh).
   The only study that ran the old code, `benchVortexSLimprovedPerturbed` (`-fluxCorrection` on a
   perturbed mesh, np 4), carried defect (a); it feeds no curated table.
3. **The change (9ccc9783, cfb1a58f).** `velocityModel.fluxProjection none | helmholtz` (default
   `none`): `setVolumetricFlux` reports the divergence and, with `helmholtz`, projects the flux once
   at the start; the cos(pi t/tau) scaling keeps it divergence-free. Token `FLUX_PROJECTION`: `none`
   in `cases/default.parameter`, `helmholtz` in the poly layer of 3Dshear, 3Ddeformation, 3Drotation
   and 3Dtranslation. Only `leiaSemiLagrangeLevelSetFoam` runs these cases on polyhedra (13
   configs); the two-phase cases and `leiaTestMeanCurvature` do not use the velocity model.
4. **G1, hex inert: PASS.** Fresh hex cases rendered with `fluxProjection none`, the old build
   (2b642398) against the new one, np 4: every CSV column and every field byte-identical (SL kinematic
   3Dshear N = 24 and 2Dvortex N = 32, `leiaLevelSetFoam` 3Dshear N = 24).
5. **G2, transport.** Pre-registered in a laptop file before the laptop runs and in the headers of
   `config/gates/fluxProjectionGate3DshearPoly{,Clip}.yaml` before the cluster runs; `none` against
   `helmholtz` on identical copies of each prepared mesh (`workflow/scripts/flux_projection_gate.sh`),
   trace `projectedFlux`, table by `workflow/scripts/flux_projection_gate_table.py`.
   - Laptop, before the stop (the finest rungs, R/h 9 to 12): published configuration, shape at T
     -0.3 / +0.2 %, volume at T +12.1 / -1.1 %, volume at T/2 and band gradient unchanged. The laptop
     prediction (a lower volume error at T at both rungs) was falsified there. Four smaller pairs were
     stopped: no result.
   - Lichtenberg, 14 runs, all COMPLETED at T = 3, np 16, wall/CPU = 1.0. Published configuration
     (`config/uncachedConv3DshearPoly.yaml`: `SL_CLIP true`, face stencil, CFL 0.5), 105,158 /
     347,073 / 1,272,989 / 4,832,366 cells (R/h 7 to 25):
     | quantity | none | helmholtz | change |
     |---|---|---|---|
     | shape error at T | 3.02e-02 / 1.08e-02 / 2.98e-03 / 8.11e-04 | 3.03e-02 / 1.08e-02 / 2.97e-03 / 8.20e-04 | +0.1 / +0.3 / -0.5 / +1.1 % |
     | its orders | 2.59 / 2.97 / 2.93 | 2.59 / 2.98 / 2.89 | |
     | volume error at T/2 | 1.03e-01 / 2.51e-02 / 3.18e-03 / 4.65e-03 | the same to four digits | 0.0 % |
     | volume error at T | 2.14e-03 / 1.36e-03 / 1.92e-04 / 3.28e-05 | 2.08e-03 / 1.27e-03 / 1.87e-04 / 7.21e-06 | -2.4 / -6.7 / -2.4 / -78.0 % |
     | band gradient error at T/2 | 2.29 / 2.45 / 2.61 / 2.64 | the same to three digits | 0.0 % |
     Q1 (a lower volume error at T at the two finest rungs and a higher volume order) passes as
     written. But the signed volume error at T changes sign across the rungs (-, +, +, -; the same
     sign in both arms at each rung): its consecutive orders are no convergence rate, and the -78 %
     at the finest rung is an absolute shift of 2.6e-05 toward zero, against a volume error of
     4.65e-03 at T/2. Q2 (shape and band gradient within 5 %) passes.
   - Production configuration (`SL_CLIP false`), 49,910 / 347,073 / 2,389,233 cells: fails with and
     without the projection (volume error at T 7.6 / 20.1 / 25.8, band gradient at T/2 up to 6e+24);
     the projection moves the failed metrics by +0.1 to +9.4 %. No rescue, as pre-registered.
6. **Reading.** The projection removes a real defect of the prescribed flux, one that does not shrink
   with refinement, for one Poisson solve at the start (217 to 912 PCG iterations). On the 3D shear it
   does not move the shape error, the T/2 volume error or the band gradient error up to 4.8M cells,
   and it shifts the T volume residual toward zero. It does not cure the far-field failure of
   `SL_CLIP false` on polyhedra, which is attributed to the fit amplification. Adopted on polyhedral
   meshes on the author's instruction, because no metric degrades by more than 1.1 %: METHOD 8.1 row
   `FLUX_PROJECTION`.
7. **Observations, the same in both arms.** The T/2 volume error of the published configuration is
   not monotone (3.18e-03 at 1.27M cells, 4.65e-03 at 4.83M cells), and the T volume error changes
   sign across the rungs.
8. **Open.** 3Ddeformation on polyhedra (3 configs) is not measured with the projection. Raw data:
   `/work/scratch/tm83tomy/leia-fluxproj/studies/fluxProjectionGate3DshearPoly{,Clip}` on Lichtenberg
   (job ids in that worktree's `.my_jobs`).

### 11.26 The combined source F = a + lambda (1 - q): the centred q fails at zero velocity, the one-sided q passes, the kinematic gate fails on the shape order (2026-10-13)

The author's direction of 2026-10-13: the SL work waits until the error amplification of the
quadratic reconstruction is understood (task T5, sent to the SL session), and this session pushes
the combined source of D. Bothe and K. Soga, F = a + lambda (1 - q) with a = n.D.n, and builds the
knowledge base into the shared memory of the agents (cb4026eb). Everything below ran on the laptop
(2D, serial or np <= 8, OpenFOAM-v2606, development cb4026eb plus this commit). The raw studies are
in `~/OpenFOAM/data/2026-10-13-combined-source/` (5.5 GB): `e1`, `e21`, `e21-np4`, `methodGate2D`,
`probes`. Every number in this section is MEASURED unless it is marked.

1. **Gate E1: the source step with the centred q at zero velocity.** `config/gates/sourceZeroFlow2D.yaml`
   quotes the pre-registration of 2026-09-28; driver `workflow/scripts/source_zero_flow_gate.sh`,
   diagnostic `workflow/scripts/source_checkerboard_diag.py`. N = 100, u = 0, linearQ, mu in
   {27, 270, 2700} 1/s at mu dt = 0.01, band 3 and 1000 cells, psi0 = d and 1.5 d, to mu t = 40.
   - E1.1 FALSIFIED as written: no growth at e^(mu t). The sawtooth amplitude (D2(D2 psi)/64 in
     |d| <= 3h) rises from 5.2e-8 to 2e-5 by mu t = 4, stays there to mu t of about 16, and then
     grows at 0.067 mu (1.87e-4 at mu t = 40). The interface cells flatten later: at mu t = 80 the
     median psi/d of the interface cells is 0.33 (OpenFOAM, the control arm of E2.1) and 0.18 (the
     numpy copy of item 2; the two agree to 2.6e-8 up to mu t = 40 and separate in the unstable
     regime).
   - A design flaw of E1, mine: dt = 1e-2/mu makes the three mu the same run in step space, so the
     rates 1:10:100 hold by construction (0.067 mu at all three). The numpy copy answers the
     dt question instead (item 2); the OpenFOAM run E1b was not needed.
   - E1.2 (psi0 = 1.5 d) PARTLY confirmed: the zero crossings move by O(0.5 h) at u = 0 (up to
     0.91 h at mu t = 40). The mechanism "one sublattice to zero within 5/mu" is FALSIFIED: q is
     restored first (band mean 1.499 to 0.993), and both sublattices flatten later (median psi/d
     0.38 at mu t = 40).
   - E1.3 (band 1000) FALSIFIED ("B disappears, A remains"): the source on the whole domain is
     worse (q band mean 4.5 and a displacement of 1.6 h at mu t = 40).
2. **The numpy copy of the source step** (`workflow/scripts/source_step_replica.py`, a research
   instrument). At u = 0 the SL step is the identity (the quadratic fit is anchored at the cell
   value and evaluated at the cell centre). The copy reproduces E1 to 2.6e-8 after 4000 steps
   (`source_step_replica.py validate`). Its tables (`source_step_replica.py table`):
   - The damage does not depend on mu dt: 0.068 mu at mu dt = 0.001 and 0.067 mu at 0.01
     (band 3, N = 100).
   - A wider band is worse: band 12 flattens the interface cells (median psi/d 0.0000) by
     mu t = 40.
   - A seeded mode 1e-6 d (-1)^(i+j) does not grow at e^(mu t).
   - THE MECHANISM (DERIVED, consistent with the three lines above). For a sawtooth with a smooth
     envelope, delta_c = (-1)^(i+j) A, the linearised centred step is A_t = mu d n.grad A: the
     envelope moves TOWARD the zero set with speed mu |d|, while smooth errors move away from it.
     This is the reversed group velocity of the sawtooth mode under a centred difference. The
     "eigenmode at rate mu", (-1)^(i+j) d, is the unbounded envelope arriving from larger |d|; a
     band cuts it off. RETRACTED: the growth law of the technical report
     (`docs/knowledge-base/retractions/centred-q-eigenmode-growth-rate.md`; a retraction paragraph
     in the report's summary and at sec:eigenmode). Consequence: the coupled rates near mu of HL1q
     (290 and 320 to 350 1/s against 270) are not explained by the source's own map; their cause
     is OPEN again (E1.4 decides the scaling with mu).
   - The q estimators, psi0 = d, band 3, mu t = 80, N = 50 / 100 / 200 (the maximum zero-crossing
     shift in h; the order of rms(psi - d)): centred 0.93 / 0.74 / 0.66, destroyed; the first-order
     one-sided q (Godunov, or least squares over the upwind face neighbours) 0.70 / 0.29 / 0.39,
     stable but first order; the same with the interface cells anchored 0 / 0 / 0, order 1.9 and
     2.0, but a wrong interface gradient stays (psi0 = 1.5 d keeps psi/d = 1.5 there); the cell's
     own quadratic fit 0.93 / 0.68 / 0.84, as centred; the single most upwind neighbour's fit
     0.22 / 0.058 / 0.20, no convergence; an upwind quadratic over the 5x5 ring 0.16 / 0.037 /
     0.0077, order 3.1 and 3.3, not compact; the upwind-weighted mean of the upwind face
     neighbours' fits 0.034 / 0.0043 / 0.0006, order 3.7 and 3.6. A smooth band taper with the
     centred q delays the damage and does not remove it.
3. **The change.** `slGradientControlSource`: `qScheme centred | upwindFit` (token `GC_Q_SCHEME`,
   default `centred`). `upwindFit`, per cell, two passes over face neighbours: (1) the SL fit is
   updated on the current psi, and its gradient g_u and Hessian H_u at every cell centre are
   exchanged across processor patches; (2) g_c = sum_u w_u (g_u + H_u (x_c - x_u)) / sum_u w_u over
   the face neighbours u upwind of c (closer to the zero set or across it),
   w_u = sign(psi_c) (psi_c - psi_u) > 0; q = |g_c|, n = g_c/q; F = 0 in a cell without an upwind
   neighbour. `quadraticWeightedLeastSquaresReconstruction` gets `fitDerivatives` (the uncached
   fit had it). `anchorInterface false | true` (token `GC_ANCHOR_INTERFACE`, default `false`) is a
   research probe: F = 0 in every cell with a face neighbour of the opposite sign. Both tokens are
   method tokens of `methodGate2D` and `methodGate3D`. Inertness: the default path re-ran E1 case
   00000_s1 byte-identically over 4001 steps (the CSV and psi), and the rendered `qScheme centred`
   path over 4000 steps (E2.1, P1); the null arm of the anchor probe (F = 0) is byte-identical to
   the baseline in 12 of 12 cases.
4. **Gate E2.1 PASS** (`config/gates/sourceZeroFlowUpwind2D.yaml`, pre-registered from the numpy
   copy before the run). `upwindFit` at u = 0, mu t = 80:

   | psi0 = d | N = 50 | N = 100 | N = 200 |
   |---|---|---|---|
   | zero-crossing shift max / h (copy) | 0.0341 (0.034) | 0.0043 (0.0043) | 0.0006 (0.0006) |
   | zero-crossing shift RMS (L2) / h | 0.01565 | 0.002104 | 0.000299 |
   | rms(psi - d)/h in abs(d) < 3h | 1.478e-2 | 2.271e-3 | 3.790e-4 |
   | sawtooth growth from mu t = 40 to 80 (limit 2x) | 1.69x | 1.32x | 1.16x |

   Correction 2026-10-14: the max row is an L_inf quantity. It stays in the table because P3 was
   pre-registered on it, but the L2 row is the one to quote: its orders are 2.89 and 2.82
   (`source_checkerboard_diag.py`, the same edges, on the preserved data in
   `~/OpenFOAM/data/2026-10-13-combined-source/e21/`). The estimator ranking in item 2 uses the
   max of the numpy copy; the copy's L2 values are not recorded.
   The orders of rms(psi - d) are 3.70 and 3.58. From psi0 = 1.5 d the median psi/d at the
   interface is 0.9978 (N = 100) and 0.9993 (N = 200). The centred control flattens (median psi/d
   0.04 at N = 50, 0.33 at N = 100). 4 ranks against serial at N = 100: psi agrees to 1e-13 at all
   161 writes, the metric columns to 1e-17 absolute (the reduction order). The C++ estimator
   reproduces the copy to three and four digits.
5. **The kinematic arms of `methodGate2D`: CS1, CS0s and CS0r FAIL** (`config/candidates/CS1.yaml`,
   `CS0s.yaml`, `CS0r.yaml`, pre-registered before the run). CS1 = linearQ plus strain weight full
   with `upwindFit`, M_mu = 1 (lambda = 1 1/s in the shear arm, band 3); CS0s = the strain term
   alone; CS0r = the restoring term alone (HL1q without the extension, with the one-sided q). The
   baseline re-ran on the same binaries. All 36 kinematic cases COMPLETED; the seams pass (np 1 and
   8 against 4 to 1e-12). Verdicts by `workflow/scripts/make_gate_summary.py`:

   | shear arm (2Dvortex, reversed, N = 68 / 96 / 136) | gradient band error at T/2, ratio to the baseline at 136 | shape error at T, order (baseline 3.25) | volume error at T, N = 136 (baseline 2.2e-4) |
   |---|---|---|---|
   | CS1 | 0.137 | 0.88 | 3.7e-2 |
   | CS0s | 0.575 | 1.24 | 1.2e-2 |
   | CS0r | 0.302 | 0.26 | 3.3e-2 |

   The exact1D arm (u = alpha x, alpha = 1, T = 1; the band mean q at T; the baseline gives
   e^(-1) = 0.368, exact): CS1 1.106 / 0.913 / 0.667 / 0.514 and CS0s 1.116 / 0.923 / 0.676 / 0.534
   at N = 32 / 64 / 128 / 256 FALSIFY the pre-registered q = 1. CS0r gives 0.546 / 0.514 / 0.523 /
   0.461, and its closed form 1/(1 + T) = 0.5 holds. CS0r hit the gradient target (0.30), against
   its prediction to miss it.
6. **Probes of the shape loss** (each config in `config/gates/` with its read-out written before
   the run).
   - The band, exact1D with `SL_SOURCE_BAND_CELLS 1000`: the strain term keeps q = 1.000119 /
     1.000040 / 1.000010 / 1.000003 (N = 32 to 256) on the whole domain, against 0.534 with the
     3-cell band. In 1D the band is the cause. (With a uniform a the whole-domain source is a uniform
     rescaling of the baseline field, so the zero set is the baseline's.)
   - The shear arm with the whole-domain source: the gradient band error is 0.17 to 0.33 of the
     baseline, but the shape error at T at N = 136 is still 1.76e-2 (CS0s), 3.99e-2 (CS1) and
     2.84e-2 (CS0r): 32x to 73x the baseline.
   - The anchor probe (`sourceAnchorProbe2D`): A1 FALSIFIED. With the interface cells anchored the
     strain arm's shape error at N = 136 is 1.29e-2, 23x the baseline (the limit was 10x): the
     direct zero-crossing shift of the cell-wise factor is not the cause.
   - The time-step probe (`sourceDtProbe2D`): D2, a spatial error. The strain arm's shape error is
     1.76e-2 / 1.80e-2 / 3.00e-2 at CFL 0.5 / 0.25 / 0.125 (N = 136); the null arm's is 5.5e-4 /
     2.6e-4 / 1.1e-4.
   - The deformation probe (`sourceDeformationProbe2D`): H1 not confirmed. The ratio strain/null
     at N = 136 is 18.6 at T = 1, 32.1 at T = 2 and 15.3 at T = 3 (H1 needed 3x between T = 1 and
     T = 2, and a larger ratio at T = 3). Even at T = 1 the strain arm's shape error converges at
     order 0.69 (8.9e-3 to 5.5e-3), the null arm's at 1.7.
   - The direction probe (`sourceDirectionProbe2D`): P1 FALSIFIED. With n from the centred
     least-squares gradient (`GC_Q_SCHEME centred`; with law none the centred q has no restoring
     term) the shape error at N = 136 is 34.3x the baseline (1.88e-2): the upwind direction is not
     the cause.
   - The fit probe (`sourceFitProbe2D`): C1 FALSIFIED by its clip part. With `SL_CLIP true` the strain
     arm has 20.2x the clipped null arm's shape error at N = 136 (1.41e-2 against 6.99e-4): the
     unbounded quadratic fit is not the cause. Its linear-fit arms are VOID (the 2Dvortex template
     has no geometryFit entry; the source asked the linear fit for derivatives and stopped at step 1).
   - The interface at T, N = 136, from the zero crossings of psi(T) against psi(0) on the cell edges
     (serial cell order): the baseline's crossings move by 0.009 / 0.010 h rms (x / y edges),
     smoothly along the interface (lag-1 correlation 0.85 / 0.97), and 2 + 2 edges change their
     crossing; the strain arm's move by 0.25 / 0.22 h rms with lag-1 correlation 0.06 / 0.36, and 74
     and 94 edges change their crossing. The shape loss is a CORRUGATION of the interface, not a
     displacement (mean shift -0.02 h). The applied F on the interface cells at T has an rms of 1.52
     and a cell-scale part D2(D2 F)/64 of rms 0.33. (A first version of this analysis, reported in the
     chat, sorted the cells on y rounded to 12 digits and mixed the rows; its numbers are void.)
   - The strain-direction probe (`sourceStrainNormalProbe2D`, a probe key `strainNormal psi | fixedX`,
     token `GC_STRAIN_NORMAL`, default `psi`): T1 CONFIRMED. With n fixed to e_x the source is
     F = D_xx, smooth, of both signs and of the size of n.D.n, and independent of psi: its shape
     error at T is 4.42e-3 / 1.49e-3 / 6.51e-4 (orders 3.16, 2.37), 1.2x the baseline at N = 136, and
     its volume error 2.06e-4 (baseline 2.16e-4). With n from psi it is 32.1x, as before. A smooth
     multiplicative F does not corrugate the interface; the dependence of F on psi through
     n = grad psi/|grad psi| does.
7. **Assessment.** (a) The one-sided `upwindFit` q is the repair of the source's q; it is ready
   (E2.1, 4 ranks, seams). (b) A 3-cell band breaks the strain term even in 1D; the whole domain
   repairs 1D. (c) In 2D the strain term alone, on the whole domain, loses the shape order (0.7 to
   1.2) through a spatial error per step: the interface corrugates, and F carries a cell-scale part.
   Falsified as the cause: the direct crossing shift (anchor), the time step, the deformation, the
   upwind direction n, the unbounded quadratic fit (clip). The cause (MEASURED by T1): the
   dependence of a = n.D.n on psi through n = grad psi/|grad psi|; a smooth psi-independent F of the
   same size keeps the shape at 1.2x the baseline. The mechanism (DERIVED, consistent with T1 and the
   six falsifications): the linearisation of psi n.D.n contains a transport of perturbations ALONG
   the level sets with speed 2 psi (n.D.t); both q schemes are centred in that tangential direction
   (upwindFit is upwind only along the normal), the E1 disease turned by 90 degrees, and the
   low-dissipation SL step does not damp it (the Eulerian SDPLS source R, which converges
   kinematically, is integrated inside a dissipative FV transport). Next: a strain term whose
   direction does not feed back the cell-scale content of psi: a normal-constant a from the zero
   set (E2.4: n and a at the foot point of the SL fit), then the same kinematic arms. No coupled arm
   runs before a kinematic arm passes.
8. **Records.** STATUS 11.26 (this section); the knowledge base: the retraction note, the negative
   log (the centred q, the taper alone, the first-order one-sided q, the cell's own fit, the single
   neighbour's fit, the band-limited strain term, the combined source on the kinematic gate, the
   anchor), `concepts/gradient-control-next-experiments` (the outcomes), `hubs/gradient-control`,
   `concepts/combined-source-note` (re-opened), `concepts/source-discretisation-defects`,
   `models/sl-source`, `sessions/current`. METHOD.md is not affected: `SL_SOURCE none` stays the
   default and nothing of this line is in production.

### 11.27 The static test of the Eulerian source terms: setup and the laptop smoke (2026-10-14)

The author's request of 2026-10-13/14, before the work returns to advection: test the level-set
source terms on their own. Only the Eulerian sources of `leiaLevelSetFoam` that the code has, those
of D. Bothe and K. Soga included; zero velocity, so the psi equation is `ddt(psi) == S(psi)` and a
run integrates the source alone in pseudo-time tau = t (every rate 1 1/s). A circle R = 0.25 with
the centre (0.5013, 0.4987) off the cell lattice, N = 64 to 512, eight initial fields with the exact
circle as zero set (the signed distance d, r^2 - R^2, its normalised form, the blends
d + eps d^2/(2R) with eps = (h/R)^2, h/R, 0.1, and d (1 + 0.1 cos(m theta)), m = 2, 4). The sources:
the seven gradient-control laws (linearQ = Soga's restoring term and the Bothe-Fricke-Soga
bounded-gradient equation; the Bothe-Maric-Soga dossier laws; Bothe's softWall with epsD 0.8, so
that its rate at u = 0 is 1 1/s), beta, and as null checks the strain sources R, Rdiv,
RdivStrictSp and the strain half of the combined source, which are identically zero at u = 0.
Source regions: the whole domain (MOLLIFIER none, the default) and a 3-layer band. tau = 80,
dt = 0.5 h. Plan and decisions: the plan of 2026-10-14; the read-out is in each header of
`config/staticSource/` (written before any run).

1. **The case and the fields** (ea7110fb). `cases/2DstaticCircle` (velocity (0 0 0),
   `adjustTimeStep no`, `deltaT #eval{ DT_COEFF/N_CELLS }`, writePrecision 17); psi0 by
   `setExprFields` from `system/initFields/<variant>`; the reference psiEnd = d and
   alphaEnd = alpha_DA(d) by `END_REFERENCE translate` at zero velocity. Three traps found and
   fixed before any study: (a) an `#include` inside the `expressions` list of setExprFieldsDict is
   expanded in the token stream and loses its `;`; (b) a list in the parent dictionary is not found
   by the expression driver, so the variant's list is copied into the entry with
   `initVariables $initVariables;`; (c) the base `config/config.yaml` sweeps PHASE_INDICATOR over
   two values, so every study pins it.
2. **The trial** (N = 64, tau = 2, linearQ in the band, serial): from r^2 - R^2 the band mean of
   |grad psi| is 0.733 at tau = 1 and 0.878 at tau = 2, against the logistic law of the zero set
   0.731 and 0.881; the Detrixhe-Aslam volume excess over that of d falls from 1.17e-3 to 6.3e-5.
3. **The laptop smoke** (`workflow/scripts/static_source_smoke.sh`; ea7110fb with clean library
   stamps; N = 64, tau = 2; stage A and B configs at np 4, Control, GcNone and GcBand also serial):
   296 cases, all COMPLETED. VOID 2026-10-14 (part 2): 60 of its 176 np-4 cases had psi solves
   without an iteration; the smoke did not check that.
   - check-init: 296 of 296 PASS (psi0 equals the analytic variant within 1e-14 in L1 and L2, the
     signs equal those of d, sdf equals psiEnd bit for bit, psiEnd and alphaEnd in every processor
     directory).
   - Null checks, 57 pairs, all bit-identical in both CSVs and in psi and alpha at every write:
     P0.3 (alpha of r^2 - R^2 equals alpha of its normalised form), P6.1 (beta equals linearQ),
     P7.1 (R, Rdiv, RdivStrictSp equal noSource), P8.1 (linearQ with strain weight full equals
     linearQ).
   - Seam, serial against np 4, the arms P9.1 judges (noSource and the band arms): psi agrees within
     2e-17 (L2), the gradient columns within 1.6e-12 (relative), the dimensionless volume columns
     within 2.5e-15 (absolute). P9.1 as written (1e-10 relative on every column) FAILS on the
     volume columns: they are differences of two nearly equal volumes, so their relative difference
     is the noise of near-zero numbers. The extremum columns (minima, maxima, L_INF_E_PSI) are not
     compared. The parallel path is correct.
   - The whole-domain arms (MOLLIFIER none; only reported): serial and np 4 differ by up to 5.2e-4
     in the volume columns and by 17 % in the gradient columns already at tau = 2, N = 64. The
     whole-domain sources amplify round-off far from the interface (the circle centre, the walls),
     so their numbers on the cluster belong to np 4 and are not decomposition-independent.
     CORRECTED 2026-10-14 (part 2, item 8): I was wrong to say this of every whole-domain source.
     Per law, with the fix and without it: linearQ, linearZ, saturatedLinearZ and twoThirdsZReg
     agree between serial and np 4 to round-off (volume columns 2.3e-15 absolute, gradient columns
     9e-13 relative); softWall differs by 7.5e-4 and 20 %, cubicQ by 4.6e-4 relative in the gradient
     columns, cubicZ by 8e-11. The decomposition dependence belongs to softWall, and less to cubicQ.
   - Nothing was written under docs/.
4. **The pace** (laptop, np 4): 7.8e-3 s per step at N = 128 (a full run, 160 N steps, 2.7 min),
   2.2e-2 to 2.9e-2 s per step at N = 256 (15 to 20 min); N = 512 about 2 h by extrapolation.
   solve_runtime: 30 min (null checks), 90 min (stage B), 480 min (Control and stage C).
5. **Next.** A Lichtenberg worktree at the commit of this section, the build, the drivers of stage A
   and B, stage C after stage A passes; then the metrics on the cluster and the results (part 2).

#### 11.27, part 2: the first cluster run is VOID; the psi solver did nothing below its tolerance (2026-10-14)

1. **What ran.** The worktree `/work/scratch/tm83tomy/leia-static` at 010b553a, built by the CI
   script (stamp `shared-method-config-2026-09-01-330-g010b553a`, `CI: PASS`). Stage A (Control,
   NullR, NullStrain; drivers 55435601/02/03) and stage B (GcNone, GcBand, Beta; 55435604/05/06):
   496 cases, all COMPLETED. The NullR case 00017 (RdivStrictSp, blendH1, N = 128) reached the
   30-minute limit on a slow node (0.168 s per step against a median of 7.7e-3) and was re-run by
   driver 55439898. The stage A null check (job 55440912) gave 114 bit-identical pairs. Stage C (the
   N = 512 rungs; drivers 55440959/60) started at 20:02.
2. **How the defect was found.** The first metrics job (55441345, metrics commit 4025143f) gave for
   linearQ in the band on d the zero-crossing shift against tau = 0 (shift2) at tau = 80: 0.44 h at
   N = 64, 0.30 h at N = 128, and exactly 0 at N = 256. At N = 256, psi at tau = 80 was
   bit-identical to psi0: the source had done nothing in 40960 steps.
3. **The mechanism.** At u = 0 the psi equation of `leiaLevelSetFoam` is
   `ddt(psi) == Sp(F, psi)`, so the matrix is diagonal. OpenFOAM normalises the solver residual by
   sum(|A psi - A psibar| + |b - A psibar|), here of the size of the whole field divided by dt. A
   source that acts only in a band, or that is of order h^2 on a signed distance, gives an initial
   residual below `tolerance 1e-10`, and PBiCGStab returns psi unchanged ("No Iterations 0"). This is
   the cancellation rule of CLAUDE.md seen from the other side: below the tolerance the solver does
   not under-converge, it does nothing.
4. **The size**, from the solver-performance lines of all logs (the count is now the command
   `static_source_metrics.py iterations`). Of the 416 cases with a nonzero source (gradient control
   and beta), 415 have psi solves without an iteration: 19.8 of 29.0 million (68 %; median per case
   0.70; band arms 0.59 / 0.67 / 0.74 and whole-domain arms 0.77 / 0.80 / 0.82 at N = 64 / 128 / 256).
   39 cases never changed psi: every cubicQ, cubicZ and softWall band case on d and on the h^2 blend
   at every rung (G'(1) = 0 makes F tiny near q = 1), and linearQ, linearZ, saturatedLinearZ and
   beta in the band on d and on the h^2 blend at N = 256. P4.1 (the flat laws keep the zero set on
   d) would have passed for the wrong reason, and the band arm of linearQ would have "converged".
5. **Consequences.** Under the rule "A wrong setup voids its data", every number of the static
   source studies at 010b553a is void, the null checks included. On Lichtenberg the directory is now
   `studies/staticSource_VOID_psiSolverDeadZone_2026-10-14` (with `VOID_README.txt` and
   `psi_zero_iteration_counts.txt`); stage C was cancelled at 20:28 with its 112 running jobs and
   both drivers, by id from the ledger. The laptop smoke of part 1 is void as well (item 3 of
   part 1). Retraction note: `docs/knowledge-base/retractions/static-source-solver-dead-zone.md`.
6. **The fix** (edb1d5bb). The psi solver of `cases/2DstaticCircle` gets `minIter`, token
   `PSI_MIN_ITER`, 1 in `cases/2DstaticCircle.parameter`. One PBiCGStab iteration with DILU solves a
   diagonal system to round-off. With F = 0 the residual is exactly zero and PBiCGStab stops at its
   singularity test before any update, so the null arms keep psi. The command `iterations` writes
   `staticSource_iterations.csv`, and `analyse` adds the row S0 (F != 0: no psi solve without an
   iteration; F = 0: no iteration at all). The smoke script runs the case that froze (linearQ, band,
   d, N = 256, tau = 1, np 4). Also: `analyse` reads its own tables without the stopped-run rule of
   `read_csv` (it dropped a last row with an empty field), and the null studies get 60 minutes.
7. **The gate**, pre-registered in the message of edb1d5bb, on the laptop with the binaries of the
   void smoke (no C++ change since ea7110fb), 301 cases:
   - G1 PASS. The dead-zone case: 1536 psi solves, none without an iteration; psi at tau = 1
     differs from psi0 (L2 of the change 3.5e-8).
   - G2 PASS. 301 of 301 COMPLETED; check-init 301/301; S0 301/301; null 57/57 bit-identical
     (P0.3, P6.1, P7.1, P8.1); `analyse` end to end; nothing written under docs/.
   - G3 FAIL as pre-registered. The prediction "every case whose psi solves all iterated in the void
     smoke is bit-identical to it" is false: 149 of those 190 cases differ (the 41 identical ones
     are the 40 cases with F = 0 and one band case, linearZ on the normalised r^2 - R^2, serial);
     the 110 cases with zero-iteration solves differ, as predicted. My model of the solver was wrong: PBiCGStab tests minIter also at its early exit after
     the first half-step (`PBiCGStab.C` line 223 of v2606), so with minIter 1 every solve does the
     full BiCGStab step, which adds a correction of round-off size. Measured size, L2 of
     psi_new - psi_void over L2 of psi at tau = 2: at most 4.3e-11 (median about 1e-15) in every arm
     except softWall on the whole domain, where it is 0.27 (median) to 0.59 (max). That arm turns
     round-off into an O(1) change within tau = 2; see item 8.
   - G4 as in part 1. For noSource and the band arms, serial against np 4: psi within 2.6e-17 (L2),
     the gradient columns pass the comparator, the dimensionless volume columns differ by at most
     2.3e-15 (absolute), which the comparator's relative test calls FAIL on numbers of size 1e-6,
     as in part 1. So the literal P9.1 still fails on the volume columns, at round-off.
   - The pace is unchanged: 2.34e-2 against 2.15e-2 s per step (linearQ, band, N = 256) and 2.93e-2
     against 2.93e-2 (softWall).
8. **The whole-domain seam, per law** (correction of part 1, item 3): serial against np 4 at
   N = 64, tau = 2, the same in the void and the new smoke: linearQ, linearZ, saturatedLinearZ and
   twoThirdsZReg agree to round-off (volume 2.3e-15 absolute, gradient 9e-13 relative); softWall
   differs by 7.5e-4 in the volume columns and 20 % in the gradient columns; cubicQ by 4.6e-4 in the
   gradient columns; cubicZ by 8e-11. The dead zone did not cause this. softWall on the whole domain
   amplifies round-off to O(1) (item 7, G3), so its cluster numbers belong to np 4 only.
9. **Next.** A fresh worktree `/work/scratch/tm83tomy/leia-static2` at the commit of this part, a
   fresh build, the drivers of stage A and B, stage C after stage A passes; the metrics from
   `leia-static-m` with `check-init`, `iterations`, `null` and `analyse`; S0 must PASS before any
   result is read.

#### 11.27, part 3: the results of the re-run (2026-10-29)

1. **What ran.** Worktree `/work/scratch/tm83tomy/leia-static2` at 3727b9e9 (`PSI_MIN_ITER 1`; build
   55441730, `CI: PASS`, stamp `shared-method-config-2026-09-01-338-g3727b9e9`). Drivers: stage A
   55441743 to 55441745, stage B 55441746 to 55441748, stage C 55446048 and 55446049 (ended
   2026-10-15, rc 0). 608 cases, all COMPLETED. Metrics job 55753419 from `leia-static-m` at
   21e8367d: check-init 608/608, S0 608/608 (no psi solve skipped a nonzero residual; 9 cases with a
   source below the round-off of the diagonal: softWall in the band on d and the h^2 blend at
   N = 256 and 512 (and the h/R blend at 512), the cubic laws on the same two starts at N = 512),
   132 null pairs bit-identical. Curated: `docs/gradient-controlled-level-set/gcls-level-set-article/
   data/tables/staticSource_*.csv`, archive `data/archive/shared-method-config-2026-09-01-338-g3727b9e9/
   staticSource/` (SHA-256 manifest). Report: `docs/gradient-controlled-level-set/
   gcls-static-source-report/staticSourceReport.tex` (tables by `workflow/scripts/
   static_source_report_tables.py`).
2. **Representation (no source, N = 64 to 512).** The Detrixhe-Aslam volume of d is below the
   circle area by 1.27e-3 (N = 64) to 1.92e-5 (N = 512), order 2.01; the L1 shape error equals that
   volume error to every digit (the DA fraction is below the exact one in every cut cell).
   (r^2 - R^2)/(2R) doubles the volume error; the difference from d is -1.17e-3 to -1.95e-5,
   order 1.97. A blend shifts it by eps times that (P1.2: ratio 0.999 to 1.000). So restoring d
   changes the measured volume by O(h^2) with the zero set in place.
3. **One mechanism: growth at G(0).** In every arm that reaches a growth phase, the band gradient
   error grows at the law's G(0) (`staticSource_growth.csv`): linearQ and beta 0.98 to 1.00 (band)
   against 1; linearZ 0.46 to 0.50 against 0.5; saturatedLinearZ 0.331 to 0.337 against 1/3;
   twoThirdsZReg 0.59 to 0.62 against 0.63; cubicZ 0.12 against 0.125; softWall 1.00 to 1.02
   against 1; on the whole domain the same within 0.81 to 1.07 (linearQ) and 0.89 to 1.04 (cubicQ).
   At a grid-scale extremum of psi the centred gradient vanishes (q = 0); on a staircase it is 1 and
   the source sees nothing to correct (the radial field of linearQ from the normalised algebraic
   start, N = 128: equal pairs 2.08 h / 2.02 h at tau = 10, the interface cell at -0.0001 h at
   tau = 20).
4. **From d, in the band:** a slow drift (the error doubles every 8 to 9 time units) before the
   growth. The zero crossings move 0.46, 0.30, 0.080 and 0.032 h at N = 64 to 512 by tau = 80, order
   2.35 in length (linearQ; linearZ and saturatedLinearZ the same). **P4.2 FAILS as written**
   (shift2(80) >= 0.05 h on every rung): 0.032 h at N = 512; its falsification line (< 0.02 h at
   N = 512 with order >= 1.8) is not met either. I was wrong that the damage from d persists under
   refinement: the slow drift converges.
5. **From the other starts:** the growth at G(0) arrives by tau = 10 to 80 (r^2 - R^2: tau = 10 on
   every rung), the earlier the farther the start is from d. No law brings psi closer to d from the
   blends or the normalised algebraic field (linearQ, N = 256, tau = 10: the field error near the
   circle 3.2e-3 h -> 2.0e-2 h from the 0.1 blend). The cubic laws and softWall keep the zero set
   of d (shift <= 2.5e-9 h) because |F| ~ |q - 1|^3 or ^5 is tiny near q = 1; for the same reason
   they leave the blends almost unchanged. twoThirdsZReg removes every crossing of d by tau = 60
   to 80 at N <= 256 (0.39 h at N = 512); P4.3 UNDEFINED.
6. **Whole domain:** every law leaves one cell of error near the circle by tau = 10 (cubicQ 10 to
   20, cubicZ 20 to 50), from the circle centre (the kink of d, q < 1, G > 0). P5.3 FAILS for linearQ
   on d at N = 256 and 512 (no far sign flip by tau = 10: a flip needs |F| dtau > 2).
7. **Reading.** MEASURED: the defect is the estimate of q, not the law: the centred gradient lets
   grid-scale extrema grow at G(0) under every law. No Eulerian source restores d from a perturbed
   profile without moving the zero set. DERIVED/next: D. Bothe's algebraic rescaling (11.28), a
   pointwise map without a growth mechanism, as an alternative to the source term.

### 11.28 D. Bothe's algebraic rescaling and blended projection extension (2026-10-29)

The author's decisions of 2026-10-29, from D. Bothe's notes ("Dieter-Besprechung-LevelSet"):
(0) the algebraic rescaling psi -> c psi, c > 0, (0a) r = psi/|grad psi| (a first-order distance)
and (0b) dhat = 2 psi/(|grad psi| + sqrt((|grad psi|^2 - 2 psi d_nn psi)^+)) (second order), as an
alternative to a source term; (1) his blended projection extension; (2) a small source with it.
The UFVM version here (FVM gradient, the Hessian as the FVM gradient of that gradient, also to show
whether its noise destroys the solution); the SL version with the quadratic fit is task T6 of the SL
session (`docs/knowledge-base/sessions/sl-session-handover.md`). The expected orders, separately for
UFVM and SL: `docs/gradient-controlled-level-set/gcls-static-source-report/`, section 5.

1. **The models** (runtime-selectable, inert by default; one shared formula,
   `src/leiaLevelSet/profile/rescaledDistance.H`):
   - `REDISTANCER rescaling` (`rescalingRedistancer`, the redistancer family): tokens
     `RESCALE_ORDER first|second`, `RESCALE_REGION band|all` (+ `RESCALE_NLAYERS`),
     `RESCALE_MAX_EVENTS` (1 = once), `RESCALE_MAG_GRAD centred|godunov` (Rouy-Tourin, the formula
     of the PDE redistancer), `RESCALE_GRAD_SCHEME`, `RESCALE_HESSIAN_SCHEME`, `RESCALE_POSITIVE`,
     `RESCALE_GRAD_FLOOR`; each event logs the cells changed, floored and with a negative
     discriminant.
   - `VELOCITY_EXTENSION projectionBlend` (the velocity-extension family): P(x) = x - dist n,
     Uext = delta U + (1 - delta) U(P), U(P) by a first-order Taylor step from the cell centre (no
     point search), delta a raised cosine from 0 at |dist| <= `PB_W1` h to 1 at `PB_W2` h; tokens
     `PB_DISTANCE`, `PB_W1`, `PB_W2`. `cases/3Ddeformation` got a velocityExtension block (none =
     the identity, as before).
   - `PSI_DDT_SCHEME` for `cases/2DstaticCircle` (aliases `PsiDdtCN`, the default, and
     `PsiDdtEuler`).
2. **Gates passed (laptop, 4 ranks):** the new tokens are inert: an existing static source study
   (linearQ and softWall, band, N = 64, tau = 2) is bit-identical with the old and the new templates
   (4/4, twice); moving the formula into the shared header left the model bit-identical (32/32).
3. **Two setup findings.** (a) Crank-Nicolson stores the last increment of psi, so it re-applies a
   change made outside the solve (any redistancer event) as a rate: one rescaling of r^2 - R^2 at
   N = 128 kept half its error after 128 further steps with CN, and reached round-off
   (9.7e-15 h, the map is exact for a quadratic psi) with Euler. The rescaling studies use Euler.
   (b) The first-order map with the centred gradient is, linearised about d, one step of the linearQ
   source with mu dt = 1: it doubles the mode (-1)^(i+j) d per application. MEASURED: applied every
   step on d at N = 64 the second-order map diverges, with CN (event changes x3 to x12 per event)
   and with Euler (x2 to x4). `RESCALE_MAG_GRAD godunov` is the one-sided option.
4. **Laptop smoke with Euler (N = 64 and 128; smoke only, not a result for the record).**
   - Once, centred, second order: the zero crossings land where d has them (zcL2 difference 0.000)
     and the DA volume equals that of d (difference ratio 0.000) from r^2 - R^2, its normalised
     form and the 0.1 blend; d stays a fixed point to 2.5e-4 h. A band of 3 face layers missed a few
     cells at 2h < |d| < 3h, which the measure includes: the configs now use `RESCALE_NLAYERS 4`.
   - Once, one-sided (godunov): first order everywhere; it moves d itself by 1.3e-2 h and moves the
     zero crossings (the one-sided slope across the interface is a first-order estimate).
   - Every step: unstable with both gradients. Centred: the change per event reaches 1e3 to 7e4 by
     event 128 to 256; godunov: 1 to 17 per event, which also destroys the field. The cluster
     configs run every step to tau = 10 only.
5. **Use-B laptop smoke (`config/projectionBlend/`, 2D vortex N = 64 to tau = 0.5 on 4 ranks and
   serial, 3D shear N = 32 to tau = 0.3; one resolution, not a result).** All 14 cases COMPLETED; the
   null pairs (none, first against second distance) are bit-identical. Uniform translation (grad U =
   0, so Uext = U): projectionBlend equals none to all ten printed digits, so the code path is right.
   On the vortex the extension makes every measure worse: shape error 1.5e-2 against 1.0e-3 (15x),
   volume error 1.1e-2 against 6.7e-5, band gradient error 6.2e-2 against 2.9e-3; 3D shear: shape
   2.3x, volume 24x, band 2x. The small source (mu 0.1) changes little. HYPOTHESIS for the cause:
   the extended field is not divergence-free, and the advective form ddt + div(phi psi) - psi div(phi)
   mixes a limited upwind and a centred term; the ladder decides whether the loss stays under
   refinement.
   Found on the way, NOT caused by the new models: serial and np 4 of the Eulerian 2D vortex BASELINE
   (no extension) differ by 1.6e-6 relative in E_GEOM_ALPHA_REL at step 1 and 2.2e-5 at tau = 0.5 (a
   decomposition dependence of the Eulerian kinematic line; open, to be located).
6. **Cluster, first submission (drivers 55810546 to 55810551, `--jobs 60` each): launch failures.**
   All six drivers ended rc 2: 162 mesh/preprocess/decompose, 90 reconstruct and 108 solve steps
   failed with `srun: error: Task launch ... Socket timed out on send` or `Job credential expired`,
   on the nodes that took most of the 697 small jobs at once (mpqc0002: 327, mpzd0001: 132). The
   commands never started: launch failures, not results. Re-submitted with `--jobs 15` per driver
   and 90 s stagger (drivers 55812674 to 55812679); snakemake re-runs only the missing outputs.
7. **Cluster, second submission (2026-10-31): complete, one setup error.** Every static case
   (Once 128, Every 128, Gauss 32) and every case of the 2D vortex and 3D shear studies (24 + 24)
   COMPLETED. On the 3D deformation all 12 gradientControl arms stopped at step 0 with `FOAM FATAL
   IO ERROR: Entry 'law' not found`: `cases/3Ddeformation/system/fvSolution.template` had no `law`
   block. A setup error, not a divergence. The study is renamed
   `projectionBlend3Ddeformation_VOID_noLawBlock_2026-10-31` and NOT read, the noSource arms
   included; the template has the block of `cases/3Dshear` now (9d483075; `src/` unchanged since
   the build commit 049cfa66, so the binaries stay); the re-run is driver 55814176. Metrics: job
   55814177 on Lichtenberg (`static_source_metrics.py` at 9d483075; check-init 288/288 PASS,
   iterations 288/288 PASS, no singular solve), tables in
   `studies/staticSource/metrics-rescale` and `studies/projectionBlend/metrics` of
   `/work/scratch/tm83tomy/leia-rescale`. Units: dist3_2 = L2 of (psi - d)/h over |d| <= 3h, so
   order p means a pointwise error O(h^(p+1)). L1/L2 only.
8. **Use A, the rescaling, static circle, uniform hexahedra, N = 64/128/256/512 (MEASURED).**
   - **Once, centred gradient, second order (0b): works as derived.** From r^2 - R^2 and its
     normalised form, dist3_2 after one event is 4.9e-15 to 4.5e-14 h: round-off, the map is exact
     for a quadratic psi (DERIVED, report section 5). The pre-registered R1 line reads FAIL as
     written (its least-squares order is -1.06 < 1.5): the read-out had no clause for an error at
     round-off. The value meets the intent of R1; the verdict stays as written. The blends and the
     modulated starts: order 1.93 to 2.01 (blend01 8.5e-4 h at N = 64 to 1.5e-5 h at N = 512). The
     zero crossings and the DA volume equal those of d (R2, R3 PASS: relative difference 0.000). d
     is a fixed point to 2.6e-4/6.5e-5/1.6e-5 h at N = 128/256/512 (R4 PASS).
   - **Once, centred, first order (0a): order 1 as derived (R1 PASS).** From r^2 - R^2: 1.25e-1,
     6.3e-2, 3.2e-2, 1.6e-2 h. On the normalised form it does not reduce the error (start 1.24e-1 h
     at N = 64): the model term -(B/2A) d^2 has the size of the start error. Order 2 where that term
     vanishes or scales with h (sdf, blendH2, blendH1); order 1.00 on blend01.
   - **Once, one-sided (godunov) |grad psi|: first order for everything (R4 FAIL).** It moves d by
     2.6e-2 h at N = 64 to 3.3e-3 h at N = 512; with the second order, the zero crossings move by
     0.9 to 1.8 times the error of d, and the DA volume difference to d grows to 1.9x (alg) and
     7.7x (blend01) of the start (R2, R3 FAIL).
   - **Every step to tau = 10: every arm FAILS (R5).** Centred, first and second order, with the
     leastSquares and the Gauss Hessian: unstable from the first events. sdf at N = 64, second
     order: band mean |grad psi| 37.6 at tau = 0.1 (13 events) and 2.7e4 at tau = 0.2. At tau = 10
     dist3_2 is 3e4 to 6e6 h for every start and every N, the zero crossings moved 0.3 to 0.7 h,
     the DA volume grew 10 to 15 %. One-sided, first order: bounded, but it settles at dist3_2 =
     1.13 h on every rung (order 0), crossings moved 0.24 to 0.41 h, volume -3.3 % (N = 64) to
     -0.2 % (N = 512). One-sided, second order: dist3_2 3 to 41 h, not monotone in N or tau.
   - **R6 (Gauss against leastSquares Hessian): PASS as written, ratio 0.89 to 1.02 at tau = 10,
     but both arms diverged.** The noise of the FVM Hessian is NOT the failure mode on uniform
     hexahedra: the first-order map, which uses no Hessian, diverges in the same way. The amplifier
     is the centred gradient (item 3b: two times per application on the mode (-1)^(i+j) d). The
     author asked to show whether the Hessian noise destroys the solution: on this mesh the
     centred gradient destroys it first; the polyhedral prediction (report section 5, item 4) is
     not measured.
   - **Reading.** On the UFVM line with these gradients the rescaling is a ONE-TIME map, not an
     alternative to a source term: applied once (centred, second order) it gives a second-order
     distance with the zero set and the DA volume unchanged; applied every step it diverges
     (centred) or settles about 1.1 h away from d and moves the interface by 0.25 to 0.4 h
     (one-sided). Not tested: an event every k steps with k > 1; a gradient that is neither
     centred nor one-sided.
9. **Use B, the blended projection extension, reversed kinematic flows (MEASURED; 3D deformation
   pending, item 7).** 2D vortex N = 64/128/256 np 4; 3D shear N = 32/64/128 np 16. Gradient error
   E_NARROW_L2_GRAD_PSI at T/2, shape error E_GEOM_ALPHA_REL at T, volume error at T/2 and T.
   - **B1 FAILS on both rungs.** The extension alone (second distance) halves the band gradient
     error at T/2 (ratio 0.34/0.46 in 2D, 0.40/0.43 in 3D at the two finest rungs), but the shape
     error at T is 4.5x/5.1x larger in 2D and 1.10x/1.56x in 3D, and the shape order falls from
     3.23 to 2.53 (2D) and from 1.87 to 1.28 (3D). The volume error at T at the finest rung is 8x
     larger in 2D (1.47e-3 against 1.85e-4) and 11x larger in 3D (5.1e-2 against 4.7e-3, order
     0.15 against 3.36). At T/2 the 2D volume error is 16x smaller (2.8e-5 against 4.7e-4 at
     N = 256), the 3D one 5x larger.
   - **The band gradient error does not converge in any arm**, the baseline included (orders -0.3
     to 0.0). The band mean |grad psi| at T/2 is 2.4 (2D) and 3.2 (3D) without the extension and
     1.45 to 1.9 with it: the extension reduces the steepening, it does not hold |grad psi| = 1.
   - **B2 (first against second distance): RECORDED.** The second distance is no worse: at the
     finest rung, 2D shape 2.12e-3 against 3.11e-3 and volume at T 1.47e-3 against 1.99e-3; 3D
     shape 5.79e-2 against 5.67e-2, volume at T 5.1e-2 against 5.2e-2.
   - **B3 PASSES as written** (with the source the band gradient error is 0.77 to 0.86 of the
     extension alone), but the shape and the volume become worse again (3D shape order 0.86 to
     0.91).
   - **B4 PASSES:** the null pairs are bit-identical (3/3 per study), every case COMPLETED.
   - **Reading.** On the Eulerian line this extension trades the gradient error for the shape and
     volume errors at the end of the reversed flow. HYPOTHESIS (not tested): the baseline's high
     shape order at T (3.23 in 2D) comes from the time reversal of a linear transport with a
     prescribed velocity, and an extension that depends on psi breaks that cancellation; the
     volume error at T/2 in 2D, which the extension improves, points the same way. A flow that
     does not reverse (`2Dtranslation`, a rotation) separates the two.
10. **Use B on the 3D deformation, re-run (driver 55814176, 24/24 COMPLETED; MEASURED).**
    N = 32/64/128, np 16. The noSource arms reproduce the void study's numbers. The rungs are NOT
    in the asymptotic range: the baseline's shape error at T is 1.00/0.63/0.33 (order 0.80) and its
    volume error at T 1.00/0.51/0.26; at N = 32 the interface is lost.
    - **B1 OUT OF BAND** (neither PASS nor FAIL as written): the extension (second distance)
      lowers the band gradient error at T/2 to 0.68/0.66 of the baseline (the 0.5 threshold is
      missed), and the shape error at T to 0.77/0.82, with the shape order 0.83 against 0.80. The
      volume error at T falls to 0.48 of the baseline at N = 128 (0.123 against 0.256), at T/2 to
      0.045 (1.0e-2 against 0.22).
    - B2 recorded (first distance: shape 0.82/0.86, gradient 0.73/0.72); B3 PASS as written (the
      source lowers the gradient error to 0.62 to 0.74 of the extension alone; the shape order falls
      to 0.63 to 0.74); B4 PASS (null pairs 3/3 bit-identical).
    - **Reading.** Where the baseline converges (2D vortex, 3D shear) the extension makes the shape
      and the volume at T worse; on the unresolved 3D deformation it improves every metric. This
      fits the HYPOTHESIS of item 9 (the extension costs the reversal cancellation, which only a
      resolved baseline has), but the 3D deformation rungs are too coarse to be a result on their
      own: errors of 25 to 100 % do not give an order.

### 10.12 The plane test on perturbed hexahedra: planar faces exact, warped faces need the wetted area vector (2026-10-02)

Asked by the panel review of the proposal (R3, R5: every static test so far ran on blockMesh hexahedra).
`cases/davof/planeNormal3D/Allrun_perturbed vertex|column <amplitude>`; pre-registered prediction:
round-off on any perturbed mesh, because the identity holds on any polyhedron. FALSIFIED in one half:

1. **Column-wise perturbation** (`workflow/scripts/perturb_columns.py`: the same (dx, dy) for all points
   above each other, boundary points fixed, 0.2 h and 0.3 h, skewness 0.41, every face planar):
   `-expectExact` PASSES for detrixheAslam and quadraticFaces at 1e-12 (normal, position, consistency,
   plane-cut alpha). planePhaseIndicator: normal 5e-12, consistency 5.6e-13, position 1e-12, but its
   `MAX_VOL_DIFF_PLANE` diagnostic reads 5.4 on the irregular cells and fails the check: a diagnostic
   defect of the plane-indicator path on non-cubic cells, not a DAVOF result (open).
2. **Vertex-wise perturbation** (`leiaPerturbMesh -alpha 0.1|0.2 -seed 0`, faces warp): the SCALAR face
   fraction loses the plane for every initialisation, E_LINF_N 0.080 (0.1 h) and 0.168 (0.2 h),
   `max |m_c - sum caps|/h^2` 0.049 and 0.102, position 0.038 h and 0.065 h, while
   `max |alpha - plane cut|` stays at 2e-15. Cause: on a warped face the wetted area vector
   sum_t a_t S_t is not parallel to S_f, so alpha_f S_f cannot represent it; (1) holds only for the
   vector. Fix measured the same day: `davofState::wettedSf_` (per-triangle wetted fractions times
   triangle area vectors, filled by quadraticFaces) and `mVec_ = -sum_f S_f^-`; the test prints
   `vector-state normal`: L2/Linf 6.6e-15 / 6.2e-14 (0.1 h), 1.1e-14 / 1.1e-13 (0.2 h), and
   9.5e-15 / 7.9e-14 on the column mesh (identical to the scalar there).

Consequence for the method (proposal, both versions, 2026-10-02): on non-planar faces the transported
face quantity is the wetted area vector and, for the explicit position (2), its first moment: four
scalars per face that reduce to alpha_f on a planar face. The first moment and the position on warped
faces are not yet measured (open); the Detrixhe-Aslam path does not fill `wettedSf_` yet (open).

Reworked the same day on the author's instruction (no per-face storage): the wetted face area is
computed from the barycentric fan, the triangles (x_f, p_i, p_{i+1}) picked up by circulating over the
face's own points with its centre x_f, each triangle's wetted fraction times its area vector summed
straight into the owner and neighbour cells during the initialisation (`davofState::mTri_`, both the
Detrixhe-Aslam path via `faceWettedAreaVector` and the quadratic path, which replaces the DA triangle
contribution of every face whose quadratic cut succeeds). `areaNormal()` uses that sum as m_c whenever
the state came from a surface; the scalar identity -sum_f alpha_f S_f is printed by the test as
`alpha_f S_f identity` (identical on planar faces). The per-face vector field of the first version is
gone.
Measured after the rework (vertex-perturbed 8^3 plane, `Allrun_perturbed vertex 0.1|0.2`): the davof
normal from the fan sum E_LINF_N 3.3e-14 / 6.2e-14 at 0.1 h (Detrixhe-Aslam / quadratic faces) and
1.8e-13 / 1.1e-13 at 0.2 h, consistency against the tet sum 1e-15, while the scalar identity reads
0.080 and 0.168; column 0.3 h and the Cartesian Allrun unchanged (3/3). `-expectExact` still fails on
the warped meshes through the POSITION: `planePosition()` uses sum_f alpha_f (x_f - x_c).S_f, which
is inexact on a warped face; with the exact normal the position error drops from 0.038 h to 0.0037 h
(the realizability diagnostics 0.004 / 0.0076 follow from it). Next: the first moment per fan
triangle (the wet polygon's centroid of each triangle) in the same loop, nothing stored.

Position (same day, on the author's instruction): the explicit position uses the same fan. Per triangle
the first moment (x_wet,t - x_c).S_wet,t with the centroid of the wet polygon
(`davof::triNegativePolygon`: a walk along the triangle boundary collecting the wet vertices and the
edge crossings; the quadratic path keeps its exact area fraction and takes the centroid from the
linear cut of the same triangle, exact for a plane and immaterial on a planar face, where
(x - x_c).n_f is constant), summed per cell on the fly (`momentTri_`); `planePosition()` uses it
whenever the state came from a surface. Measured: vertex-perturbed 0.1 h, both states PASS at 1e-12;
0.2 h: normal 1.8e-13 / 1.1e-13, position 1.5e-12 h, plane-cut alpha 2.6e-15, area 2.6e-13, curvature
2.3e-15; column 0.3 h: position 2.2e-12 h, the rest 1e-13 and below. The two position maxima sit in
corner-sliver cells (alpha 2e-5 and 0.99998, |m| 0.002 V^(2/3)), where p = (3 alpha V - M)/|m| divides
the difference of two O(V) numbers by a tiny area: round-off, so the position check of `-expectExact`
has a ten-fold allowance (1e-11 h). In such a cell on the warped mesh the old alpha_f moment put the
plane 0.004 h off. The ellipsoid at N = 20 with quadratic faces is unchanged to every printed digit
(normal 0.0111565466185 / 0.115032544554, identical plane offsets). The plane indicator keeps its
scalar path (its own fan sums are open), as is its realizability diagnostic on non-cubic cells.

### 10.13 DAVOF static gate 3: the zero-step regeneration, measured (2026-10-04)

What the proposal's Stage 1 pre-registers, run without a time step: from the
static state (alpha_k, {alpha_f}) every interface cell recovers its normal
(the Gauss identity), its explicit plane and, from the ring of recovered
normals, its curvature tensor (`quadricFit normalsOnly`); a clipping surface
is built from the three; every face of the cell is cut again with it; the
regenerated face fractions are compared with a reference AS FRACTIONS over
the (cell, face) pairs of the interface cells (each cell with its own view;
the owner-against-neighbour disagreement on shared faces is the C0
diagnostic); the normal and the position are recovered from the regenerated
data once more (`davofState::setRegenerated`). Code:
`src/leiaLevelSet/davof/davofRegeneration.H` (header-only: `cellSurface`,
`faceCut` with the quadratic cut on every fan triangle and a four-way split
where it falls back, `cellWettedArea`, `cellLiquidVolume[Refined]`,
`solveOffset`, `refFaceFraction`, `regenerate`), option
`leiaTestDavofNormal -regenerate <arm>` / `fvSolution davof.regenerate`
(token `DAVOF_REGEN_ARM`), output `leiaTestDavofRegen.csv`, the model row
`davofRegen` and the eight worst (cell, face) pairs in the log, tables and
figures `workflow/scripts/make_davof_regen_table.py` (`davof_regen_*`, run
by the report step for a study with that CSV; the compact table exported by
`make davof-proposal`), studies `config/davof/sphereRegeneration3D.yaml` and
`ellipsoidRegeneration3D.yaml` (PREDICTION 6 in their headers), gate
`cases/davof/planeNormal3D/Allrun_regenerate`.

Arms (the clipping surface of a cell; the paraboloid in the frame of the
plane polygon's centroid with the DAVOF normal, its second derivatives from
the fit's coefficients C3..C5 / h_c):

| arm | offset along the normal | q predicted |
|---|---|---|
| plane | the explicit plane (2) | 1 |
| paraboloidPlane | zero: vertex on the plane | 1 |
| paraboloidFaces | the cell's total wetted face area reproduced (one monotone scalar, bisection to 1e-13 h); THE METHOD'S anchoring (no volume matching, Tomislav 2026-10-03) | 2 |
| paraboloidVolume | alpha_k V_k with the Detrixhe-Aslam tet quadrature of the paraboloid | 1 on the chord cell fraction |
| paraboloidVolumeExact | alpha_k V_k with the linear tet cut on tets split twice (named "own cut volume" before the ladder; see the falsification) | 1 on the chord cell fraction, 2 on the exact state |

Reference: the exact face fractions on the `exactSphere` state; otherwise
the quadratic cut of the exact distance on every fan triangle subdivided
twice (its error 16 times below the quadraticFaces initialisation).

Plane gate: every arm regenerates the plane to round-off on both
surface-based states (alpha_f 1e-14, normal 1e-14, position 1e-16 m).

**Sphere ladder, N = 20 to 160 (R/h = 5 to 40), both states, five arms**
(orders over the three finest rungs, all four rungs in parentheses; the
face-fraction error as a fraction over the (cell, face) pairs of the
interface cells; `docs/davof/davof-article/data/tables/davof_regen_orders_sphereRegeneration3D.csv`):

| state | arm | p(alpha_f, L1) | p(alpha_f, L2) | p(mismatch, L1) | p(n, L1) | p(n, L2) | p(x, L2) | alpha_f L1 at N = 160 |
|---|---|---|---|---|---|---|---|---|
| exact sphere | plane | 1.00 (0.99) | 0.99 (0.99) | 1.00 (1.00) | 2.00 (2.05) | 1.87 (1.98) | 2.00 (2.00) | 3.49e-3 |
| exact sphere | paraboloidPlane | 0.98 (0.96) | 0.98 (0.96) | 1.00 (0.98) | 2.10 (2.11) | 2.35 (2.10) | 1.97 (1.92) | 1.19e-3 |
| exact sphere | paraboloidFaces | 1.98 (1.97) | 1.91 (1.91) | 1.97 (1.97) | 2.06 (2.06) | 2.34 (2.10) | 2.00 (2.00) | 1.12e-5 |
| exact sphere | paraboloidVolume | 1.00 (0.99) | 0.98 (0.98) | 1.13 (1.22) | 2.10 (2.10) | 2.31 (2.12) | 2.01 (2.04) | 1.05e-3 |
| exact sphere | paraboloidVolumeExact | 1.05 (1.15) | 1.20 (1.30) | 1.91 (1.92) | 2.07 (2.06) | 2.35 (2.10) | 2.01 (2.04) | 7.26e-5 |
| DA + quadratic faces | plane | 1.00 (1.00) | 0.98 (0.96) | 1.00 (1.00) | 1.97 (2.00) | 1.79 (1.87) | 2.00 (2.00) | 1.29e-3 |
| DA + quadratic faces | paraboloidPlane | 1.01 (1.02) | 0.98 (0.98) | 1.01 (0.99) | 1.98 (2.02) | 1.75 (1.95) | 2.02 (2.06) | 1.97e-3 |
| DA + quadratic faces | paraboloidFaces | 2.00 (2.07) | 1.18 (1.65) | 2.00 (2.03) | 1.99 (2.03) | 1.83 (1.90) | 2.00 (2.00) | 4.55e-6 |
| DA + quadratic faces | paraboloidVolume | 1.97 (2.03) | 1.49 (1.65) | 1.98 (2.03) | 1.99 (2.02) | 1.82 (1.88) | 2.00 (2.01) | 6.25e-6 |
| DA + quadratic faces | paraboloidVolumeExact | 1.00 (1.01) | 0.98 (0.99) | 1.04 (1.12) | 1.99 (2.03) | 1.85 (1.94) | 2.02 (2.05) | 9.81e-4 |

Pairwise L1 orders of the face-anchored arm: exact state 1.96, 1.96, 2.00;
chord state 2.23, 2.07, 1.92. At N = 160 its L1 error is 300 times below
the plane's on the chord state (4.6e-6 against 1.3e-3) and 310 times on the
exact state.

**Ellipsoid ladder (the proposal's state: DA cell fraction, quadratic
faces; half-axes 1.0/0.8/0.6 mm; N = 20 to 160), the reference the
twice-subdivided quadratic cut
(`davof_regen_orders_ellipsoidRegeneration3D.csv`):**

| arm | p(alpha_f, L1) | p(alpha_f, L2) | p(mismatch, L1) | p(n, L1) | p(n, L2) | p(x, L2) | alpha_f L1 at N = 160 |
|---|---|---|---|---|---|---|---|
| plane | 0.99 (0.98) | 0.97 (0.95) | 0.98 (0.99) | 1.93 (1.92) | 1.67 (1.69) | 2.00 (1.99) | 1.68e-3 |
| paraboloidPlane | 1.01 (1.04) | 0.98 (1.00) | 0.99 (1.01) | 1.96 (1.97) | 1.85 (1.80) | 2.11 (2.12) | 2.55e-3 |
| paraboloidFaces | 2.09 (2.11) | 2.16 (2.01) | 2.01 (2.01) | 1.93 (1.93) | 1.64 (1.70) | 1.99 (2.00) | 8.84e-6 |
| paraboloidVolume | 2.04 (2.05) | 1.83 (1.77) | 2.04 (2.07) | 1.92 (1.93) | 1.61 (1.68) | 1.99 (2.00) | 1.30e-5 |
| paraboloidVolumeExact | 1.02 (1.04) | 1.01 (1.01) | 1.16 (1.24) | 1.94 (1.93) | 1.66 (1.70) | 2.04 (2.10) | 1.27e-3 |

Pairwise L1 orders of the face-anchored arm 2.12, 2.18, 2.00; its L1 error
at N = 160 is 190 times below the plane's. The original state's normal on
this ladder: 1.97 (L1) / 1.77 (L2) over the three finest rungs, the numbers
of 10.11 (1.96 / 1.78) within the fit's rounding. Anchoring residual at or
below 2e-11 relative on every rung; triangle fallbacks 0 except
paraboloidVolume at N = 20 (6) and 40 (1); no cell without a bracket.

Reading. The face anchoring regenerates the face fractions at q = 2 on the
chord state (2.00 sphere, 2.09 ellipsoid in L1) and on the exact state
(1.98); the plane and the vertex-anchored paraboloid at q = 1 (0.98 to
1.01): the tilt of the explicit plane and the half-sagitta offset of the
vertex anchoring are the O(h) fraction errors of the derivation of
2026-10-03 (article folder, FINDINGS.md). The owner-neighbour mismatch
follows the same orders (2.00 / 2.01 face-anchored, 1.00 / 0.98 plane), so
the C0 defect of the cell-local regeneration is O(h^2) as a fraction for the
method's anchoring. The regenerated normal and position are second order
for every arm: in a zero-step test the regenerated fractions are the
clipping surface's own, and (1) returns that surface's mean normal (the
plane's exactly), so the fraction order, not the normal, carries q. The
regenerated normal's 1.99 / 1.83 (sphere) and 1.93 / 1.64 (ellipsoid) in
L1 / L2 satisfy the proposal's WP1 criterion (1.8 / 1.5) trivially for the
same reason; the result of this gate is the fraction order.

Predictions against the ladders (PREDICTION 6):

- plane q = 1: confirmed (1.00 / 1.00 / 0.99).
- paraboloidPlane q = 1: confirmed (0.98 / 1.01 / 1.01).
- paraboloidFaces q = 2: confirmed (1.98 / 2.00 / 2.09 in L1).
- paraboloidVolume q = 1 on the chord cell fraction: FALSIFIED (1.97 sphere,
  2.04 ellipsoid): the Detrixhe-Aslam tet quadrature of the paraboloid
  carries the chord defect of the cell fraction it is matched to, and the
  two defects cancel (the smoke run's finding holds over both ladders). On
  the exact state the same arm is q = 1 (1.00): there the quadrature's chord
  defect has no partner.
- paraboloidVolumeExact q = 2 on the exact state: FALSIFIED (1.05, pairwise
  1.38, 1.09, 1.01). Its "own cut volume" is the LINEAR tet cut on tets
  split twice: the chord defect is 1/16 of the Detrixhe-Aslam one, not zero,
  and the matched offset carries 1/16 of the chord shift; the finest L1
  error is 7.3e-5 against 1.05e-3 for the unrefined quadrature (ratio
  14.5). A truly exact paraboloid volume needs the quadratic cut. On the
  chord state the arm is q = 1 (1.00 / 1.02) as derived (15/16 of a chord
  shift off). The arm keeps its name with this note.

Consequence for the design (now over both ladders): a volume anchor is
consistent only in the quadrature that defined the cell fraction, and it
must be the chord quadrature for the chord state; the face anchor needs no
such pairing and is second order on both states and both surfaces.

**The chord state's L2 at N = 160 (sphere, face-anchored: 1.18 over the
three finest rungs, pairwise 2.25, 2.64, -0.29; Linf 1.4e-2 against 1.1e-3
at N = 80).** The worst-pair diagnostic names one internal face (6216215,
cells 2080726 / 2080886, alpha_k 0.013 / 0.983): both cells regenerate it
at 0.4650 / 0.4654, the state's own value is 0.4651, the twice-subdivided
reference says 0.4788. A grazing face at the sphere's pole: from alpha_k
the sphere enters the empty cell by about 0.01 h through this face, so the
in-plane circle has a radius of about 0.9 h and the quadratic cut of the
fan triangles misses 1.4e-2 of its area in the initialisation; the
face-anchored regeneration reproduces the state's value to 1e-4 and inherits
the defect. The next six pairs are corner slivers (alpha_k 0.99999) with
errors of 2e-3 to 3e-3 of the same kind. Such faces exist with an expected
count of a few h/R per rung (none at N = 80, one at N = 160), so their
weight in L1 is 1e-8 and L1 is clean (2.00); L2 and Linf at the finest rung
are theirs. The ellipsoid's L2 (2.16) has no such face. Open: the exact
fraction of a grazing face from the sphere's disc for the record; the
quadratic cut on a fan triangle whose in-plane curve radius is below the
triangle size (a split criterion by curvature, not by fallback).

Regression found and fixed: `computeFromExactSphere` let the Detrixhe-Aslam
fan sums (`mTri_`, 2026-10-02) stand in for the exact face fractions; the
exact state's normal was first order from 2026-10-02 to 2026-10-04 (2.0e-2 /
9.7e-3 at N = 20 / 40 instead of 7.0e-3 / 1.6e-3). The sphere ladder of
2026-09-29 (section 10.7) and the proposal's Table 1 predate the fan.
`hasMTri_` is false for the exact state now. On this ladder the exact
state's normal reads 2.00 (L1) / 1.88 (L2) over the three finest rungs
(pairwise L2 2.16, 2.03, 1.73), the position 2.00.

Running the ladders: `--jobs 1` (an N = 160 sphere case peaks at 5.1 GB;
a sphere N = 160 case runs 20 to 60 s, the paraboloidVolumeExact arm the
longest). The morning's six parallel jobs OOM-killed one solver, which
poisoned systemd's `init.scope` cgroup of the WSL VM so that every later
session died after 90 s until `wsl --shutdown` (AGENTS.md, "The DAVOF
zero-step regeneration"). Not yet in the proposal: the manuscript changes
only on Tomislav's decision (both versions, one sentence after finding
(iv) and the Stage 1 arms as results).

### 10.14 The iterated regeneration on Lichtenberg: q = 2 per step, q = 1 per period (2026-10-06)

The ladders of `config/davof/sphereRegenIterLong3D.yaml` (K = 5000, N = 20 and 40),
`sphereRegenIter3D.yaml` and `ellipsoidRegenIter3D.yaml` (K = 500, N = 20 to 160),
arms plane / paraboloidFaces / paraboloidVector, views own / cell, origin volume,
refit on, run in the clone `/work/scratch/tm83tomy/leia-davof` (jobs 55339952 to
55339954, resubmitted 2026-10-06 morning after the YAML boolean failure of the
overnight run: `DAVOF_REGEN_REFIT: [true]` became the token `True`; quote booleans).
Tables: `docs/davof/davof-article/data/tables/davof_regen_iter_<study>.csv` and
`davof_regen_iter_orders_<study>.csv`; per case `leiaTestDavofRegenIter.csv`.

Long ladder, completed 20:31 (L1 face-fraction error as a fraction; the per-period
accounting compares k proportional to 1/h: N = 20 at k = 40 against N = 40 at k = 80):

| arm / view | E(1) at N 20, 40 | E(2N) | E(4N) | E(5000) | per-period order |
|---|---|---|---|---|---|
| plane / cell | 3.92e-3, 1.98e-3 | unchanged | unchanged | unchanged | exact fixed point (P1 confirmed) |
| plane / own | 3.92e-3, 1.98e-3 | 2.48e-2, 1.52e-2 | 2.33e-2, 1.57e-2 | 2.32e-2, 1.60e-2 | saturates in 40 iterations at order 0.5; normal destroyed |
| paraboloidFaces / cell | 2.30e-4, 4.45e-5 | 5.52e-3, 2.98e-3 | 1.05e-2, 6.00e-3 | 9.37e-2, 8.97e-2 | 0.89 (2N), 0.81 (4N) |
| paraboloidFaces / own | 2.30e-4, 4.45e-5 | 6.25e-3, 1.63e-3 | 1.76e-2, 4.33e-3 | 0.37, 0.37 | diverges; 51 and 163 cells drop out |
| paraboloidVector / cell | 2.10e-4, 2.84e-5 | 8.21e-4, 4.80e-4 | 1.34e-3, 8.70e-4 | 8.0e-3, 7.5e-3 | 0.78 (2N), 0.62 (4N); constant 6 to 7 times lower |
| paraboloidVector / own | 2.10e-4, 2.84e-5 | 3.19e-2, 1.38e-2 | 6.21e-2, 4.14e-2 | 0.31, 0.36 | diverges; Newton fails in 60 and 277 cells |

Verdicts on the pre-registered lines of the config headers: P1 CONFIRMED (plane/cell
constant to every digit over 5000 iterations). P1' (plane/own increment first order):
the arm saturates, the increment is not the measure; the saturated level is order 0.5.
P2' FALSIFIED beyond the first few hundred iterations: at fixed K = 5000 the error of
paraboloidFaces is independent of h (9.4e-2 against 9.0e-2); the increment is O(h^2)
only at the start (smoke run, STATUS 10.13 addendum of 2026-10-05). P2'' half: the
vector arm's drift is a fifth to a seventh of the scalar arm's but not second order; the
Newton failures (11 to 15 % of the cells, scalar fallback) are the suspected residual.
The measured statement for the proposal: the zero-velocity regeneration with the
face-anchored paraboloid is q = 2 per step and q = 1 per period, the alpha_k-positioned
plane with cell views is the only fixed point, and a fixed point of the second-order
map needs a clipping surface that reproduces the cell's fractions (the proposal's
Stage 1 projection; a six-coefficient paraboloid fitted to the F fractions is the
identity of the map by construction for F <= 6 and is the next arm to test,
`paraboloidFull`, not yet implemented).

K = 500 ladders (sphere and ellipsoid, N = 20 to 160): at 23:30 at 94 % and 89 %, the
N = 160 cases running; their per-period orders over four rungs, the displaced-face cut
at k = 1 (P4) and the Newton-failure share against N are to be appended here when the
drivers end (`cluster_status2.sh` of the session record; the data return by git from
the clone). The proposal (commit 50451c2 of `research/projects`) carries the long
ladder's result in finding (v) and Stage 1.

**K = 500 ladders, completed 2026-10-06 23:39 (sphere) and 2026-10-07 00:24 (ellipsoid),
48 cases, no error; leia 0d2bffc carries the tables and figures.** L1 face-fraction error
as a fraction at k = 2N (one period at fixed Courant number, k proportional to 1/h) for
N = 20, 40, 80, 160 and the per-period order between successive rungs (4N lies inside
K = 500 only for N <= 80):

| arm / view | surface | E(2N) at N = 20, 40, 80, 160 | order at 2N | order at 4N |
|---|---|---|---|---|
| plane / cell | sphere | 3.92e-3, 1.98e-3, 9.92e-4, 4.96e-4 (= E(1), every digit) | exact fixed point | exact fixed point |
| plane / cell | ellipsoid | 5.48e-3, 2.82e-3, 1.40e-3, 7.05e-4 (= E(1)) | exact fixed point | exact fixed point |
| plane / own | sphere | 2.48e-2, 1.57e-2, 1.42e-2, 9.66e-3 | 0.66, 0.14, 0.56 | 0.57, 0.15 |
| plane / own | ellipsoid | 2.99e-2, 1.87e-2, 1.36e-2, 1.04e-2 | 0.68, 0.46, 0.38 | 0.63, 0.47 |
| paraboloidFaces / cell | sphere | 5.52e-3, 2.98e-3, 1.60e-3, 8.67e-4 | 0.89, 0.90, 0.89 | 0.81, 0.84 |
| paraboloidFaces / cell | ellipsoid | 1.29e-2, 6.30e-3, 3.40e-3, 1.85e-3 | 1.03, 0.89, 0.88 | 1.14, 0.81 |
| paraboloidFaces / own | sphere | 6.25e-3, 4.33e-3, 3.92e-3, 4.89e-3 | 0.53, 0.14, -0.32 | 0.56, -0.20 |
| paraboloidFaces / own | ellipsoid | 1.51e-2, 9.65e-3, 8.76e-3, 7.82e-3 | 0.64, 0.14, 0.16 | 0.40, 0.01 |
| paraboloidVector / cell | sphere | 8.21e-4, 4.80e-4, 2.50e-4, 1.26e-4 | 0.78, 0.94, 0.98 | 0.63, 0.86 |
| paraboloidVector / cell | ellipsoid | 2.34e-3, 1.12e-3, 5.58e-4, 2.95e-4 | 1.06, 1.00, 0.92 | 1.12, 0.94 |
| paraboloidVector / own | sphere | 3.19e-2, 4.14e-2, 9.36e-2, 1.47e-1 | diverges (-0.4 to -1.2) | diverges |
| paraboloidVector / own | ellipsoid | 2.75e-2, 4.82e-2, 1.01e-1, 1.69e-1 | diverges (-0.8 to -1.1) | diverges |

The report's own order table (`davof_regen_iter_orders_*.csv`, quantity EK = the error
at K = 500, three finest rungs) reads 1.71 (sphere) / 1.69 (ellipsoid) for
paraboloidFaces/cell and 1.76 / 1.83 for paraboloidVector/cell: at FIXED K the error
still falls with h because K = 500 is 1.6 periods at N = 160 and 12.5 at N = 20; the
per-period accounting above compares like with like and is the one to quote.

Verdicts. (1) The one-scalar face anchoring drifts at order 0.9 per period on both
surfaces over four rungs (the long ladder's 0.89 / 0.81 on the two coarsest meshes was
not a coarse-mesh artefact); (2) the area-vector anchoring drifts at 0.8 to 1.0 per
period with a constant 5.5 to 6.9 times lower (sphere 6.2 to 6.9, ellipsoid 5.5 to
6.3), tending to first order under refinement (0.98 and 0.92 on the finest pair), so
P2'' stays half-confirmed: a lower constant, not a higher order; (3) the own-view
(single-valued) arms do not converge at all: plane/own saturates, both paraboloid/own
arms diverge, the vector arm fastest; (4) the Newton failures of the vector arm
(N_NO_BRACKET at k = 1, scalar fallback) are a constant share of the interface cells,
60/472, 277/1863, 1155/7418, 4651/29739 = 12.7, 14.9, 15.6, 15.6 % on the sphere and
51/298, 208/1168, 851/4649, 3400/18642 = 17.1, 17.8, 18.3, 18.2 % on the ellipsoid;
they do not vanish under refinement, so they are a property of the anchoring (the
in-plane vertex position has no root in those cells), not the residual of a
second-order arm. (5) P4, the displaced-face cut at k = 1 (`leiaTestDavofRegen.csv`,
columns `E_ALPHAF_SHIFT_{M050,M025,P025,P050}_L1`, faces displaced by -0.5, -0.25,
+0.25, +0.5 h along the normal and cut against the k = 1 surface): the face-anchored
paraboloid gives 5.6e-4, 8.7e-5, 1.4e-5, 3.1e-6 at -0.5 h on the sphere (orders 2.7,
2.6, 2.2) and 1.7e-3, 2.6e-4, 4.7e-5, 1.0e-5 on the ellipsoid (2.7, 2.5, 2.2), the
vector arm the same within 10 %, the plane 1.05e-2, 4.8e-3, 2.2e-3, 1.06e-3 (1.1, 1.1,
1.0); the other three displacements agree within 30 %. So the ONE-STEP cut against
displaced faces (reviewer C's variant of the transport step) is q = 2 for the
paraboloid arms and q = 1 for the plane; it is the repetition, not the displacement,
that costs the order. P4 CONFIRMED.

Manuscript (2026-10-09, both versions, finding (v)): "first order (0.9 over four
refinements on the sphere and on the ellipsoid) for the face-anchored paraboloid and,
with a six times smaller constant, for the paraboloid anchored by the cell's wetted
area vector (0.8 to 1.0)"; the Detailed version names the ladders (sphere and
ellipsoid, N = 20 to 160, K = 500, and 5000 on the two coarsest sphere meshes).

### 10.15 The six-coefficient clipping surface (`paraboloidFull`): the identity of the zero-velocity map (2026-10-12)

The fifth proposal review (2026-10-12) read the Stage 1 projection as inert (a trigger
above the O(h^2) floor cannot act on an O(h^2) per-step drift) or undefined (target set,
degrees of freedom, one value per shared face). The record's answer, named in 10.14, is
the paraboloid whose six coefficients (offset, two slopes, the three tensor components,
in the frame of the recovered normal) are fitted to the cell's F face fractions, with the
ring tensor as prior: it reproduces the fractions by construction, so the zero-velocity
regeneration is the identity. Implemented 2026-10-12 as the arm `paraboloidFull` (leia
36a3667, a9e6798): `cellSurface` gains the slopes a1, a2 (value = w - c - a1 u - a2 v -
(b11 u^2 + 2 b12 u v + b22 v^2)/2, negative in the liquid; the other arms unchanged to
every digit, plane gate `Allrun_regenerate` all seven arms PASSED); unknowns
(c/h, a1, a2, b11 h, b12 h, b22 h) from the `paraboloidFaces` start, residual the
|S_f|-weighted difference between the face cut and the cell's own view of its fractions,
forward-difference Jacobian, normal equations with Marquardt damping relative to the
diagonal (the prior enters as damping, not as penalty rows: with four or five cut faces
the system is under-determined and a penalty row cannot reach 1e-10; the damped step
keeps the null-space components at the start, i.e. the ring tensor, zero slopes and the
bisection offset), step limited to h, halving up to six times, at most 50 iterations,
converged at a maximum face residual of 1e-10; on failure the best iterate is kept and
the cell counted in N_NO_BRACKET. New columns E0_ALPHAF_L1 / LINF in
`leiaTestDavofRegen.csv`: the input state's own fraction error against the reference
(k = 0).

Pre-registered (config headers, before the run): P7 zero-step identity (E at k = 1 at
round-off where the fit converges, chord and exact state); P8 non-converging share below
2 % and falling with refinement; P9 the displaced-face cut at k = 1 q = 2 with a constant
at or below the face-anchored arm's; P10 iterated to K = 500 the error stays at
round-off and the regenerated normal equals the state's.

Laptop smoke, sphere N = 20 (R/h = 5, 472 interface cells; feedback own, origin volume,
refit on; `studies/davof/paraboloidFullSmoke`, git-ignored):

| arm, state | E_ALPHAF_L1 (k = 1) | N_NO_BRACKET / 472 | MISMATCH_L1 | E_L2_N (k = 1) | SHIFT L1 at -0.5 / -0.25 / +0.25 / +0.5 h | E_ALPHAF_L1 (k = 50) |
|---|---|---|---|---|---|---|
| paraboloidFaces, chord | 2.304e-4 (= 10.13) | 0 | 4.6e-4 | 2.85e-2 | 5.6e-4 / 4.9e-4 / 4.3e-4 / 4.5e-4 | 8.54e-3 |
| paraboloidFull, chord | 9.616e-5 = E0 (9.617e-5) | 11 (2.3 %) | 1.8e-7 | 6.80e-3 | 7.4e-4 / 5.3e-4 / 1.04e-3 / 1.07e-3 | 9.626e-5 |
| paraboloidFaces, exact | 2.61e-4 | 0 | 6.0e-4 | 1.03e-2 | 4.5e-4 / 4.1e-4 / 4.3e-4 / 4.2e-4 | - |
| paraboloidFull, exact | 5.7e-7 | 13 (2.8 %) | 9.0e-7 | 6.95e-3 | 5.2e-4 / 3.9e-4 / 1.20e-3 / 1.33e-3 | 3.7e-6 |

Reading. P7 holds in its measurable content: on the exact state E(1) = 5.7e-7 comes
entirely from the 13 non-converged cells (Linf 4.2e-4 is one of them); on the chord
state E(1) equals E0 to four digits, because E_ALPHAF measures against the twice-refined
reference and not against the state, so "round-off" is unreachable there by
construction; the owner-neighbour mismatch is at 1e-7 (the other arms 5e-4). The
regenerated normal is the state's normal (E_L2_N 6.80e-3 = the davof row's 6.803e-3;
the face-anchored arm's 2.85e-2 is four times worse). P8 marginal at N = 20 (2.3 and
2.8 %; the failures are faces with tiny targets, 1e-7 to 1e-5, that the surface misses,
and six-cut-face cells with an irreducible least-squares residual of order 1e-5); the
ladder decides the trend. P9 FALSIFIED on the constant: the displaced-face errors are
1.3 to 2.4 times the face-anchored arm's (the fit is exact on the faces and worse away
from them; the order is for the ladder). P10 at K = 50: drift 1e-7 (chord) and 3e-6
(exact) in L1 from the failed cells feeding back through shared faces, the normal
constant to five digits; the identity of the map holds on every converged cell.

Ladders submitted 2026-10-12 (jobs 55408801 sphere, 55408802 ellipsoid; the K = 500
studies of 2026-10-06 moved to `*.k500-2026-10-06`; all four arms rerun): the
non-converging share against N, the displaced-face orders, E(K = 500) against E0 and
the mismatch over the rungs are to be appended here.

**Ladders done 2026-10-12 (ellipsoid 16:45, sphere 18:09; 64 cases, no error; leia
4e613f9 carries the tables and figures; all four arms rerun, the 6 October results of the
three old arms reproduced to every digit).** paraboloidFull, cell view, L1 face-fraction
error as a fraction; E0 = the input state's own error against the twice-refined reference;
E(k) after k applications; the fit's non-converged share N_NO_BRACKET / N_INTERFACE at
k = 1; the owner-neighbour mismatch at k = 1; the displaced-face cut at -0.5 h with the
paraboloidFaces value in parentheses:

| surface | N | E0 | E(2N) | E(500) | non-converged | mismatch | shift -0.5 h |
|---|---|---|---|---|---|---|---|
| sphere | 20 | 9.62e-5 | 9.99e-5 | 9.99e-5 | 3/472 (0.6 %) | 1.2e-5 | 7.4e-4 (5.6e-4) |
| sphere | 40 | 1.25e-5 | 1.28e-5 | 1.28e-5 | 1/1863 (0.1 %) | 7.1e-7 | 1.13e-4 (8.7e-5) |
| sphere | 80 | 2.03e-6 | 2.03e-6 | 2.03e-6 | 5/7418 (0.1 %) | 8.1e-9 | 1.67e-5 (1.42e-5) |
| sphere | 160 | 7.48e-7 | 7.47e-7 | 7.47e-7 | 15/29739 (0.1 %) | 6.5e-9 | 3.78e-6 (3.07e-6) |
| ellipsoid | 20 | 1.49e-4 | 1.51e-4 | 1.51e-4 | 0/298 (0.0 %) | 1.9e-6 | 1.96e-3 (1.69e-3) |
| ellipsoid | 40 | 3.30e-5 | 3.31e-5 | 3.31e-5 | 2/1168 (0.2 %) | 1.6e-7 | 3.39e-4 (2.62e-4) |
| ellipsoid | 80 | 5.82e-6 | 5.83e-6 | 5.83e-6 | 9/4649 (0.2 %) | 4.6e-8 | 6.76e-5 (4.65e-5) |
| ellipsoid | 160 | 1.38e-6 | 1.38e-6 | 1.38e-6 | 17/18642 (0.1 %) | 1.9e-8 | 1.50e-5 (1.03e-5) |

Orders of the displaced-face cut (-0.5 h, successive rungs): paraboloidFull 2.71 / 2.75 /
2.15 (sphere), 2.53 / 2.33 / 2.17 (ellipsoid); paraboloidFaces 2.69 / 2.62 / 2.21 and 2.69 /
2.49 / 2.17; paraboloidVector 2.95 / 2.99 / 2.41 and 2.80 / 2.59 / 2.12; plane 1.14 / 1.14 /
1.03 and 1.19 / 1.12 / 1.05. The own-view paraboloidFull has the same E(2N) and E(500) as
the cell view (9.63e-5 ... 7.48e-7 and 1.51e-4 ... 1.39e-6), i.e. the arm is the identity in
the single-valued view as well, where every other arm saturates or diverges (10.14).

Verdicts. P7 CONFIRMED in its measurable content: E(1) = E(2N) = E(500) = E0 to three
digits on every rung and both surfaces (the error against the reference cannot fall below
the input state's own error; the mismatch 1e-5 to 1e-8 is the fit's residual). P8
CONFIRMED: 0.0 to 0.6 % non-converged cells, 0.1 % on the three finer meshes (the laptop
smoke's 2.3 to 2.8 % at N = 20 came from its different fallback settings and is
superseded). P9 half: the displaced-face cut is q = 2 (2.2 to 2.8) but its constant is
1.2 to 1.5 times the paraboloidFaces arm's on every rung (the interpolating surface is exact
on the faces and worse away from them); the vector arm has the lowest displaced-face
constant of all. P10 CONFIRMED: over 500 applications the error does not move from E0,
and the regenerated normal equals the state's except in the non-converged cells (the N =
20 sphere L2 of 2.8e-2 is three such cells). Statement for the record and the manuscripts:
the paraboloid with six coefficients fitted to the cell's face fractions IS the fixed point
of the zero-velocity regeneration at every resolution tested; the transport question is
the remainder of the fit at the displaced pre-image, O(h^2) per step with a constant
slightly above the face-anchored arm's, and whether its sum over a period is O(h^2) or
O(h). Both proposal versions (finding (v)) and the preprint (Section 6.3) carry it since
2026-10-12 evening.

### 10.16 The static recovery on perturbed-hexahedral and polyhedral meshes (2026-10-12)

Part B of the plan of 2026-10-12: the static DAVOF recovery (normal, position, curvature)
of the plane, the sphere and the ellipsoid on three mesh classes, hexahedral (the ladders
of 10.7 to 10.11), vertex-perturbed hexahedral (`mesh: perturbed`: blockMesh, then
`leiaPerturbMesh` with its defaults, every point displaced by up to 0.1 h with the
deterministic seed 0, so the mesh rule needed no change; the faces warp) and polyhedral
(`mesh: poly`: cfMesh `pMesh` on the 4 mm box `box4mm-faces.stl`, one solid per box face
from `make_box_stl.py --solids faces`, so every box edge is a feature edge and the patches
are left/right/front/back/bottom/top, covered by one regex group in the `0.org` fields).
Configs `config/davof/{sphere,ellipsoid}Normal3D_{perturbed,poly}.yaml` and
`planeNormal3D_{hex,perturbed,poly}.yaml` (the plane on the N = 20/40/80/160 ladder of
the other two, case `planeNormal3DLadder`, whose `fvSolution.template` gained the
curvature block); `cases/davof/<case>/system/meshDict.template` and
`cases/davof/<case>_poly.parameter`; the gate `cases/davof/planeNormal3D/Allrun_poly`
(`system/meshDict`); alpha sources quadraticFaces and detrixheAslam on the non-hex meshes
(exactSphere is hex-only). Two derived tokens in `materialize.py`: `DOMAIN_CELL_SIZE` =
DOMAIN_LENGTH/N_CELLS (h) and `CFMESH_CELL_SIZE` = h/2^(-1/3), the cfMesh maxCellSize
whose dual cells at the interface measure h (the pin of the README's polyhedral droplet),
so the polyhedral studies run the SAME N_CELLS ladder as the hex ones. Measured on the
plane box at N = 20: with maxCellSize = h the mesh has 31471 cells and a mean cell size
(DELTA_X) of 0.63 h, with the pin 13017 cells, DELTA_X 0.85 h and 784 interface cells
against 772 on the hex mesh, i.e. the interface resolution of the hex ladder. The
Snakefile no longer passes `-fluxCorrection` to `leiaTestDavofNormal` on perturbed
meshes (an unknown option is a FatalError in argList). `make_davof_normal_table.py` keys
every series by (mesh, alphaSource, model) with the mesh class from `case_params.json`
(the per-study outputs are byte-identical to the old script's on every study present,
checked) and writes, for a study `<surface>Normal3D[_hex|_perturbed|_poly]`, the combined
table `tables/davof_normal_proposal_<surface>Normal3D_meshes.tex` (mesh column first, a
`\midrule` between the mesh blocks, comparator rows collapsed per block when the states
share alpha_k) and `davof_normal_orders_<surface>Normal3D_meshes.csv` from the sibling
study directories that exist (a missing one is noted); `make davof-proposal` exports them
with the other `davof_normal_proposal_*.tex`.

Pre-registered (the config headers, before any run). P11 (plane, every mesh class):
normal, position and curvature at round-off (1e-12) for both states with the fan sums.
P12 (perturbed 0.1 h and polyhedral): the quadratic-face normal converges at second order
with a larger constant than on the hexahedral mesh; the Detrixhe-Aslam normal at first
order; the position at second order for both; the one-ring curvature converges (order
between 1 and 2) with a smaller constant on polyhedra, where the point-neighbour ring is
larger. P13: plicRDF stays at order about 1.1 on every mesh class; gradAlpha does not
converge; isoAlpha 0.5 to 0.7.

The plane gate at N = 20 (`-expectExact`, tolerance 1e-12, position 1e-11 h), both
surface-based states (detrixheAslam / quadraticFaces):

| mesh | cells (interface) | max skewness | normal Linf | position Linf / h | consistency | curvature Linf h | area diagnostic | verdict |
|---|---|---|---|---|---|---|---|---|
| hexahedral | 8000 (772) | 0 | 5.6e-14 / 5.6e-14 | 1.3e-12 / 1.3e-12 | 2e-15 | 1e-13 | 6e-14 / 1e-13 | PASSED |
| perturbed 0.1 h | 8000 (772) | 0.13 | 2.2e-13 / 2.2e-13 | below 1e-11 | 1e-14 | 1e-13 | below 1e-12 | PASSED |
| polyhedral | 13017 (784) | 2.18 | 1.9e-13 / 1.9e-13 | 1.9e-12 / 6.8e-12 | 6.6e-15 / 8.2e-15 | 1.9e-14 / 2.5e-14 | 2.2e-12 / 1.1e-11 | area diagnostic above 1e-12 |

(The plane indicator is not exact on perturbed or polyhedral cells, normal Linf 0.098
and 0.17, as in 10.12.) P11 HOLDS in its stated content on all three mesh classes: the
normal, the position and the curvature of the plane are at round-off on polyhedra too,
and the Detrixhe-Aslam tets and the fan triangles needed no change for polyhedral cells
(no code change in `davofState`). The ONE quantity above the tolerance on the polyhedral
mesh is the area realizability diagnostic MAX_AREA_DIFF_PLANE, 2.2e-12 and 1.1e-11
against 1e-12: it divides by h^2 in the corner-sliver cells of a mesh with skewness 2.2,
the same floor for which the position already carries a ten-fold allowance;
`Allrun_poly` therefore exits 1, and whether the area diagnostic gets the position's
allowance is Tomislav's decision (the gate's tolerance was not changed).

Laptop smoke of the sphere ladders at N = 20 and 40 (`--jobs 1`; studies
`sphereNormal3D_{perturbed,poly}Smoke`, git-ignored; orders between the two rungs; the
hex row from the ladder of 10.10):

| mesh, state | L1(n) 20 to 40 (order) | L2(n) 20 to 40 (order) | Linf(n) at 40 | L2(x) order | plicRDF L2 (order) | gradAlpha / isoAlpha L2 order |
|---|---|---|---|---|---|---|
| perturbed, quadraticFaces | 2.90e-3 to 1.36e-3 (1.09) | 5.83e-3 to 2.84e-2 (-2.28) | 1.22 | 1.44 | 3.55e-2 to 1.76e-2 (1.01) | 0.11 / 0.39 |
| perturbed, detrixheAslam | 1.25e-2 to 6.27e-3 (1.00) | 1.93e-2 to 9.93e-3 (0.96) | 0.042 | 2.06 | same alpha_k | |
| polyhedral, quadraticFaces | 6.58e-4 to 1.26e-4 (2.38) | 2.22e-3 to 3.87e-4 (2.52) | 0.010 | 2.07 | 1.83e-2 to 8.97e-3 (1.03) | 0.12 / 0.16 |
| polyhedral, detrixheAslam | 2.78e-3 to 1.22e-3 (1.19) | 5.77e-3 to 2.53e-3 (1.19) | 0.019 | 2.01 | same alpha_k | |
| hexahedral, quadraticFaces | 3.03e-3 to 6.83e-4 (2.15) | 6.80e-3 to 1.56e-3 (2.13) | 0.025 | 2.01 | | |

Reading. The perturbed quadratic-face L2 at N = 40 is ONE cell: cell 28460 has
alpha_k = 0 (the Detrixhe-Aslam tets see no liquid) while the quadratic cut of its warped
fan triangles wets faces, so |m_c| passes the wisp threshold and the "normal" of a cell
without volume is scored (e = 1.22; N_FACE_FALLBACK 4 of 3.8e5 faces). Without that cell
L2 = 1.47e-3 and L1 = 7.06e-4, the hex constants (1.56e-3, 6.83e-4), and the pairwise
orders read 1.99 (L2) and 2.04 (L1): the perturbation of 0.1 h costs nothing in the
constant, and P12's "larger constant" is not seen; the ladder decides whether such
volume-less wetted cells recur (they are the realizability defect of the inconsistent
quadratic-face state in its sharpest form, and a candidate for the two-piece/defect rule
of the proposal). The polyhedral quadratic-face normal is second order with a constant
4.0 times BELOW the hex one at N = 40 (3.87e-4 against 1.56e-3; more faces per cell enter
the sum) and its position is second order: P12 FALSIFIED in the favourable direction for
the constant on the smoke. The Detrixhe-Aslam normal is first order on both mesh classes
(1.00, 1.19), its position second order (2.06, 2.01). P13 holds on the smoke: plicRDF
1.01 and 1.03 (its error 12 and 23 times the quadratic-face DAVOF error at N = 40),
gradAlpha 0.11 and 0.12, isoAlpha 0.39 and 0.16 (below the predicted 0.5 to 0.7 on two
rungs). The curvature part of P12 waits for the ellipsoid ladders (no curvature model on
the sphere).

PENDING: the ladders on Lichtenberg (`sbatch --parsable -J leia-davof-<cfg>
--export=ALL,STUDY=davof/<cfg> run-studies.sbatch` for sphereNormal3D_perturbed,
sphereNormal3D_poly, ellipsoidNormal3D_perturbed, ellipsoidNormal3D_poly,
planeNormal3D_hex, planeNormal3D_perturbed, planeNormal3D_poly; the laptop needs
`LEIA_PMESH_PRELOAD` for pMesh, the cluster does not); their orders over the three finest
rungs, the combined tables per surface and the verdicts on P12 and P13 are to be appended
here.

**Ladders on Lichtenberg (2026-10-13; leia 072de77 carries the tables; the four hex and
perturbed studies done, jobs 55421098, 55421100, 55421102, 55421103; the three polyhedral
studies resubmitted with `solve_mem_mb: 24000` after two OOM kills at N = 160, 4000 and
12000 MB, jobs 55422221-23, pending).** Orders over N = 20 to 160 (three finest in
parentheses), errors at N = 160:

| study | state / model | p1(n) | p2(n) | L2(n) | Linf(n) | p(x) | L2(d) [m] | p(kappa) | kappa err |
|---|---|---|---|---|---|---|---|---|---|
| sphere perturbed 0.1 h | DAVOF, quadratic faces | 2.12 (2.49) | 2.40 (4.11) | 9.49e-5 | 3.43e-3 | 2.07 | 7.77e-8 | - | - |
| | DAVOF, Detrixhe-Aslam | 0.99 (0.98) | 0.97 (0.98) | 2.57e-3 | 1.23e-2 | 2.04 | 1.77e-8 | - | - |
| | plicRDF | 0.90 (0.83) | 0.93 (0.87) | 5.25e-3 | 1.45e-1 | 1.50 | 2.37e-7 | - | - |
| | gradAlpha / isoAlpha | 0.06 / 0.17 | 0.05 / 0.20 | 6.71e-2 / 4.75e-2 | 1.45e-1 / 1.97e-1 | 1.51 / 1.57 | 2.40e-7 / 2.03e-7 | - | - |
| ellipsoid perturbed 0.1 h | DAVOF, quadratic faces | 2.02 (2.00) | 1.87 (1.91) | 2.81e-4 | 1.06e-2 | 1.99 | 1.04e-7 | 1.53 | 4.65e-3 |
| | DAVOF, Detrixhe-Aslam | 1.04 (1.03) | 1.01 (1.02) | 3.80e-3 | 3.01e-2 | 2.06 | 2.44e-8 | 1.27 | 7.23e-3 |
| | plicRDF | 1.06 (0.98) | 1.02 (1.01) | 6.43e-3 | 1.39e-1 | 1.64 | 2.39e-7 | - | - |
| | gradAlpha / isoAlpha | 0.10 / 0.29 | 0.11 / 0.31 | 6.86e-2 / 4.81e-2 | 1.45e-1 / 1.93e-1 | 1.63 / 1.78 | 2.46e-7 / 2.06e-7 | - | - |
| plane hex (ladder) | DAVOF, both states | round-off | round-off | 1.8e-14 / 9.8e-15 | 3.3e-13 | - | 4.6e-17 | - | - |
| | plicRDF / gradAlpha / isoAlpha | - | - | 2.51e-4 / 7.46e-2 / 4.18e-2 | 1.89e-2 / 0.40 / 0.54 | 0.12 / 1.31 / 1.45 | 8.3e-12 / 3.0e-8 / 3.6e-8 | - | - |
| plane perturbed 0.1 h | DAVOF, both states | round-off | round-off | 1.9e-14 / 1.2e-14 | 3.6e-13 | - | 4.6e-17 | - | - |
| | plicRDF / gradAlpha / isoAlpha | - | - | 5.26e-3 / 7.56e-2 / 6.08e-2 | 0.38 / 0.41 / 0.56 | 0.95 / 0.96 / 1.02 | 2.7e-7 / 2.6e-7 / 2.2e-7 | - | - |

Reading. P11 CONFIRMED on hex and perturbed (the plane at 1e-14 for every N; the
polyhedral ladder pending, the N = 20 gate passed). P12 half: the orders hold (quadratic
faces second order, Detrixhe-Aslam first, position second, the ellipsoid curvature 1.53
against 1.55 on hex), but the constant is NOT larger on the perturbed mesh (ellipsoid L2
2.81e-4 against 3.01e-4 on hex, and the L2 order rises from 1.78 to 1.87 because the
perturbation breaks the pole alignment that set the hex L2): the "larger constant" half
of P12 is falsified in the favourable direction. P13 CONFIRMED and sharpened: on the
perturbed meshes plicRDF's order falls to 0.90 / 0.93 (sphere) at a maximum normal error
of 0.145, and the comparators' position order falls to 1.5 to 1.8, while the DAVOF
position stays at 2.0 and its maximum normal error at 3.4e-3 (sphere) and 1.1e-2
(ellipsoid); on the perturbed plane plicRDF's normal error is 5.3e-3 with a maximum of
0.38 against 1e-14. The sphere's quadratic-face L2 order 2.40 (4.11 over the three finest)
is the N = 20 rung's volume-less cell of the smoke run (alpha_k = 0 with wetted warped fan
triangles) dropping out of the ladder as the meshes refine; L1 (2.12) is the order to
quote.

**Polyhedral ladders done 2026-10-13 11:20-11:27 (jobs 55422221-23, `solve_mem_mb` 24000;
leia af4c58f carries the tables and the combined `_meshes` tables).** Orders over
N = 20 to 160 (three finest in parentheses), errors at N = 160, cfMesh polyhedra with the
mean cell size of the hex ladder:

| study | state / model | p1(n) | p2(n) | L2(n) | Linf(n) | p(x) | L2(d) [m] | p(kappa) | kappa err |
|---|---|---|---|---|---|---|---|---|---|
| sphere poly | DAVOF, quadratic faces | 2.14 (2.04) | 2.19 (2.08) | 2.17e-5 | 1.63e-3 | 2.02 | 1.33e-8 | - | - |
| | DAVOF, Detrixhe-Aslam | 1.05 (0.99) | 1.04 (0.99) | 6.46e-4 | 5.07e-3 | 2.01 | 9.22e-9 | - | - |
| | plicRDF | 1.05 (1.04) | 1.06 (1.05) | 2.08e-3 | 1.07e-2 | 2.00 | 6.07e-8 | - | - |
| | gradAlpha / isoAlpha | 0.05 / 0.06 | 0.06 / 0.06 | 4.64e-2 / 5.37e-2 | 0.10 / 0.12 | 1.99 / 1.97 | 6.2e-8 / 6.4e-8 | - | - |
| ellipsoid poly | DAVOF, quadratic faces | 1.97 (1.97) | 1.79 (1.80) | 8.36e-5 | 4.23e-3 | 1.98 | 1.77e-8 | 1.83 | 2.33e-3 |
| | DAVOF, Detrixhe-Aslam | 1.26 (1.17) | 1.06 (1.02) | 8.89e-4 | 9.25e-3 | 2.01 | 1.22e-8 | 1.58 | 2.60e-3 |
| | plicRDF | 1.18 (1.12) | 1.11 (1.10) | 2.73e-3 | 2.02e-2 | 2.00 | 8.03e-8 | - | - |
| | gradAlpha / isoAlpha | 0.12 / 0.09 | 0.13 / 0.09 | 4.55e-2 / 5.36e-2 | 0.12 / 0.12 | 1.99 / 1.98 | 8.1e-8 / 8.3e-8 | - | - |
| plane poly | DAVOF, both states | round-off | round-off | 1.7e-14 / 8.1e-15 | 2.9e-13 / 2.1e-13 | - | 2.5e-17 | - | - |
| | plicRDF / gradAlpha / isoAlpha | - | - | 3.47e-3 / 6.99e-2 / 8.14e-2 | 0.47 / 0.55 / 1.95 | 1.47 / 1.58 / 1.40 | 5.9e-8 / 8.1e-8 / 1.4e-7 | - | - |

Reading. P11 CONFIRMED on all three mesh classes (the plane at 1e-14 on cfMesh polyhedra
for every N; plicRDF's maximum normal error there is 0.47, isoAlpha's 1.95). P12: the
orders hold on polyhedra (quadratic faces 2.14 / 1.97 in L1, Detrixhe-Aslam 1.05 / 1.26,
position 2.0, the ellipsoid curvature 1.83 against 1.55 on hex), and the constants are
SMALLER, not larger: the sphere normal L2 2.17e-5 against 1.19e-4 on hex (5.5x; the Detrixhe-Aslam state 6.46e-4 against 2.43e-3, 3.8x), the
ellipsoid 8.36e-5 against 3.01e-4 (3.6x), the curvature error 2.33e-3 against 4.55e-3
(2x); the polyhedral cells have more faces (the F fractions over-determine the normal)
and the point-neighbour ring is larger (the tensor fit sees more samples), which is the
mechanism the second half of P12 named for the curvature and did not expect for the
normal. P13 CONFIRMED: plicRDF 1.05 to 1.18 on polyhedra, gradAlpha and isoAlpha do not
converge at all there (0.05 to 0.13). Combined tables per surface
(`davof_normal_proposal_<surface>Normal3D_meshes.tex`): the sphere and ellipsoid ones lack
the hexahedral block because the hexahedral studies live on the laptop, not in the cluster
clone; the article stitches the three per-study bodies itself.

Verdicts of 10.16, all seven ladders in: P11 CONFIRMED (hex, perturbed, polyhedral). P12
CONFIRMED for the orders and FALSIFIED in the favourable direction for the constant: the
quadratic-face normal is second order on every mesh class with the hex constant on the
perturbed mesh and a 3.6 to 5.5 times smaller one on cfMesh polyhedra; the Detrixhe-Aslam
normal first order (1.0 to 1.3); the position second order everywhere; the one-ring
curvature 1.5 on hex and perturbed, 1.8 on polyhedra with half the error. P13 CONFIRMED
and sharpened: plicRDF 0.9 to 1.2 on every mesh class with maximum normal errors of 0.14
to 0.47 off the hex mesh, gradAlpha and isoAlpha below 0.3 and non-convergent on
polyhedra. Open: the volume-less wetted cells of the perturbed quadratic-face state (the
N = 20 rung of the sphere) as a case of the proposal's defect rule; the area diagnostic's
tolerance in `Allrun_poly` (Tomislav).

### 10.17 The transported plane and sphere tests through the TwoPhaseFlow fork (2026-10-14)

The first transport measurements of the DAVOF loop, run reproducibly through this workflow
with the fork's `advectorVoF` as the solver (configs `config/davof/planeTranslation3D_hex.yaml`
and `sphereTranslation3D_hex.yaml`, cases `cases/davof/{plane,sphere}Translation3D`, the row
token `TPF_ROW` expanded by `workflow/scripts/tpf_rows.py`, the converter
`tpf_advection_metrics.py`, the report `make_davof_advection_table.py`; fork at 8f098c1 with
the abort guard; cluster jobs 55428354/55 of 2026-10-13 23:08, interrupted by a NODE_FAIL of
node mpzd0001 at 00:31 that the executor does not resubmit, resumed as 55430286/87 with
`slurm-requeue` in the profile and the guard's parser fixed for snakemake 9's indented group
blocks; plane done 09:42, sphere 09:03; 224 and 63 cases, no solver failure; tables in
10f2f438). Seven rows on the identical initial alpha of `initDavofFields`: davof-cellLocal
(the own normal), davof-ringArea (the normal of the ring's union), davof-ringFit (the
weighted quadric through the ring's planes), davof-exact (the exact normal, control),
davof-plicRDFnormal (the loop driven by the plicRDF normal), plicRDF, isoAlpha. Plane:
detrixheAslam state, arms normal (U = n) and oblique (U = (1 0 0)), travel 0.2 L, N = 20 to
160, Co = 0.05 to 0.5, the gate at 1e-12 on the run maxima of L1(alphaf) and L1(n). Sphere:
quadraticFaces state, R = 0.15 in the 2 x 1 x 1 box, 3.3 diameters, N = 32 / 64 / 128,
Co = 0.1 / 0.2 / 0.5; errors at the end, orders least-squares over the three meshes.

Plane gate (32 cases per row: 2 arms x 4 N x 4 Co): davof-exact, davof-ringArea and
davof-ringFit PASS everywhere (max L1(alphaf) 1e-15 to 1e-14, max L1(n) 1e-15 to 1e-13);
davof-cellLocal passes 10 and fails 22: at Co 0.05 to 0.2 it is at round-off for N = 20 and
40 (and marginal, 1e-11 in L1(n), at N = 40 on the normal arm at Co 0.2), drifts to 1e-10
to 1e-7 at N = 80 and breaks at N = 160 (L1(alphaf) 3e-3 to 0.14), and at Co 0.5 it breaks
on the normal arm from N = 40 on (0.2 to 0.36); davof-plicRDFnormal fails everywhere (the
plicRDF normal of a plane is not exact at the corner cells: 1e-4 at N = 20 to 0.17 at
N = 160); plicRDF and isoAlpha carry no face fractions (gate "-"). P-A1 CONFIRMED for the
ring rows and the control; P-A2 FALSIFIED: the own normal does not pass at every N below
Co 0.5, the amplification through sliver cells grows with the number of steps and with
N, not with Co alone; P-A3 CONFIRMED.

Sphere, end of 3.3 diameters, L1(alphaf) as a fraction / L1(n) / L1(x) / Eshape at
N = 32, 64, 128 with the least-squares order (pairwise in parentheses):

| row, Co | L1(alphaf) | L1(n) | L1(x) | Eshape | bounded |
|---|---|---|---|---|---|
| ringArea, 0.1 | 2.33e-2, 1.22e-2, 7.72e-3: 0.80 (0.93 / 0.66) | 4.67e-2, 2.53e-2, 1.26e-2: 0.94 | 1.76e-3, 4.56e-4, 1.34e-4: 1.86 | 4.89e-4, 1.34e-4, 3.90e-5: 1.82 | 1e-13 |
| ringArea, 0.2 | 1.78e-2, 9.45e-3, 5.76e-3: 0.81 (0.92 / 0.71) | 4.06e-2, 2.23e-2, 1.09e-2: 0.95 | 1.35e-3, 3.56e-4, 1.02e-4: 1.86 | 3.85e-4, 1.08e-4, 3.05e-5: 1.83 | 1e-14 |
| ringArea, 0.5 | 1.19e-2, 6.06e-3, 2.96e-3: 1.00 (0.97 / 1.03) | 3.34e-2, 1.84e-2, 8.12e-3: 1.02 | 7.71e-4, 1.89e-4, 4.88e-5: 1.99 | 2.58e-4, 6.27e-5, 1.58e-5: 2.02 | 1e-14 |
| exact, 0.2 | 1.04e-2, 5.68e-3, 3.32e-3: 0.82 | 3.64e-3, 1.72e-3, 4.70e-4: 1.48 | 9.83e-4, 2.53e-4, 6.76e-5: 1.93 | 2.76e-4, 7.16e-5, 1.94e-5: 1.92 | 1e-14 |
| plicRDF, 0.2 | - | 3.89e-2, 1.91e-2, 9.20e-3: 1.04 | 1.53e-3, 3.80e-4, 1.04e-4: 1.94 | 4.32e-4, 1.14e-4, 3.08e-5: 1.91 | 1e-14 |
| isoAlpha, 0.2 | - | 5.66e-2, 3.46e-2, 2.03e-2: 0.74 | 1.60e-3, 4.25e-4, 1.20e-4: 1.87 | 4.67e-4, 1.28e-4, 3.53e-5: 1.86 | 1e-14 |
| plicRDFnormal, 0.2 | 2.07e-2, 1.17e-2, 1.68e-2: 0.15 | 4.03e-2, 3.32e-2, 4.10e-2: -0.01 | 1.58e-3, 4.68e-4, 3.09e-4: 1.18 | 4.31e-4, 1.15e-4, 6.26e-5: 1.39 | 1e-14 |
| ringFit, 0.2 | 7.93e-2, 1.04e-2, 6.02e-3 | 2.05e-1, 1.22e-2, 5.49e-3 | 1.32e-2, 3.83e-4, 1.05e-4 | 1.15e-3, 1.13e-4, 3.10e-5 | 1e-14 |
| cellLocal, every Co | aborted (interface cells above 10 x the initial count) at step 205 / 232 / 177 (Co 0.1), 111 / 117 / 97 (0.2), 46 / 56 / 45 (0.5) | | | | |

Reading and verdicts. P-B1 CONFIRMED: ringArea transports the face fractions at first
order (0.80 / 0.81 / 1.00 over the three Courant numbers, the clipping law's q = 1 for the
plane clipping, which the exact-normal control reproduces at 0.85 / 0.82 / 0.99: the order
is the update's, not the normal's), the normal at first order (0.94 to 1.02) at 1.1 to 1.35
times plicRDF's error (1.09e-2 against 9.20e-3 at N = 128 and Co 0.2; 8.12e-3 against
6.03e-3 at Co 0.5), the centre at second order (1.86 to 1.99) at plicRDF's error to three
digits (1.02e-4 against 1.04e-4), the shape error equal to plicRDF's (3.05e-5 against
3.08e-5), bounded to 1e-14 and conservative to round-off, at 1.16 times plicRDF's cost per
run (3797 against 3283 s at N = 128, Co 0.2, serial). P-B2 CONFIRMED: ringArea, exact,
plicRDF and isoAlpha bounded at every N and Co; cellLocal aborts at every N and Co (the
sliver amplification is a property of the own normal, not of the resolution); ringFit stays
bounded but is erratic (fit fallbacks 0 to 1702 per step; N = 64 at Co 0.5 ends at a normal
error of 0.54): unusable as it stands. P-B3 FALSIFIED in its stated direction: at fixed N
the ringArea errors RISE as Co falls (N = 64: L1(alphaf) 1.22e-2 / 9.45e-3 / 6.06e-3 for
Co 0.1 / 0.2 / 0.5; the normal 2.53e-2 / 2.23e-2 / 1.84e-2), because the per-step clipping
error accumulates over the 1/Co more steps; the exact control is flat in Co (6.57e-3 /
5.68e-3 / 7.27e-3) and plicRDF's own normal error falls with Co too (2.31e-2 / 1.91e-2 /
1.39e-2). NEW and open: the loop driven by the plicRDF normal (davof-plicRDFnormal) does not
converge on the sphere (normal error 4e-2 to 5e-2 at every N and Co, face fractions 1.7e-2
to 2.7e-2 at N = 128), although plicRDF alone converges at 1.04 on the same alpha; the
difference between the two rows is the DAVOF face update's flux rules on the faces beyond
the downwind faces (the second ring and the plane's flux where the upwind cell is a sliver
or is crossed) and the plane positioned by alpha along the helper's normal; which of the
two costs the convergence is not measured. On the plane the same row fails the gate because
the plicRDF normal is not exact at the corner cells. Conclusion for the design: the
one-ring area-weighted normal is the first stable DAVOF transport loop, first order in the
face fractions by the clipping law, equal to plicRDF in position and shape and within 35 %
in the normal, at a cost of 16 %; the paraboloid update is what q = 2 needs.

Appendix to 10.17 (2026-10-14 evening). (a) The perturbed twins (`planeTranslation3D_perturbed`,
`sphereTranslation3D_perturbed`, Co 0.2, 0.1 h vertex displacement; tables c9cc9ba): no row
passes the plane gate (the exact normal keeps the normal at round-off while the transported
scalar face fraction is off by 1 to 5 %), every DAVOF row diverges on the sphere, the
exact-normal control included (abort at step 144 / 217 / 315), the ring normal at 101 / 147 /
181; plicRDF and isoAlpha stay bounded with converging shape errors but non-convergent normals
(plicRDF 4.9e-2 / 5.5e-2 / 8.8e-2, ten times its static values). P-C1 FALSIFIED, P-C2 too
optimistic (divergence, not a floor), P-C3 half; P-D1 and P-D3 CONFIRMED, P-D2 FALSIFIED.
Reading: the scalar face fraction is not transportable on warped faces (the wetted area vector
and its first moment are the face quantities, 10.12), and the face update's plane-based flux
rules lose boundedness there; distorted-mesh transport is open for the framework as a whole.
(b) The plicRDF-normal control of the hex study: the "kept m" explanation (own normal where
the helper has no plane) is withdrawn, those cells receive no plane at all; the ring fallback
(`noNormalFallback ringArea`, fork 1019e09, row `davof-plicRDFnormal-ring`, f4e22198)
reproduces the control to all digits (the `*_hexControl` configs are not submitted). The
repeated-reconstruction hypothesis is falsified by `sphereTranslation3D_hexInterp`
(interpolateNormal false, e3d9ff2): the control's normal error 4.03e-2 / 3.45e-2 / 4.52e-2 at
N = 32 / 64 / 128 (switch on: 4.03e-2 / 3.32e-2 / 4.10e-2), standalone plicRDF within 4 % of
its values. P-G1 FALSIFIED, P-G2 CONFIRMED. The control's non-convergence stays open (the
candidate: the interaction of the plicRDF normal with the face update's flux rules beyond the
downwind faces); the ring-normal result does not depend on it.

Appendix to 10.17 (2026-10-15, cost). The study `sphereTranslation3D_hexTiming` (220c9b0:
rows ringArea, exact, plicRDF; N = 32 / 64 / 128; Co 0.2; the diagnostics at the end only via
the tokens TPF_AFE_WRITE_CONTROL onEnd, TPF_AFE_CONSISTENCY false, TPF_VFE_WRITE_CONTROL onEnd;
profiling on) ran on the fork at 33198a9 (the six bit-identical speedups of the day). P-T2
CONFIRMED: every end value equals the hex study's to all digits in all nine cases. P-T1
CONFIRMED at N = 32 (medians equal, 0.020 s per step) and N = 128 (1.02 against 1.19 s, the
run 799 against 870 s) and contaminated at N = 64 by node contention (the shared code paths
ran twice as slow in the ringArea run). Profile at N = 128: davof::reconstruct 94 s against
plicRDF::reconstruct 265 s; the face update about 45 s more than plicRDF's flux (two full-mesh
default passes 37 s, the second-ring sweep 7 s, the second-layer bounding 10 s). The 1.16x of
the hex study was the diagnostic's cost. The `TPF_PROFILING` block renders inert (false) in
every other study.

Appendix to 10.17 (2026-10-15 12:40, the second speedup round). Fork c1b3995 / 660d741 /
bfe0c00 (the default face fractions without the full-mesh passes, the area normal over the
published wet-face list in global face order, extendMarkedCells over the marked faces).
`planeTranslation3D_hexCheck` (16 cases) and `sphereTranslation3D_hexTiming2` (27 cases, three
repetitions through TPF_REPEAT; tables c104c1f): P-U1 CONFIRMED, every gate maximum and end
value equals the hex study's to all digits, the repetitions identical to each other. P-U2
CONFIRMED: medians of the per-step medians ringArea / plicRDF 0.02 / 0.02 (N = 32), 0.13 /
0.15 (N = 64), 1.31 / 1.72 s (N = 128); the same-node profile at N = 128 davof::reconstruct
106 s (20 % of advect) against plicRDF::reconstruct 398 s (49 %), formAreaNormal 4 s, the
default passes 12 s. Node noise: the same N = 128 case 639 to 1019 s across repetitions;
quote medians only.

Appendix to 10.17 (2026-10-16, the sagitta face clipping). The studies
`sphereTranslation3D_hexSagitta` (21 cases) and `planeTranslation3D_hexSagitta` (32 cases; fork
912fdb3, tables 8d538cc) FALSIFY P-S1, P-S2, P-S4 and confirm P-S5: the reference rows equal the
hex study's to all digits; with the exact normal the sagitta correction leaves L1(alphaf) at
1.028e-2 / 5.528e-3 / 3.233e-3 (N = 32 / 64 / 128, order 0.83) against the plane clipping's
1.039e-2 / 5.683e-3 / 3.322e-3 (0.82), applied on every cut face (860 / 3542 / 13570 per step, no
tensor fallback); the ring-normal loop is unchanged; the own normal with and without the sliver
fallback diverges at every N with thousands of tensor fallbacks per step; the plane passes at
1e-12 for the exact and the ring rows (8 of 8), the sliver variant in 6 of 8. Diagnosis in three
pre-registered steps: the formula with the exact tensor removes 92 to 97 % of the plane's face
error in pure geometry (the proposal folder's `sagitta_design_check.py`); the fitted tensor is
right on every interface cell (`sphereTranslation3D_hexSagittaDiag`, one step at N = 32 with the
tensor fields written, `davof_tensor_check.py`: eigenvalues 1.04 to 1.07 times 1/R, z_0 < 0 of
the expected size, P-D1 confirmed); and the per-face fields of fork 0a5207b (`alphafError`,
`sagittaCorrection`; `davof_sagitta_face_check.py`, `davof_sagitta_cell_check.py`) show the
correction tracking -e_plane in pattern (r = 0.86) with an offset of about -1.1e-2 per face,
the plane row's errors of mixed sign where the geometry gives one sign, and the state's volume
fractions below the exact sphere's on 384 of 412 cut cells (mean -8.5e-3 of V): the
quadraticFaces state carries the Detrixhe-Aslam chord cell fractions, the plane positioned by
them sits inward of the plane the correction's volume anchor z_0 = -(1/2) B:M assumes, and the
correction is off by that shift (the finding of 10.13 in transport: a volume anchor is
consistent only in its own quadrature). The anchor must come from the face fractions. Submitted
2026-10-16: `hexSagittaDiag2` / `hexSagittaDiag3` (one step on both states at Co 0.2 / 0.02,
P-D2, P-D3) and `hexSagittaExactState` (the ladder on the exact-sphere state, P-S7, P-S8), jobs
55459343-45; the article FINDINGS entry of 2026-10-16 has the full account.

Appendix to 10.17 (2026-10-16 01:00, the sagitta diagnostics on both states). `hexSagittaDiag2`
(Co 0.2) and `hexSagittaDiag3` (Co 0.02), one step at N = 32: P-D2 CONFIRMED, on the exact-sphere
state the plane's face error is one-signed (mean 1.28e-2 at Co 0.02, x and y/z faces alike) and
the correction removes 90 to 93 % of it (L1 6.34e-3 -> 4.40e-4 at Co 0.02, 5.79e-3 -> 5.86e-4 at
Co 0.2; r = 0.99, the storage identity to 1e-13); P-D3 CONFIRMED, on the quadraticFaces state
all 416 cut cells lie below the exact volume (mean -8.4e-3 of V), the plane's error is of mixed
sign and less than half the exact state's (the deficit's inward shift cancels most of the secant
overestimate), and the full correction makes it 2.2 times worse (2.78e-3 -> 6.22e-3). The x-face
asymmetry of the first diagnostic is a Courant-dependent sweep effect (gone at Co 0.02), which
the correction removes too. The exact-state ladder (job 55459345) decides P-S7 / P-S8.

Appendix to 10.17 (2026-10-16 11:00, the exact-state sagitta ladder). `sphereTranslation3D_
hexSagittaExactState` (12 cases, job 55459345, tables 0729fd5): P-S7 FALSIFIED, the sagitta row
with the exact normal ends at L1(alphaf) 8.42e-3 / 4.33e-3 / 2.58e-3 (order 0.85) against the
plane clipping's 1.15e-2 / 6.24e-3 / 3.64e-3 (0.83), a constant 27 to 30 % lower at the same first
order, where one step from the same state had removed 93 %; P-S8 nominally confirmed (the ring
loop's L1(n) 1 % lower, its face fractions 13 % lower, bounded, no tensor fallback) and void in
practice. Cause: the transported alpha is driven by the plane's volume fluxes and acquires a
one-signed O(h/R) deviation from the volume under the surface within the steps a cell holds the
interface, after which the volume-anchored offset overshoots as on the chord state. A
second-order face update under transport needs the offset anchored by the face fractions and
volume fluxes of the same clipping surface (Stage 1 of the proposal), not a correction of the
plane loop. The sagitta rows, configs and fields stay as the measured record; `faceClipping
plane` remains the default and the loop of 10.17 the baseline.

### 10.18 The dual advection with one curved surface per cell: the gate exact, the interpolating paraboloid unstable (2026-10-23)

The fork's `clippingSurface exactSphere | paraboloid` (isoAdvectionCurved.C) replaces the plane
sweep by one surface per cell for the volume flux (the liquid volume of the prism between the
pre-image and the face, adaptive Gauss over the face with exact segment fractions) and the face
update (the pre-image's quadratic face cut); the studies run through `cases/davof/*Translation3D`
with the row elements TPF_CLIPPING_SURFACE, TPF_FIT_ANCHOR and TPF_FIT_DOF derived from TPF_ROW
(`tpf_rows.py`), the converter columns of the "curved clipping" Info line and the report's run
maxima. Smokes 1 and 2 (`sphereTranslation3D_hexCurvedSmoke`, `hexCurvedSmoke2`; N = 32, Co 0.2):
the exact-surface gate gives exact face fractions (1e-14) from the second step, bounded and
conservative to round-off, carrying the initial state's volume unchanged (the chord deficit of
quadraticFaces, 8e-3 in L1; on the exact state a 2.4e-4 residual between the initialisation's
box-ball volumes and the ray quadrature, under measurement in `hexCurvedQuad`); the
six-coefficient surface interpolating the cell's face fractions is unstable from the first step on
both initial states and with every normal (first step 20 / 13 / 2.6 times better than the plane
loop's with the exact / own / ring normal, then growth 2 to 2.5 per step, stopped at step 10 to
21): the volume fraction never enters that surface and the faces of a cell come from different
surfaces, so the exact interpolation amplifies. Predictions P-S2b falsified as foreseen in the
reply to the proposal session; the quadrature cost 9 s per step at 1e-10 / 12 and 1.2 s at
1e-8 / 9 against 0.02 s for the plane loop. Running: smoke 3 (`fitAnchor volume`: the offset
shifted so that the volume under the surface is alpha_k V), the quadrature study, smoke 4
(`fitDof none`: the ring-tensor paraboloid positioned by the volume alone, and the one-scalar face
anchoring). The article FINDINGS entry of 2026-10-23 has the account; the ladders
(`hexExactSurface`, `hexParaboloid`, `planeTranslation3D_hexParaboloid`) wait for a stable
variant.

Appendix to 10.18 (2026-10-23 night). Smoke 3 (`hexCurvedSmoke3`, variant 2: the six-coefficient
face fit with the offset shifted afterwards to the volume alpha_k V, slopes and tensor as fitted):
diverges like the unanchored surface on both initial states with every normal. Quadrature study
(`hexCurvedQuad`): the ray quadrature of the cell volume under the exact sphere agrees with the
initialisation to 3e-6 in L1 at every tolerance 1e-8 to 1e-12 and depth 9 to 14 (cost 4.6 to 158 s
per step at N = 32); the 2.4e-4 of smoke 2 was the old tet-quadrature defect routine. Smoke 4
(`hexCurvedSmoke4`, variant 3, rows davof-paraboloidRing-*: the frame from the normal, the tensor
from the ring, zero slopes, the offset from the volume alone; fitDof none, fitAnchor volume):
STABLE with the exact and the ring normal over 160 steps at N = 32, Co 0.2 on the exact state
(bounded 1e-20, conservative, the defect at the anchor's tolerance): exact normal L1(alphaf) 5.7e-4
against the plane loop's 1.15e-2, own-faces normal 2.8e-4 against 3.7e-3, centroid 4.1e-4 against
7.7e-4; ring normal 5.9e-3 against 1.78e-2, normal 3.3e-2 (the ring's bias), centroid 5.3e-4
against 1.35e-3; the own-normal row diverges through the sliver cells (stopped at step 24); the
one-scalar face anchoring (paraboloidOne) drifts and is stopped at step 81. The anchor's Newton
with the flux's quadrature cost 28 s per step; fork 988fdf6 runs it at anchorTolRel 1e-6 with one
Newton and secant steps and the defect every tenth step. Queued: the gate ladder
`hexExactSurface` (55557458, running), smoke 5 (`hexCurvedSmoke5`: the interpolating surface at
Co 0.05 and at the tight quadrature, the proposal session's check), then the rebuild and the
ladders `sphereTranslation3D_hexParaboloid` (variant 3 rows, exact state, 36 cases; P-P1 to P-P5
restated in the config) and `planeTranslation3D_hexParaboloid` (48 cases).

Appendix to 10.18 (2026-10-24 early, smoke 5). The face-interpolating surface's instability is
independent of the quadrature tolerance (identical digits at 1e-8 / 9 and 1e-10 / 12, the same
abort step) and of the Courant number (at Co 0.05 stopped after 0.9 cell lengths against 2.8 at
Co 0.2: the amplification is per application of the map). P-S5a and P-S5b held.

Appendix to 10.18 (2026-10-24 morning). The plane test of variant 3 was not at round-off (1 to 76
anchor failures per case, errors to 4e-4, the own-normal rows diverging): the anchor's
Newton-plus-secant failed where V(c) is flat or the start far. Fork 2eb3496 brackets the root and
solves it by the Illinois rule; the plane test (55561277) and the sphere ladder (55561278) were
restarted on it after the rebuild (55561276); the partial runs are kept aside as
`*.secantAnchor-*`. The gate ladder (55557458) runs on, 14 of 27 cases done after three hours (the
N = 128 cases).

Appendix to 10.18 (2026-10-24 midday, the quadrature). The plane test with the bracketed anchor
stayed at 1e-5 to 4e-4: the adaptive six-point triangle rule's floor along the surface traces
(about 4e-6 of the cell volume at depth 9). Fork bcf7dd3 splits the triangle integrals at the
quadric traces (exact roots along sweep lines, Gauss-12 per piece, adaptive outer rule):
`hexCurvedQuad` rerun gives the defect 7e-9 in L1 at every tolerance (was 3e-6), 16 000 to 27 000
leaves per step (was 6.7 million), 1.3 to 1.6 s per step at N = 32. The plane test (55562658) and
the sphere ladder (55562659) restarted on it; the partial runs kept aside as `*.before-split-*`.

Appendix to 10.18 (2026-10-24 afternoon, the anchor's criterion and the two quadrature layers).
With the split quadrature the plane test stayed at 4e-6 to 1e-5 in L1(alphaf), with identical
digits across the anchor's changes: fork 9515ea9 refines the outer rule at least three levels
before accepting and runs the anchor and the flux at 1e-11 of the volume (templates 7e052553);
fork 5b8c613 closes the anchor on the offset (bracket width 1e-11 h) instead of the volume
residual, which left the offset unbounded in corner cells where V(c) is flat. The one-step
diagnostic `planeTranslation3D_hexCurvedDebug` (fork 90c0918, leia 35bc5190: the cell with the
largest anchor residual before the anchor, its pyramids against the exact linear cut of the
Detrixhe-Aslam tets; N = 40, Co 0.2, exact normal, both arms) located the error in the quadrature
of a cell whose centre lies a few 1e-3 h from the plane: the ray weight of the pyramid rule has a
layer of that width next to the trace (the rays cross the surface at s near zero on one side of
the trace and not at all on the other), the trace was an exact breakpoint, the layer was not, and
the 12-point rule on the piece missed it by up to 6.4e-5 of the cell per triangle (2.1e-4 in the
cell, 18 to 30 leaves). Fork cc8effa refines the inner integral adaptively per piece (1e-12, depth
20): the worst residual 2.1e-4 -> 3.9e-10 of the cell, the anchor's face shift 2e-4 -> 4e-10, the
one-step L1(alphaf) 4e-6 -> 4.1e-12 (normal arm) and 3.6e-12 (oblique), Linf 7e-10, 59 s per step
at N = 40 (the diagnostic's 927 000 leaves). The remaining 3.9e-10 sits in one triangle with 18
leaves: the kink of the outer sweep where the trace crosses the swept edge, which bisection
resolves at second order only; fork 272dc2c splits the outer sweep at those crossings (the same
exact roots along the edge). Build 55566595; the diagnostic (55566596), the plane test (55566597)
and the sphere ladder (55566598) rerun on it; the partial runs kept aside as `*.innerGauss-*`
and `*.innerOnly-*`. The gate ladder (55557458) runs on, 19 of 27 after seven hours.
The diagnostic on 272dc2c (55566596): the worst anchor residual before the anchor 2.0e-14 of
the cell (the quadrature against the exact linear cut: 0.8776474705299629 against
0.8776474705299703), the anchor's face shift max 8.8e-13 mean 2.2e-14, the surface defect max
1.0e-14, the one-step L1(alphaf) 2.4e-15 (normal arm, Linf 2.5e-14) and 6.5e-15 (oblique,
Linf 4.0e-12), 506 000 leaves (was 927 000), 44 and 38 s per step at N = 40 with the
diagnostics on. The split quadrature is at round-off on the plane; the plane test and the
sphere ladder of variant 3 run on this binary.
The cost: 44 s per step at N = 40 extrapolates to days for the N = 160 plane and the N = 128
sphere cases, and the three forced outer levels (9515ea9, against accidental acceptance at the
edge-crossing kinks) are not needed once those crossings are exact breakpoints. Fork 8e76295
forces one level: the diagnostic (55566844) repeats every digit of 272dc2c (worst cell 2.0e-14,
face shift 8.8e-13 / 2.2e-14, L1(alphaf) 2.4e-15 / 6.5e-15) with 128 400 leaves (was 506 000)
and 13.6 / 12.0 s per step at N = 40 with the diagnostics on (was 44 / 38). The first eleven
plane cases of 272dc2c (N = 20) were at round-off (run maxima of L1(alphaf) 1e-14, no anchor
failure) except the own normal on the normal arm at Co 0.5 (3e-8 after eight steps, the sliver
amplification of the plane loop). Build 55566843; the plane test (55566845) and the sphere
ladder (55566846) rerun on 8e76295, the partial runs kept aside as `*.minDepth3-*`. The
remaining cost is the anchor's cell-volume evaluations (24 pyramids per Illinois iteration);
the exact sphere-tetrahedron overlap (Strobl, Formella, Pöschel 2016) for the control and the
Evrard et al. (2023) closed forms for the paraboloid are the next levers if the N = 128 cases
do not fit the wall time.

Appendix to 10.18 (2026-10-24 evening, the run-time selectable volume rules). Tomislav's
decisions: Kromer and Bothe's method as the general volume rule, the exact sphere-tetrahedron
overlap for the sphere translation case, both run-time selectable; every implemented algorithm
cited in full with its DOI (and the journal version of every arXiv preprint). Fork 038f4d7:
`davofVolumeRule` (RTS, key `volumeRule` of the isoAdvector dictionary) with the rules
`splitQuadrature` (the reference, bit-identical to 8e76295), `kromerBothe` (J. Kromer, D.
Bothe, J. Comput. Phys. 475 (2023) 111840, doi:10.1016/j.jcp.2022.111840, arXiv:2111.01073;
the divergence theorem twice, the paraboloid patch as the line integral of H1 = c t1 - (b11
t1^3/6 + b12 t1^2 t2/2 + b22 t1 t2^2/2) along the conic traces, the wetted face areas by
Green's theorem; the conic in principal form (their Eqs. 26-34) only to order the crossings
and split long arcs, every arc integrated as the graph over its chord with the exact root
along the chord's normal and adaptive Gauss-Legendre 12; fallback per polyhedron to the split
quadrature, counted; `davofKromerBothe.H`) and `exactSphere` (S. Strobl, A. Formella, T.
Pöschel, J. Comput. Phys. 311 (2016) 158-172, doi:10.1016/j.jcp.2016.02.003, through their
MIT header-only reference implementation vendored as `src/VoF/davof/thirdParty/overlap`,
Eigen 3 from `EIGEN_INC`, set by `etc/davof-env.sh`; the cell as the centre-face-edge
tetrahedra, the prism as three tetrahedra per fan triangle). The anchor, the flux, the face
update and the defect all go through the selected rule; the Info line gains "; volume rule
<name> fallbacks N" (converter columns volumeRule, nRuleFallback; leia b9a1e935 + 877284a0:
the token TPF_VOLUME_RULE, default splitQuadrature, in both templates and parameter files).
Studies (predictions in the configs): `planeTranslation3D_hexCurvedDebugKB` (the one-step
plane diagnostic with kromerBothe: must reproduce the linear cut to round-off, no fallbacks,
cheaper than 13.6 / 12.0 s per step; 55573931), `sphereTranslation3D_hexRuleKromerBothe`
(variant 3 rows exact / ringArea at N = 32, Co 0.2, split against kromerBothe: P-KB1 agreement
to 1e-9 relative, P-KB2 fallbacks below 1 %, P-KB3 a third of the time; 55573932),
`sphereTranslation3D_hexRuleExactSphere` (the control, split against exactSphere: P-ES1 the
gate holds, P-ES2 the defect agrees, P-ES3 a third of the time; 55573933), all behind the
cluster build 55573930 (Eigen 3.4.0 downloaded to ~/OpenFOAM/thirdparty/eigen on the cluster
as on the laptop). The serial ladders (55557458, 55566845, 55566846) run on unchanged. The
MPI exchange of the surfaces follows the rules.
Results so far. `hexRuleExactSphere` (55573933): the exactSphere rule holds the gate with the
split quadrature's digits (L1(alphaf) 1.59e-10 at step 1, 2.7e-16 at step 2, 1.9e-14 at the
end, Eshape 3.5803e-4 in both, min alpha -9.7e-13 against -2.8e-13), P-ES1 and P-ES3 held
(0.090 s per step against 0.450, diagnostics included); P-ES2 falsified in the informative
direction: the surface defect is 6.6e-12 in L1 with the exact overlap against 2.7e-6 with the
split quadrature at the templates' depth 9, so the initialisation's cell fractions agree with
the exact sphere to 7e-12 and the residuals attributed to it (3e-6, 7e-9) were the ray
quadrature's floor at finite depth (preprint sentence corrected). `hexCurvedDebugKB`
(55573931): on the normal arm the kromerBothe rule reproduces the exact linear cut
(0.4575043255096169 against 0.4575043255096162), no fallbacks, L1(alphaf) 2.1e-15, 24 656
leaves and 0.25 s per step (was 13.6); on the oblique arm (U along x) the first step's fluxes
are wrong (alpha to 2.8 after bounding, 184 cells corrected): a prism configuration of the
axis-aligned displacement is mis-integrated; fork 955362b adds the per-prism comparison with
the split quadrature (key volumeRuleDebug) and the diagnostic reruns (55574157 after build
55574156). Fork 955362b also carries the parallel curved flux (the surfaces exchanged per
processor face, one side computes, syncProcPatches copies, counters reduced); its check is
`sphereTranslation3D_hexParallel` (np 4, both smokes' rows and rules, P-PAR1 round-off
agreement with the serial references).
The oblique-arm defect located and fixed (fork 1bb9724): the twelve mismatching prisms of the
diagnostic were all faces normal to y or z under the displacement (2e-5, 0, 0), whose d.Sf was
8.7e-28 instead of zero and passed the exact-zero test; the flat prism built for them is not a
closed polyhedron (top and bottom offset within one plane, the sides degenerate), so the face
sum of the divergence theorem does not cancel and gave up to 5e-14, five percent of the cell
volume, per face, while the split quadrature multiplied the same prisms by their zero
thickness. The sweep test is relative now (1e-14 of |d||Sf|) in the caller and in the rule,
and the rule falls back to the split quadrature, counted, where its volume leaves [0, V] by
more than 1e-9. Diagnostic on 1bb9724 (55574588): the normal arm unchanged (L1(alphaf)
2.1e-15), the oblique arm at round-off (L1(alphaf) 4.5e-15, Linf 2.7e-12, min alpha -8e-16,
7 fallbacks of about 6000 faces). The Kromer-Bothe sphere smoke reruns on 1bb9724 (55574594;
the run on 038f4d7 kept aside as `*.degenerate-*`). One more prism slipped through the 1e-14
sweep test (d.Sf 3e-27 of a face normal to the displacement: the zero components of the face
area vectors carry 1e-14 of round-off); the threshold is 1e-10 of |d||Sf| (fork 31028dd).
The four-processor check (`hexParallel`, 55574223, on 955362b): every case ran to the end,
conservative and bounded, the control's gate held (end L1(alphaf) 2.0e-14, 0.11 s per step
with the exactSphere rule), but the agreement with the serial runs was not at round-off: the
control's first step 2.33e-10 against 1.59e-10 and the variant 3 row 7 % off in L1 at step
64, with the norm over 1708 faces against 1668 and 3332 faces set against 3240. Mechanism:
under the translation along x the faces normal to y and z have phi = 0 exactly; both sides of
a processor patch saw themselves upwind by phiF >= 0, both computed the face fraction with
their own surface, the sync swapped the two values, and areaFractionError counted the
processor faces on both sides. Fork 164691d: a zero-flux processor face goes to the owning
side of the patch (the serial rule gives it to the owner cell), and the norm counts a
processor face once, on the owning side, adjacent when either cell is an interface cell (the
remote flag swapped across the patch). The check reruns (55576072 after build 55576071; the
first run kept aside as `*.zeroFluxTie-*`).
`hexRuleKromerBothe` (55574594, on 1bb9724): variant 3 at N = 32, Co 0.2 on the exact state,
160 steps, split quadrature (depth 9) against kromerBothe. Exact normal: L1(alphaf) at step 1
identical (2.581510e-4), at the end 5.173e-4 against 5.205e-4 (0.6 %), Eshape 3.5803e-4 to
twelve digits in both, the surface defect 5e-14 and 4e-14 (each rule consistent with its own
anchor), min alpha -5.6e-14 and -8.7e-19, no fallbacks, no linear cuts; ring normal: 5.6451e-3
against 5.6472e-3 (0.04 %). Cost: 37.6 s per step (split, 5334 s total) against 0.21 s
(kromerBothe, 36 s total), a factor 180; the split quadrature's cost on the sphere is the
adaptive resolution of the silhouette kinks of the pyramids, which the face-based rule does
not meet. P-KB1 (agreement to 1e-9) falsified, P-KB2 and P-KB3 held; whether the 0.6 % is the
split quadrature's depth-9 floor (2.7e-6 of V on the control) is decided by
`hexRuleDebug` (55577404, one step with the debug statistics at depth 9 and 14; prediction:
the difference falls with the depth). Decision: the split-rule sphere ladder (55566846; 8 of
36 cases after 4.3 h, the N = 128 cases unable to finish in 48 h at 600 s per step) cancelled
and kept aside as `*.splitRule-*`; the variant 3 ladder resubmitted with the kromerBothe rule
(55577406 after build 55577403; the N = 128, Co 0.1 case estimated at about 1.2 h).
`hexRuleDebug` first run (55577404): the split quadrature gives the same prism volumes at depth
14 as at depth 9 (converged by its own test) and the kromerBothe rule differs from it by up to
5.3e-6 of the prism volume (mean 1.3e-7) on a few x-normal prisms while the cell volumes
agree to 6.3e-9 (mean 2.5e-11); since the split quadrature and the exact overlap agreed to
6e-12 in the shape error over 160 steps of the control, the split quadrature is the reference
and the Kromer-Bothe PRISM is off at the 5e-6 level (the cells are right): the prediction of
the config falsified. Second run (55578132, fork 93149e3): the knobs kromerBotheMinSplit 1 | 8
(the arc quadrature's convergence) and kromerBotheFan true | false (planar faces whole) to
locate the defect in the side parallelograms or the arcs.
Parallel, second run (55576072, fork 164691d): the control agrees with the serial run at
round-off (the first step's 1.588e-10 identical, the end 1.928907e-14 against 1.928920e-14,
the largest relative difference 9e-4 at a step with L1 1.9e-15); the variant 3 row 0.3 % apart
at worst (step 98) and 6e-5 at the end, with two faces fewer processed: the second ring of a
processor face saw only the local cell's face neighbours, and a face between a remote
candidate and a local non-candidate was processed by nobody. Fork 91729ae exchanges per patch
face the candidate flag and the closest surface of the cell's face neighbours with its
distance, so the serial rule holds across the boundary; third run 55578374 after build
55578373 (the second kept aside as `*.localRing-*`).
Third run (55578374): the face counts match the serial run (3240 at the first step; 9 steps
with a different count), the control at round-off, but the variant 3 row still 0.29 % apart
at step 98; the per-step comparison shows the two runs apart by 2.8e-10 at step 1 (round-off:
the anchor's face shift differs in the eleventh digit), 1.1e-6 at step 2, 6.7e-5 at step 3 and
1e-5 to 2e-3 from then on without further growth, the interface-cell counts identical at
every step. A round-off difference amplified a million-fold in two steps and then bounded is
a discontinuous choice in the loop: the second-ring search takes the closest surface among
the face neighbours by `d < dMin`, and on the Cartesian mesh with the sphere centred on a
cell corner two surfaces are often at the same distance, so the first considered wins (the
local one in parallel, the lower cell index in serial); a different surface changes that
face's fraction by O(h^2). Fork c7b2058 breaks ties within 1e-9 by the surface origin
lexicographically (order-independent); the serial smoke (55582019) and the parallel check
(55582020) rerun on the same binary after build 55582018 (the earlier runs kept aside as
`*.ringTies-*`). The Kromer-Bothe ladder (55577406) started on 93149e3 and its later cases
load whatever library the cluster build last wrote (the version stamp per case records
which); it is a dry run and restarts on the final binary once the tie-break and the
brute-force comparison are in.
Fourth parallel run (55582020, the tie-break): no digit changed in either the parallel or the
serial run (both reproduce their earlier values exactly), so ties never occurred and the
difference is deterministic. Its signature, 2.8e-10 at the first step when every surface
still coincides with the sphere and 1e-4 to 1e-3 from the third, is a different surface on
some faces: the zero-flux faces (two thirds of the processor faces under the translation
along x) took the face-owner cell in serial, the lower cell index of the undecomposed mesh,
and the patch-owning side in parallel, an unrelated rank. Fork 2727892: in serial and in
parallel a zero-flux face goes to the cell with the lexicographically smaller centre (the
neighbour centres across a patch from patchNeighbourField); the serial smoke (55582697) and
the parallel check (55582698) rerun on this binary after build 55582696 (the earlier runs kept
aside as `*.tieBreak-*`). Fifth run: the convention changed the parallel result (end 5.17254e-4
against 5.17280e-4) and halved the worst difference (8.7e-4 at step 52) but left the pattern:
2.8e-10 at step 1 with the anchor's face shift in its eleventh digit, 1e-4 by step 3, 1e-5 to
1e-4 afterwards; the step-1 difference is the same as in every run, consistent with the ring
tensor's summation order across processors (a round-off difference that cannot be removed).
Whether the loop amplifies round-off a million-fold within two steps is decided in serial
by `sphereTranslation3D_hexNoise` (two serial runs differing only in curvedTolRel by 1 %;
prediction in the config): if they differ by 1e-5 or more from step 3, the loop has a
round-off noise floor and the parallel check is as good as serial reproducibility allows.

Appendix to 10.18 (2026-10-24 night, the harvest after a day's suspension of the session;
all SSH watches had died). (1) The split quadrature's defect, settled: in the self-test boxes
that contain the silhouette its integrand is right (the segment fraction against the exact
liquid length on a 60 x 60 grid agrees to the reference's own band width, 5e-7 of dx) but its
value depends on the sweep direction and the triangulation (fan 0.4904706, sweep reversed
0.4905202, the face's two diagonal triangles 0.4904690, exact 0.4905208 of the prism) and
it accepts with 38 to 60 leaves where the Kromer-Bothe rule, exact in all 72 boxes and
matching the exact per-face references to 1e-16, is the reference for the paraboloid; the
split quadrature stays the reference on the plane (no silhouette) and is cross-checked by
the exact overlap on the sphere (9e-12). Its early acceptance at the silhouette is open;
it is the fallback only. (2) The round-off test's first form was void: curvedTolRel 1e-11
against 9.9e-12 left the two serial runs bitwise identical (L1 3.710221e-4 both after 16
steps); the second form perturbs the sphere centre by 1e-13 (55608426). (3) The
Kromer-Bothe ladder dry run (32 of 36 cases, cancelled; kept aside as `*.dryRun-*`): the
exact and ring rows without fallbacks at 0.2 s per step (N = 32), 0.9 s (N = 64) and 5 to
8 s (N = 128; the N = 128, Co 0.1 cases in three hours); the own-normal row aborted at every
N and Co (steps 62 to 331) and the row with the ring normal below 0.1 h^2 at Co 0.5 (steps
57, 67, 79; at Co 0.1 and 0.2 it completed at N = 32 and 64), both with hundreds to 26 000
fallbacks per step to the split quadrature on their wild surfaces and single steps of up to
27 000 s; fork 7845dd2 caps the fallback (1e-8, depth 6, clamped to [0, V]). (4) The
split-rule control ladder (55557458): 26 of 27, the N = 128, Co 0.1 own-normal case stopped
by the 24 h limit at 121 s per step; the split-rule plane test (55566845): 44 of 48, the
exact and ring rows at round-off everywhere (run maxima of L1(alphaf) below 8e-14), the
own-normal row drifting (3e-8 to 8.5e-2 with 23 anchor failures), its four unfinished cases
own-normal cases at N = 80 and 160 stalled by the split quadrature on wild surfaces (kept
aside as `*.splitRule-*`). (5) The three ladders restarted on the final binary 7845dd2
after build 55608481: the plane test (55608482) and the sphere ladder (55608483) with
kromerBothe, the control (55608484) with exactSphere; configs' headers carry the split-rule
runs' results and the dry run's. (6) The round-off floor of the loop (`hexNoise`, 55608426,
two serial runs with the sphere centre 1e-13 apart, kromerBothe, 16 steps): 1.3e-10 of
L1(alphaf) at step 1, 2.0e-6 at step 2, 1.5e-6 at step 3, then 1e-9 to 2.4e-7, interface
counts identical. So the loop does amplify round-off a million-fold within two steps, to a
floor of about 1e-6, and the parallel runs' 1e-4 to 1e-3 were a hundred times above it: a
systematic difference remained, and the split quadrature's silhouette value, which depends
on the sweep direction, supplies it, because the fan of a processor face is traversed in
reversed order on the non-owner side; the two sides integrate the same prism to values
5e-6 of its volume apart. Sixth parallel run (55608669; a first submission, 55608551, went
out with the old config before the push and was cancelled) with the kromerBothe rule against
the ladder's serial case 00004 on the same binary; prediction P-PAR3 in the config: agreement
within the serial floor. RESULT (55608669): against the serial run of `hexNoise` (16 steps,
the same binary up to the fallback cap, which no fallback-free run touches) the four-processor
run differs by 2.8e-10 at step 1 and at most 3.6e-7 (step 4) afterwards, no step above 1e-6,
interface counts and mass identical, min alpha -1.8e-18: P-PAR3 holds, the parallel curved
flux agrees with serial within the loop's round-off floor (the 160-step comparison with the
ladder's case 00004 follows when that case is in). 160 steps in 16 s on four processors
(0.18 s per step, against 0.3 s serial: the N = 32 case is too small to scale). The sensitivity itself is a
property of the second-ring rule worth stating: runs that differ in round-off differ by up to
1e-3 of L1(alphaf), below the ladder's resolution of orders but above a bitwise comparison.
The `hexRuleDebug` second run (55578132): neither kromerBotheMinSplit 8 nor kromerBotheFan
false moves a digit of the 5.316e-6 prism maximum, so the arcs and the fan are
self-consistent; third run (55582004, fork 685a6e9) prints a brute-force midpoint-grid value
(n = 200, 400, 800, Richardson) of every printed mismatching prism as the third opinion:
inconclusive, the midpoint grid scatters at 1e-5 of the prism volume on an integrand with
kinks. Fourth run (55582053, fork 3503079): the split quadrature against the exact
sphere-tetrahedron overlap on the same prisms with the exact SPHERE as the surface agrees to
9.4e-12 of the prism volume over 556 prisms and to 3.0e-12 over the 36 equatorial ones (the
faces at the sphere's equatorial plane, where the segments are tangent to the surface and the
split rule's integrand has the silhouette kink it does not mark): the split quadrature is the
reference even there, and the Kromer-Bothe PRISM is off by up to 5.3e-6, one-signed, at the
equatorial prisms (the mismatching prisms are all at x = 0.5 under the displacement along
x). Fifth run (55582136, fork 2c8daf5): a self-test at the rule's construction against an
exact reference, thin axis-aligned boxes (dx = 0.2 h, h = 1/32) under the axis-aligned
paraboloid z = -7 (x^2 + y^2)/2, the equatorial configuration exactly (the traces on the
side faces are parabolas, on the top and bottom circles), the reference exact in x and
adaptive in y, with the per-face breakdown of every failing box. RESULT: the Kromer-Bothe
rule is exact (1e-15 of the prism) on all 36 boxes, the split quadrature at the run's
settings off by 2.3e-8 (box 15) and 8.7e-9 (box 32), i.e. an unmarked kink of the split
rule's sweep (a trace tangent to a sweep line) accepted early. The axis-aligned
configuration does not reproduce the 5e-6; the sixth run (55582183, fork 33836c8) adds a
tilted frame (e3 with 0.1 and 0.3 rad along the thin direction, 0.33 rad about it) and
b12 = 0.5, against the split quadrature at 1e-15 of the prism and depth 20. RESULT: all
cases with a tilt along the thin direction (a = 0.1, 0.3) agree to 5e-15, as do the a = 0
cases whose box sits at t1 = 0.02; the six cases with a = 0 AND the box straddling t1 = 0
(whichever b and zShift) have the Kromer-Bothe rule off by 3.2e-5 to 5.1e-5 of the prism
while the split quadrature agrees with its tightened version to 1e-10. So the defect needs
the frame axis exactly perpendicular to the thin direction and the box across the surface
origin's plane t1 = 0 (with b12 = 0.5 the parabolic traces on the faces normal to y then
carry their vertex inside the box). Seventh run (55582761, fork afc0008): exact per-face
references for the axis-aligned frame (the wetted area of every box face and the patch
integral int_S g, exact in one direction and adaptive in the other) next to the rule's
per-face terms, to name the defective term. RESULT (reversing the attribution): in the three
failing boxes the Kromer-Bothe wetted areas of all six faces, the face sum, the line integral
and the volume agree with the exact references to 1e-16 (e.g. V 2.99390157064e-06 both)
while the split quadrature, at the run's settings and tightened alike, is 5e-5 of the prism
below (2.99359526506e-06): the SPLIT quadrature is the one off, consistently, in prisms that
contain the silhouette of the surface along the sweep direction (the line where the segments
are tangent to the surface, at x = -b12 y/b11 inside the box only when the box straddles
t1 = 0), which it leaves unmarked; on the sphere control that line lay exactly on the
equatorial face plane x = 0.5 and the trace breakpoints caught it, hence the 9e-12 agreement
with the exact overlap there, while the paraboloid's frame at the PLIC centroid puts it
slightly inside the equatorial prisms. A value the split rule converges to with every
tightening is not a resolution problem; the integrand or the breakpoints are wrong near the
silhouette (under inspection in davofCurvedGeometry.H).

Appendix to 10.18 (2026-10-25, the control ladder with the exact overlap, 55608484, 70 min,
tables committed as leia 9e262ff). 24 of 27 cases complete: P-X1 HELD at every N and Co: the
face fractions exact to 1e-14 from the second step (L1 at the end 1.9e-14, 9.1e-14, 3.3e-13
for N = 32, 64, 128 at Co 0.2; the run maxima 1.6e-10, 1.9e-11, 2.4e-12 are the first-step
linear cuts of grazing faces, falling at third order, and absent at Co 0.5 where no face
grazes), bounded (min alpha -1e-12 to -1e-14), conservative, the surface defect against the
initialisation 1e-11 to 2.5e-10 in L1; the centroid second order (1.98) and the shape error
second order (1.98) identically in all three rows, as a flux that does not use the normal
must give. P-X2 FALSIFIED: the own-faces normal on the exactly transported fractions is
9.5e-4, 3.3e-4, 1.4e-4 at N = 32, 64, 128 (Co 0.2), least-squares order 1.40 (pairwise 1.53,
1.27), against the static recovery's second order on the same state (4.2e-5 at N = 160,
2.05, davof_normal_orders_sphereNormal3D.csv); the static value extrapolated to N = 32
agrees (1.1e-3) and the transported one is 2.1 times larger at N = 128. The two measures
differ in the cell set (the transport's wisp threshold) and possibly in the reference point
of the normal (the exact row's own L1(n) is 8e-5 to 1e-5, not zero); which explains the
factor is open and must be settled before the number enters the preprint. The ring normal
is first order as predicted (3.0e-2, 1.7e-2, 7.7e-3; 0.98). Cost 0.1 s per step at N = 32,
0.5 to 0.8 s at N = 64, 3 to 6 s at N = 128 (the split quadrature: 121 s). The three N = 128,
Co 0.1 cases aborted at step 29 on the overlap library's debug-only assertion ("negative
volume detected": a thin prism tetrahedron's overlap beyond [0, V] by more than sqrt(eps)
V); fork 3f32320 disables the assertions as a release build does and clamps the tetrahedron
overlap to [0, V]; the three cases rerun (55610001 after build 55610000; the aborted ones
kept aside as `*.overlapAssert-*`). RERUN DONE (2026-10-25 01:50, tables leia e65a334f, 27 of
27): the N = 128, Co 0.1 cases complete over 1280 steps at L1(alphaf) 7.8e-13 at the end
(run maximum 2.4e-12), min alpha -9.8e-15, defect 9.3e-10, 5.6 s per step; every number of
the other rows unchanged. The report script skips cases moved aside with a suffix inside a
study folder (leia c5653553), which the first re-score had counted as crashed duplicates.

Appendix to 10.18 (2026-10-25 01:10, the paraboloid sphere ladder, 55608483, PRELIMINARY: 23
of 36 cases; the ring and exact rows complete except exact N = 128 at Co 0.1; tables leia
61d6b0c8). The milestone's question is answered: the ring-tensor paraboloid positioned by
alpha_k with the EXACT normal transports the face fractions at order 2.84 per period at Co 0.2
(5.20e-4, 6.67e-5, 1.02e-5 over N = 32/64/128; Co 0.5: 2.87; Co 0.1 over two meshes: 2.97) and
2.76 after the first step (P-P1 HELD, P-P2 HELD above the hypothesis q >= 1.8): the per-step
error does not accumulate (end-to-first-step ratio 2.0, 1.9, 1.8 over N, stationary from the
second step at Co 0.5). Own-faces normal 2.05 (P-P5 HELD), centroid 1.99, shape 1.98, bounded
to -1.1e-13, no anchor failures, no rule fallbacks, anchor shift 1.75e-3 -> 4.0e-5 over N.
With the RING normal: 1.35 per period (5.65e-3, 2.12e-3, 8.71e-4; Co 0.1: 1.38, Co 0.5: 1.29),
1.05 after the first step (the ring normal's tilt sets the per-step order); normal 1.00 at
8.19e-3 (plicRDF 9.20e-3, plane loop 1.09e-2 at N = 128); centroid 2.09 at 2.85e-5 (plicRDF
1.04e-4); shape 2.30e-5 (3.08e-5); bounded to -1.5e-13; anchor failures at most 8 cells per
step (0.45 % at N = 64, Co 0.1: P-P4's 0.1 % clause FALSIFIED for the ring row, HELD for the
exact row); fallbacks to the split rule at most 3 per step. Courant dependence reversed
against the plane loop: at N = 128 the ring row's error rises with Co (8.52e-4, 8.71e-4,
1.22e-3), the exact row is flat. Own normal (P-P3): N = 32 at Co 0.1/0.2 completes without
tripping the guard but at L1(alphaf) 6e-2, normal error 1.15 and min alpha -0.1; Co 0.5
diverges at steps 62/64; the row with the ring normal below 0.1 h^2 at N = 32 completes at
5e-2 with normal errors 0.4 to 0.5; the remaining own-normal cases run with thousands of
capped fallbacks per step. Cost with the per-step diagnostics on: ring row 0.34 / 1.6 / 8.6 s
per step at N = 32 / 64 / 128, Co 0.2. Follow-ups submitted (leia 1e8b89d0, predictions in
the headers): the ring-QUADRIC-normal row of the ladder (sphereTranslation3D_hexParaboloidRingFit,
55611739; the proposal session's question whether a second-order computed normal keeps the
loop near q = 2) and the paraboloid timing study against plicRDF with the diagnostics off
(sphereTranslation3D_hexParaboloidTiming, 55611741). Preliminary scores sent to the proposal
session with the caveat that nothing enters the proposal before the final tables.

Appendix to 10.18 (2026-10-25 02:20, the paraboloid timing study, 55611741, 59 min, tables
leia on origin after the score): the ring-area row of the paraboloid loop against plicRDF on
the exact-sphere state, N = 32/64/128, Co 0.2, three repetitions, diagnostics at the end
only. Per-step medians (cpu/nSteps, includes the start-up): paraboloid 0.126 / 0.546 / 4.47 s,
plicRDF 0.021 / 0.155 / 1.47 s; factors 6.0 / 3.5 / 3.0. Step times of the logs at N = 128:
4.2 against 1.23 s (3.4). The prediction (2 to 6 times plicRDF at N = 128) HELD at 3.0; the
spread on the shared nodes is a factor 1.5 to 1.8 between repetitions (ring 2.43 to 4.47 s,
plicRDF 1.01 to 1.49 s at N = 128). The errors of the three repetitions reproduce the ladder's
digits exactly (L1(alphaf) 5.647061e-3 at N = 32 in all three and in the ladder). The plane
loop's earlier medians (hexTiming2: ring 1.69 s, plicRDF 1.96 s at N = 128) were on other
nodes; the comparison holds within a study only.

Appendix to 10.18 (2026-10-25 02:50, the ring-QUADRIC-normal row, 55611739, 9 of 9, tables on
origin after the score). All four pre-registered predictions HELD: P-RF1 bounded at every N
and Co (min alpha -2e-14); P-RF2 the transported normal 1.34e-3, 3.61e-4, 1.63e-4 at Co 0.2
(ring-area row 8.19e-3 at N = 128, plicRDF 9.2e-3: fifty times below), order 1.52 (pairwise
1.89 / 1.15, at the margin of the 1.5 clause and falling on the finer pair); P-RF3 q per
period 2.11 at Co 0.2 (8.75e-4, 1.37e-4, 4.73e-5; pairwise 2.68 / 1.53), 2.24 at Co 0.1, 1.93
at Co 0.5, first-step order 1.92 (end-to-first ratio 3.2, 2.8, 2.5 over N); P-RF4 no fit
fallback, no ring fallback, no anchor failure in any step of any case, rule fallbacks at most
2 per step. Centroid 2.00 at 2.57e-5 (the control's value), shape 1.98 at the control's
value, cost 4.5 s per step at N = 128 with the diagnostics on, as the ring-area row. Reading:
the closed loop's order is the order of the normal fed back; the ring quadric's normal is a
computed normal that keeps q at 2 over a period, against 1.35 with the ring-area normal and
2.84 with the exact one, and the pairwise orders say its own order falls toward one on the
finer pair, which the face fractions follow. The erratic behaviour of this normal in the
plane-clipped loop (fit failures in 1700 cells per step) is absent under the surface's own
flux. Preprint: paragraph written into Section 7 (untracked); the row is in CROWS of
make_table_advection.py. Sent to the proposal session.

Appendix to 10.18 (2026-10-25 03:40, the plane test with the kromerBothe rule, 55608482,
PARTIAL: 35 of 48 cases, N = 160 and the own-normal rows still running; gate table on origin,
e262e1a4). The gate is NOT held by the Kromer-Bothe run: the exact row passes at N = 20 and
40 (1e-14), reaches 1.4e-12 at N = 80 (Co 0.2) and 1.6e-6 at N = 160 (Co 0.5, run maximum;
3e-12 at the end); the ring row passes at N = 20 on both arms and at N = 40 on the normal arm
(2e-14), is at 1e-12 at N = 80 on the normal arm and at 6e-9 (N = 40), 7.5e-6 and 1.1e-5
(N = 80), 3.7e-6 (N = 160) on the oblique arm. The cause is in the counters: the rule falls
back to the capped split quadrature (1e-8, depth 6) in thousands of prisms per step on the
finer meshes (exact row: 0 at N = 20, 1 to 16 at N = 40, 1303 to 4010 at N = 80, 43779 at
N = 160; ring row oblique: 250 at N = 20, 2614 and 3307 at N = 40, 12365 and 13849 at N = 80,
69834 at N = 160), and the capped fallback is not exact on a plane while the uncapped split
rule is (the split-rule run of the same study, kept aside as *.splitRule-*, held the gate at
1e-14 up to N = 160 for both rows). On a plane the ring tensor is zero to round-off, every
trace is a line, and the rule should reduce to the exact polygon cut; which check rejects the
flat traces is not visible from the counters. Fork 01ee5d4 counts the fallbacks by reason
(conic, point, root, gradient, area, volume) and prints them per step; diagnostic study
planeTranslation3D_hexParaboloidDiagKB (55614649 after build 55614648; four cases, N = 80,
Co 0.5, exact and ring rows, both arms; prediction in the header: the chord-normal root).
Consequence for the records: the plane gate statement of the preprint and the proposal rests
on the split-rule run (valid: the same loop with the other volume rule, which is exact on
planes); the Kromer-Bothe run's plane table enters only after the fix, as the rule's own
test. The sphere ladder is unaffected (fallbacks 0 to 3 per step there) but the own-normal
rows' thousands of fallbacks per step may share the cause. Proposal session informed.
DIAGNOSED (55614649, 55615537; fork 01ee5d4, a9e20cc): every fallback is the AREA check, and
the printed faces (N = 40, Co 0.5: 326 and 2647 per step for the ring row, 5 for the exact
row's normal arm, none on its oblique arm) carry a LINE trace (33 to 40 of 40 printed; the
rest parabolas of round-off curvature): the ring tensor on the plane is 1e-10, the scaled
curvature 4e-19 against 1e-5 is classified as a line, and the chord-normal quadratic of the
arc integrand has a leading coefficient at round-off with one root on the chord and the
other at 1e9 face sizes; the root was chosen by the side of the chord the arc's midpoint lies
on, which for a flat arc is round-off, so the far root was taken in about half the faces and
the arc area came out at 1e11 to 1e13 times the face area, caught by the range check and
sent to the capped fallback. The first diagnostic's prediction (the root's discriminant)
named the right place for the wrong reason; the second's (an eccentric conic) was wrong: the
kind is the line. FIX (fork 748e401): the side decides only when the midpoint is off the
chord by more than 1e-9 of the face size, otherwise the root nearest to the chord is taken;
curved arcs (sagitta Ls^2/R, far above the threshold) are untouched, so the sphere ladder's
exact, ring and ring-quadric rows stand (their 0 to 3 fallbacks per step were short arc
pieces of the same kind, now resolved). RERUN: the Kromer-Bothe plane run and the second
diagnostic moved aside as *.kbArea-*, both resubmitted after the cluster build (the
diagnostic as the verification: zero fallbacks expected; the plane test with the prediction
of the split-rule run: the exact and ring rows at round-off at every N and Co). VERIFIED
(55616010, fork 748e401): zero fallbacks in all four cases over the whole run, the
quadrature leaves per step down from 1.6e6 to 2.4e7 to 2e3 to 6e3 (the capped fallbacks were
the cost); the gate at 6.9e-14 to 1.0e-13 on all four cases (the ring row's oblique arm was
3.1e-12 before). The plane test rerun is 55616011.

Appendix to 10.18 (2026-10-25 06:50, the cluster cleared and the sphere studies rerun on the
fix). The job list showed 96 own jobs: 71 solve jobs of the drivers of 2026-10-23 (the
split-rule and dry-run sphere ladders, studies long moved aside) still running after two
days (own-normal cases of the uncapped-fallback era, single steps costing hours), the old
Kromer-Bothe plane driver 55608482 with 11 children (its study moved aside at 05:13, so the
driver could not have collected them), and the sphere driver 55608483 with its five own-normal
children at t = 0.08 to 0.27 after 8.7 h (binary before the flat-arc fix). All 90 cancelled
by explicit job id (`cancel_stale.sh`; the watch scripts list drivers by name only, which is
how the 10-23 solves went unnoticed: a lesson, the watch now lists every own job). The sphere
ladder and the ring-quadric study moved aside as *.preFlatArc-* (their exact, ring and
ring-quadric rows are the scored ones above, 0 to 3 fallbacks per step) and both resubmitted
on the fixed binary (fork 748e401) so that the whole ladder is on one binary, with the
own-normal rows expected to run faster without the flat-arc fallbacks; the predictions of
the configs are unchanged, and the scored rows are predicted to reproduce their digits up to
the 0 to 3 resolved prisms per step.

Appendix to 10.18 (2026-10-25 07:30, the plane rerun on the flat-arc fix, 55616011, 43 of 48
at the score, own-normal N >= 80 still running; tables on origin). The exact row holds the
gate at every N, Co and arm (16 of 16; 7e-15 to 2.5e-13, the run maxima growing with N as
round-off does); the ring row holds it in 14 of 16 (8e-15 to 2.5e-13) and misses it on the
oblique arm at N = 160 (7.6e-10 at Co 0.2, 3.1e-10 at Co 0.5, against 3.7e-6 before the fix
and below 8e-14 in the split-rule run): there 3 to 4 faces per step in 4 to 5 steps fall
back on a DEGENERATE conic, the remaining classification gap: the ring tensor's round-off
curvature rotates the principal axes of a line trace onto its direction, one curvature and
the slope along that axis are both at round-off, and the conic B u^2 + 2 l u + K = 0 in the
other coordinate is two parallel lines, the second at -2 l/B, 1e10 face sizes away. Fork
9dbca10 classifies this as the near line when |B K| <= 1e-6 l^2 (the root in the stable
form); third diagnostic planeTranslation3D_hexParaboloidDiagKB3 (the two failing cases;
prediction: zero fallbacks, gate at 1e-13). The own normal fails the gate at every N but
N = 20, Co 0.2 (as in the split-rule run: 3e-8 at N = 20, Co 0.5, 8e-2 at N = 40, Co 0.5,
6e-3 at N = 80 on the oblique arm), with fallbacks of every reason on its wild surfaces.
Once the third diagnostic verifies, the final binary is 9dbca10 and the plane test, the
sphere ladder and the ring-quadric study are rerun on it once more, so that every table of
the preprint stands on one binary. VERIFIED (55618726, 2026-10-25 08:30): zero fallbacks in
both cases over all 160 and 64 steps (85000 quadrature leaves per step against 2.4e7 with
the fallbacks). FINAL RERUNS on fork 9dbca10 (cluster build 55618725): the intermediate runs
moved aside as *.on748e401-* (the plane run's own-normal N >= 80 cases cancelled unfinished),
plane test 55619126, ring-quadric study 55619127, sphere ladder 55619128; predictions as in
the configs, and the scored rows of the sphere ladder (exact 2.84, ring 1.35, ring quadric
2.11 per period) are predicted to reproduce their digits (their 0 to 3 fallbacks per step
were flat arc pieces, now resolved). Lesson from the cancellations: `ssh host bash -s "$X"`
splits a multi-id string into separate positional parameters (ssh joins the arguments with
spaces), so only $1 arrives; the id lists go into the command string (`cancel_ids.sh`).
BUT the third diagnostic's gate: with zero fallbacks the ring row's oblique arm at N = 160
still ends at 3.0579825799923463e-10 at Co 0.5, the SAME digits as with the four fallbacks of
the 748e401 binary, and at 2.6e-9 at Co 0.2 (7.6e-10 before), the transported ring normal at
8e-10 and 8e-9; the exact-normal row on the same binary is at 2.5e-13 and the split-rule run
of the same case below 8e-14. The residue is therefore not a fallback. Hypothesis (fourth
diagnostic planeTranslation3D_hexParaboloidDiagKB4, prediction in the header): the rule's
per-prism values differ from the split rule's at round-off (1e-14) and the closed loop with
the ring normal amplifies that difference at N = 160 (the sphere's measured round-off floor:
1e-9 to 2e-7 from a 1e-13 perturbation), which the exact-normal row cannot show because its
frame is prescribed; the alternative is a 1e-11 floor of the rule itself. The diagnostic runs
the failing case with volumeRuleDebug (|kb - split| per prism and cell, 8 steps) and its
split-rule twin over the full run. RESULT of the debug case (55619345, 8 steps, 131 s per
step with the comparison): every PRISM volume of the Kromer-Bothe rule is within 4.9e-14 to
6.3e-14 of the split quadrature's (mean 3.2e-15 over 28000 to 29000 prisms per step), but the
CELL volumes, which position the surface through the volume anchor, disagree in a few cells
per step: the maximum over the 25000 cells per step is 2.1e-10 of the cell in steps 3 and 5,
1.2e-11 in steps 1 and 7, and 3e-14 in the other four steps (mean 5e-15 to 2.4e-14). The
residue of the face fractions in this case (3e-10) is therefore the anchor's: a few cell
volumes off by 2e-10 shift the surface by 2e-10 h, and the ring normal carries it along.
The per-prism prediction of the fourth diagnostic held; the cell volumes name the defect's
place but not its cause (which face of the cell polyhedron; the prisms, built from the same
face routine on the same surface, are exact). Fork commit after 9dbca10 (debug branch only:
the first twelve cells per step above 1e-12 are printed with the per-face breakdown); the
diagnostic reruns. NOTE on the binaries: this rebuild happens while the final reruns
(55619126/27/28) run; the change is inside `if (debug_)`, so the cases that start on the new
library compute the same digits as the ones on 9dbca10, and the per-case tpfCommit stamp may
show either.

Appendix to 10.18 (2026-10-25 10:35, the FINAL ring-quadric study, 55619127, 9 of 9 on fork
9dbca10, one case stamped 8329439 as noted; tables on origin). Every case reproduces the
748e401-era digits exactly except N = 128 at Co 0.1 (5.06255e-5 against 5.06254e-5, a relative
2e-6: that case had 2 fallbacks per step before, now 0, so the loop's round-off floor moved
it); the orders are unchanged: q 2.24 / 2.11 / 1.93 per period, normal 1.67 / 1.52 / 1.31,
centroid 2.00, zero fallbacks, zero anchor failures, min alpha -2e-14. The ring-quadric row's
numbers in the preprint, the proposal and the messages to the proposal session stand.

Appendix to 10.18 (2026-10-25 10:50, the split-rule twin, 55619346): the ring row, oblique
arm, N = 160, Co 0.5 with the SPLIT quadrature on the same binary (9dbca10) ends at
L1(alphaf) 2.75e-13, normal 4.07e-13, over the 64 steps: the gate held. So the loop with the
ring normal does not amplify round-off to 3e-10 here; the Kromer-Bothe run's residue is the
rule's own: the few CELL volumes per step off by up to 2e-10 of the cell (fourth diagnostic),
which position the surface through the anchor. The fourth diagnostic's prediction is
therefore FALSIFIED in its conclusion (the per-prism floor and the twin came out as
predicted, but the cell volumes did not): a defect of the rule in the cell polyhedron, not
in the prisms built from the same face routine. The per-cell print (fork 8329439, study
rerunning as 55621064) names the face.

Appendix to 10.18 (2026-10-25 11:00, the FINAL sphere ladder and plane test on fork 9dbca10,
55619128 and 55619126, PARTIAL: the exact and ring rows complete in both, the own-normal rows
still running; tables on origin 5fdc7495, 685ce0aa). SPHERE: the exact row (9 of 9) and the
ring row (9 of 9) reproduce the scored digits (ring N = 64, Co 0.2: 2.118872e-3 against
2.118873e-3, the loop's floor where the 1 to 3 fallbacks per step are now resolved; exact
N = 128, Co 0.1 now 1.098e-5 as before) with ZERO rule fallbacks in every case; the orders
stand (exact 2.84, ring 1.35 per period). The own-normal rows now run at normal speed
(fallbacks in tens to hundreds of prisms per step, not thousands: the flat-arc defect was
most of their cost): the own normal completes at N = 32, Co 0.1 and 0.2 at L1(alphaf) 6e-2
with normal error 1.15 and diverges at step 266 (N = 64, Co 0.2), 208 (N = 128, Co 0.2), 63
and 65 (N = 32 and 64, Co 0.5); the row with the ring normal below 0.1 h^2 completes at
N = 32, Co 0.1 and 0.2 at 4.4e-2 and 5.2e-2 (normal 0.39 and 0.48); the rest pending. PLANE:
the exact row holds the gate in 16 of 16 (7e-15 to 2.5e-13), the ring row in 14 of 16, the
two misses being the oblique arm at N = 160 (2.6e-9 at Co 0.2, 3.1e-10 at Co 0.5: the
Kromer-Bothe cell-volume residue above, the split-rule twin of the Co 0.5 case at 2.75e-13);
the own-normal cases pending.

Appendix to 10.18 (2026-10-25 13:00, the PROFILE of the paraboloid loop on Lichtenberg, by a
profiling agent at Tomislav's request; OpenFOAM profiling trees of the timing study, perf with
DWARF call graphs, and chrono counters in a separate instrumented copy of libVoF under
/work/scratch/tm83tomy/davof/profile/, production library and studies untouched, nothing
committed; jobs 55623213 to 55623490). Ring row, N = 64 (1760 interface cells, 12850 faces set
per step, 4290 with flux), serial, one node: step 0.53 s, of which advect 0.48 (plicRDF 0.079):
the VOLUME ANCHOR 0.273 s = 57 % of advect (6.2 cell-volume evaluations per interface cell per
step: 1 start + 1.46 bracket + 3.73 Illinois; each evaluation 30 us = 24 fan triangles); the
anchor's two FACE-FRACTION DIAGNOSTICS (the "fit residual" before and the "face shift" after
the anchor) 0.067 s = 14 %; the PRISM volumes 0.042 s = 9 % (11 us per prism, 12 fan faces);
the FACE FRACTIONS 0.032 s = 7 % (2.8 us per face; two thirds of them on zero-flux faces);
second-ring search 0.2 %, ring normal 0.5 %, tensor fit 0.8 %, bounding 1.5 %, reconstruct
3 %. N = 128: step 4.34 s, advect 3.84 (plicRDF 0.89), anchor 2.08 (54 %), diagnostics 0.52,
prisms 0.35, fractions 0.26. Diagnostics ON (the ladder's setting) add 0.30 s/step at N = 64,
0.24 of it areaFractionError recomputing the exact sphere state every step. perf self time:
kbIntegrateFace's onArc lambda 17 %, kbIntegrateFace body 16 %, cellSurface::value 7.4 %,
kbFace::setFrame 3.9 %, the allocator family 13 % (Lists and std::function per face), the
adaptive recursion 3.3 %, conic2D::at 2.8 %, sincos 2.3 %. MEASURED remedy: whole planar faces
instead of the fan (`kromerBotheFan false`, the knob exists): step 0.67 -> 0.37 s at N = 64
(-45 %), 3.1 -> 1.9 s at N = 128 (-40 %), anchor 2.7 times cheaper, prisms 1.7 times, numerics
changed at round-off only (L1 0.00195336 -> 0.00195339), 0 fallbacks; the face fractions
ignore the knob (always fan). ESTIMATED remedies: the diagnostics behind a switch (-14 %); a
safeguarded Newton on the anchor with the exact derivative dV/dc = the projected wetted patch
area, one more accumulator in the arcs the rule already walks (3 instead of 6.2 evaluations,
anchor -50 %); the cell polyhedron built once per cell for all anchor evaluations and
stack arrays instead of Lists/std::function (-10 to -15 % of the rule's time); the conic's
rotation reused across the anchor iterations and skipped on uncut faces. Combined estimate:
advect 0.48 -> 0.15 to 0.18 s at N = 64, about twice plicRDF instead of six times. Nothing
of this is implemented; the ladders stand on the fan (kromerBotheFan true).

Appendix to 10.18 (2026-10-25 13:30, the per-cell print of the fourth diagnostic, 55621064,
fork 8329439). Twenty cells printed over the eight steps (diff/V 4.5e-12, 1.2e-11, 2.1e-10;
the same handful of alpha values recur, 0.0369, 0.1600, 0.5076, 0.8400, 0.9631: the same
configuration repeated across cells, as a plane on a Cartesian grid repeats it). Every
printed cell has a VERTEX within 1e-10 of the surface (phi = -1.2e-10 at the vertex against
1e-5 at the others, i.e. 1e-5 of the edge, far above the vertex-on-surface tolerance of
1e-14), so that one or two fan triangles carry a corner sliver of liquid of 2e-20 m^2
against a face area of 1.6e-10 (relative 2e-10). The discrepancy of the cell volume equals
one such sliver's contribution to the face sum (face 3 of cell 3096764: faceTerm 3.0e-25,
the cell's |kb - split| 1.9e-25). The sliver's wetted area by hand from the printed vertex
values (legs 5.4e-10 and 1.5e-10 at 45 degrees: 2.83e-20) is exactly the Kromer-Bothe value
(2.833e-20), so the rule's face value is right there; whether the split quadrature drops the
sliver (a breakpoint within its tolerance of the edge end) or another face of the same cell
is off in the rule is not decided by the log. Open, and bounded: 1e-11 to 2e-10 of the cell
volume in cells with a vertex grazing the surface, the loop's residue 3e-10 at N = 160 on
the ring row's oblique arm, nothing at the sphere ladder's level. The next step, when wanted,
is a unit test in kbSelfTest with a plane grazing a box vertex at 1e-10 against the exact
sliver volume, for both rules. Not pursued further now.

Appendix to 10.18 (2026-10-25 14:30, five agents launched on Tomislav's instruction "do all of
the other points, we have resources"; each reports to the main session, which records here).
Convention: agents that change code work on their own fork branch (`davof-perf`,
`davof-sliver`, `davof-warped`, pushed to tmaric only, never merged by them) in their own
clones under /work/scratch/tm83tomy/davof/agents/<name>/{TwoPhaseFlow,leia} (leia-env.sh
resolves the sibling fork, so their studies run their own build and the production clones
stay untouched); their leia configs carry unique suffixes (Perf, Sliver, Warped, N256) and
land in leia development; job ids go to .my_jobs. (1) P-X2: why the own-faces normal on the
exactly transported fractions of the control reads order 1.40 against the static 2.05, and
why the exact row's own normal error is not zero (cheapest check first: the diagnostic's
step-0 value against the static table; then cell set, reference point, state). (2) The fourth
mesh: the three paraboloid rows at N = 256 (33.6 million cells, parallel, diagnostics at the
end), Co 0.2, for the pairwise order 128 -> 256 of the ring-quadric row (production build, no
code change). (3) Cost: whole planar faces by a per-face planarity test (also for the face
fractions), the anchor's diagnostics behind a switch, a safeguarded Newton anchor on the
exact derivative (the projected wetted patch area), the cell polyhedron built once per cell
and stack arrays; verification by the plane gate, the sphere digits at N = 32/64 and the
timing study on its own build. (4) The vertex-grazing sliver: a kbSelfTest series with a plane
at 1e-6 to 1e-14 from a box vertex against the exact volume for both rules, the responsible
branch fixed, verified on the two failing plane cases. (5) Warped faces: the wetted face area
vector (and first moment) transported instead of the scalar fraction, behind a run-time
switch, verified by the planar reduction and the perturbed-hexahedra plane test with the
paraboloid rows. Merging any branch into davof is a decision for Tomislav after the reports.

Appendix to 10.18 (2026-10-25 15:30, P-X2 RESOLVED by the P-X2 agent; study
sphereTranslation3D_hexExactSurfaceStep0, leia 5fe40fb7, job 55624775; per-cell analysis
under /work/scratch/tm83tomy/davof/px2/). The own-faces normal on the exactly transported
fractions is as good as on the static exact state; the 1.40 is a property of the DIAGNOSTIC
and of the sphere's position on the mesh, not of the transport. (a) Identity: on a sphere
m_c = (A_c/R)(x*_c - c) with x*_c the exact patch centroid, so m_c/|m_c| IS the exact normal
at x*_c; every nonzero L1(n) on an exact state equals the mean tangential offset of the
chosen REFERENCE POINT from x*_c divided by R. The transport diagnostic (reconstructionError)
takes the exact normal at the centroid of the alpha-positioned PLIC polygon, the static test
(leiaTestDavofNormal) at the centroid of the Detrixhe-Aslam zero set; measured offsets 6.6e-3,
4.2e-3, 2.1e-3 h (PLIC) against 6.9e-3, 5.7e-3, 3.1e-3 h (static) at N = 32/64/128, and every
per-cell error equals offset/R to four digits. (b) The end value is Co-independent to nine
digits (the end state is a cell-by-cell translate of the initial one) and the per-step twin
reproduces it at every integer cell shift. (c) The static definition applied to the
TRANSPORTED fractions gives 1.387e-3, 6.707e-4, 1.641e-4 at R/h = 4.8, 9.6, 19.2; the static
study (R/h = 5, 10, 20, 40) gives 2.985e-3, 6.767e-4, 1.638e-4, 4.204e-5: agreement within
1 % at R/h 9.6 and 19.2, pairwise order 2.03 on the fine pair. The "2.1 times larger at
N = 128" of the earlier record compared at equal N instead of equal R/h (the static study
has R = 1 mm in a 4R box); at matched R/h the transport diagnostic is 0.32 to 0.83 of the
static value. (d) The ladder's sphere centre (0.5 0.5 0.5) sits on a mesh vertex at every N;
shifting it by 0.2 to 0.8 h changes the diagnostic's value by factors 0.82 to 1.9 and the
pairwise orders from 1.27 to 1.97: three-rung orders at R/h <= 19 from one symmetric position
carry +-0.5. (e) No O(1) outliers, no wisp effect; the diagnostic's cell set equals the static
threshold's. (f) The exact row's floor (8.2e-5, 1.9e-5, 1.1e-5): exactNormal evaluates the
exact normal at the centroid of the plane positioned along m_c, the scheme then repositions
the plane along that normal, and the error compares the exact normal at the two centroids
(0.4 theta h/R per cell, dominated by grazing cells); the exact normal is exact. Caveat for
per-cell analyses: the scheme's written fields at time t are the reconstruction at the START
of the last step (t - dt), alpha and alphaf the end state. Verdict on P-X2 as worded:
FALSIFIED by its diagnostic, HELD by the identity and under the static definition on the fine
pair; the number leaves the open list. Proposed by the agent and launched: the control ladder
with the sphere centre off the symmetry planes (TPF_SPHERE_CY 0.5137, CZ 0.4871), scored under
both definitions (prediction: static-definition L1(n) on the transported state within 5 % of
the static study at matched R/h, order 2.0 +- 0.2; the PLIC diagnostic 0.7 to 1.0 of it).
Code proposals for the merge round (not applied): exactNormal evaluated at the centroid of
the plane positioned along the exact normal itself (removes the exact row's floor);
reconstructionError to report the error against the exact patch centroid c + R m_c/A_c (zero
by identity: a round-off gate on the fractions) next to the PLIC-reference number and to
write the per-cell error; the table script to state the reference point and to compare
ladders by R/h.

Appendix to 10.18 (2026-10-25 17:00, the off-centre control, 55625094, leia b3d91618; P-X2
CONFIRMED, a new P-X1 finding). Sphere centre (0.5 0.5137 0.4871), N = 32/64/128, Co 0.2, rows
exact and cellLocal. The own-faces normal on the transported fractions is second order at a
generic position under both definitions: static definition 2.70e-3, 6.17e-4, 1.81e-4 (order
1.95, pairwise 2.13/1.77; 0.83, 0.84, 1.02 of the static study scaled to matched R/h), PLIC
diagnostic 1.77e-3, 4.25e-4, 1.14e-4 (1.98, pairwise 2.06/1.90; 0.63 to 0.69 of the static
definition). The agent corrects its earlier "within 1 %": scaled by (R/h)^-2 the control's
single-position values are 0.91 to 0.92 of the static study; the accurate statement is
agreement to 10 to 16 % in magnitude at one position (position scatter of the measure, the
state being exact to 1e-13) and agreement in order (2.03, 1.95 against 2.05). Exact row's floor
0.11 to 0.15 of the cellLocal value, carried by grazing cells (worst 1 % hold 60 %). NEW:
P-X1 fails at this position: L1(alphaf) exceeds 1e-12 on 128 of 320 steps at N = 64 (max
1.44e-8) and 256 of 640 at N = 128 (max 3.3e-9) with ZERO linear cuts, clips, skips and
fallbacks, the end state clean at 1e-13 and mass/boundedness at round-off; the symmetric
position showed none (2e-14 at N = 32 here too). Periodic in the fractional cell shift;
faces not located; presumably the vertex-grazing configuration (STATUS above, the sliver
agent); forwarded to the sliver agent as a test case. N = 256 skipped (16 h, 100 GB).

Appendix to 10.18 (2026-10-25 17:00, the FOURTH MESH, 55624859, leia 7c213fce/90011e91/81374eb;
np 96, 1280 steps, 62 to 66 min per solve, fork 8329439 = 9dbca10 numerically). N = 256 end
values: ringFit L1(alphaf) 2.10e-5, normal 7.22e-5; exact 2.06e-6, 6.97e-7; ringArea 3.90e-4,
3.98e-3; centroid 6.27e-6 (7.16e-6 ringArea), shape 5.74e-6 in all rows; bounded (-1.4e-13),
conservative, zero fallbacks and anchor failures. Pairwise orders 32->64 / 64->128 / 128->256:
ringFit face fractions 2.68 / 1.53 / 1.17 and normal 1.89 / 1.15 / 1.18; exact 2.96 / 2.71 /
2.30 (normal not a converging quantity: 1.34 then 4.01, the reference-point effect); ringArea
1.41 / 1.28 / 1.16 and 0.89 / 1.11 / 1.04; centroid 2.04 and shape 2.00 everywhere. VERDICT:
the computed-normal loop does NOT keep second order: on the finest pair the ring-quadric row
is first order in both the face fractions and the normal, with a constant 18 times below the
ring-area row's (ratio 18.4 at N = 128, 18.6 at N = 256); a fit e = c1 h + c2 h^2 to the two
finest meshes puts 88 % of the N = 256 error in the first-order term. P-N1's "second order
kept" FALSIFIED; P-N3 to P-N6 held; the exact row's 2.30 lies below its predicted 2.5 to 3.0.
CAVEAT: this parallel run skipped 7 to 87 faces per step (4e-4 of the curved faces; a face is
skipped when neither its upwind cell nor its first or second ring carries a surface, which
in parallel happens at processor patches: the serial runs skipped 0, the four-processor
validation 0 to 2), so the digits carry an unquantified parallel effect; the control (the
ringFit row at N = 128 on np 96 against the serial 4.73e-5 / 1.63e-4) is launched before the
N = 256 numbers enter the preprint. Infrastructure: profiles/slurm-fat (64 to 96 GB for the
serial mesh, initialisation, decomposition and reconstruction; the pre-processing peaked at
25 GB), run-studies.sbatch reads PROFILE from the environment, the Makefile lifts the local
task cap; 3000 MB per rank requested, 2.4 GB used.

Appendix to 10.18 (2026-10-25 17:00, WARPED FACES, the agent's branch davof-warped on top of
davof 8a1c5e4: a03dd87, ee31d97, 73a3f57, 60ae03c; leia e6e18aec, 2b2c2c5b; configs
planeTranslation3D_hexParaboloidWarped(.yaml, Ref.yaml), planeTranslation3D_perturbedWarped
(.yaml, Apex.yaml), sphereTranslation3D_perturbedWarped.yaml; tokens TPF_FACE_STATE,
TPF_TENSOR_CENTROID, TPF_KB_PRISM_APEX). DESIGN: the wetted area vector a_f = sum over the fan
triangles of A_wet n_t stored per face (surfaceVectorField wettedAreaDavof) next to alphaf;
no separate first moment is needed because every fan triangle contains the face centre, so
the first moment is (x_f - x_c).a_f exactly (three scalars per face, not six); planar faces
reduce to alpha_f S_f; the update takes the pre-image's wetted area per fan triangle under
the upwind surface; faces no surface sets take alpha_up S_f; the vector is exchanged with
alphaf across processor patches with its sign flipped; the reconstruction sums the vectors.
Two further pieces proved necessary: `tensorCentroid anchored` (cutCellPLIC closes the wet
part of a warped face with a chord, so the alpha-positioned centroids are off the plane and
the ring Monge fit returns a spurious tensor; re-anchoring each centroid by the volume rule
before the fit removes it) and `kromerBothePrismApex faceCentre` (the prism's top and bottom
fanned about the face centre, the cell's own fan, not the vertex mean). Two flux defects of
davof on warped faces found and fixed unconditionally (the prism oriented by the sign of
d.S_f with backward-swept triangles signed in the split fallback; the net liquid volume of a
warped face admitted in [-V_back, V_fwd]): before them the oblique arm failed at 6e-3 to 3e-2
in EVERY combination including davof as it stood, with 220 prism volumes per step rejected.
PLANAR REDUCTION: scalar byte-identical to the reference build in all 8 hexahedral cases;
vector at round-off (7e-15 to 6.5e-14). PERTURBED PLANE (vertices displaced up to 0.1 h,
N = 20/40/80, both arms, Co 0.2): exact row at round-off with anchored centroids for both face
states (1.5e-5 with cut centroids: so the 1 to 5 % failure of the earlier record belonged to
the plane sweep, the dual advection's fan fractions were already right); ring row at round-off
with vector + anchored (scalar: 2e-3 in the normal, flat in N) in 5 of 6 arm/N combinations,
the exception the oblique arm at N = 80 (1.1e-8 / 2.4e-8: single-face jumps at steps 17, 36,
62, 71, the first on a face with a vertex 2.2e-4 h from the plane: vertex grazing again);
apex control: vertexMean fails at 2e-5 to 3.5e-5 in every combination. PERTURBED SPHERE
(N = 32/64, three rows, 12 cases, no abort): NOT bounded with either face state (min alpha
-5e-4 to -3.3e-3 at N = 64, anchor failures in 7 to 1163 cells per run; hexahedra: -8e-13);
centroid 2 to 2.3 times the hexahedral value, shape error below it; the vector state matters
for the ring-quadric normal (9.1e-4 against 2.6e-3 at N = 64; two-rung slopes 1.25 against
0.45). OPEN: the vertex-grazing events (debug copy at agents/warped/debug/c47), the perturbed
sphere's boundedness and anchor failures, the parallel exchange untested beyond one
processor, the exactSphere rule's prism path on backward-swept triangles. Merging is for
Tomislav.

Appendix to 10.18 (2026-10-25 18:30, COST, the agent's branch davof-perf: ef142fe whole faces
by a per-face planarity test (`kbFace::warp` > 1e-10 L_s fans; `kromerBotheFan auto|true|false`,
also in the face fractions and prism tops), 8a1c5e4 the anchor's diagnostics behind
`anchorDiagnostics` (default off), decb99d the safeguarded Newton anchor on dV/dc = oint t1 dt2
(`kbSums::patchSum`; rtsafe of Numerical Recipes 9.4 with a Halley correction, Scavo and Thoo
1995, doi:10.2307/2975033; Illinois fallback; `anchorMethod illinois|newton`), a0460dc the
cell faces cached per (cell, time index), stack lists and plain recursion, f6090c4 the
uncut-face skip by the quadratic variation bound, 1e824cf the default `anchorMethod illinois`
and `anchorMethod compare`; leia cd450914 (converter: nAnchorEvals) and a4b1b309 (token
TPF_ANCHOR_METHOD, default illinois); README updated with the citations). VERIFIED: steps 2,
4 and 5 bit-identical; `kromerBotheFan true` + illinois reproduces the ladder's ring N = 32
digits and production's two plane misses bit for bit. DEFAULT BUILD (whole faces, illinois):
sphere ring 5.647047e-3 against 5.647061e-3 (2.5e-6), 2.118887e-3 against 2.118872e-3 (7e-6),
exact rows equal, everything else at round-off, anchor failures per step 2 against 3; plane
gate 30 of 32 below 2.5e-13; the two vertex-grazing misses move with the round-off of the
path (Co 0.2: 1.67e-9 from 2.63e-9; Co 0.5: 2.59e-9 from 3.06e-10, i.e. WORSE, and 2.8e-13 with
newton + fans: the "not worse" clause fails for that case until the sliver fix). TIMING
(medians of cpu per step, N = 32/64/128, Co 0.2): default build ring 0.046 / 0.333 / 1.35 s
against plicRDF 0.030 / 0.164 / 1.35 in the same study, ratios 1.5 / 2.0 / 1.0 (reference 6.0 /
3.5 / 3.0): raw speed-up 2.8 / 1.6 / 3.3, normalised 3.9 / 1.7 / 3.0; with newton 0.041 / 0.214 /
1.71 (ratios 1.4 / 1.3 / 1.3; the N = 128 figure confounded by node scatter: plicRDF 1.05 to
1.76 s). Anchor evaluations per cell and step: illinois 6.1 to 6.6, newton 3.1 to 4.0. NEWTON
DOES NOT VERIFY on the ring row (0.5 % lower at N = 32, 2.5 % at N = 64, with 0 anchor failures
against 70 and 148): the cause, found with `anchorMethod compare`, is a METHOD DEFINITION GAP:
cells whose alpha is exactly 0 or 1 but which are interface cells by |m_c| > wispTol have a
flat V(c) over an interval (every offset there is a root); Illinois stops at the first bracket
end of its doubling (0.75 h or 1.75 h from the start), Newton at the interval's edge (0.72 to
0.80 h), and because that surface also cuts the face prisms and second-ring faces outside
the cell the two loops diverge: THE LADDER'S RING DIGITS DEPEND ON AN ARBITRARY BRACKET END
in those cells. Decision for Tomislav: define the offset of such a cell (the interval edge,
the surface touching the cell, is the natural choice), make newton the default, rerun the
ladders. Not done: step 5(a) (conic rotation reuse, would change digits), parallel and
polyhedral tests of the planarity test, a new profile. Note: the shared laptop clone's libVoF
was the agent's step-2 build between 13:04 and 14:27 (no laptop runs happened); it is rebuilt
from davof 8329439 and the clone is on davof with a clean tree.

Appendix to 10.18 (2026-10-25 19:00, the PARALLEL CONTROL of the skipped faces, 55628348, leia
41fd73fb and e317c31): the ring-quadric and exact rows at N = 128, Co 0.2, on 96 ranks against
the serial ladder. End values differ by 4.5e-5 (ringFit L1(alphaf)), 4.1e-5 (its normal), 6.0e-4
(exact L1(alphaf)), 3.6e-4 (its normal), 1e-5 (centroid, shape) relative; bounded and
conservative as serial; 0.65 s per step on 96 ranks against 4.9 serial (7.5 min per solve).
Skipped faces per step at N = 128 on 96 ranks: 0 / 13 / 40 (min / median / max), nonzero in 638 of
640 steps; the serial twin 0 in every step; at N = 256 7 / 42 / 87 (2.1e-4 of the curved faces);
the skipped count is IDENTICAL between the ringFit and exact rows at every step (a property of
the candidate set and the decomposition, not of the surfaces). P-C1 (harmless at 1e-3) HELD
for both rows (the exact row's Linf at 1.3e-3 the only value above 1e-3); P-C2 (a decomposition
effect) HELD; P-C3 (cost) HELD. Consequence: a perturbation of 6e-4 moves the pairwise orders
128 -> 256 by 1e-3: the N = 256 verdict (the computed-normal loop first order) STANDS and its
digits enter the preprint. The mechanism (the agent's reading of the code, not demonstrated
per face): a candidate face of a non-interface cell whose nearest interface cell lies beyond
the one remote second-ring surface the processor exchange passes (corners of three parts,
two patches away) finds no surface and keeps the flux set before the curved pass. OPEN for the
merge round: extend the processor exchange (two layers of remote surfaces, or exchange the
second-ring choice itself) so that parallel runs skip none; the serial N = 256 twin (14 h on
one core) was not run.

Appendix to 10.18 (2026-10-25 19:30, the SLIVER defects SETTLED, the agent's branch davof-sliver
on davof 8329439: 5991916 self-test series and anchor event print, 09ab419 split-rule fix,
58cc582 Kromer-Bothe fix, 45436d4/2741c52 self-test additions; leia c7e1a845, 3280e7c9,
b2410d4a with the configs *Sliver*). TWO defects, neither the one I guessed. (1) The printed
"cell mismatch" of 2e-10 to 4.5e-12 was the SPLIT rule's error, not a sliver lost by
Kromer-Bothe: the exact plane volume of cell 3096764 from the printed vertices (mpmath, two
formulas to 2e-28) puts Kromer-Bothe 3.8e-15 and the split rule 1.23e-11 off; cause: a grazing
vertex as the sweep apex of a pyramid triangle puts the sweep-line root within 7.5e-6 of the
outer parameter, a layer the breakpoints do not mark and depth 9 does not resolve
(triangleIntegralSplit via pyramidLiquidVolume/prismLiquidVolume); fix: the sweep apex
rotated to the vertex farthest from the traces when the given apex is within 1e-3 of the
largest distance (split cells 1.2e-11 -> 8.2e-15 in the self-test). (2) The plane gate's two
misses were single-step anchor events (L1 at 2e-13, a jump at step 12 (Co 0.5) and 102 (Co 0.2)
with Linf 4e-6 and 4e-5): in one cell the Kromer-Bothe cell volume toggled by 1.2e-5 V between
offsets 1e-16 apart, so the anchor landed on a wrong offset; cause: the plane's ring tensor is
round-off (b ~ 1e-8 1/m), B/l in the face's scaled coordinates between 1e-13 and 1e-9 sits just
ABOVE the LINE threshold of 1e-13, the trace is classified as an ellipse or hyperbola with its
centre 1e12 Ls away, its parameter carries noise of 1e-4 Ls, and a corner sliver arc with a
chord of 3e-4 Ls is dropped (by sb > sa or by the inside test at the parameter midpoint); the
fan triangle's wet area ends 1.5e-4 off, inside [0, A], so no fallback; the same mechanism with
b = 0 on faces nearly parallel to the plane. Fix: a trace with max|B| <= 1e-3 |l| is ORDERED as a
line (arcs still integrated with the exact quadric), an arc between two exact crossings is
kept when their parameters coincide (its chord length decides), and the inside test of a
one-piece arc is made at the arc's point over the chord midpoint. Debug knobs kbGrazingFixOn,
splitApexRotationOn (default on). SELF-TEST (2 boxes x 4 normals x 3 grazed points x 2 sides,
d = 1e-6 to 1e-14): Kromer-Bothe cells exact (8e-16) at b = 0 before and after; under weak
curvature (b L = -1e-10, 1e-12) before 4.5e-7 to 4.5e-11 of V scaling with d (the dropped
sliver's signature), after <= 8e-16; event-cell replicas scanning 201 offsets within 1e-15:
1.6e-5 and 1.1e-5 V before, 1.4e-14 and 6.2e-15 after. VERIFIED on the agent's build: the two
failing plane cases PASS (2.30e-13 and 2.83e-13, from 2.63e-9 and 3.06e-10; 0 fallbacks, 0 anchor
events); no regression on 16 cases (exact and ring rows, N = 40/80, both arms, Co 0.2/0.5; all
<= 1.7e-13; exact rows digit-identical, ring rows at 1e-14); the sphere ring row at N = 32
bit-identical over 160 steps. The OFF-CENTRE control's excursions (1.44e-8, 128 steps) are
bit-identical before and after: that path (tetOverlap + the quadratic cut faceCutDisplaced)
calls none of the changed code; a grazing problem of the quadratic cut is the likely analogue,
not shown. OPEN: fallback (unresolved) cases when d ~ |b L| with three vertices grazed at once
and for the axis-near normal (1, 1e-7, 3e-7) (counted fallbacks, 0 in the plane runs); a
Kromer-Bothe face error of 4.6e-11 on faces tilted 3e-7 against the plane (conditioning of the
trace position); one axis-near case where Kromer-Bothe and the quadratic cut disagree by
1.2e-3 on a face with no valid reference; the fix untested in parallel; the apex rotation may
move split-rule values within the quadrature tolerance on curved surfaces. Merging is for
Tomislav. Correction to the records above: "which rule drops the sliver is open" is answered
(the split rule, in its sweep-apex layer), and the plane gate's residue was a separate
Kromer-Bothe arc loss, now fixed on the branch.

Appendix to 10.18 (2026-10-25 20:30, Tomislav's DECISIONS and the merge). Decisions: (1) the
offset of a cell whose alpha is exactly 0 or 1 while it counts as an interface cell is DEFINED
as the edge of the flat interval, the surface tangent to the cell; (2) the anchor becomes the
Consecutive Cubic Spline positioning (Marić, J. Comput. Phys.: X 11 (2021) 100093,
doi:10.1016/j.jcpx.2021.100093) applied to the paraboloid: between vertex crossings the iterate
is the root of the cubic Hermite interpolant through the bracket ends with the exact V and the
exact dV/dc = A_p, re-bracketed, bisection-safeguarded; `anchorMethod ccs`, the default;
(3) merge order sliver, perf, warped, then one cluster build and the reruns of the three
ladders and the plane test on the merged binary. DONE: davof-sliver merged into davof as
f133781 (no conflicts, 4 files; built on the laptop, pushed to tmaric). The cost agent is
rebasing davof-perf onto f133781 and implementing the CCS anchor with the acceptance criteria
revised for the new definition (exact row at round-off; the ring row's change traced to the
flat-interval cells with `anchorMethod compare`, expected 0.5 to 2.5 %; plane gate 16 of 16;
evaluations per cell 2 to 3; timing). The production library on the cluster stays at
9dbca10/8329439 until the final own-normal cases of the last reruns are done and all three
branches are merged.

Appendix to 10.18 (2026-10-25 21:30, davof-warped REBASED onto f133781: tmaric/davof-warped =
94dddd3, five commits; the pre-rebase head kept as the agent's local davof-warped-pre-rebase;
its base had carried two perf commits that f133781 lacks, dropped and returning with the perf
merge; conflicts in kbFanFaces/kbOrientedFan/kbFaceWettedArea resolved to f133781's
kromerBotheFan bool, to be switched to kbWholeFace after perf). Verified on the agent's clones
against a build of f133781 (jobs 55631503, 55631514, 55631702/03/07): scalar byte-identical in
all 8 hexahedral cases, vector at round-off (6.3e-14); the perturbed plane (48 cases rerun): the
twelfth case (ring row, oblique arm, N = 80) now at 7.0e-14 / 2.2e-16 (from 1.1e-8 / 2.4e-8: its
jumps were the dropped sliver arc), so vector + anchored centroids + face-centre apex is at
round-off in both rows, both arms, every N (P-W2 holds in full); the other combinations
unchanged. leia c132e854 (results in the config headers).

Appendix to 10.18 (2026-10-25 23:30, davof-perf MERGED as davof 1f914f9 after the agent's second
report: head 3f5270b = e5b6205 merge of f133781, 46db35e the edge definition and the CCS anchor,
3f5270b compare classes; leia 30d68880 TPF_ANCHOR_METHOD default ccs, converter column
nAnchorEdge, *Perf3 configs). The CCS anchor (Marić 2021, doi:10.1016/j.jcpx.2021.100093,
arXiv:2012.02227): Newton step from the start until bracketed, then the root of the cubic
Hermite interpolant through the bracket ends with exact V and dV/dc, re-bracketed, bisection
when the iterate leaves the bracket or the bracket is not halved in two steps; the edge rule
(kbOffsetRange: the exact range of phi + c over the cell from vertices and edge- and
face-plane stationary points; a target within 1e-14 V of 0 or V takes cMin or cMax moved
1e-12 h onto the flat side, no volume evaluation, counted as `edge N`). VERIFIED on the
agent's build: exact row digits equal to the ladder (L1(n) to 6e-7); ring row -0.53 % (N = 32)
and -2.47 % (N = 64) against the ladder, EVERY differing cell traced by `anchorMethod compare`
to the edge definition (1294 of 1302, 1322 of 1519) or to differences below the anchor's
resolution (|dc| A <= 1e-13 V; nearly full cells with corner slivers) or to Illinois failures,
none other; anchor failures 0 (ladder 70 and 148), fallbacks 0, mass 8e-17, bound 9e-14. Plane
gate 32 of 32 at round-off (max 2.75e-13; f133781 gives 2.83e-13 on that case). Evaluations
per cell and step 3.4 (ccs) against 6.3 (illinois) and 3.5 (newton): start, one Newton step,
the Hermite root and a confirming evaluation for the offset criterion. TIMING (medians of
three, Co 0.2): ring 0.051 / 0.248 / 1.457 s against plicRDF 0.030 / 0.204 / 1.345 in the same
study, ratios 1.70 / 1.21 / 1.08 (reference 6.0 / 3.5 / 3.0); raw 2.5 / 2.2 / 3.1 times faster
than the ladder's binary. Self-test bit-identical to f133781 with fans over all 534 lines, at
round-off with whole faces. Notes: the sliver fix's anchor event print now needs
anchorDiagnostics true; builds before the merge reject `kromerBotheFan auto`; leia's
sphereTranslation3D.parameter had TPF_KB_FAN ( true ), set to auto now so that the reruns use
whole faces. The warped agent rebases onto 1f914f9 next; then the warped merge, the cluster
build and the four reruns.

Appendix to 10.18 (2026-10-26 00:30, davof-warped MERGED: tmaric/davof-warped bbd12e4 rebased
onto 1f914f9 (scalar byte-identical to a 1f914f9 build in all 8 hexahedral cases, vector at
round-off, the perturbed plane at 5e-15 to 6.3e-14 in every exact and ring run with vector +
anchored + faceCentre; leia 36a5d971), merged as davof 7c06c57 (16 files; the VoF library
built on the laptop). ALL THREE BRANCHES ARE IN: davof 7c06c57 is the final binary of the
preprint. Next: the cluster build of 7c06c57 and the reruns of the plane test, the sphere
ladder, the ring-quadric study, the timing study and the N = 256 study (with the fat profile)
on it; the superseded own-normal cases of the pre-merge reruns are cancelled by id and their
studies kept aside as *.preMerge-*. SUBMITTED (2026-10-26 00:45): build 55634206; plane test
55634207, ring-quadric study 55634208, sphere ladder 55634209, timing study 55634210, N = 256
55634211 (afterok the build; the N = 256 with PROFILE=profiles/slurm-fat); the five pre-merge
study directories moved aside as *.preMerge-10251913; the pre-merge drivers 55619126/55619128
and their nine remaining own-normal solves cancelled by id. The settings of the reruns: the
merged binary's defaults (kromerBotheFan auto, anchorMethod ccs, faceState scalar,
anchorDiagnostics off), so the ring row's digits move by up to 2.5 % against the pre-merge
tables (the edge definition) and the plane table should read 16 of 16 for exact and ring.

Appendix to 10.18 (2026-10-26 01:20, the FINAL PLANE TEST on davof 7c06c57, 55634207, 48 of 48
in 24 min; tables on origin, every case stamped 7c06c57). Exact row 16 of 16 at round-off (max
L1(alphaf) 2.4e-13), ring row 16 of 16 (max 2.75e-13; the N = 160, Co 0.5 normal-arm entry of the
preprint's table 9.8e-14), own-normal row 1 of 16 (at round-off only at N = 20, Co 0.2; 1.7e-8
at N = 20, Co 0.5; 7e-2 to 1.5e-1 at N >= 40 on the normal arm at Co 0.5 and at N = 160 on both
arms; 3e-11 to 8e-7 in between; up to 10211 rule fallbacks per step on its wild surfaces, 12.9 s
per step at most, which is why these cases finish now where they crawled for hours on the
fan binary with the flat-arc fallbacks). The plane gate of the dual advection with the
Kromer-Bothe rule is therefore held by the exact and the ring normal at every N, Co and arm on
the final binary, and the own normal fails it beyond N = 20 as in the plane-clipped loop.

Appendix to 10.18 (2026-10-26 01:50, the FINAL TIMING on davof 7c06c57, 55634210, 18 of 18, every
case stamped 7c06c57; tables on origin). Medians of three per step (Co 0.2, diagnostics at the
end): ring row 0.053 / 0.358 / 2.117 s against plicRDF 0.031 / 0.184 / 1.829 s in the same study
at N = 32 / 64 / 128, ratios 1.7 / 1.9 / 1.16 (the N = 128 pair on a slower node than the agent's
run: 1.46 against 1.35 there; the ratio is what carries). The ring row's end digits on the final
binary: 5.616950e-3 (N = 32), 2.066471e-3 (N = 64), 8.709252e-4 (N = 128), identical in the three
repetitions, i.e. -0.53 %, -2.47 % and -0.003 % against the fan/Illinois ladder (the edge
definition's cells are coarse-mesh cases); zero fallbacks, zero anchor failures.

Appendix to 10.18 (2026-10-26 02:20, the FINAL N = 256 on davof 7c06c57, 55634211, 3 of 3 in 55
min with the fat profile, np 96; tables on origin). End values: ringFit L1(alphaf) 2.1015e-5,
normal 7.2214e-5; exact 2.0648e-6, 6.9690e-7; ringArea 3.8992e-4, 3.9805e-3; centroid 6.27e-6
(7.16e-6 ringArea), shape 5.738e-6; min alpha -1.9e-12; zero fallbacks and anchor failures. These
reproduce the pre-merge N = 256 run to three or four digits (2.10e-5 / 7.22e-5, 2.06e-6 /
6.97e-7, 3.90e-4 / 3.98e-3), so the fourth-mesh orders (ringFit 1.17 / 1.18, exact 2.30, ringArea
1.16 / 1.04 on 128 -> 256) stand on the final binary; the preprint's printed digits need no
change. The step now costs about half (55 min against 62 to 66 for the solve including
pre-processing on the merged binary).

Appendix to 10.18 (2026-10-26 03:00, the FINAL SPHERE LADDER on davof 7c06c57, 55634209, 36 of 36
in 1 h 41 min, every case stamped 7c06c57; tables on origin). Exact row: 5.2050e-4, 6.6668e-5,
1.0183e-5 at Co 0.2 (orders 2.84 / 2.87 / 2.87 at Co 0.2 / 0.1 / 0.5), digits equal to the
pre-merge ladder; own-faces normal 2.05; zero fallbacks and anchor failures. Ring row:
5.6169e-3, 2.0665e-3, 8.7093e-4 at Co 0.2 (order 1.34; Co 0.1: 5.7508e-3, 2.0047e-3, 8.5191e-4,
1.38; Co 0.5: 7.2302e-3, 2.5182e-3, 1.2179e-3, 1.28), normal 1.00 at 8.19e-3, bounded to -8e-13,
zero fallbacks and anchor failures (the edge definition replaces the 70 to 148 failures of the
Illinois ladder). OWN-NORMAL ROWS (P-P3 settled): the own normal DIVERGES at every N and Co on
the final binary, aborted at steps 66 / 76 / 82 (Co 0.1), 46 / 63 / 68 (Co 0.2), 45 / 51 / 54
(Co 0.5) for N = 32 / 64 / 128 with alpha reaching the abort bound, where on the pre-merge
binaries two N = 32 cases had limped to the end at 6e-2 without tripping the guard; the row
with the ring normal below 0.1 h^2 diverges everywhere except N = 32, Co 0.2 (completed at
3.85e-2, normal 0.35), aborted at steps 41 to 317. So P-P3's first clause (own normal diverges
at every N) HELD, its third (the sliver rule bounded at N = 64 and 128) FALSIFIED: the ring
normal below 0.1 h^2 is not enough, the whole loop needs the filtered normal. Hundreds to
thousands of rule fallbacks per step in both own-normal rows (wild surfaces), none in the
others.

Appendix to 10.18 (2026-10-26 03:40, the FINAL RING-QUADRIC study on davof 7c06c57, 55634208, 9 of
9, every case stamped 7c06c57; tables on origin). Digits reproduce the pre-merge study to five
or six figures (Co 0.2: 8.75429e-4, 1.36932e-4, 4.72535e-5 against 8.75436e-4, 1.36932e-4,
4.72530e-5; normal 1.33781e-3, 3.61347e-4, 1.63241e-4), the orders unchanged (2.24 / 2.11 / 1.93
per period at Co 0.1 / 0.2 / 0.5, pairwise 2.68 / 1.53 at Co 0.2; normal 1.67 / 1.52 / 1.31;
centroid 2.00), zero fallbacks, anchor failures and fit fallbacks, min alpha -2e-13. With this
EVERY TABLE OF THE PREPRINT STANDS ON ONE BINARY, davof 7c06c57: the plane gate (exact 16/16,
ring 16/16, own 1/16), the sphere ladder (exact 2.84, ring 1.34, own and sliver rows
diverging), the ring-quadric row (2.11, first order on 128 -> 256 by the N = 256 study), the
timing (1.7 / 1.9 / 1.2 times plicRDF), the N = 256 study, and the control (exactSphere rule,
untouched by the merges, 27 of 27). The preprint's tables are regenerated
(table_advection_curved.tex without the anchor-shift column, which the final runs do not
record; table_advection_curved_plane.tex 8/8, 8/8, 1/8, 0/8), the build is 34 pages with every
reference resolved, the dated copy is _build/davof-preprint-draft-2026-10-26.pdf in the
proposal folder. Remaining open items of the method (for agents on Tomislav's word): the
perturbed sphere's boundedness with the vector face state, the parallel second-ring exchange
gap at processor corners, the off-centre control's 1e-8 face-fraction excursions in the
exact-sphere path (the quadratic face cut), and a normal of proven second order on the
transported state (the computed-normal loop is first order asymptotically).

Appendix to 10.18 (2026-10-26 04:10, Tomislav's next question: the phase-specific flux by a TIME
QUADRATURE instead of the prism). With face fractions as state the flux through a face is phi_f
times the time integral of alpha_f over the step; the prism is that integral exactly for uniform
translation. Launched on the cost agent (branch davof-fluxint from 7c06c57): `fluxIntegration
prism|trapezoidal|simpson` (default prism, bit-identical), trapezoidal = phi_f dt (alpha_f^n +
alpha_f^{n+1})/2 from the two face fractions the loop has, simpson = phi_f dt (alpha_f^n +
4 alpha_f^{n+1/2} + alpha_f^{n+1})/6 with the half-step pre-image's liquid fraction under the
same upwind surface; token TPF_FLUX_INTEGRATION. Plane test first (exact and ring rows, both
arms, N 20 to 160, Co 0.2/0.5; studies *FluxSimpson, *FluxTrap). Pre-registered: P-F1
trapezoidal not at round-off, run maxima of order Co^3 (1e-3 at Co 0.2), end states after
integer crossings better than the maxima (the composite error telescopes), bounded and
conservative; P-F2 simpson at round-off except in steps in which the trace passes a face
vertex within the step (the quadratic in time breaks), run maximum 1e-12 to 1e-6, end state at
round-off when no such step ends the run; P-F3 simpson's step cheaper than the prism's. Then
the sphere ring row at N = 32/64 with simpson against the prism digits as a first look.

Appendix to 10.18 (2026-10-26 09:00, the TIME-QUADRATURE FLUX measured; branch davof-fluxint
2660a69 on 7c06c57: 4110f48 prism|trapezoidal|simpson, 27c4b21 simpsonSplit (breakpoints at the
roots of phi along every vertex's and the centre's trajectory, Simpson per sub-interval),
3f6ee8d the coincident-root jump, 2660a69 gaussSplit (three-point Gauss per sub-interval: no
value at a breakpoint, no stored a^n, every value a fraction under the same surface S); leia
0b3b594a, 731dd7ab, f0624f37, 26b76213; prism on the branch identical to 7c06c57 at every step).
PLANE (exact and ring rows, both arms, N 20 to 160, Co 0.2/0.5): trapezoidal 3e-3 at Co 0.2,
1e-2 on the oblique arm at Co 0.5 and UNBOUNDED on the normal arm at Co 0.5 (0.11 to 0.15, min
alpha -0.3), the maximum at the last step (the telescoping clause of P-F1 FALSIFIED, its Co^3
clause held where bounded); simpson 1e-5 to 1e-4 on the oblique arm, 1e-1 on the normal arm at
N >= 80 and one divergence (P-F2 FALSIFIED: the trace passes a vertex of a swept face in nearly
every step, so the quadratic breaks almost always); simpsonSplit at round-off (4e-15 to 2.7e-13)
on both arms at N = 20/40 and on the oblique arm at every N but one (1.2e-6), and 5e-6 to 7.5e-2
on the normal arm at N >= 80 with one unbounded case (P-F4 FALSIFIED there: the sub-interval
ends ARE the degenerate configurations, a pre-image vertex exactly on the surface, and the
first end value is the stored a^n); gaussSplit at the prism gate's level in all ten decisive
cases (2.2e-14 to 2.8e-13, bounded, no fallbacks; the full 32-case study queued), at 1.5 to 1.8
times the prism's cost (three fractions per sub-interval on every face). SPHERE ring row
N = 32/64, Co 0.2: trapezoidal, simpson and simpsonSplit all DIVERGE (steps 48 to 145);
gaussSplit completes bounded with 5.610596e-3 / 2.066677e-3 against the prism's 5.616950e-3 /
2.066471e-3 (-1.1e-3 / +1.0e-4 relative), normal 3.2734e-2 / 1.7601e-2 against 3.2733e-2 /
1.7601e-2, at 1.5 times the prism's cost. READING: every rule that uses the stored a^n diverges
on the curved case because under the anchored surface a^n differs from the face's fraction
under S by the face shift (up to 1e-2 on the ring row): those rules integrate a mix of two
surfaces, the prism and gaussSplit one; this is the one-surface requirement of the preprint
seen from the time side. CONCLUSION: the prism stays the flux at Co <= 1 (cheaper, exact in
space-time); the consistent time quadrature is gaussSplit, which is the form that extends to
pre-images spanning several cells (breakpoints at the passages of cell faces, each piece
under its own cell's surface), which nothing in the face geometry blocks but the one-surface-
per-face selection, the candidate set and the processor exchange do. Not merged.

Appendix to 10.18 (2026-10-26 12:00, the time-quadrature follow-ups). gaussSplit FULL plane study
(55639111, 32 of 32): ring row 16 of 16 (max 2.748e-13, the prism's own 2.750e-13 on that case),
exact row 16 of 16 (max 2.445e-13), 0 fallbacks, bounded; the ten direct runs reproduced digit
for digit; cost 1.5 to 1.8 times the prism. Sphere ring row (55639110): bounded, 0 fallbacks,
5.610596e-3 / 2.066677e-3 (-1.1e-3 / +1.0e-4 against the prism), 1.5 times the cost.
simpsonSplitS (73d2721: the first value the face's fraction under S instead of the stored a^n,
breakpoint values as one-sided limits at 1e-12 of the step): at round-off on the four
normal-arm cases at N = 80/160 that failed before (2.1e-14 to 5.6e-14, the prism 3.8e-14 to
1.1e-13) and the sphere ring row at N = 32 completed bounded at 5.625619e-3 (+1.5e-3 against the
prism); cost equal to gaussSplit's (every breakpoint now costs two fractions). So the two
changes, not the quadrature rule, were the cause of simpsonSplit's failures: Simpson and Gauss
between the passages are equivalent once every value is a fraction under S and none sits at
a passage, both at 1.5 to 1.8 times the prism. CONCLUSION stands: the prism at Co <= 1; the
breakpoint quadrature under one surface is the consistent form for larger Courant numbers.

Appendix to 10.18 (2026-10-26 evening, the tilt diagnostic of the own-normal loop). Tomislav's
objection: on the plane every operation of the loop is exact, so a small wetted patch can be no
source of error. Right: the plane is a fixed point of the loop in exact arithmetic, and the own-
normal plane runs start at round-off (2e-15 to 2e-14 after step 1, the exact and ring rows'
values) and grow geometrically from step 2 by 1.10 to 1.26 per step at Co 0.2 and 1.6 to 8.8 at
Co 0.5 (davof_advection_history_planeTranslation3D_hexParaboloid.csv): the linear instability
of that fixed point. Linearised mechanism (discussion document, sec. "The own normal in the
loop"): the identity a_k = -sum alpha_f S_f is exact for ONE surface (own faces: signed weights
sum to 1, gain exactly 1, no restoring force); the loop feeds it faces set by other cells'
surfaces with weights w_f = l_f s_f / A_k (s_f the trace's distance from the SETTING cell's
patch centroid), above 1 where the patch is small. TEST (study
planeTranslation3D_hexParaboloidTiltDiag, config/davof, N = 80, Co 0.2, normal arm, own normal,
80 steps, job 55661810, fork branch davof-tiltdiag `tiltDiagnostics true`, NOT merged into davof;
leia branch davof-tiltdiag merged here; predictions P-TD1..4 and the measured paragraph in the
config header; summary workflow/scripts/tilt_diagnostics_summary.py): (i) the linearised sum IS
the turn, log-log correlation 0.83 to 0.996 (median 0.992), median ratio 0.97 to 1.01, cosine
> 0.9 in 85 to 97 %; (ii) own-only cells turn by their own tilt (ratio 0.99 to 1.06, max 2e-11 to
2e-9), cells with a foreign face reach 2e-6; (iii) amplification (turn / largest setting tilt)
by sum|w|: 0.64 (1-2), 0.94 (2-5), 2.99 (> 5, p90 21); the largest turn of every step is a
corner cut WITHOUT a surface (alpha rounded to 1, A_k 2e-4 to 5e-3 h^2, sum|w| 60-300,
amplification 15-67), a dead end (0.7 % set a traced face next; 71 % of the 2-5 cells, 64 % of
5-20); (iv) one mode: the turn does not compound by the weight per step; max turn, median turn,
max own tilt and L1(alphaf) all grow at 1.14 to 1.22 per step (1.158 / 1.149 / 1.218 / 1.155).
Caveat: sum|w| includes the own faces (moduli about 2), so no cell is below 1.6 and the
pre-registered "below 1" baseline bin is empty by construction; verdict on the deciding numbers
CONFIRMED with that caveat. NOT shown: that removing the foreign input removes the growth (the
consistency-measure row is that test). Preprint: one sentence in "What this says"; the
"normal in the loop" paragraph states the mixed input and the weights.

### 11.29 The PDE level-set direction of D. Bothe and K. Soga on the Eulerian line: plan and audit (2026-11-12)

The author's decisions of 2026-11-12: the goal is a PDE level-set method on the Eulerian FVM line
that is usable for multiphase flow ("better than interFoam is enough"); the semi-Lagrangian line is
out of scope for this direction; the model is split into sub-problems with exact references, the
velocity extension first; earlier verdicts are re-read critically; the progress goes into a deck for
the supervisor. Plan: `docs/plan-velocity-extension-verification.md`. Deck:
`docs/pde-level-set/pde-level-set-presentation/pde-level-set.template.html` (17 slides). Knowledge
base: `concepts/pde-level-set-verification`.

1. **Two read-only audits** (no run). (a) The evidence chain of every negative verdict on velocity
   extension: no verdict was measured against the exact extension u(Pi(x)); every advected verdict
   carries at least one confound (the reversed flow read at T, which favours a linear transport with
   a prescribed velocity; the extension and the SL trace changed together; the seam defects fixed on
   2026-08-26; the closed box voided on 2026-09-02); read at T/2 the extensions win in every data set
   found (bench N = 512: band gradient error 0.87 against 1.67 for `none`). "closestPoint 2185x
   worse" is the reversal artefact. (b) The code: every model except `none` and `haloLimited`
   transports psi with `interpolate(Uext) & Sf` on every face (`interfaceExtension.C` 435-468,
   `projectionBlend.C` 172), so the exact prescribed flux is replaced in the far field too, and every
   comparison against `none` also compared two far-field fluxes; `closestPoint` and `meshWaveExt`
   write the extension only inside the band, so the velocity jumps at the band edge; the
   `closestPoint` far-field solve runs when any cell on any rank fails; `pseudoTime` reaches 2.5 h,
   less than its band; `anisotropicDiffusion` never iterates its lagged tensor term; the static test
   `leiaTestVelocityExtension` measures only |n . grad Uext|, which a wrong but constant field passes.
   Tables: plan section 12.
2. **Consequence.** The advected extension verdicts are re-opened (retraction log, 2026-11-12); the
   static verdicts on `meshWave` (first order) and the code facts stand.
3. **Next** (the plan's order): step 0, the Eulerian transport alone against closed-form solutions
   (translation, rotation, linear strain, a manufactured solution), with the open serial/np 4
   difference of 11.28 item 5 located; step A0, the repairs (the correction-form flux, the band
   edge, the failure switch, the settings), each gated by bit identity; step A, every extension
   against u(Pi(x)) at one instant. Nothing of this has run yet.
4. **The supervisor's decisions, second round (2026-11-12).** The reading of D. Bothe's notes is
   right; the advected extension verdicts are re-opened and analysed; the q range needs more
   material first (plan section 4b and the deck: the geometry operators that read psi as a function
   are invariant under a uniform psi -> c psi and suffer only from the profile curvature
   eps = h |dn q|/q; those that read psi as a distance need q near 1; a static gate to measure the
   admissible region is proposed as step 0.5); step 0 and step A0 start on Lichtenberg.
5. **Step 0 configs** (`config/pdeLevelSet/`, read-outs pre-registered in the headers):
   `s0Translation2D` and its serial twin (one-way translation, the exact solution stays a signed
   distance; N 32 to 256, CFL 0.5 and 0.25, nDefCorr 3 and 6; 16 cases each) and `s0Seam2Dvortex`
   with its serial twin (where do serial and np 4 differ; `workflow/scripts/compare_psi_fields.py`).
   Theme `pde-level-set` registered in `workflow/scripts/paths.py`. Results follow in 11.30.
6. **Step A0, repair 1: the extension flux** (commit after fb6a0ada). `velocityExtension` gets the
   dictionary entry `fluxForm` (token `VE_FLUX_FORM`, default `interpolate`, rendered by the 17
   case templates with a velocity-extension block): `interpolate` = `interpolate(Uext) & Sf` on every
   internal and coupled face (the form of every earlier study), `correction` = `phi +
   interpolate(Uext - U) & Sf`, which keeps the exact base flux wherever `Uext = U`. The models of
   the `interfaceExtension` base and `projectionBlend` build their flux through one helper,
   `assembleExtensionFlux()`. Laptop: compile check only (Allwmake rc 0), nothing ran. Gates,
   pre-registered in `config/pdeLevelSet/a0Identity2Dvortex.yaml` (old against new binaries,
   tolerance 0) and `a0FluxForm2Dvortex.yaml` (an inert projectionBlend equals none in the
   correction form; its difference in the interpolate form is the size of the confound); read-out
   `workflow/scripts/pde_a0_analysis.py`. Lichtenberg: clone `leia-pde` (fb6a0ada, before the
   change) and clone `leia-pde-a0` (after it).
7. **Step A, the exact reference** (f3b8cd90). `leiaTestVelocityExtension` also compares Uext with
   u(Pi(x)) (Pi from the analytic signed distance of `levelSet.implicitSurface`, u the prescribed
   velocity at the foot point): L1 and L2 over |d| <= 1h..4h and |d| <= W, the face-flux error,
   and the raw velocity as the no-extension reference, in `leiaTestVelocityExtensionExact.csv` (the
   existing CSV unchanged). First ladder `config/pdeLevelSet/aStatic2D.yaml` (nine models, the
   correction flux form, N 32 to 256, serial; predictions pre-registered).
8. **Lichtenberg ledger** (`/work/scratch/tm83tomy/leia-pde/.my_jobs`): builds 56253375 (clone
   `leia-pde`, fb6a0ada) and 56253537 (clone `leia-pde-a0`, f3b8cd90); step 0 drivers 56253382 to
   56253385 and analysis 56253408; A0 drivers 56253538 (identity, old binaries), 56253539
   (identity, new), 56253540 (flux form) and analysis 56253541; step A driver 56253589 and
   analysis 56253590. Note: the "new" identity arm runs at f3b8cd90, which adds only the test
   application's exact reference to 00706283; the solver path is the same.
9. **Corrected (the supervisor, 2026-11-12).** Item 4 said that `cellCentreInverse` reads psi as a
   distance. I was wrong: its offset is the stable quadratic root d = 2 psi/(|g| + sqrt(|g|^2 -
   2 psi h_nn)) of the cell's own fit (`signedOffset`, D. Bothe's d-hat), so it is invariant under
   psi -> f(psi); it needs only the level sets near the interface to be parallel to it, i.e. it is
   sensitive to q varying along the interface. The Eulerian two-phase solver uses the same fit with a
   foot-point re-referencing. The static gate of plan 4b also used interFoam's curvature as the bar;
   that bar is withdrawn (div(grad alpha/|grad alpha|) is the worst curvature approximation); the
   bar is the same operator on psi = d. Plan 4b and the deck are corrected.
10. **The goal, third round (the supervisor, 2026-11-12):** "forget interFoam, we go for an accurate
    adaptive resolved solver first". interFoam is removed from the plan as a reference; every gate is
    judged against exact solutions and observed orders; step E adds the statically refined meshes
    (`hexRefined`, `polyRefined`), because the method must keep its order across a refinement
    interface. Plan rows 1 and 10, section 10, the deck's title slide and plan table.

### 11.30 PDE level set: the first results of step 0, A0 and A (2026-11-12, Lichtenberg)

Jobs 56255045 to 56255060 (account special00004; they started at 22:28, before the supervisor's
switch to special00005 at 22:59; the resubmitted duplicates 56259200 to 56259210 were cancelled by
id and submitted no solver job). Clones `leia-pde` (fb6a0ada) and `leia-pde-a0` (f3b8cd90), both
built on the login node, CI PASS. Read-outs in `studies/pdeLevelSet/{step0,a0,aStatic2D}` of the clones.

1. **The solver check first.** No psi solve of the first deferred-correction pass ran without an
   iteration (0 of N in every case of every study); the 5046 zero-iteration solves are all in
   passes 2 to 6, whose update starts below the absolute tolerance 1e-10: the correction loop has
   converged. Not the dead zone of 11.27.
2. **Step 0.1, the one-way translation: PASS as pre-registered** (all four arms). Observed orders
   over N 64-128-256 at T: band gradient error L1 2.4 and 3.3, L2 2.3 to 3.9; shape 2.2 to 2.3;
   volume 2.1 to 4.1. Finest rung (N 256, CFL 0.5, nDefCorr 3): band gradient L1 2.1e-4, shape
   1.8e-4, volume 8.4e-6. CONTROLS: CFL 0.25 is not better than 0.5 (the time error does not
   dominate); nDefCorr 6 against 3 changes the errors by less than 1 % (e.g. band gradient L1 at
   N 256: 2.163e-4 against 2.147e-4) -- the control as written (identical to 1e-10) FAILS, the
   effect is small. READING: where the exact solution stays a signed distance, the Eulerian
   transport keeps |grad psi| = 1 to second order and better. So the non-convergence of the band
   gradient error on the reversed vortex (11.28 item 9) is NOT a transport defect: under strain the
   exact psi is not a signed distance (D_t q = -a q), so "|grad psi| - 1" is not an error there. I
   was wrong to list that non-convergence as evidence that the transport is unverified.
3. **Seam, serial against np 4: 32 of 32 CSV pairs differ at 1e-12** (max relative column
   difference 1e-8 to 1.3e-6, the largest in E_GEOM_ALPHA_REL at N 64). Step 0.2 (vortex, N 64,
   45 steps): psi differs by 3.3e-10 (L1) and 1.7e-8 (max) relative to max|psi|, in 3998 of 4096
   cells; the 6.4 % of cells next to a processor seam carry 41 % of it. Not decided: solver noise
   from a preconditioner decoupled at the seams, or a seam defect. Discriminator (pre-registered):
   `config/pdeLevelSet/s0SeamTol2Dvortex{,serial}.yaml`, psi tolerance 1e-10 against 1e-14 (new token
   `PSI_TOLERANCE`, default 1e-10, inert).
4. **A0.1a, the flux refactor: PASS**, 4 of 4 CSVs identical at tolerance 0 between the old and the
   new binaries (projectionBlend and closestPoint, N 64, np 4).
5. **A0.1b, the far-field flux confound: (1) PASS** (an inert projectionBlend in the correction form
   equals none bit for bit, N 64 and 128); **(3) PASS** (the token does not touch none); **(2) the size
   of the confound** (interpolate form against none, 2D vortex, T = 0.5): shape at T -0.17 % (N 64) and
   -0.12 % (N 128), volume at T +4.0 % and +1.0 %, band gradient L1 -0.16 % and -0.09 %. The confound
   is real and small on this flow: it does not explain the 4.5 to 5 times losses of projectionBlend
   (11.28 item 9).
6. **Step A, first ladder (aStatic2D: the circle in shear2D at t = 0, signed-distance input, the
   correction flux form, N 32 to 256, serial).** Error against u(Pi(x)) in the band |d| <= 4h, L1, at
   N 256 and the order over 64-128-256 (raw velocity, i.e. no extension: 3.3e-2, order 1.0):
   closestPoint 9.2e-5, order 1.9 to 2.0 (predicted 2: CONFIRMED); meshWave 3.2e-3, 1.0 (CONFIRMED);
   pseudoTime 1.3e-2, 1.0; anisotropicDiffusion 1.8e-2, 1.0; projectionBlend 1.7e-2, 1.0 in 4h but
   3.5e-4, order 2.0 then 1.3, in 2h (predicted <= 1 everywhere: FALSIFIED inside 1.5 h, where its
   blend weight is zero); haloLimited 2.6e-2, 1.0 (as designed: exact only for |d| <= h); steadyUpwind
   5.1e-3, order 0.6 (L2 0.2: it does not converge); steadyUpwindLinear 8.8e-2 at N 256, larger than
   no extension at every rung, orders erratic (worse than nothing). THE FACE FLUX: closestPoint's flux
   error converges at order 0.6 to 1.2 only (1.6e-3 at N 256), seventeen times its cell error: the
   interpolation of the cell field to the faces loses the second order (plan, section 9 idea 2).
   LIMITATIONS: the circle centre lies on a mesh vertex; W = 4 h shrinks with h, so the W band equals
   the 4h shell; the q != 1 inputs and the off-lattice ellipse follow.
7. **Two questions of the supervisor (2026-11-12, late).** (a) The narrow band: the cases use
   `signChange` (topological), and the band metrics read that band; my exact-reference metric uses the
   analytic distance. But the six models of the `interfaceExtension` base built their band and fade on
   |psi| <= (nLayers+1) h (`fadeMode levelSet`, the code default, because the vortex and translation
   templates did not render `FADE_MODE`): that band assumes psi is a distance. Harmless on the
   signed-distance input of aStatic2D, circular under strain. The 16 templates with an extension block
   now render `fadeMode @!FADE_MODE!@` (default `levelSet`, inert); from step B on, the extensions run
   with `layer`. (b) The face flux: item 6 read closestPoint's first-order flux error as "the
   interpolation of the cell field to the faces loses the second order". That reading is not
   supported: the measurement did not separate interpolation from the velocity jump at the band edge.
   Withdrawn until `config/pdeLevelSet/aStatic2Dfade.yaml` (flux error per shell, both fade modes,
   pre-registered) decides it. The face-flux idea itself stands as the supervisor framed it: in a
   two-phase run only the scalar flux and the cell velocity come from Navier-Stokes, so an extended
   face flux has the form phi_f + [u(Pi(x_f)) - u(x_f)] . S_f with both u from the same cell-velocity
   reconstruction: it keeps the Navier-Stokes flux exactly at the interface (Pi(x_f) = x_f) and adds
   only a difference of two samples of one field.
8. **The seam test: solver noise, not a defect** (drivers 56259378 and 56259379, special00005,
   clone `leia-pde-a0`). 2D vortex, N 64, 45 steps, serial against np 4, psi at t = 0.02, relative to
   max|psi|: PSI_TOLERANCE 1e-10 gives L1 3.2e-10, L2 9.8e-10, max 1.5e-8; 1e-14 gives L1 1.6e-14,
   L2 2.4e-13, max 9.5e-12. The L1 difference falls by a factor of 2.0e4 (pre-registered: >= 1e3 =
   solver noise), the maximum by 1.6e3; the seam cells still carry 43 % and 56 % of it, which is
   where a block preconditioner decoupled at the processor boundaries converges differently.
   CONTROL PASS: the 1e-10 arm equals s0Seam2Dvortex (other clone, other binaries) at tolerance 0 in
   both the serial and the np 4 run, so `PSI_TOLERANCE` is inert. The Eulerian baseline has no seam
   defect; a seam gate on it needs the 1e-14 tolerance (as for the SDPLS R arm in September).
9. **The fade ladder, aStatic2Dfade** (driver 56259754). P2 CONFIRMED: closestPoint's face-flux error
   is second order in the shells |d| <= 1h, 2h, 3h (L1 orders 1.8 to 2.2; 4.1e-5 to 5.2e-5 at N 256)
   and first order only in the 4h shell, which holds the band edge (order 1.2, 1.6e-3). So the first-
   order flux of aStatic2D is the velocity jump at the band edge (plan A0 repair 2), not the
   interpolation to the faces. P1 CONFIRMED: inside 2h the two band modes give identical errors for
   every model (signed-distance input); they differ only in the outer shell, where the layer band
   (a fixed 4 cells) puts the edge elsewhere: closestPoint 4h cell error 5.1e-4 (layer) against
   9.2e-5 (levelSet), meshWave 3.6e-3 against 3.2e-3. steadyUpwind does not converge in either mode.


### 11.31 PDE level set: step A0.2, the band-edge repair (2026-11-13, Lichtenberg, special00005)

The supervisor's go of 2026-11-13: A0 repair 2 first, then step A on the harder inputs.

1. **The change.** `interfaceExtension` gets the dictionary entry `fadePlacement` (token
   `VE_FADE_PLACEMENT`, default `legacy`, rendered by the 17 templates with `fadeMode`):
   `legacy` = the old behaviour (the extension stops at L, the fade [L, 2L] blends U with U);
   `extendThroughFade` = the band goes out to 2L and the fade blends the extension into U;
   `insideBand` = the band stays at L, the fade covers [L/2, L]. `closestPoint` scales its descent
   reach, its step budget and its walk budget with `reachLayers()` (= nLayers for legacy, so the
   default is unchanged; 2 nLayers + 1 for extendThroughFade). Laptop: compile check only.
2. **The test application** writes the shells 1h..8h (cell and flux) and `E_FADEFLUX_L1/L2`, the face-
   flux error against the reference with the intended fade, over |d(x_f)| <= 3L; a jump at L is a
   first-order error against it. The columns of 11.30 keep their names and definitions.
3. **Gates, pre-registered** in `config/pdeLevelSet/aStatic2Dedge.yaml` (inertness against
   aStatic2Dfade at tolerance 0; predictions P1 to P5) and `a2Seam2Dvortex{,serial}.yaml` (the 4-rank
   check: the serial/np 4 difference of extendThroughFade at most 10 times that of legacy). The
   advected identity re-runs `a0Identity2Dvortex` in the new clone. Read-out
   `workflow/scripts/pde_a2_analysis.py` and `pde_a_static_analysis.py`. Clone `leia-pde-a2`.
4. **Results** (jobs 56296366 to 56296370, special00005, clone `leia-pde-a2` at bfa0b14a, all
   COMPLETED; read-out `studies/pdeLevelSet/a2/a2_summary.txt` and
   `studies/pdeLevelSet/aStatic2Dedge/aStatic_summary.txt` of the clone). Orders over N 64-128-256, L1.
   **Inertness: PASS.** 32 of 32 CSVs of the legacy arms equal aStatic2Dfade at tolerance 0; the
   advected a0Identity2Dvortex (np 4, closestPoint and projectionBlend) 4 of 4 identical.
5. **The band-edge jump is removed inside L (P2, shells): CONFIRMED.** closestPoint, levelSet band,
   face-flux error against u(Pi(x_f)) in the 4h shell (the shell that holds L): legacy 1.58e-3 at
   N 256, orders 0.56 / 1.19; extendThroughFade 6.71e-5, orders 1.75 / 1.97 (24 times smaller). The
   shells 1h-3h are identical between the two placements (same descent), orders 1.8 to 2.1. The
   fallback cells are 0 at N 64 to 256 (4 cells, 0.9 %, at N 32).
6. **E_FADEFLUX (P2, P3): FALSIFIED as pre-registered.** Against the reference with the intended fade,
   extendThroughFade gives 2.50e-4 at N 256, orders 1.37 / 1.15 (predicted >= 1.8); insideBand 2.28e-4,
   1.22 / 1.05; legacy 9.08e-3, 1.07 / 1.00 (P1 CONFIRMED). The repair lowers the error by a factor of
   36 but does not raise its order. DERIVED, not yet tested: the fade width L = (nLayers+1) h scales with
   h, so the fade weight has w'' ~ 1/L^2 and the interpolation of w (u_e - u), where u_e - u ~ L |grad u|,
   commits an error h^2 w'' L |grad u| ~ h: a fade whose width scales with h is first order by itself.
   The falsification condition of the config says "the jump is not the only first-order source at the
   band edge; repair 2 is not done": that holds. Discriminator (not run): a fade of fixed physical
   width (nLayers proportional to N) predicts order 2 for E_FADEFLUX.
7. **P4 (layer band, extendThroughFade): FAILED in the 4h shell** (orders 1.41 / 1.51; the 1h-3h shells
   pass at 1.8 to 2.1). The layer index is not the normal distance: on a circle the cells of layer 4
   lie between about 3h and 5.7h from the interface, so the 4h shell holds fade cells. **P5 CONFIRMED**:
   meshWave gives E_FADEFLUX order 1.0 to 1.1 in every placement; the metric does not reward a first-
   order extension.
8. **The 4-rank check: PASS, and better than predicted.** psi at t = 0.02, serial against np 4, relative
   L1: levelSet legacy 2.3e-5, extendThroughFade 7.0e-8 (330 times smaller); layer legacy 7.8e-6,
   extendThroughFade 5.7e-8. READING (HYPOTHESIS): with legacy, a cell near |psi| = L that is in the band
   on one decomposition and out of it on the other carries the whole O(h) jump; without the jump that
   sensitivity goes. A NEW DEFECT for the parallel path: with extendThroughFade, np 4 sends 66 to 67 of
   about 900 band cells (7 %) to the fallback fill (serial: 0 to 1), because the descents now reach 8h
   and the one-layer halo cannot represent a foot point that far across a seam. The fallback is the
   steadyUpwind fill, which does not converge (11.30 item 6). Plan A0 repair 3 (the failure switch)
   must cover this before extendThroughFade is used on more ranks.

### 11.32 PDE level set: step A0.3, closestPoint repair 3, and the fixed-width fade (2026-11-14)

The supervisor's decisions of 2026-11-14 (decision log): (1) step B uses `extendThroughFade`; (2) the
first-order fade is accepted, and its derivation is tested; (3) repair 3 first.

1. **The change.** Two strategy families of `closestPoint` (`closestPointStrategies.{H,C}`), defaults =
   the shipped model: `cpFill` (token `CP_FILL`): `steadyUpwind` | `footPointTaylor` (a Jacobi
   propagation of the nearest foot point p with n, u and grad u at p over face and processor
   neighbours; Uext = u + (Pi - p).G with Pi = p + (I - n n).(C - p); compact, MPI through the
   processor patches, independent of the cell order); `cpStep` (token `CP_STEP`): `distance`
   (dx = -psi n) | `newton` (dx = -psi n/|grad psi|). New tokens `CP_MAX_DIST` (2Dvortex) and
   `N_LAYERS` in the extension block of 2Dvortex, 2Dtranslation, 2DstaticCircle and 3Dshear (default 3
   = the hardcoded value). Laptop: compile check and the dependency guard only.
2. **Gates, pre-registered:** inertness (aStatic2Dedge, a2Seam2Dvortex{,serial}, a0Identity2Dvortex
   re-run in clone `leia-pde-a3`, tolerance 0 against `leia-pde-a2`); `aStatic2Dfill` (failures forced
   by CP_MAX_DIST 0.5; predictions F1 to F4, N1); `aStatic2DfillPar` (np 4; P1, P2);
   `a3Seam2Dvortex{,serial}`; `aStatic2DfixedWidth` (decision 2). Read-out `pde_a3_analysis.py` and
   `pde_a_static_analysis.py` (the model label now names every token that varies; a varying
   N_LAYERS reads as the fade width L).
3. **Results** (jobs 56315215 to 56315224, special00005, clone `leia-pde-a3` at 425b47f3, all
   COMPLETED; read-out `studies/pdeLevelSet/a3/a3_summary.txt` and the `aStatic_summary.txt` of
   aStatic2Dfill, aStatic2DfillPar and aStatic2DfixedWidth in that clone). Orders L1.
   **Inertness: PASS**, 116 of 116 CSVs identical to clone `leia-pde-a2`; the control (steadyUpwind,
   distance, cap 1.5 against aStatic2Dedge) identical at every N.
4. **The fixed-width fade (decision 2): the derivation is CONFIRMED.** With L fixed at 0.0625
   (N_LAYERS 3, 7, 15, 31 at N 64 to 512), E_FADEFLUX_L1 converges at orders 1.85 / 1.87 / 1.84
   (extendThroughFade; 3.0e-5 at N 512) and 1.89 / 1.92 / 1.92 (insideBand); L = 0.03125 gives 1.92.
   With L = 4 h it was order 1.0 to 1.4 (11.31 item 6). So the first order of 11.31 item 6 is the
   width of the fade, L ~ h, and nothing else; every shell 1h..8h inside a fixed L is second order.
5. **footPointTaylor: no gain; the premise of repair 3 was wrong.** With the descent capped at 3.5 h
   (serial, 520 to 2164 failed cells, 0 unreached, 6 to 7 sweeps): footPointTaylor E_EXT_L1_4H 1.22e-4
   at N 256, orders 1.98 / 2.05 (F1 CONFIRMED); but the shipped steadyUpwind fill gives 9.31e-5, orders
   1.97 / 2.04 (F2, predicted <= 1.2: FALSIFIED). F3, F4 CONFIRMED. At np 4 (the real failures, 11 to
   74 cells): steadyUpwind equals serial to within 1.6 % at N 128 and 256 (P2 FALSIFIED: the defect is
   not visible); footPointTaylor too, but 7.7 % and 4.8 % off at N 32 and 64 (P1 FAILS at the coarse
   rungs). Advected seam check, psi at t = 0.02, serial against np 4: footPointTaylor 1.9e-7 (levelSet)
   and 1.45e-7 (layer), 2.7 and 2.5 times LARGER than steadyUpwind (a2Seam2Dvortex): FAIL as
   pre-registered. READING: pinned at every successful cell, the steadyUpwind fill is second order;
   "the steadyUpwind fill does not converge" (11.31 item 8) took the standalone model's result (pinned
   at the interface layer only, 11.30 item 6) for the fill's. RETRACTED (retraction log). The parallel
   fallback of 7 % is therefore not an accuracy defect at N >= 128. `cpFill steadyUpwind` stays the
   default; `footPointTaylor` stays available and is not used (negative log).
6. **The Newton step (N1): CONFIRMED** on the signed-distance input: newton equals distance to three
   digits in every shell. Its test on q != 1 belongs to step A.
7. **No case-specific parameters (the supervisor, 2026-11-14).** The fixed fade width L = 0.0625 of
   aStatic2DfixedWidth was a TEST value, tied to R = 0.15 (2L < R) and to the 0.1 distance to the
   top wall; it is not a setting. Rule: a method setting is dimensionless in mesh units with one
   default for every case, or derived from local fields. Consequences in the plan: row 11, rule 10,
   step A0.4 (the parameter audit, before step A), step D (beta gets a rule from local quantities).
   Known violations: `SDPLS_W1 0.05`, `SDPLS_W2 0.15` (physical mollifier widths); the unset beta;
   `epsilonModel fixed` (legacy option).

### 11.33 PDE level set: no free parameters (repository-wide) and the curvature stencil (2026-11-14)

1. **The supervisor, 2026-11-14:** the rule of 11.32 item 7 is repository-wide: no free parameters
   that require tuning to problems or problem families. `CLAUDE.md` and `AGENTS.md` get the section
   "No free parameters: every method setting is derived or global"; the per-case `.parameter` layer
   holds problem data only.
2. **The curvature sets the band.** The curvature will be computed with UFVM operators, e.g.
   kappa = div(grad(psi)/|grad(psi)|); the stencil of that operator sets how many layers around the
   interface must hold a second-order, smooth psi, and a first-order value in an outer layer that the
   stencil reads enters kappa at the interface. Plan section 4c (the derivation) and section 6 (the
   plateau test of step B).
3. **The exact-solution gate** `config/pdeLevelSet/a4CurvStencil2D.yaml`, new test application
   `leiaTestCurvatureStencil` (psi = exact distance of the circle, O(h) perturbation on the layers
   l >= k, kappa with four gradient schemes; new inert fvSchemes keys `kappaGrad*` and the inert
   `levelSet.curvatureStencil` dictionary in `cases/2DstaticCircle`). Pre-registered S1 to S4: compact
   schemes read l <= 2 (cell) and l <= 3 (face); pointCellsLeastSquares one layer more. Read-out
   `workflow/scripts/pde_a4_curvstencil.py`. Laptop: compile check only.
4. **Result of a4CurvStencil2D: S1 to S4 CONFIRMED** (driver 56327220, analysis 56327221,
   special00005, clone `leia-pde-a4` at 20b5e442; the case sweeps PHASE_INDICATOR, which the test
   does not read: the two cases of each N are byte-identical; read-out fixed for that). Circle R = 0.25,
   N 64 to 512, an O(h) perturbation on the layers l >= k:
   - Gauss linear, leastSquares, cellLimited leastSquares 1: the cell curvature at l = 0 is bit-
     identical to the unperturbed one for k >= 3 (0 changed cells), the face curvature for k >= 4;
     pointCellsLeastSquares one layer deeper (k >= 4 and k >= 5). The derived depths hold exactly.
   - A perturbation inside that depth: E_KAPPA order -0.8 to -1.2 at every rung (the error grows as
     1/h; at N 512 it is 8 to 170 against 1.7e-4 unperturbed). A perturbation one layer outside
     the depth has no effect at all.
   - Unperturbed: cell and face curvature second order (orders 1.98 to 2.00); E_KAPPA_CELL_L1 at
     N 512: 1.7e-4 (Gauss linear = leastSquares = cellLimited on this distance field) and 5.9e-5
     (pointCellsLeastSquares, 3 times smaller).
   CONSEQUENCE: with compact schemes, psi must be second order and smooth on the layers l <= 2 (cell
   curvature) and l <= 3 (face curvature, where snGrad(alpha) is nonzero); with
   pointCellsLeastSquares l <= 3 and l <= 4. The default extension band (fadeMode layer, nLayers 3)
   holds the full extension on l <= 4: one layer of transport margin for the face curvature with
   compact schemes, none with pointCellsLeastSquares. Step B's plateau test decides whether one layer
   is enough.

### 11.34 PDE level set: step A proper, round 1 -- q != 1 inputs and the ellipse (2026-11-14)

1. **The change (inert for every existing study).** `leiaTestVelocityExtension` gets
   `velocityExtension.testInput` (token `VE_TEST_INPUT`, default `distance`): `scaledDistance`
   (psi = d g, q between 0.8 and 1.25, smooth) and `quadratic` (psi = d (d + 2R) = r^2 - R^2, q = 2r);
   all inputs have the same zero set, so u(Pi(x)) and alpha do not change. `cases/2Dvortex` renders its
   interface from per-case problem data (`SURFACE_TYPE`, `SURFACE_X0/Y0`, `SURFACE_R`, `SURFACE_A/B` in
   `cases/2Dvortex.parameter`; defaults = the historical circle), so the ellipse
   (`signedDistanceEllipse`, exact distance and closest point) and an off-vertex centre are available.
2. **Gates, pre-registered:** `aStatic2Dq` (off-vertex circle, three inputs, both closestPoint steps,
   both bands, closestPoint and meshWave, N 64 to 512; Q1 to Q5, with the derivation that the distance
   step leaves an O(h) foot point on the quadratic input), `aStatic2DqPar` (the Newton step at np 4),
   `aStatic2Dellipse` (semi-axes 0.18 x 0.12, N 128 to 512; E1 to E3); inertness: aStatic2Dedge and
   a0Identity2Dvortex re-run against clone `leia-pde-a3`. Read-out `pde_a5_analysis.py` and
   `pde_a_static_analysis.py`. Clone `leia-pde-a5`. Laptop: compile check only.
3. **Results** (jobs 56356510 to 56356515, special00005, clone `leia-pde-a5` at 45fa83f2, all
   COMPLETED; read-out `studies/pdeLevelSet/a5/a5_summary.txt` and the `aStatic_summary.txt` of
   aStatic2Dq, aStatic2DqPar, aStatic2Dellipse). Orders over N 128-256-512 (circle also 64), L1.
   **Inertness PASS** (100 of 100 CSVs identical to clone `leia-pde-a3`); the input was applied in
   every non-distance case (94 of 94).
4. **The Newton step makes closestPoint independent of q; the distance step does not (Q3 CONFIRMED).**
   Off-vertex circle, quadratic input (q about 0.3), layer band, E_EXT_L1_2H: newton 3.7e-4, 8.3e-5,
   2.1e-5 (orders 2.17 / 2.00), distance step 5.6e-4, 2.4e-4, 1.2e-4 (orders 1.22 / 1.04: the O(h) foot
   point of the derivation). Face flux in the shells 1h-3h: newton orders 2.0 to 2.3, distance step 1.0
   to 1.6. On scaledDistance (q 0.8 to 1.25) and on the distance input both steps are second order in
   the shells 1h-3h (Q1, Q2 there CONFIRMED). The ellipse (E1): newton orders 1.85 to 2.35 in 1h-3h
   on both inputs. meshWave: order 0.95 to 1.2 on every input and both surfaces (Q5, E3 CONFIRMED).
   At np 4 the Newton arm equals serial to 1.7 % (N 128) and 0.2 % (N 256, 512): PASS.
5. **The 4h shell is first order with the layer band, on every input (Q1, Q2, Q3 in that shell
   FAILED; E1 too).** Distance input, circle: E_EXT_L1_4H orders 1.43 / 1.21 (layer) against 1.93 /
   2.17 (levelSet). READING (DERIVED from the geometry, consistent with 11.31 item 7): with nLayers 3
   the full extension holds on the layers l <= 4, and on a hexahedral mesh the face layer 4 lies at a
   distance between about 2.8 h (diagonal) and 4 h (axis); the fade (first order by its width,
   11.32 item 4) starts inside the 4h shell. This is a property of measuring in distance shells, not
   a defect of the extension; the requirement of the curvature is stated in LAYERS (11.33 item 4).
   The test application must therefore report the error per topological layer.
6. **The levelSet band fails on q != 1 (Q4).** On the quadratic input it reads |psi| as a distance:
   the band holds 1.9 to 3.4 times the cells of the layer band, and 476 to 15604 descents fail
   (layer band: 0 to 2). N 64 misses the pre-registered factor 2 (1.87). The layer band is the only
   one that does not assume a distance.
7. E2 and the 2 % clause of Q1 FAIL at single rungs (newton and distance step differ by up to 14 % at
   N 64 to 128 and 8 % at N 512 on the ellipse; both are second order; the difference is at the size of
   the error itself).

### 11.35 Ghost cells for the semi-Lagrangian fit at a 2:1 transition: the refined-box gate (2026-11-13, Lichtenberg)

Branch `feature/sl-ghost-cells`, clone `/work/scratch/tm83tomy/leia-ghost` (own binaries,
libraries `davof-v1.0-42-g5b853707`, OpenFOAM-v2606). Configs
`config/gates/ghostCellRefinedBox3D.yaml`, `ghostCellRefinedBoxUniform3D.yaml` and
`ghostCellRefinedBoxN256Ghost3D.yaml`; the read-out was written in the first header before the
build of the class. Tables: `docs/semi-lagrangian-level-set/sl-level-set-article/data/tables/
ghostCellRefined{Box3D,BoxUniform3D,BoxN256Ghost3D}_errors.csv`. Driver jobs 56260684 and
56267191, 8 ranks per case.

The case: `3Dtranslation`, a sphere (R = 0.15) moves with U = (1 0 0) from x = 0.5 to x = 1.5
through a fixed refined box, x in [0.8, 1.2], one refinement level, CFL 0.5 on the fine cells.
N is the cell count per unit length IN the box; outside it is N/2. The two arms differ only in
`SL_RECONSTRUCTION`: `uncachedQuadraticWeightedLeastSquares` (the original scheme, C-Cp/L2) and
`ghostCellQuadraticWeightedLeastSquares` (C-Cp/L2+g, new class, hexRef8 meshes only). The
control is the original scheme on a uniform mesh with N/2.

All numbers at T = 1. Shape error: `E_GEOM_ALPHA` (L1, absolute). Volume error: relative.
Gradient error: the band column `gradientErrorBand` of the errors table.

| N | steps | shape, original | shape, ghost | shape, uniform N/2 | volume, original | volume, ghost | volume, uniform N/2 | band gradient, original | band gradient, ghost | band gradient, uniform N/2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 32  | 111 | 5.588e-3 | 5.695e-3 | 6.403e-3 | 8.53e-2 | 1.351e-1 | 2.259e-1 | 0.760  | 0.230  | 0.298  |
| 64  | 172 | 3.736e-2 | 2.287e-3 | 2.766e-3 | 2.59    | 3.215e-2 | 3.481e-2 | 288    | 0.115  | 0.118  |
| 128 | 296 | 2.512e-1 | 3.488e-4 | 5.687e-4 | 17.9    | 4.529e-3 | 3.557e-3 | 7.6e6  | 0.0589 | 0.0805 |
| 256 | 548 | 5.059e-1 | 1.122e-4 | 1.361e-4 | 35.8    | 7.370e-4 | 8.091e-4 | 3.6e16 | 0.0133 | 0.0114 |

Observed orders of the shape error (per pair of rungs): ghost 1.32, 2.71, 1.64, fitted over the
four rungs 1.97; uniform control 1.21, 2.28, 2.06. Orders of the volume error: ghost 2.07, 2.83,
2.62; uniform control 2.70, 3.29, 2.14.

1. **G1 (the original scheme does not converge on the refined box): HOLDS, MEASURED.** The
   shape error grows at every rung and the band gradient error grows from 288 (N = 64) to
   7.6e6 (N = 128). All four runs reach T = 1; the solver does not stop, the field is destroyed.
   Location, N = 64, T = 1 (job 56272383, `|psi - exact distance|` summed over the cells, not
   volume-weighted): the cell with the largest error is 0.65 coarse cells from the transition
   at x = 0.8 and 25 coarse cells from the interface; 71 % of the summed error lies within 3
   coarse cells of a transition, where 31 % of the cells are. With ghost cells that share is
   17 %. Limit of this diagnostic: at t <= 0.5 the sum of both arms is dominated by the far
   field upstream of the sphere (largest error in the first cell layer at the inflow patch,
   equal in both arms), so the diagnostic does not show WHEN the growth at the transition starts.
2. **G2 (ghost cells): PASS, MEASURED.** All four rungs complete. Shape error at most 0.89
   times and volume error at most 1.27 times the uniform coarse control (limit 2). Shape order
   over the four rungs 1.97 (limit 1.5).
3. **The falsification condition is not met.** The ghost arm does not diverge, and its shape
   error is larger than that of the original scheme at one rung only (N = 32, 5.695e-3 against
   5.588e-3).
4. **Cost.** Solve wall clock, ghost against original: 282 s against 204 s at N = 128, 5193 s
   against 3043 s at N = 256. Memory: more than 4.9 GB per rank at N = 256 (10.2e6 cells, 8
   ranks) against 2.7 GB; the first N = 256 ghost run was killed for lack of memory in step 1
   (job 56265553, a launch failure, not a result) and was re-run with 12 GB per rank.
5. **The ghost path is active.** Log at N = 256: 2 refinement levels, 1 177 287 ghost data,
   291 848 restricted data, 0 linear and 0 constant fallback fits, 0 refined cells without a
   parent point, 32 768 cells that are not a hexahedron (they keep coarse neighbours as data).
6. **Before the gate.** `leiaTestGhostCellReconstruction` (E1 to E3) passes in serial and on 4
   ranks: linear field exact to 3.0e-16; quadratic field exact to 3.2e-16 away from a
   transition and 2.7e-6 at a transition (the restriction is the mean of the children, which is
   not exact for a quadratic).
7. **Open.** (a) A serial against np 4 equivalence run of the solver arm. (b) The interface
   starts and ends on coarse cells, so the gate does not show a gain from the fine box; against
   a uniform mesh with the same N the ghost shape error is 2.1, 4.0 and 2.6 times larger. (c) A
   restriction that is exact for a quadratic. (d) More than one refinement level, refinement
   that follows the interface, 2D, and the coupled solvers. (e) The memory and the cost of the
   class. (f) The symbol predicts the two arms in the right sense, but the measured growth of
   the original scheme was not compared with 1.096 per step.

### 11.36 Ghost-cell class: HPCToolkit profile, serial and 4 ranks (2026-11-13, Lichtenberg, special00005)

The full note with commands, jobs and the text reports of the databases is
`docs/semi-lagrangian-level-set/ghost-cell-profile-2026-11-13.md`. Case: the N = 128 rung of
`config/gates/ghostCellRefinedBox3D.yaml` (1 269 760 cells, 296 steps), HPCToolkit 2025.0.1,
`REALTIME@5000`, clone `/work/scratch/tm83tomy/leia-ghost`. All compared runs are on m01 nodes.
No source file was changed.

1. **Serial bottleneck (MEASURED).** The ghost class runs 1644 s. The reconstruction `update`
   takes 1132 s (69 %). The fit per cell (`fitCell`) takes 985 s (60 %): the solve of the fit
   567 s, the basis 103 s, heap allocation 94 s. The coefficient exchange for all stencil
   entries takes 109 s. The function objects take 220 s; `fvc::reconstruct` 83 s; the
   departure-point evaluation 41 s.
2. **The fit is not specific to ghost cells (MEASURED).** The fit arithmetic costs 857 s with
   the ghost class and 853 s with the original class. Both classes assemble and factorise the
   fit of every cell in every step on a static mesh. The `update` of the ghost class costs
   1.28 times that of the original class (1132 s against 883 s).
3. **Memory (MEASURED totals, DERIVED split).** 7.0 GB against 2.9 GB in serial. The
   per-stencil-entry lists explain about 3.8 GB of the difference (derived from the list sizes).
4. **Do not compare the wall clock of the two classes on this mesh.** The serial totals are
   1644 s and 1648 s by coincidence: the original class destroys the field, and its
   iso-surface function object then costs 295 s against 104 s. Compare `update`.
5. **Parallel bottleneck on 4 ranks (MEASURED).** Wall clock 583 s to 602 s, speed-up 2.7 to
   3.0, efficiency 0.68 to 0.76. 686 of 2405 rank-seconds are inside MPI. 622 s of them are at
   two call sites: `MPI_Waitall` in the coefficient exchange between the levels (299 s, ranks
   1 and 2) and `MPI_Allreduce` in `slCorrector::footRadiusGuard`, the first collective call
   after `update` (324 s, ranks 0 and 3). Cause: the decomposition balances cells and not
   levels. Ranks 0 and 3 hold about 196 000 level-0 cells each, ranks 1 and 2 about 12 000.
   The class fits level 0, exchanges, then fits level 1, so two ranks wait in each phase. The
   fit work per rank is balanced (260 s to 271 s). Without the wait the speed-up is about 3.7
   (DERIVED).
6. **OPEN DEFECT: the ghost class depends on the decomposition (MEASURED).** At N = 128,
   serial against 4 ranks, the metric CSVs differ at tolerance 0 and at 1e-10. The volume error
   differs from step 8 (1.4e-12 relative) and reaches 6.1e-5 relative (1.3e-11 absolute). The
   L1 shape error differs by at most 1.0e-6 relative; the L2 gradient error by 1.0e-4 at
   T = 1. Each decomposition is deterministic.
   **Control (MEASURED 2026-11-13, `config/integration/ghostDecompN64{serial,np4}.yaml`,
   N = 64, 172 steps, merged clone at d9b1e2c2):** largest relative difference between serial
   and 4 ranks over the run:

   | metric | original class | ghost class |
   |---|---|---|
   | relative volume error | 1.4e-10 | 5.2e-5 |
   | shape error (L1) | identical | 1.4e-5 |
   | gradient error, L1 | 2.4e-12 | 4.2e-5 |
   | gradient error, L2 | identical | 2.9e-5 |

   The original class stays at round-off size, although its field is destroyed on this mesh.
   The ghost class adds the dependence. Its gradient errors (L1, L2, mean) differ from step 1;
   those of the original class are identical at step 1. The pre-registered reading "the ghost
   class adds it" holds. The cause is not established. HYPOTHESIS: a ghost value or a
   restricted value at a processor boundary differs from its serial value (summation order,
   or a stencil entry that one side does not see). The unit gate
   `leiaTestGhostCellReconstruction` gives equal numbers in serial and on 4 ranks (11.37), but
   it reads cell-centre fits of analytic fields and prints two error norms; it does not
   compare the field cell by cell. Until the cause is found and removed, a multi-rank result
   of the ghost class is not a reference value. A second, separate defect: the column
   `MEAN_DELTA_X` of the gradient function object differs by 2.8e-4 between serial and
   4 ranks at time 0 in both classes (a metric, not the solver).
   RESOLVED 2026-11-17: the cause is found and removed on the branch
   `fix/ghost-decomposition`, section 11.38. The HYPOTHESIS above was right in its second
   form (a stencil entry that one side sees as a different thing).
7. **Proposed changes, not made.** (a) Fit the cells that need no coarser coefficients first,
   exchange once, then fit the transition cells. (b) Exchange and store coefficients only for
   stencil entries coarser than their cell. (c) Remove the heap allocation from `fitCell`.
   (d) HYPOTHESIS: store the factorised fit per cell on a static mesh, for both classes.
   (e) Exclude the function objects from timing comparisons.

### 11.37 Integration of the semi-Lagrangian and the PDE level-set lines: the identity check (2026-11-13, Lichtenberg, special00005)

Branch `integration/sl-pde` joins the hub's `development` (PDE level-set work), the laptop
commits of the amplification analysis and `feature/sl-ghost-cells`. Scripts:
`workflow/scripts/integration_identity_check.{sh,py}` and `workflow/scripts/integration/`;
configs `config/integration/`. Clones: merged `/work/scratch/tm83tomy/leia-integration`, base
`/work/scratch/tm83tomy/leia-integration-base`; each has its own binaries. Job ledgers: the
`.my_jobs` of each clone (188 and 168 ids, all COMPLETED, none cancelled).

**Pre-registered read-out (written before the runs).** PASS if (1) both trees build and
`leia-check-deps.py` passes; (2) every metric CSV of the merged tree equals that of the base
tree at tolerance 0, wall-clock columns skipped, for `advConv2Dtranslation`,
`advConv3DshearHex`, `advConv3DshearPoly` (shared mesh), `pdeLevelSet/s0Translation2D` and
`pdeLevelSet/a0Identity2Dvortex`; (3) `leiaTestGhostCellReconstruction` exits 0 in serial and
on 4 ranks; (4) the N = 64 rung of the ghost-cell gate reproduces the feature-branch result at
tolerance 0.

**Result (MEASURED): PASS on all four items, for merged 0ba14c08 against base 87a70b22.**

| study | case pairs | ranks | CSV pairs identical |
|---|---|---|---|
| `advConv2Dtranslation` (N 32 to 256, three value bounds) | 12 | 8 | 36 of 36 |
| `advConv3DshearHex` (N 32 to 128, three value bounds) | 9 | 48 | 27 of 27 |
| `advConv3DshearPoly` (cell size 0.04, 0.02, 0.01, three value bounds, shared meshes) | 9 | 48 | 27 of 27 |
| `pdeLevelSet/s0Translation2D` (`leiaLevelSetFoam`) | 16 | 4 | 48 of 48 |
| `pdeLevelSet/a0Identity2Dvortex` (`leiaLevelSetFoam`) | 2 | 4 | 6 of 6 |
| ghost-cell gate N = 64, both arms, against `leia-ghost` | 2 | 8 | 10 of 10 |

154 of 154 CSV pairs in 50 case pairs. Each pair passed `compare_metrics_csv.py --tol 0` and
an exact text comparison of every cell outside `ELAPSED_CPU_TIME` and `ELAPSED_CLOCK_TIME`.
Every log state is COMPLETED in both trees. The unit gate (N = 32 refined-box mesh) exits 0
in serial and on 4 ranks with equal numbers; the ghost class has a relative error of 2.7e-6
for a quadratic field at a transition (the restriction is not exact for a quadratic) and
round-off elsewhere.

**Round 2 (MEASURED, 2026-11-13/14): PASS on all four items, for merged d9b1e2c2 against
base 4e89b060.** Both clones were rebuilt (`Allwmake rc=0`, `leia-check-deps: PASS`; the string
`fadePlacement` is in `libleiaVelocityExtension.so` of both trees). The round-1 output was
moved to `studies_round1_87a70b22` in both clones before the runs. The same six studies give
the same counts: 36 of 36, 27 of 27, 27 of 27 (polyhedral, steps 967, 1989, 3945 on 48 ranks),
48 of 48, 6 of 6 and 10 of 10; 154 of 154 CSV pairs, overall rc 0
(`int.round2.compare.log` in the merged clone). The unit gate exits 0 in serial and on
4 ranks with the numbers of round 1.

**Round 3, the control after the move of `development` (MEASURED, 2026-11-14): PASS on all
four items, for merged 31c4a032 against base 45fa83f2.** Both clones were built from an empty
state (`platforms/`, `build/`, every `lnInclude` deleted; `Allwmake rc=0`,
`leia-check-deps: PASS`; build jobs 56356578 and 56356579). The round-2 output was moved to
`studies_round2_4e89b060` first. Counts as in rounds 1 and 2: 36 of 36, 27 of 27, 27 of 27,
48 of 48, 6 of 6, 10 of 10; 154 of 154 CSV pairs in 50 case pairs, overall rc 0
(`int.round3.compare.log` in the merged clone). All log states are COMPLETED. The unit gate
exits 0 in serial and on 4 ranks with the numbers of round 1.

**Limits of the check.**

1. The hub moved during every round, so each round has its own pair: 0ba14c08 against
   87a70b22, d9b1e2c2 against 4e89b060, and 31c4a032 against 45fa83f2 (round 3). `development`
   was fast-forwarded to 31c4a032 before round 3 ran (supervisor's decision, 2026-11-14);
   round 3 is the control after the move.
2. `config/advConv3DshearHex.yaml` and `config/advConv3DshearPoly.yaml` had
   `solve_runtime: 14400` (minutes, 10 days); sbatch refused the jobs in both trees. This was
   a launch failure. The value is 1440 now. The time limit does not enter the solver.
3. The polyhedral rung used one mesh per resolution, built in the merged clone; each tree ran
   its own `leiaSetFields` and solver on it. The rendered dictionaries come from the merged
   tree.
4. The check proves that the merge changes no number of the listed studies. It does not test
   a coupled two-phase solver, and it has no study that uses a semi-Lagrangian model and a
   PDE level-set model in one run: the two lines are separate solvers (rule 7 of "Extension
   without modification").
5. `compare_metrics_csv.py` does not detect a difference between two non-numeric cells or two
   NaN cells. The identity script adds the text comparison for this reason.

### 11.38 Ghost-cell class: the cause of the decomposition dependence, and the fix (2026-11-17, Lichtenberg, special00005)

Branch `fix/ghost-decomposition` (not in `development`). Code commits 6c935a0a, 555042d4,
adc0e01e. Clone `/work/scratch/tm83tomy/leia-integration`, OpenFOAM-v2606. The read-outs were
written into `config/integration/ghostDecompLocateN64.yaml` and
`config/gates/ghostCellRefinedBoxFix3D.yaml` before each run.

1. **The measurement (MEASURED).** Case: the N = 64 rung of the refined-box gate (11.35), one
   prepared case, run in serial and on 4 ranks, psi compared cell by cell
   (`workflow/scripts/integration/ghost_locate.sbatch`, `ghost_locate_compare.py`). Before the
   fix the class built 73122 ghost data in serial and 73143 on 4 ranks. 101 cells differed
   after step 1. All of them are at the transition; 93 are within 2 fine cells of a boundary
   patch and 84 are within 2 cells of a processor boundary. The first difference in the
   interface band appears at step 65 (t = 0.17). The mean of |psi(serial) - psi(4 ranks)| over
   all cells at t = 1 was 1.4e-5.
2. **The cause (MEASURED).** `slReconstruction::stencilIsBoundaryFace()` tests the stencil
   index against the boundary faces of the own rank only. A physical patch face that another
   rank owns is also in the stencil of a cell near a processor boundary. The ghost class read
   a refinement level for this entry from its level field, which had zeroGradient patches, and
   treated the patch face as a cell: a fine cell took the patch face of a coarser cell for a
   coarser cell and replaced it with a ghost value, and a coarse cell took the patch face of a
   finer cell for a finer cell and replaced it with a restricted value. The defect acts only
   where a boundary patch, a processor boundary and the transition meet.
3. **Three attempts, two falsified.**

   | attempt | change | ghost data, serial / 4 ranks | cells that differ after step 1 | read-out |
   |---|---|---|---|---|
   | before | - | 73122 / 73143 | 101 | - |
   | T1 | a guard for the equal-distance tie of the nearest coarser cell | 72696 / 72723 | not zero | FALSIFIED, withdrawn |
   | T2 | a ghost position is used only if a coarser stencil cell contains it (lattice coordinates, no tolerance) | 72200 / 72217 | 86 | FALSIFIED as the cause; the change is kept |
   | T3 | the level field has the value -1 on every physical patch; an entry with this level is a boundary-face datum | 72200 / 72200 | 0 | HOLDS |

   T2 is kept because it removes the ghost positions outside the domain (922 at N = 64 in
   serial) and has no tie and no tolerance.
4. **The result of T3 (MEASURED, jobs 56530011 and 56530012).** No cell differs at the
   threshold at any written step (0, 1, 2, 10, 65, 100, 172). At t = 1 the mean absolute
   difference of psi over all cells is 1.1e-16 and the largest is 1.1e-14; in the interface
   band the mean is 1.5e-16. The condition of the negative-log line of 2026-11-14 ("identical
   to round-off") is met for psi.
5. **The gate re-run (MEASURED, driver job 56530725, study `ghostCellRefinedBoxFix3D`, 8 ranks,
   T = 1).** The fix changes the scheme in serial too (item 3, T2), so the ghost arm of 11.35
   ran again. All four rungs completed.

   | N | L1 shape error | ratio to uniform N/2 | relative volume error | ratio to uniform N/2 | L1 shape error before the fix |
   |---|---|---|---|---|---|
   | 32 | 5.692e-3 | 0.89 | 1.349e-1 | 0.60 | 5.695e-3 |
   | 64 | 2.287e-3 | 0.83 | 3.213e-2 | 0.92 | 2.287e-3 |
   | 128 | 3.488e-4 | 0.61 | 4.529e-3 | 1.27 | 3.488e-4 |
   | 256 | 1.122e-4 | 0.82 | 7.370e-4 | 0.91 | 1.122e-4 |

   Fitted order over the four rungs: shape 1.97 (pairwise 1.32, 2.71, 1.64), volume 2.54
   (pairwise 2.07, 2.83, 2.62). The band gradient error at T/2 is 1.141e-1, 1.039e-1,
   2.219e-2, 7.981e-3 (fitted order 1.37; ratio to the control 0.61 to 1.07). **G2 PASSES**:
   every ratio is at most 2 and the shape order is at least 1.5. The PREDICTION holds: the L1
   shape error changes by 0.05 % at N = 32 and by less than 0.01 % at the other rungs, and
   the volume error by at most 0.15 %. The numbers of 11.35 are therefore confirmed to this
   accuracy, and this table supersedes them. Table:
   `docs/semi-lagrangian-level-set/sl-level-set-article/data/tables/ghostCellRefinedBoxFix3D_errors.csv`.
6. **The pre-merge control (MEASURED 2026-11-17; driver job 56566967, polyhedral arms
   56566968 to 56566977, unit gate 56566978).** The criteria C1 to C3 were written into
   `config/integration/ghostDecompN64np4.yaml` before the runs. The reference is the round-3
   tree of 11.37 (31c4a032); the only code difference is the ghost-cell class.
   - **C1 identity: PASS.** 144 of 144 metric CSV pairs are identical at tolerance 0 in 48
     case pairs: advConv2Dtranslation 36 of 36, advConv3DshearHex 27 of 27, s0Translation2D
     48 of 48, a0Identity2Dvortex 6 of 6, advConv3DshearPoly 27 of 27 (shared meshes). The
     ghost rung is not in this comparison, because the fix changes it by design (item 5).
   - **C2 unit gate: PASS.** `leiaTestGhostCellReconstruction` returns 0 in serial and on
     4 ranks on both meshes; E1 to E3 pass with the same error values as in round 3. The
     ghost data count is 17672 in serial and on 4 ranks (round 3: 17932 and 17948).
   - **C3 serial against 4 ranks, metric CSVs, N = 64: PASS.** Largest relative difference of
     the ghost class: 1.4e-10 (volume error), 7.7e-12 (gradient error, L2), 4.2e-12 (gradient
     error, L1); the shape error is identical. The original class gives 1.5e-10 (volume) as
     before. Before the fix the ghost class gave 5.2e-5. `MEAN_DELTA_X` still differs by
     2.8e-4 in both classes (the metric defect of 11.36 item 6).
   Not measured: a decomposition other than 4 ranks at N = 64 for the cell-by-cell
   comparison. The branch is merged into `development` after this control (supervisor,
   2026-11-17).
7. **Open, a base-class defect.** The option that excludes boundary faces from the stencil
   (`slReconstruction.C`, not the default) uses the same index test. In parallel it misses the
   patch faces of another rank. The fix belongs in the base class and needs its own
   bit-identity gate. The `MEAN_DELTA_X` defect of 11.36 item 6 is also open.
   MEASURED 2026-11-18 on the branch `fix/sl-remote-patch-faces`: section 11.41.

### 11.39 PDE level set: step A round 2 -- the model's own extension u(Y), per layer (2026-11-18, Lichtenberg, special00005)

1. **The change.** `leiaTestVelocityExtension` writes a third CSV, `leiaTestVelocityExtensionLayers.csv`
   (c44b5738). It holds the error per topological layer l = 0..8 and over l = 0..3 (the layers that the
   compact face curvature reads, 11.33 item 4) against three references: u(Pi(x)), u(Y) at the Newton
   point Y = x - psi grad psi/|grad psi|^2 of the EXACT input, and the blend reference of
   `projectionBlend`. It also holds the face flux against u(Y).Sf and |Y - Pi|/h. The two existing CSVs
   are unchanged. Arms: `projectionBlend` (distance first, w1 = 4 h, w2 = 8 h: the model's own
   extension of the Bothe-Maric-Soga manuscript) and `closestPoint` (newton step, layer band,
   extendThroughFade). Configs `aStatic2Dr2`, `aStatic2Dr2Ellipse`, `aStatic2Dr2Par` (R1 to R9 in the
   headers, written before the run); read-out `pde_a6_analysis.py`. Clone `leia-pde-a6` at c44b5738,
   jobs 56592686 to 56592689.
2. **R1 PASS: projectionBlend is second order against u(Y) on the layers that the curvature reads,
   on every input.** E_EXTY_L1_L0TO3 at N 128 / 256 / 512: 2.52e-3 / 6.33e-4 / 1.59e-4 (distance),
   2.60e-3 / 6.36e-4 / 1.59e-4 (quadratic, q about 0.3), 2.52e-3 / 6.33e-4 / 1.59e-4 (scaledDistance);
   orders 1.99 to 2.03. The face flux E_FLUXY_L1_L0TO3: orders 1.91 to 2.06. Ellipse: orders 1.92 to
   2.00 (R1e). The error does not depend on q: the three inputs agree to 2 %. The falsification
   condition (an order below 1.5) is not met.
3. **R3 PASS: closestPoint is second order against u(Pi) and against u(Y)** in layers 0..3 on every
   input and on the ellipse (orders 1.83 to 2.23). On the quadratic input it targets Pi, not Y: against
   u(Y) its error is 2.56e-4 at N 512, ten times its error against u(Pi) (2.59e-5); |Y - Pi| = O(d^2) at a
   fixed layer, so both references give the same order (R5 PASS: D_YPI order 0.90 to 1.03).
4. **R4 PASS: the Taylor sample of projectionBlend sets its error, and the error grows with the layer.**
   Distance input, N 512, E_EXTY_L1 per layer 0 / 1 / 2 / 3: projectionBlend 9.9e-6 / 6.9e-5 / 1.9e-4 /
   3.7e-4 (ratio l3/l0 = 37); closestPoint 1.2e-5 / 1.9e-5 / 2.6e-5 / 3.1e-5. On a signed distance,
   closestPoint is 12 times more accurate in layer 3. On the quadratic input projectionBlend is the more
   accurate one against u(Y) (1.6e-4 against 2.6e-4 over l = 0..3).
5. **The face flux of closestPoint degrades at the face layer 3.** Distance input, N 512, E_FLUXY_L1:
   1.7e-5 (face layer 2) against 1.9e-4 (face layer 3); the layer-0..3 flux converges at order 1.40 to
   1.60 only (circle), 1.31 to 1.63 (ellipse). READING (DERIVED from the per-layer cell errors): the
   layer band of nLayers 3 extends fully on l <= 3; layer 4 is already in the fade (E_EXTY_L1_L4 =
   1.6e-3), and the faces between layers 3 and 4 interpolate a faded value. projectionBlend has no such
   step: its face flux at face layer 3 is 3.1e-4 and second order. This bears on the band width of step
   B (the plateau test): the transport reads the face flux of layer 3.
6. **R2 FAIL as pre-registered, on the coarse pair only.** projectionBlend reproduces its own blend
   operator at order 1.91 to 2.07 on every layer between N 256 and 512, but between N 128 and 256 three
   columns miss 1.8: layer 8 on the distance input (1.79), layers 5 and 6 on the quadratic input (1.76,
   1.64). Ellipse: R2e PASS. The blend lies outside the layers that the curvature reads.
7. **R8 FAIL as pre-registered; the cause is the read-out, MEASURED.** At np 4, every CELL column of
   projectionBlend equals serial to 1.2e-12 (all layers, both inputs, N 128 to 512); the FACE columns
   differ by 0.2 to 1.2 %, because the face norms summed internal faces only, so np 4 lost the processor
   faces. Fixed in the test application (each coupled face counted once, owner side; serial unchanged).
   R7 PASS (layer counts equal at np 4), R9 PASS (closestPoint within 1.72 % at N 128, 0.07 % at N 512).
8. **R6 PASS (inertness):** 18 of 18 `leiaTestVelocityExtensionExact.csv` of the closestPoint arms are
   byte-identical to round 1 (clone `leia-pde-a5`). Duplicate cases of one arm: 12 of 12 identical.
9. **Wrong-reason checks.** (a) Three cases have no CSV: projectionBlend first N 64 (distance,
   quadratic) and projectionBlend second N 512 (distance). These are LAUNCH FAILURES, not results:
   `/work/scratch` reached its hard file limit during the run (cquota: 24,999,191 of 25,000,000 files
   for tm83tomy; "Disk quota exceeded" in the driver log). No pre-registered verdict reads these cases.
   (b) On the quadratic input E_EXTB differs from E_EXTY on l <= 3 by up to 0.6 % (N 128) and 0.02 %
   (N 512): some layer-3 cells are partly blended. DERIVED: the Newton distance of psi = d (d + 2R) is
   d (d + 2R)/(2 (d + R)), larger than |d| inside the circle, so a layer-3 cell inside can have
   |psi|/|grad psi| > 4 h. The ratio goes to 1 as h -> 0 at a fixed layer, and R1 holds. A blend in
   Newton-distance units does not guarantee the full extension on a fixed layer count when q != 1; a
   blend by topological layer would.
10. **Verdict and next step.** The core read-outs pass (R1, R3, R4, R5, R6, R7, R9); R2 fails on the
    coarse pair outside the curvature layers; R8 fails on the instrument. Step A in 2D is a pass for
    escalation: step B round 1 (the marker test, `bMarker2D*`) is submitted from a clone in $HOME,
    because /work/scratch cannot take new files. The 3D studies (`aStatic3Dr2*`) wait for space on
    /work/scratch (they need about 15 GB). The 3D template identity run (`a6Identity3Dshear`) is
    incomplete for the same reason: one of its two CSVs could not be written.

### 11.40 PDE level set: step B round 1 -- the marker test (2026-11-18, Lichtenberg, special00005)

1. **The change (all new runtime-selectable classes; fc679662).** `gradedSphere` (implicitSurface):
   psi0 = g(z)(|z| - R), g = 1 + 0.3 (z0^2 - z1^2)/(|z|^2 + 0.01^2), so q0 = g is 0.70 to 1.30 on the
   circle (the marker test of the Bothe-Maric-Soga manuscript, section 5). `linearFlow` (velocityModel):
   v = G (x - x0) + b. `interfaceMarkers` (function object, libleiaCore): 720 markers on the initial zero
   set moved with the prescribed flow by RK4; q_h and psi_h sampled by cell-point interpolation;
   E_Q = q_h - q0 (without feedback q is constant along the markers for the extension u(Y)) and
   E_POS = psi_h/q0, L1 and L2. Case `markerTest2D` (problem data only). Configs `bMarker2Dtranslation`,
   `bMarker2Dstrain`, `bMarker2DstrainPar` (B1 to B8 in the headers, written before the run); read-out
   `pde_b1_analysis.py`. Clone `$HOME/leia-pde-h` on Lichtenberg (/work/scratch at its file limit,
   11.39 item 9), jobs 56594964 to 56594969.
2. **Inertness PASS:** 100 of 100 CSVs of aStatic2Dedge and a0Identity2Dvortex identical to clone
   `leia-pde-a5`.
3. **The instrument passes.** t = 0 row: E_Q_L1 9.4e-4 / 2.3e-4 / 5.8e-5 at N 128 / 256 / 512 (orders
   2.02, 2.00; B5 PASS); every marker found in every row (B6, B7 PASS).
4. **Translation (the null arm) PASS.** The three arms (none, projectionBlend, closestPoint) agree to
   1.1e-10 relative (B1); E_Q_L1 and E_POS_L1 converge at orders 1.97 to 2.04 at T/2 and T (B2).
5. **Pure strain: the baseline behaves as derived (B3 PASS).** Without an extension E_Q_L1(T) = 0.33 at
   every N (order 0.00): q changes by exp(-T n.G.n) along the markers.
6. **Pure strain with an extension: B4 FALSIFIED.** projectionBlend E_Q_L1(T) = 1.23e-2 / 2.19e-2 /
   2.45e-2 at N 128 / 256 / 512 (orders -0.84, -0.16); closestPoint 1.03e-2 / 2.46e-2 / 3.54e-2. The
   extension reduces the error by a factor 13 to 33 against the baseline, but the error GROWS under
   refinement. Time history (MEASURED): E_Q_L1 stays at its t = 0 level, then grows by 1.7 to 3.1 % per
   step; the onset is at a nearly fixed step count (about 67, 58, 44 steps at N 128, 256, 512), so the
   onset time falls with h. The signed mean stays small: the error is noise, not a bias. E_POS_L1 also
   degrades at N 512 at T (5.0e-5 against 2.5e-5 at N 256; B2s FAIL). The pre-registered consequence
   holds: step D does not start until the cause is known.
7. **np 4 (B7, B8 PASS, read from processor0).** The function object wrote its CSV into `processor0/`
   (time_.path() in a parallel run; fixed to globalPath in aebad0c7). np 4 equals serial to 4e-6
   (projectionBlend) and 2.6e-3 (closestPoint): the growth does not depend on the decomposition.
8. **Next: the discriminators `bDiscr2Dstrain`** (N 256, projectionBlend; CFL, the psi time scheme, the
   reconstruction gradient of linearUpwind and the flux form; D0 to D4 pre-registered in the header).
   DERIVED: a linearised continuum analysis of the loop psi -> Y -> u_e gives rates near |G| = 1 per unit
   time, far below the measured 17 to 30 per unit time at N 512, so the discretisation is suspected.
9. **The discriminators `bDiscr2Dstrain` (N 256, projectionBlend; jobs 56599221, 56599222; read-out
   `pde_b2_analysis.py`).** D0 PASS: the base arm reproduces round 1 exactly (293 rows, difference 0).
   **D1: the growth runs PER UNIT TIME.** The onset (E_Q_L1 > 2 x its t = 0 value) is at t = 0.093 /
   0.092 / 0.090 for CFL 0.5 / 0.25 / 0.125 (spread 4 %), at step 83 / 126 / 211 (spread 154 %). The
   growth rate is about 10 per unit time (1.85, 0.91, 0.45 % per step), against a strain rate |G| = 1.
   E_Q_L1(T) = 2.19e-2 / 2.14e-2 / 2.11e-2: the time step does not move it, so the amplifier is a SPATIAL
   operator, not the time integration. D2 FAIL: Euler reduces E_Q_L1(T) to 0.41 to 0.84 of the CN value
   (limit 0.2), and it doubles to quadruples E_POS: Euler only damps. D3 and D4 FAIL (no effect): the
   unlimited gradient and the interpolate flux form change E_Q by less than 1e-3 relative (the tokens
   were consumed: every CSV differs). DERIVED after the run (should have been before): for a LINEAR
   velocity the interpolate and correction forms are equal to round-off on a uniform mesh, so D4 could
   not discriminate on this case. The cause is not the time scheme, the limiter or the flux form.
10. **The raw-velocity control `bRaw2Dstrain` (no extension, read against its own exact q; job
    56599430, clone `$HOME/leia-pde-h2` at 2d371702).** `interfaceMarkers` integrates the deformation
    gradient F along each marker (dF/dt = grad(u) F) and reports E_QRAW = q_h - |F^{-T} grad psi0|.
    W1 PASS (the t = 0 row equals E_Q). **W2 PASS: the Eulerian transport under strain converges at
    order 2 against its own exact q:** E_QRAW_L1(T) = 3.30e-3 / 8.29e-4 / 2.07e-4 at N 128 / 256 / 512
    (orders 1.99, 2.00); the error grows smoothly with time (the field is compressed by up to e^0.5) and
    shows no onset. The transport is sound; the growth of item 6 belongs to the extension. Next: the
    band-width sweep `bBand2DstrainPB{2,4,8}` and `bBand2DstrainCP` (H1, H2 pre-registered; the
    hypothesis: the rate scales with the band width in cells, from the linearised loop).
11. **The band-width sweep (`bBand2DstrainPB{2,4,8}`, `bBand2DstrainCP`; jobs 56600094 to 56600098;
    read-out `pde_b3_analysis.py`). H1 and H2 FALSIFIED, with the sign reversed:** the growth is SLOWER
    and starts LATER in a WIDER band. projectionBlend (w1, w2) = (2, 4) / (4, 8) / (8, 16) cells: rate 28.2
    / 24.3 / 6.3 per unit time, onset t = 0.013 / 0.093 / 0.218, E_Q_L1(T) = 8.2e-2 / 2.2e-2 / 2.6e-3.
    closestPoint nLayers 2 / 3 / 5: rate 29.6 / 23.8 / 5.3, onset t = 0.048 / 0.089 / 0.187, E_Q_L1(T) =
    1.7e-2 / 2.5e-2 / 2.4e-3. I was wrong about the mechanism (the linearised loop inside the band); the
    measurement says the disturbance comes from the band EDGE (the blend or the fade, where u_e returns to
    u) and reaches the interface after a delay that grows with the band width. HYPOTHESIS (consistent with
    round 1, item 6): a band of a fixed CELL count is physically thinner at a finer mesh, so the
    disturbance arrives earlier, and the error at T grows under refinement. Test: `bEdge2Dstrain*`.
12. **The band-edge test (`bEdge2Dstrain*`, jobs 56600396 to 56600400; read-out `pde_b4_analysis.py`;
    research instrument: the blend at a FIXED PHYSICAL width, w1 h = 1/16, w2 h = 1/8).** The q error now
    CONVERGES, but at FIRST order: E_Q_L1(T) = 3.28e-3 / 1.41e-3 / 6.59e-4 at N 128 / 256 / 512 (orders
    1.22, 1.10; at T/2 1.45, 1.00); E_POS_L1(T) = 1.87e-4 / 8.02e-5 / 3.66e-5 (orders 1.22, 1.13), worse than
    the raw transport (1.38e-5 at N 256). E1 FAIL. The domain-wide arm (w 64/128 at N 256) gives the same
    error as the 1/16 band (1.42e-3 against 1.41e-3): beyond about 16 cells the band edge no longer acts,
    and a first-order error that does not depend on the band position remains (E2 FAIL as written: ratio
    0.065 to the (4, 8) arm passes, but the onset at t = 0.23 is before 0.3). TWO DEFECTS, MEASURED: (1) the
    band-edge disturbance, which makes a band of a fixed cell count non-convergent; (2) a first-order error
    with a wide band. HYPOTHESIS for (2): the band crosses the medial axis near the sharpening tips (rho =
    0.15 exp(-3t) = 0.033 at T), where the Newton point jumps. Test: `bSkel2Dstrain*` (S1, S2).
13. **The medial-axis test (`bSkel2Dstrain*`, jobs 56600781 to 56600787; read-out `pde_b5_analysis.py`;
    the blend at a fixed physical width 1/32 to 1/16). The medial-axis hypothesis is FALSIFIED.** At
    a = 0.3, where the band never reaches the medial axis (rho(T) = 0.096 > 1/16), E_Q_L1 converges at
    order 2.06 / 1.85 at T/2 but only 1.38 / 1.14 at T (7.3e-4, 2.8e-4, 1.3e-4), and the growth starts at
    N 512 at t = 0.47. At a = 1 the orders are 1.92 / 1.19 (T/2) and 2.26 / 1.94 (T); E_POS converges at
    order 0.9 to 1.6 in all arms. S1 and S2 FAIL. READING (MEASURED across items 6 to 13): every arm with
    an extension carries a component that grows in time at a rate that scales with the strain (about 2.5
    per unit time at a = 0.3, 5 to 8 at a = 1), that starts earlier at a finer mesh, and that
    the band edge excites (a narrow band in cells excites it strongly, items 6 and 11). The transport
    without an extension has none of it (item 10). The cause inside the extension is NOT known: it is not
    the time scheme, the limiter, the flux form, the band position alone or the medial axis.
14. **Figure:** `docs/pde-level-set/pde-level-set-article/data/figures/stepB_marker_histories.png`
    (`workflow/scripts/plot_b_marker_histories.py`, from the study directories of the home clones):
    E_Q_L1 against t for round 1, the raw transport, the band-width sweep and the fixed physical band.
15. **Open, for the supervisor (no run started):** (a) the next discriminator inside the extension, for
    example a frozen extension (u_e computed once from psi_0 and kept) against the updated one, which
    separates the feedback of psi on u_e from the transport of a non-solenoidal u_e; (b) the band edge
    must not excite the interface with a band of a fixed cell count (rule "No free parameters"); a
    candidate is an edge that the extension characteristics leave (an outflow boundary, as the source
    term with feedback makes it, plan section 6); (c) step D (the source) waits; the 3D step-A studies
    wait for space on /work/scratch.

### 11.41 Patch faces of another rank in the stencil, and the cell-size metric (2026-11-18, Lichtenberg, special00005)

Branch `fix/sl-remote-patch-faces` (merged into `development` on 2026-11-23, supervisor), code commits 1b2108a4 and
ead89f97. Clone `/work/scratch/tm83tomy/leia-integration`, OpenFOAM-v2606. The read-out
P1 to P4 is in `config/integration/remotePatchFaceLocateN64.yaml`, written before the runs.
This closes item 7 of 11.38 as a measurement; the merge waits for the supervisor.

1. **The defect.** `slReconstruction::stencilIsBoundaryFace()` and `buildKeep()` tested the
   compact stencil index against the boundary faces of the own rank. A physical patch face of
   another rank has an index in the halo range and was treated as a cell. Three code paths
   read the test on more than one rank: `stencilBoundaryFaces exclude`, `stencilBoundaryFaces
   inflowOnly`, and `valueBound lipschitzCone` with `coneBoundaryFaces false` (its default).
   The default settings (`include`, no bound) do not read it.
2. **The fix.** A flag "physical patch face" and the drop decision of the owning rank are
   distributed over the stencil map (`faceTail_`, `dropFlat`). One rank: unchanged.
3. **Serial against 4 ranks, psi cell by cell, N = 64 refined box, ghost class (MEASURED).**
   The first run of the AFTER jobs and of the identity set failed on the scratch file quota
   (item 7) and was repeated; the numbers below are from the repeat (jobs 56597212 to
   56597226).

   | arm | BEFORE: cells that differ after step 1 | AFTER: after step 1 | AFTER: mean abs. difference at t = 1 |
   |---|---|---|---|
   | exclude | 848 (dropped entries 130040 serial, 128090 on 4 ranks) | 0 (130040 in both) | 1.1e-7 |
   | inflowOnly | 0 (8836 dropped in both) | 0 | 1.1e-16 |
   | lipschitzCone | 0 | 0 | 1.1e-16 |

   - **P1 holds for exclude.** inflowOnly is a null arm as predicted. The lipschitzCone arm
     shows no difference before the fix, so it is not a discriminator on this case.
   - **P2 FAILS as written for exclude.** No cell differs at the threshold at any written
     step, and the difference is at round-off size until step 60 (4e-15). It then grows by a
     constant factor of 1.25 per step (largest difference 4e-15, 2e-11, 2e-9, 1.6e-7, 1.2e-4
     at steps 60, 100, 120, 140, 170). The mean at t = 1 is 1.1e-7, above the limit 1e-12.
     HYPOTHESIS: the option `exclude` amplifies round-off at the walls (one-sided fits), and
     the decomposition only seeds the round-off. Not tested: the same growth between two
     serial runs with a perturbed initial field. Before the fix the mean at t = 1 was 1.4e-4.
4. **P3 identity against the tree of `development` (c2301068), HOLDS** (all nine polyhedral
   arms completed). advConv2Dtranslation 36 of 36, advConv3DshearHex 27 of 27, s0Translation2D
   48 of 48, a0Identity2Dvortex 6 of 6 CSV pairs identical at tolerance 0. Polyhedral arms on
   48 ranks: the arms `none` and `stencilBounds` differ only in `MEAN_DELTA_X`; the three
   `lipschitzCone` arms change, as pre-registered: relative volume error by 1.6 to 1.9 %,
   shape error by 0.4 to 1.9 %. Every earlier multi-rank `lipschitzCone` result carries the
   defect at this size.
5. **P4, the metric `MEAN_DELTA_X`.** The function object `gradPsiErrorCSV` averaged the
   cell-to-cell distance over the internal faces of each rank only. It now counts each
   processor face with the weight 1/2 on both ranks. Serial against 4 ranks at N = 64:
   4.7e-12 relative after the fix (before: 2.8e-4); the serial value is identical to the one
   before the fix. **P4 FAILS as written** (limit 1e-12): the remaining difference is the
   summation order over about 1e6 faces. The limit was too strict for a sum of this size.
   `MAX_DELTA_X` did not differ before or after. On the polyhedral meshes at 48 ranks the
   old value was wrong by 0.14 to 1.2 %.
6. **Assessment.** The defect of item 1 is removed where it was measurable (exclude, step 1;
   the dropped-entry counts agree). Two read-outs fail as written, both at a size that the
   fix does not explain: an amplified round-off in a non-default option, and a summation
   order. The supervisor decides the merge.
7. **Incident: the scratch file quota.** On 2026-11-18 at about 01:55 the scratch area of
   the account reached its hard limit of 25,000,000 files (soft limit 20,000,000, grace
   period until about 2026-11-18 18:00). OpenFOAM failed with "Couldn't create directory" in
   every job of this session that started a new case, and `foam_log_state.sh` reports such a
   run as DIVERGED. All outputs of that window are void and were repeated. An archive job
   packed finished check directories of this session into tar files
   (`leia-integration/archives_20261118/`, member counts verified before removal).
### 11.42 The first 3D baseline of the method gate: stationary, translating and oscillating droplet (2026-11-18, Lichtenberg, special00005)

Branch `work/droplets3D` (merged into `development` on 2026-11-23, supervisor). Supervisor, 2026-11-18: "work until we can
simulate the 3D stationary, translating and oscillating droplet accurately". The 2D gate has
no pass; this run is the supervisor's decision to measure 3D now. Clone
`/work/scratch/tm83tomy/leia-drop3d`, binaries c2301068, OpenFOAM-v2606, hexahedral
blockMesh, 6 mm box, R = 1 mm, 32 ranks, viscosity `geo_lin` (the open item of
`methodGate3D.yaml`). The proposed criteria A and the predictions P1 to P3 are in the header
of `config/gates/methodGate3D.yaml`, written before the run (1284c499). The number 11.41 is
used on the branch `fix/sl-remote-patch-faces`.

**Summary.** The stationary droplet is accurate except for one criterion. The oscillating
droplet completes, but its period is 1.4 to 2.7 % short and moves away under refinement. The
translating droplet is NOT accurate: it ends inside a blow-up, and two separate defects are
measured. The reference period of the 3D oscillating droplet in the record was wrong and is
corrected (item 4).

1. **Runs.** 4-rank smoke first (11 of 11 cases completed, 8 ranks against 4 ranks 9e-12).
   Full gate, driver 56597106: 16 of 16 cases completed; exact 1D arm passes (2.5e-6); shear
   16 ranks against 32 ranks 7e-12 (PASS). The first full run failed on the scratch file
   quota and is void (`*_VOID_quota_20261118`). Tables:
   `docs/gradient-controlled-level-set/gcls-level-set-article/data/tables/methodGate3D_baseline_*.csv`.
2. **Stationary droplet (T = 0.025 s; N = 60, 78, 102; R/h = 10, 13, 17).**

   | metric | N = 60 | N = 78 | N = 102 | fitted order |
   |---|---|---|---|---|
   | shape error / R (L2 of the zero set) | 5.51e-4 | 2.84e-4 | 1.85e-4 | 2.06 |
   | relative pressure-jump error | 1.01e-3 | 4.78e-4 | 3.01e-4 | 2.28 |
   | curvature error in the band (L2, relative) | 1.10e-3 | 7.08e-4 | 3.78e-4 | 2.02 |
   | band gradient error | 2.17e-3 | 1.28e-3 | 7.42e-4 | 2.02 |
   | relative volume error | 6.2e-7 | 9.9e-7 | 2.8e-7 | not monotone |
   | spurious current, L2 [m/s] | 1.15e-6 | 1.09e-6 | 1.85e-6 | -0.90 |
   | spurious current, L1 [m/s] | 2.4e-7 | 2.0e-7 | 4.9e-7 | -1.33 |

   A-stationary: four of five criteria hold. The end-time current does not fall with N
   (P1 holds). Its size is 1.9e-6 m/s (capillary number about 2.5e-8).
3. **Translating droplet (U0 = 0.05 m/s, T = 0.02 s = 1 R of travel).** Every rung
   completes, but the end time lies inside a blow-up, so the end-time numbers are not errors
   of a converged solution and their orders mean nothing: shape error / R 8.8e-2, 2.6e-2,
   1.8e-2; L2 disturbance velocity 7.7e-2, 1.1e-2, 9.6e-3 m/s (19 % of U0 at N = 102);
   relative volume error 2.6e-3, 2.9e-4, 4.4e-4; pressure-jump error 1.4e-2, 7.1e-3, 8.6e-3.
   A-translating FAILS. P2 named the right weak points and did not predict the blow-up.
   - **Defect 1, the growth of the curvature error (MEASURED).** The standard deviation of
     the band curvature (exact value 2000 1/m) is flat until t = 0.008 s and then doubles
     about every 2 ms:

     | t [s] | 0.010 | 0.012 | 0.014 | 0.016 | 0.018 | 0.020 |
     |---|---|---|---|---|---|---|
     | 6 mm box, N = 60, BDF2 | 4.2 | 7.5 | 14 | 28 | 94 | 3502 |
     | 6 mm box, N = 102, BDF2 | 2.9 | 5.0 | 10.6 | 20 | 40 | 1645 |
     | 6 mm box, N = 60, Euler (instrument) | 3.0 | 6.4 | 13 | 27 | 94 | 4483 |
     | 8 mm box, N = 80 (same h as N = 60), BDF2 | 4.2 | 7.5 | 14 | 26 | 41 | 42 |

     The rate does not depend on h (N = 60 against 102), on the time scheme, or, until
     t = 0.016 s, on the box. The extreme curvature and velocity sit at the band edge on the
     trailing diagonals until t = 0.014 s and at the leading pole from t = 0.016 s
     (`fieldMinMax` on the written times). The band gradient error grows linearly in time
     from the first step (L2: 2.2e-3 to 5.9e-3 at t = 0.01 s on N = 60; 7.5e-4 to 9.0e-3 on
     N = 102, larger on the finer mesh), and the ratio max/min of |grad psi| in the band
     reaches 1.05 and 1.11. On the stationary droplet the same error stays at 2.2e-3 and the
     curvature deviation falls from 2.2 to 0.5. HYPOTHESIS: the curvature error is driven by
     the loss of the signed-distance property under translation, the open mechanism of the
     gradient-control line ([[hubs/gradient-control]]); not tested here.
     - H-ddt (`config/droplets3D/translatingEulerHorizon3D.yaml`): FALSIFIED. With Euler in
       both equations the growth is the same (third table row).
     - H-outlet (`config/droplets3D/translatingBox8mm3D.yaml`): the pre-registered case
       "between 20 and 100: both mechanisms act". On the 8 mm box the deviation is 42 1/m at
       t = 0.02 s (6 mm box: 3502) and the largest disturbance velocity is 7.9e-3 m/s (6 mm
       box: 2.9 m/s). The growth until t = 0.016 s is the same in both boxes, so it does not
       come from the outlet. The last factor of 37 in 2 ms on the 6 mm box appears only when
       the leading pole is about 1.1 mm from the outlet.
       After t = 0.02 s the 8 mm run gives 29, 58, 5240 1/m at t = 0.024, 0.028, 0.032 s: it
       blows up between t = 0.028 and 0.032 s, when the pole is about 1.5 mm from the
       outlet. My prediction "not before t = 0.034 s" (a fixed distance of 1.1 mm) is
       FALSIFIED. The blow-up comes later in the larger box, but neither a fixed outlet
       distance nor the time alone gives its onset. The inlet and the side walls are also
       1 mm farther away in the 8 mm box, and this study cannot separate them from the
       outlet. The cause of the final blow-up is NOT established.
   - **Defect 2, the disturbance at step 2 (MEASURED,
     `config/droplets3D/translatingKickDdt3D.yaml`).** The largest disturbance velocity is
     2.3e-4 m/s after step 1 and 1.6e-2 m/s after step 2 on N = 60 (4.3e-5 and 9.0e-2 m/s on
     N = 102, 1.8 U0). Step 2 is the first step with the three-level formula. Largest value
     over steps 2 to 5 on N = 60, (momentum scheme, density scheme): (backward, backward)
     1.95e-2; (backward, Euler) 1.95e-2; (Euler, backward) 6.0e-3; (Euler, Euler) 3.8e-4 m/s.
     The pre-registered prediction holds (limit 1e-3). With the backward density scheme the
     auxiliary density equation has, at step 2 only, a relative mass residual of 4.1e-3 (L1)
     and a clip of 8.7e-5; at every other step the residual is about 1e-10. The disturbance
     decays slowly: the largest value stays near 6e-3 m/s (12 % of U0) until the blow-up,
     against 5e-4 m/s with Euler. DERIVED from `rhoLENTEqn.H` and `resetRhoLENT.H`: the
     density of the old time levels is the geometric density after the end-of-step reset,
     and the BDF2 form of `ddt(rho U)` needs two old levels that are consistent with the
     mass flux. HYPOTHESIS: at step 2 the level n-1 is the initial density, which is not
     consistent with the reset density of step 1. Not tested: the same run with the initial
     density taken from the reset.
4. **Oscillating droplet (prolate spheroid a = 1.1 R, T = 0.025 s).** Every rung completes.

   | metric | N = 60 | N = 78 | N = 102 |
   |---|---|---|---|
   | period [ms] | 8.120 | 8.088 | 8.011 |
   | period against Lamb, 8.232 ms | -1.4 % | -1.8 % | -2.7 % |
   | damping rate [1/s] | 6.94 | 4.04 | 5.14 |
   | relative volume error | 4.3e-3 | 3.6e-3 | 2.4e-3 |
   | band gradient error | 0.065 | 0.049 | 0.059 |

   A-oscillating FAILS: the period error is above 2 % at the finest rung and grows under
   refinement (Celik: divergent), and the volume error is above 1e-3 (order 1.1). The damping
   rate is not monotone; Lamb's rate for a viscous drop without an outer fluid,
   (n - 1)(2n + 1) nu / R^2 = 5.0 1/s, is a reference that the record did not have (DERIVED,
   air neglected). The Laplace pressure drifts from 145.0 to 147.9 Pa on N = 102.
   **RETRACTION.** The record gave the Lamb period of the 3D mode as 11.65 ms. The formula in
   `make_gate_summary.py` was `n (n - 1)(n + 2) sigma / ((n rho_d + (n + 1) rho_a) R^3)`.
   Lamb's formula is `n (n + 1)(n - 1)(n + 2) sigma / (((n + 1) rho_d + n rho_a) R^3)`; for
   rho_a -> 0 it is Rayleigh's `8 sigma / (rho_d R^3)` at n = 2. The correct period is
   8.232 ms and `T_REF` is 1.310e-3 s. The gate summary of this run printed -30 to -31 %
   against the wrong value; the table above uses the correct one. P3 ("period error above
   2 %") was written against the wrong reference; it holds against the correct one at the
   finest rung only. The 2D value (9.508 ms) is not affected. No earlier result used the 3D
   value.
5. **Shear arm (kinematic, reversed, T = 3).** Shape error 1.5e-2, 6.5e-3, 2.7e-3 (order
   3.1); volume error 2.9e-3, 1.2e-3, 3.1e-4 (order 4.1); the band gradient error at the end
   time grows, 2.4, 3.3, 53.
6. **Assessment, and what I propose.**
   - Stationary: usable. Open: the current that does not fall with N (the two-factor law of
     the 2D record).
   - Translating: two defects, both measured, neither removed. (a) The step-2 disturbance
     has a cheap test: take the density of the level n-1 at step 2 from the same reset as
     every later step, as a run-time-selectable start-up option of the mass-flux family,
     inert by default. (b) The curvature growth is the 3D form of the gradient drift; the
     routes are the gradient-control candidates (all failed the 2D gate) and the PDE
     level-set line with a velocity extension (in progress in another session). A
     redistancing instrument is not selectable in the 3D templates (`type noRedistancing`
     is written into them).
   - Oscillating: the period error needs a discriminator between transport (gradient drift)
     and force; none ran.
   - Not measured in 3D: the viscosity model `alg_lin` (the templates have no token), any
     candidate, the Eulerian line, a polyhedral mesh, a horizon longer than 0.025 s.
### 11.43 Scratch data: the clean-up and the lean field output (2026-11-18, Lichtenberg, special00005)

Branch `feature/lean-output` (merged into `development` on 2026-11-23, supervisor; commits 3e6a1f48, bcc8b05a). The numbers
11.41 and 11.42 are used on the branches `fix/sl-remote-patch-faces` and `work/droplets3D`.
The plan with the open decisions D1 to D7 is `docs/plan-3d-droplets-next-steps.md` on
`work/droplets3D`.

1. **The limit.** The scratch area of the account has a quota on the number of files: soft
   20,000,000, hard 25,000,000 (`cquota`). It reached 24,999,191 on 2026-11-18 at about
   01:55; jobs then fail with "Couldn't create directory", and `foam_log_state.sh` reports
   DIVERGED. State on 2026-11-19: 17,335,850 files, below the soft limit, no grace period.
2. **The clean-up of this session's data (supervisor's go, job 56627323, MEASURED).**

   | item | action |
   |---|---|
   | eight tar files of finished identity rounds and locate runs (157 GB) | removed |
   | clones `leia-integration`, `leia-ghost`, `leia-integration-base` | CSVs, logs, ledgers and the profile files copied into one tar per clone (1,379, 554 and 735 files; member counts verified), then removed |
   | `leia-amp-schemes`, `leia-amp-schemes-c`, `.leia-int-logs` | copied (42, 28, 49 files), then removed |
   | `leia-drop3d` | void and smoke directories removed; `processor*` and all times except 0 and the last removed in 23 cases; 138,917 files to 8,404 (54 GB to 5.8 GB) |
   | `leia-curvature` (supervisor: this session's to prune) | the same rule in 559 cases, 8,157 directories; 583,452 files to 45,042 (281 GB to 87 GB) |

   The copies are in `/work/scratch/tm83tomy/leia-kept-20261118/`. The account went from
   23,214,885 to 22,176,796 files during the job. Every result of the removed data is in
   sections 11.35 to 11.42 with its committed table; a case is simulated again from its
   committed config. The rule script is not in the repository (`$HOME/prune.py` on the
   cluster): a case directory is a directory with `system/controlDict`.
3. **Lean field output (workflow and templates only, no solver change).**
   - Token `PURGE_WRITE` (controlDict `purgeWrite`), default 0; all 38 case templates had 0.
   - Workflow key `keep_fields`, default `all`. With `last`, a finished parallel case keeps
     time 0 and the last written time, and its processor directories are removed, except
     `processor0/constant/polyMesh/owner`, the declared output of the `decompose` rule. A
     failed case is not reconstructed and keeps its processor directories.
   - The method gates set `keep_fields: last` and `purge_write: 2`.
   - A full gate run removes the case directories of its finished smoke.
   - `ghost_locate.sbatch` packs its two solved copies into one tar.
   - **4-rank smoke of the 3D gate (MEASURED, drivers 56628958 and 56629448, binaries
     c2301068):** the first run failed in the three droplet arms: their only written time is
     0, and `reconstructPar -latestTime` without `-withZero` selects no time. Fixed in
     bcc8b05a. The second run returns 0; the exact 1D arm and the 8-rank check pass (1.1e-12,
     9.1e-12); the stationary, oscillating and shear values equal those of the smoke of
     11.42 to all printed digits. A finished droplet case holds 54 files (about 136
     before), a shear case 69.
   - **Not measured:** a full-length run (about 6,900 files per case before), the path of a
     failed case, a study outside the gates with `keep_fields: last`, and the default
     path `all` on this branch (it is the old command, unchanged).
   - Not done: collated file handling, binary format, and a smaller set of written fields
     (steps 3 to 5 of the plan).

### 11.44 The AMR line: SLLS on cubic cells with dynamic AMR, first runs (2026-11-23, Lichtenberg, special00005)

Branch `feature/slls-amr` (from `development` 835b8728). The plan and the scope of the
pre-print, version 1, are in `docs/plan-sl-amr-preprint.md`. Clone
`/work/scratch/tm83tomy/leia-amr-dev`, binaries 5d54032f; blastAMR is the own clone
`$HOME/OpenFOAM/blastAMR-v2606` (fork at 9c4f667, built for OpenFOAM-v2606).

1. **What the branch adds.** Every item is a new run-time-selectable class or a
   composition root; the defaults are inert (`DYNAMIC_MESH staticMesh`,
   `SL_MESH_TRANSFER none`, `SL_SOURCE none`).
   - `leiaSemiLagrangeLevelSetFoam` constructs a dynamic mesh and calls `mesh.update()`.
     After a change of the topology the solver constructs its semi-Lagrangian objects,
     the narrow band, the velocity model and the phase indicator again.
   - `cubicLatticeQuadraticWeightedLeastSquares`: the fit of the ghost-cell class, with
     one operator of the unit cube (9 x 26) for every cube that has the 26 lattice
     positions filled. It reads the levels from the registry and supports three levels.
   - `slMeshTransfer quadraticFit`: a child cell gets the value of the parent's
     quadratic; a merged cell gets the mean of its children minus (h_c^2/8) tr(H).
   - `slRefinementBand`: the field `amrBand`, 1 within 6 cell layers of the interface
     (3 for the face curvature, 1 for the fit stencil, 1 guard against ghost values,
     1 for the travel at CFL <= 1). blastAMR refines on it: two levels, 2 buffer cells.
   - `slSource rescaling`: the algebraic rescaling with the trigger
     max| |grad psi| - 1 | > theta over the band. Written, not yet run in a study.

2. **Smoke, 4 ranks** (`config/slAmr/amrSmokeTranslation3D.yaml`, base N = 16, finest
   h = 1/64, T = 0.1, CFL 0.5; MEASURED). PASS. 56 steps in 14 s. The initial
   adaptation takes 4 mesh updates and ends at 50472 cells; the time loop has 16 mesh
   changes with 46104 to 50472 cells. No linear fit, no constant fit, no cell without a
   lattice, no cell that keeps a coarser cell in its stencil. At t = 0.1 the relative
   volume error is 2.03e-5 and the relative shape error is 3.73e-3. The first run of the
   smoke (binaries 831f3f55) reported 4768 cells "not a hexahedron": a cell with hanging
   nodes has no hexahedral shape. The lattice now comes from the 8 anchor points.

3. **Serial against 4 ranks** (`amrDecompSerial3D`, `amrDecompNp4_3D`; MEASURED). Not a
   pass as written. Equal: 56 steps, the cell count at each of the 20 mesh changes. The
   gradient CSV differs by at most 1.0e-12 relative, the shape error by 1.9e-12. The
   volume error differs by 5.2e-8 relative in one row, where it changes its sign and is
   1.67e-10; the absolute difference is 8.7e-18, 6.8e-16 of the droplet volume. The
   criterion (1e-9 relative for every metric) cannot hold for a metric that crosses
   zero. The next check divides the difference by the reference volume.

4. **Load balancing** (`amrBalance3D`, `allowableImbalance 0.02`; MEASURED). 15
   redistributions against 5 in the standard run. The gradient CSV and the shape error
   are identical to the standard run; the volume error differs as in item 3 (1.0e-17
   absolute). A redistribution does not change the result.
   RETRACTED: "the smoke did not exercise load balancing" (the first reading of the
   smoke). Its log has 5 redistributions, 2 of them in the time loop.

5. **Amplification with three cell sizes** (`docs/analysis-amplification-sl`, numerical
   matrix symbol, laptop; MEASURED, branch `wp-analysis/three-levels`, merged). Growth
   factor - 1 of `C-Cp/L2+g` in 3D at Co 0.5 / 1.0: one transition 4.4e-3 / 3.7e-3;
   buffer of 1 cell 1.2e-3 / 0; 2 cells 2.1e-3 / 2.4e-3; 3 cells 4.5e-3 / 5.2e-3. The
   buffer of 2 cells of the AMR line passes the criterion 4.41e-3 in 2D and 3D (P5a,
   P5b hold). P5c is falsified: the buffer of 1 cell is not worse. P5d is missed: the
   buffer of 3 cells is 1.3 to 2.2 times the buffer of 2. Each value belongs to one
   block geometry and is not a bound (a 2D scan of 70 blocks gives 2.2e-4 to 3.7e-3).
   The powers of the update matrix over 2000 steps follow the growth factor; the neutral
   cases stay bounded (at most 18.5 in 3D), with no algebraic growth. The tables
   evaluate the polynomial of the arrival cell, as the solver does (DERIVED from the
   script).

6. **Open** (state before items 7 to 11). The unit gate of the transfer. Every study of
   the plan. Up to
   three fits per step (advection, transfer, rescaling trigger). The second pass of the
   initial adaptation refines to 136684 cells before it settles at 50472.

7. **Unit-cube operator against the ghost-cell class** (`cubicRefinedBoxN64`, static
   refined box, 8 ranks; MEASURED). PASS. The gradient CSV agrees within 1.3e-12
   relative; the volume-error difference is 7.3e-15 of the reference volume. CPU time
   11.1 s against 20.6 s.

8. **The inert composition root** (regression set; MEASURED). Hexahedral rungs: 36 of
   36 (`advConv2Dtranslation`) and 27 of 27 (`advConv3DshearHex`) metric CSV pairs
   identical at tolerance 0 against the base b14c72b9. Polyhedral rung: 50 of 54 pairs
   identical; 4 arms still run.

9. **Ladder A1, 3D translation, T = 1, CFL 0.5, rescaling off** (MEASURED). The
   pre-registered falsifier is met: the dynamic AMR line does not keep the accuracy of
   the uniform mesh.

   | finest h | uniform shape | AMR shape | uniform band gradient L1 | AMR band gradient L1 |
   |---|---|---|---|---|
   | 1/64 | 4.05e-2 | 4.82e-2 | 5.5e-2 | 8.0e-2 |
   | 1/128 | 9.64e-3 | 1.18e-2 | 6.9e-3 | 5.2e-2 |
   | 1/256 | 2.31e-3 | 1.80e-2 | 2.3e-3 | 7.4e-2 |

   Uniform shape orders 2.07 and 2.06; AMR 2.03 and -0.61. The AMR band-gradient
   error grows from t = 0.1. Map of |psi - distance|/h_fine at t = 0.9985, h = 1/128,
   finest level: interface layer 0.11 (leading side) and 0.05 (trailing side); layers 6
   to 8 0.33 and 0.12; coarse cells ahead 0.60. No coarser cell is nearer than 7.8
   layers, so the band is as designed. The error enters at the leading edge of the
   band. HYPOTHESIS: psi ahead of the band is transported on coarse cells (R/h = 4.8 on
   the base mesh of this rung), lags, and drifts into the fine band.
   VOID: the AMR volume error. It is 1.0e-1, 2.6e-2, 6.3e-3 at t = 0; the reference
   volume belongs to the unrefined initial mesh.
   Cost at the finest rung: 956804 cells (2.9 % of 33.5e6), 1173 s on 16 ranks against
   954 s on 96 ranks.

10. **Ladder A1 with the rescaling** (second order, trigger max||g| - 1| > 0.1 over the
    region; MEASURED). Negative. An event does not clear the trigger (0.1136 before,
    0.1145 one step later, uniform N = 64), so the map runs in every step from the
    first event, and the field is destroyed within 5 steps (deviation 16, negative
    discriminants). All AMR rungs and the uniform N = 64 rung end with a shape error
    above 20. On the uniform N = 128 rung the only event is at the last step: the
    band-gradient error falls from 6.9e-3 to 7.5e-4 and the shape error stays
    (9.69e-3). One event improves the gradient; a trigger that its own action does not
    clear is not usable.

11. **Defects found.** The AMR run does not write the mesh at the last time after a
    mesh change (the final fields cannot be read back). The parallel post-processing
    `postProcess -func "grad(psi)"` on an AMR case did not end in 20 minutes.


### 11.45 Walls, the H-band and the FE host (2026-11-24 to 2026-11-26, FE host and Lichtenberg)

Branch `feature/slls-amr`. Runs on Lichtenberg (special00005) and, since 2026-11-25, on a
machine without a scheduler through the Apptainer image `etc/apptainer/leia-openfoam-v2606.def`
and the profiles `profiles/container16` and `profiles/container48` (usage:
`etc/apptainer/README.md`). The image reproduces Lichtenberg: the curvature gate equal in every
printed digit, the inflowOnly translation within round-off (largest relative difference
2.3e-5 in a column of size 1.6e-12).

1. **Curvature of the unit-cube class: pass** (`config/slAmr/curvatureCubicLattice3D.yaml`).
   Quadratic sphere, rows solverCellCentreInverse, stableFootPoint, cutCellInverse: relative
   error 2e-12 (N = 32) and 3e-11 (N = 52); every row equals the uncached class within 3e-11
   relative to 2/R.
2. **Exact inflow data** (`rigidMotionProfile`, the mesh adaptation at the end of the step).
   Uniform N = 128: translation E = 8.4e-11 h (exact); rotation E = 7.3e-4 h. AMR translation
   E = 8.4e-4 h (T1 falsified). AMR rotation fails: a level-0 wall cell next to the level-1
   buffer grows by 2.4 per step from step 27, false sign changes appear at step 30, the
   volume error ends at 26 %. The band (6 fine layers and 2 buffer cells) reaches the wall
   above the sphere. Two fixes of `rigidMotionProfile` were needed (header name; the balance
   step of blastAMR builds patch fields on meshes without the fvSolution of the case).
3. **The foot is not the leading error of the rotation** (`quadSphereRotationUniformDt3D`):
   E = 7.27e-4, 7.90e-4, 2.70e-3 h at dt = 2 pi/1600, /3200, /6400. The error grows toward
   the walls (9.3e-3 h in the wall cells, 7e-5 h at the axis). Neither rk2 nor the
   prescribed cell velocity changes it (`quadSphereRotationWallSource3D`). Source: inflowOnly
   drops the outflow faces of 33,280 wall cells and 32,256 of them fall back to a LINEAR fit
   (two wall-normal positions only).
4. **H-band falsified** (`hBandQuadSphere{Translation,Rotation}3D`, class `layerBlended`).
   E at bandLayers 2 / 4 / 6: translation 0.67 / 0.40 / 0.17 h, rotation 2.05 / 1.58 / 1.10 h
   (limit 1e-3). The class has no defect: with the quadratic fit on both sides it reproduces
   the exact control (E = 8.36e-11 h, `hBandIdentityTranslation3D`). The error of the outer
   linear fit (about 0.0065 h per step on this profile) reaches the interface through the
   stencils of the inner fit.
5. **The foot-integrator family** (`slFootIntegrator`: taylor, rk2; later taylorCellGradient)
   and the hook `slReconstruction::advanceBoundary` are inert: serial runs before and after
   are bit-identical in 12 arms (`footFamilyIdentitySerial{2D,3D}`). The parallel form of the
   gate is not decisive on the FE host: the scotch decomposition there is not reproducible
   between two runs (11 of 14 cases differ), and results then differ at round-off.
6. **Boundary treatment decided (supervisor, 2026-11-26)**: boundary-face, edge and corner
   values as advected unknowns, the wall cell on the 27-point tensor interpolant. Symbol
   analysis (`docs/analysis-amplification-sl/sympy/wall_face_unknowns.py`,
   `wall_edges_corners.py`): exact for a quadratic (4e-14); no growth at walls, edges and
   corners for Co >= 0.1; a slab-wide remainder 2.6e-4 at Co 0.0164 that falls with the slab
   thickness; the production inflowOnly grows by 1.2e-3 to 3.1e-3 at the inflow wall at every
   thickness. Plan section 6 items 8 and 9; the unstructured form is a roadmap item.
   RETRACTED 2026-11-30: "the production inflowOnly grows by 1.2e-3 to 3.1e-3 at the inflow
   wall at every thickness". The script lets the cells of the SECOND layer read the wall
   faces (`slots_of_cell`, every variant but the last); OpenFOAM's point-neighbour stencil
   gives a boundary face only to the cells that share a point with it. With faces for the
   wall cells only, the growth of the standard data at Co 0.0164 is -2.0e-5 (normal) and at
   most +2.4e-5 (tangential). What stands: the standard data are not exact for a quadratic,
   and their growth for 0.1 <= Co <= 0.75 is 3.7e-2 (tangential flow). Found by the check of
   the pre-print section against the code.
7. **Class `cubicLatticeWallTensor`** (stage A, static cubic meshes).
   - Exactness gate (`wallTensorExact3D{serial,np4}`): the quadratic sphere translates out
     through the outflow wall; max error over all cells 1.6e-9 h (N = 32), 2.4e-9 h (N = 64),
     serial equal to 4 ranks.
   - Rotation (`wallTensorRotationDt3D`): first run falsified (the boundary-point velocity came
     from the Gauss gradient, biased in wall cells and applied transposed); second run E =
     2.63e-4, 7.66e-5, 4.65e-5 h, wall cells 1.74e-3, 8.45e-4, 4.32e-4 h (first order in dt).
   - With the foot integrator `taylorCellGradient` (the dt^2 term from a least-squares gradient
     of the cell values; `wallTensorRotationCellGradDt3D`): E = 2.59e-4, 6.48e-5, 1.62e-5 h,
     wall cells 2.81e-4, 7.05e-5, 1.77e-5 h; order 2.0 in dt for both. Against the production
     setting: wall cells 33 times lower, E at dt/4 167 times lower.
8. **Open.** Stage B (AMR): face values across level transitions along a wall, and the wall
   rule of the refinement (no level transition in the stencil of a wall cell that the band
   reaches). A mesh ladder of the rotation (the dt sweeps above are at N = 128 only). The
   regression set with taylorCellGradient (not a default). The corner power bound (P6d).

### 11.46 Pre-print, version 1: advection and geometry (2026-11-30, FE host)

Folder `docs/sl-amr/sl-amr-article/` (`make article-sl-amr`, `make arxiv-sl-amr`), title "A
semi-Lagrangian level-set method with a quadratic least-squares fit on cubic meshes". Scope
decided by the supervisor on 2026-11-30 (plan section 6 items 10 to 12): transport, wall
treatment, volume fraction, curvature; the Navier-Stokes equations as the model; no
rescaling. Every table comes from `workflow/scripts/make_sl_amr_tables.py`; every study has
its RESULT block in `config/slAmr/`. All runs of the tables: FE host, Apptainer image.

1. **Exactness** (`paperTranslationExact3D{serial,np4}`): the quadratic sphere leaves through
   the outflow boundary; max error over all cells 1.6e-9 h (N = 32), 2.4e-9 h (N = 64),
   serial equal to 4 ranks.
2. **Rotation along the walls.** Time-step sweep at N = 128: order 2.00 (section 11.45). The
   joint refinement N = 72, 102, 144 with dt proportional to h gives 6.40e-6, 3.19e-6,
   1.60e-6 (absolute, interface cells): this is the departure-point error, which depends on
   dt only (the fit is exact for this field). It is NOT an order in h.
3. **Shear, paper configuration** (`paperShear3D`): falsified. The wall treatment with a
   zeroGradient value of psi at the inflow walls z = 0, 1 gives a shape error of 2.8e-2
   (N = 64) and 2.1e-1 (N = 128). The wall treatment needs a prescribed psi at inflow.
4. **Shear and deformation with the unit-cube fit and zeroGradient boundary data**
   (`paper{Shear,Deformation}UnitCube3D`), shape error at T, N = 32, 64, 128. Shear:
   quadratic 3.92e-2, 5.48e-3, 7.80e-4; distance 7.88e-2, 1.78e-2, 2.10e-3. Deformation:
   quadratic 3.79e-1, 1.53e-1, 5.81e-2; distance 2.62e-1, 1.02e-1, 3.68e-2 (orders 1.3 to
   1.5; the pre-registered order check fails). The wall treatment is inert in the
   deformation flow (zero velocity on the boundary).
5. **Static curvature and volume fraction** (`paperCurvature{Sphere,Ellipsoid}3D`, unit-cube
   class, N = 32 to 128). Quadratic level set with the foot-point evaluation: 2e-12 to
   1e-11 relative (sphere), 3e-8 to 1.5e-9 relative (ellipsoid). Signed distance with the
   parallel-surface correction: orders 2.1 falling to 1.9. Volume error: order 2.0 in all
   four arms (2.5e-3 quadratic, 1.6e-3 distance at N = 128, sphere).
6. **Rescaling: negative in every tested form** (`scheduledRescaling`, events at k T/(n+1);
   `paperShear3D`, `paperShearDiscriminator3D`, `paperRescaleProbe*`,
   `rescaleProbeFootPoint3D`). One event raises the shape error from 3.8e-4 to between
   3.6e-2 (exact distance to the fit) and 1.6 (second-order map, whole domain) in the T =
   0.75 shear flow at N = 64. Not in the pre-print; roadmap item 11 of the plan.
7. **Retraction** of the small-Courant inflow growth of the standard boundary data
   (section 11.45 item 6; retraction log).
8. **Review of the paper by an independent agent** (same day): the rotation ladder is not an
   order in h, "standard boundary data" had two meanings, the abstract overstated; all
   corrected in the text. What a referee can attack: the wall treatment is verified only
   where it is exact by construction; no test shows a clean order in h for the transport.
9. **Review of the supervisor** (2026-11-30, `ms-review.pdf`, seven annotations): the
   level-set function is phi in the paper (the code keeps `psi`); the abstract states the
   linear approximation of the volume fraction; Figure 1 below the heading of the model
   section, with the phase indicator; the curvature is the closed form of the cell
   polynomial; "future work" replaces "later versions"; the declaration of generative AI.
10. **Gradient error against the exact gradient** (supervisor, 2026-12-01; MEASURED, FE
   host, `workflow/scripts/sl_grad_error.py`, read-out in its header). e_c = |g_c - grad
   psi_e| / |grad psi_e| with the gradient g_c of the fit, L1 over the interface cells at
   T, N = 32, 64, 128. Shear: quadratic 3.65e-2, 5.26e-3, 6.62e-4 (orders 2.79, 2.99);
   distance 9.64e-2, 2.73e-2, 4.07e-3 (orders 1.82, 2.75). Deformation: quadratic 4.76e-1,
   3.36e-1, 2.14e-1 (orders 0.50, 0.65); distance 3.16e-1, 1.95e-1, 1.16e-1 (orders 0.69,
   0.75). The metric | |grad psi| - 1 | of `gradPsiErrorCSV` is an error only for a signed
   distance at t = 0 and t = T, and is not used in the paper.
11. **OPEN, a transient in the shear flow at N = 128** (MEASURED, `gradPsiError.csv` of
   `paperShearUnitCube3D`): the largest |grad psi| in the narrow band rises to 9.7e3
   (quadratic) and 2.0e3 (distance) between t = 0.7 and t = 2.2 and returns to 1.05 and
   1.01 at T; at N = 64 it stays below 9.3. HYPOTHESIS (not tested, the fields at T/2 are
   not kept): growth at the inflow boundaries z = 0, 1 with the zero-gradient data, which
   the reversed flow carries out again. The rung N = 256 (`paper{Shear,Deformation}
   UnitCubeN256`, running) has twice the steps and is read with this in view.

### 11.47 The deformation flow, the wall rule without data, dynamic AMR (2026-12-01, FE host)

Branch `feature/slls-amr`. Job of the supervisor (2026-12-01): find the problem of the
deformation flow and solve it; improve the method for dynamic AMR; fix the wall influence
of the reconstruction. Runs on the FE host (image, clones `leia-amr`, `-b`, `-c`, `-d`,
`-e`; cores 0-47, 80-95 and, as a loan of the full-stress session until 05:10Z, 160-191).
Every study has its read-out in the config header, written before the run.

**A. The deformation flow: the error is the damping of a sheet that the mesh does not
resolve.**

1. **Where the error is at T** (MEASURED, fields of `paperDeformationUnitCube3D`). One
   patch of the sphere, direction (+0.77, -0.28, -0.28) from the centre: 5 % of the
   interface cells at N = 128 have a displacement above 1 h (mean 4.9 h, a dent up to 15 h
   deep); the median displacement of all interface cells is 0.21 h (N = 64) and 0.07 h
   (N = 128). The same analysis of the shear flow at N = 128 gives at most 0.013 h.
2. **The sheet** (DERIVED from the exact field, `workflow/scripts/sl_exact_field.py`:
   psi_e(x, t) = psi_0 at the foot of the characteristic, RK4 in the pseudo-time
   (T/pi) sin(pi t/T)). At T/2 the part of the exact phase that is at least 3 cells thick
   is 4.5 % of its volume at N = 64 and 33 % at N = 128; at least 5 cells: 0 % and 4 %.
3. **Not the departure point** (MEASURED). `deformationFootProbe3D`, N = 64, quadratic
   arm, shape error at T: taylor 1.532e-1, rk2 1.530e-1, taylorCellGradient 1.532e-1. The
   Taylor departure point with the exact velocity and gradient, without interpolation,
   displaces the interface by 5e-7 over the run (laptop).
4. **The error rises with the time step on a fixed mesh** (MEASURED,
   `deformationCflProbe3D`, N = 64, CFL 0.15 / 0.3 / 0.6 / 0.9): quadratic 8.38e-2,
   1.53e-1, 2.60e-1, 3.43e-1; distance 5.49e-2, 1.02e-1, 1.79e-1, 2.40e-1. Fewer steps
   do not reduce the error (the pre-registered expectation C2 was wrong).
5. **The mechanism** (DERIVED, `docs/analysis-amplification-sl/sympy/
   damping_marginal_waves.py`). The symbol of the step damps a wave of 8 cells to 0.73,
   0.53, 0.31, 0.19 of its amplitude over 100 cells at Co 0.075, 0.15, 0.3, 0.6, and a
   wave of 12 cells to 0.94, 0.88, 0.78, 0.71: about in proportion to Co, as item 4. For
   a wave vector along an oblique flow the least-squares fit damps more than the tensor
   interpolant (0.29 against 0.86, 8 cells, Co 0.3); for an oblique flow parallel to the
   wave fronts it damps less (0.93 against 0.72).
6. **A numpy prototype of the step** (laptop, exact velocity, edge-padded boundary)
   reproduces the solver: sign-mismatch volume at T 0.386 (N = 32) and 0.111 (N = 64)
   against the shape errors 0.379 and 0.153 of the solver. So the error is in the
   reconstruction and not in the velocity or the departure point.
7. **The reversed flow hides the error at T/2** (MEASURED with the prototype). The step
   with the back-and-forth error compensation (item C3) gives 8.6e-3 (N = 32) and 5e-4
   (N = 64) at T. At T/2, against the exact field, it gives 2.79 and 1.25, the plain step
   2.73 and 1.22: no difference. The phase volume at T/2 is 1.8 times the exact one at
   N = 64 for both. The error at T measures the part of the error that the way back does
   not undo (the damping); the error at T/2 is the resolution of the sheet.
   CONSEQUENCE: the verification of a reversed flow needs the error at T/2 against the
   exact field. The solver has it now (item C4).

8. **The solver fields at T/2 against the exact field** (MEASURED, `deformationDiag3D`,
   `exactError.csv`), N = 64 / 128. The thin part (less than 3 cells) is 95.5 % / 67.4 % of
   the exact phase volume. The phase volume of the solution is 1.84 / 1.18 times the exact
   one (quadratic) and 1.50 / 1.10 (distance): the sheet is too thick. 83 % / 94 % of the
   cells with a wrong sign lie in the thin part or within 2 cells of it (quadratic; 92 % /
   100 % distance). The mean displacement of the interface cells is 1.18 / 0.90 h
   (quadratic) and 1.08 / 0.99 h (distance): about one cell on both meshes, so the
   absolute error at T/2 falls with first order between these meshes.

**B. Decided by measurement so far.**

- NEGATIVE: a more accurate departure point as a remedy for the deformation flow (item 3).
- NEGATIVE: a larger time step as a remedy (item 4).
- NEGATIVE: the corrected step (back-and-forth error compensation) as a remedy at T/2
  (item E1).
- The remedy for the deformation flow is resolution. Dynamic AMR is the route; items E3 to
  E5 are its state.

**C. New code, every item a new run-time-selectable class or an opt-in key; the defaults
are unchanged.**

1. `cubicLatticeWallTensorKeptInflow` (reconstruction): the wall treatment on a boundary
   without data. A boundary point whose departure point is outside the domain keeps its
   value where the patch does not fix psi; the first values are the linear extrapolation
   of two cell values. Two hooks in the base class (`hasBoundaryDatum`,
   `initialFaceValue`). Symbol (`wall_edges_corners.py --inflow kept`): no growth for
   Co <= 0.75 at an edge and a corner, largest power norm 9.03 for Co <= 0.5; growth 1.15
   to 1.29 per step at Co = 1 normal to a wall. Inertness of the hooks: PASS, tolerance 0
   (`wallHooksIdentity3Dserial`, four arms against `wallTensorExact3Dserial`).
2. `slRefinementBand` is a family (root `slRefinementBand::New`, default `interface`);
   `interfaceAndWalls` keeps 2 finest layers at the domain boundary, so that no 2:1
   transition touches a wall (the count follows from the nodes {wall, 0, 1} of the wall
   interpolant). The boundary state of `cubicLatticeWallTensor` lives in the mesh registry
   with the cell size at which it was set; a cell that the mesh changed gets its state
   again from the boundary data. Token `SL_REFINEMENT_BAND`. Gates queued.
3. `pointValueBackAndForth` (scheme): three steps per time step, psi* = psi^n +
   (psi^n - S_b S_f psi^n)/2, then S_f psi*. Symbol |G_c| = |G| (3 - |G|^2)/2: a wave of 8
   cells keeps 0.994 over 100 cells at Co 0.3 against 0.31. Boundary cells are not
   corrected; the boundary state is advanced once. Gates queued.
4. `endReference characteristic` (solver `leiaSemiLagrangeLevelSetFoam`, cases 3Dshear
   and 3Ddeformation): the reference of the error metrics is the exact field at the
   report time, by RK4 along the characteristics; static and dynamic meshes; needs
   `REPORT_WRITE_ONLY true`.

**D. Void or not run.** `deformationDtScan3D` and `deformationN128Dt3D` were not run (the
chain was stopped after item 3; items 5 to 7 answered their question). `bfDeformation3D`
and `bfShear3D` are replaced by `exactDeformation3D` and `exactShear3D`, which have both
schemes and the exact reference.

**E. Results of 2026-12-01, 00:00Z to 02:10Z** (each with its RESULT block in the config
header).

1. **The deformation flow at T/2 against the exact field** (MEASURED, `exactDeformation3D`,
   `endReference characteristic`). Shape error at T/2 | at T, N = 32, 64, 128, plain step:
   quadratic 3.50 | 3.79e-1, 1.32 | 1.53e-1, 3.52e-1 | 5.81e-2; distance 2.37 | 2.62e-1,
   1.06 | 1.02e-1, 3.14e-1 | 3.68e-2. Orders at T/2: 1.40 and 1.91 (quadratic), 1.15 and
   1.76 (distance). At N = 128 the error at T/2 is 6 to 8.5 times the error at T. The
   corrected step `pointValueBackAndForth` gives 1.34 and 3.48e-1 at T/2 (ratios 1.01 and
   0.99 to the plain step) and 1.34e-3 and 2.8e-4 at T (113 and 206 times lower): it
   removes the part of the error that the way back does not undo, and nothing at T/2.
   E3 not met: it is not a remedy.
2. **The shear flow at N = 256 with the unit-cube fit is destroyed** (MEASURED,
   `paperShearUnitCubeN256`). Both arms: the largest error of psi is 1.5 to 7.6 at
   t = 0.42 and 2e8 at t = 1.4; the largest |grad psi| in the band reaches 2e9; shape
   error of the distance arm at T 2.44 (N = 128: 2.1e-3). I stopped the quadratic arm at
   t = 0.70. CAUSE (HYPOTHESIS, under test in `shearKeptInflowN256` and
   `exactShearWall3D`): growth at the inflow boundary z = 0, where the fit reads the
   zero-gradient face value as a datum; the factor per step does not depend on h, so twice
   the steps square the amplification (9.7e3 at N = 128 as a transient, about 1e8 at
   N = 256). The shear ladder of the pre-print (N = 32 to 128, orders 2.8 and 3.1) stands
   on this boundary treatment. DECISION NEEDED (supervisor): the shear ladder of the
   pre-print must run with a stable inflow treatment.
3. **The wall rule carries the dynamic mesh** (MEASURED, `wallBandRotationAmr3D`): the
   adapted rotation along the walls (base 32, finest 1/128, `cubicLatticeWallTensor`, band
   `interfaceAndWalls`) has the shape error 4.0299e-5 and the volume error 1.1e-7; the
   uniform mesh N = 128 has 4.0307e-5 and 1.0e-7. The failure of 2026-11-25 (volume error
   26 %) is removed. 690 000 to 1 030 000 cells against 2 097 152.
4. **Dynamic AMR on the deformation flow has a deficit** (MEASURED, `amrDeformation3D`,
   interface band of 6 layers). Shape error at T: finest 1/64 quadratic 1.97e-1 (uniform
   1.53e-1), distance 9.3e-2 (1.02e-1); finest 1/128 quadratic 1.46e-1 (5.8e-2), distance
   7.7e-2 (3.7e-2). The adapted run with the finest cell 1/128 has the error of the uniform
   mesh N = 64. Shear flow (`amrShear3D`): finest 1/64 quadratic 7.7e-2 (5.5e-3),
   distance 2.3e-2 (1.8e-2); finest 1/128 distance 8.5e-3 (2.1e-3).
5. **DEFECT found and corrected: the time step of a reversed flow on a dynamic mesh**
   (f6829d00). `rebuildAfterMeshChange.H` set the flux to the base amplitude after every
   change of the mesh, and the time step came from it: it stayed at its first value (1520
   steps against 1046; 3125 against 2053). The flux and the velocity are now set to the
   present time there. Static meshes do not run this code. The runs of item 4 have the
   old law; the `amrBand*` studies repeat them with the new law.

**F. Dynamic AMR on the deformation flow: the cause of the deficit and the graded band**
(2026-12-01, 02:10Z to 02:40Z).

1. **The adaptation itself is clean** (MEASURED, `amrBandDeformationB16`). With 24 layers
   at base 16 every cell is at the finest level at the peak (262 144 cells), and the run
   equals the uniform mesh N = 64: quadratic 1.3219 | 1.5326e-1 at T/2 | T against
   1.3217 | 1.5318e-1; distance 1.0633 | 1.0221e-1 against 1.0634 | 1.0212e-1. The fit on
   refined cells, the transfer and the flux do not change the result. The step count is
   1046 in every arm (uniform: 1046): the corrected time-step law holds (N2 PASS).
2. **The deficit with the matched time-step law** (MEASURED, 6 layers, band `interface`,
   finest 1/64, shape error at T/2 | T): quadratic 1.446 | 2.512e-1 (uniform
   1.322 | 1.532e-1: ratios 1.09 and 1.64); distance 1.081 | 1.365e-1 (ratios 1.02 and
   1.34). The old law gave 1.97e-1 and 9.3e-2 at T: its smaller Courant number had hidden
   a part of the deficit. The deficit is in the part of the error that the way back does
   not undo.
3. **The cause is the loss of information outside the band** (MEASURED, numpy prototype of
   the step, laptop, N = 64, quadratic, 1046 steps, sign-mismatch volume at T;
   `docs/analysis-amplification-sl/numpy/sl_proto_amr.py`, RESULT block in its header).
   After every step the field outside the band is replaced by its coarse representation
   (block means and the quadratic of the fit of the block means; exact for a quadratic,
   idempotent). Uniform 0.111. Outside 6 layers, ratio 4: 0.188 (1.68 times; the solver
   has 1.64). Outside 12 layers, ratio 4: 0.143. Outside 6 layers, ratio 2: 0.128.
   Outside 3 layers, ratio 2: 0.141. 6 finest layers, then 12 finest cell sizes at the
   ratio 2, then the ratio 4: 0.131 at 1.13 times the cells of the first variant. A band
   that also holds every cell with |psi|/|grad psi| below 6 cells: 0.142 at 70 % of the
   uniform cell count (no gain per cell). MECHANISM: the compression of the flow carries
   level sets from the coarse region into the stencils of the interface cells; a wider
   finest band is an expensive remedy, one more level of resolution next to the band is
   a cheap one.
4. **NEW: the refinement band `interfaceGraded`** (4ba288cb; run-time selectable, the
   default is unchanged). The same count of cell layers at EVERY level: 6 finest layers,
   then 6 layers of the middle level, then the base level. The distance from the
   interface is counted in finest cell sizes through point neighbours; the class writes
   refine / keep / unrefine from the target level of each cell, and the mesh dictionary
   `blastAMRgraded` adds no buffer layers of its own. No new setting: the count is the
   stencil count 6.
5. **First result of the graded band** (MEASURED, `amrGradedDeformationB16`, finest 1/64,
   shape error at T/2 | T; mean and largest cell count):
   quadratic 1.387 | 2.046e-1 (ratios to uniform 1.05 and 1.34), 67 800 and 113 800 cells;
   the band `interface` has 1.446 | 2.512e-1 with 83 100 and 158 900 cells.
   distance 1.070 | 1.182e-1 (ratios 1.01 and 1.16), 57 800 and 92 100 cells; the band
   `interface` has 1.081 | 1.365e-1 with 71 600 and 143 700 cells.
   The graded band has a lower error with 0.8 times the cells. H2 (at most 1.25 times
   the uniform error at T) holds for the distance and FAILS for the quadratic arm (1.34)
   on this mesh, whose base cell is 0.42 of the sphere radius. The base 32 rung decides.

**G. Walls on the shear flow, the dynamic mesh at base 32, the cost** (2026-12-01, 02:40Z to
03:15Z).

1. **The wall treatment with exact inflow data carries the shear flow** (MEASURED,
   `exactShearWall3D`; patch value `characteristicProfile`, `cubicLatticeWallTensor`).
   Shape error at T/2 | T against the exact field, N = 32, 64, 128: quadratic
   7.60e-1 | 3.72e-2, 1.58e-1 | 5.47e-3, 3.80e-2 | 7.88e-4 (orders 2.27, 2.05 at T/2; 2.77,
   2.80 at T); distance 5.45e-1 | 7.80e-2, 2.35e-1 | 1.78e-2, 8.10e-2 | 2.11e-3 (orders 1.21,
   1.54; 2.13, 3.08). The largest |grad psi| in the band is 14.7, 9.3, 6.5 (quadratic). The
   unit-cube fit (`exactShear3D`) has the same errors at T, 1.60e-1 and 5.26e-2 at T/2
   (N = 64, 128, quadratic) and a band gradient of 1.5e4 at N = 128. V1 to V4 PASS. The
   gradient error against the exact gradient at T (`gradError.csv`): quadratic 3.58e-2,
   5.74e-3, 7.94e-4; distance 9.63e-2, 2.74e-2, 4.07e-3.
   Running: N = 256 with exact data (`exactShearWallN256`) and with the kept-inflow rule
   (`shearKeptInflowN256`; the band gradient is 2.1 at t = 0.29, the destroyed run had
   217 at t = 0.42).
2. **The dynamic mesh at base 32 (finest 1/128), deformation flow** (MEASURED). Band
   `interface`, 12 layers, quadratic: 3.87e-1 | 8.87e-2 at T/2 | T (uniform
   3.52e-1 | 5.81e-2: 1.10 and 1.53 times) with 505 000 cells in the mean (24 % of the
   uniform mesh). Band `interfaceGraded`, distance: 3.41e-1 | 5.74e-2 (uniform
   3.14e-1 | 3.68e-2: 1.09 and 1.56 times) with 226 000 cells (11 %). H2 FAILS at this
   rung. The quadratic arms of both bands with 6 layers are running.
   READING. The adapted mesh adds an error of about the same size at T/2 and at T (graded,
   distance: 0.027 and 0.021 at the finest size 1/128; 0.007 and 0.016 at 1/64). At T/2 this
   is 9 % of the error; at T it is 56 %, because the reversal removes most of the other
   error on the uniform mesh. At an equal cell count the adapted mesh is far ahead: 226 000
   cells give 3.41e-1 | 5.74e-2, the uniform mesh N = 64 (262 144 cells) gives
   1.06 | 1.02e-1.
3. **The graded band on the shear flow** (MEASURED, `amrGradedShear3D`, unit-cube fit).
   Finest 1/64: quadratic 2.22e-1 | 4.23e-2 (uniform 1.60e-1 | 5.48e-3: 1.39 and 7.7
   times), distance 2.36e-1 | 2.64e-2 (uniform 2.36e-1 | 1.78e-2: 1.00 and 1.48 times).
   Finest 1/128, distance: 8.52e-2 | 6.35e-3 (uniform 9.11e-2 | 2.10e-3: 0.93 and 3.02
   times; 194 000 cells, 9 %). J2 FAILS, and at T the falsifier (3 times) is met for this
   arm. With the wall rule and the kept-inflow value on the old band the quadratic arm had
   6.68e-2 (`amrWallShear3D`, one arm). The quadratic level set is the weak arm on this
   flow: its values at the boundary that the flow enters are large, and the base cells
   treat that boundary. The complete configuration (wall treatment, exact inflow data,
   graded band with wall layers) is queued: `amrWallGradedShear3D`.
4. **A level indicator from the residual of the fit** (MEASURED, prototype only,
   `sl_proto_amr.py` with L2 = -1). A block keeps the ratio 4 or 2 only where the fit on
   that spacing represents the field within tau finest cells. Sign-mismatch volume at T
   over the uniform value, and the cell count over the uniform count: tau 0.5: 1.00 at
   0.51; tau 1: 1.02 at 0.42; tau 2: 1.14 at 0.35; tau 4: 1.38 at 0.32; with 3 finest
   layers and tau 1: 1.10 at 0.34. The graded band has 1.18 at 0.34. The indicator removes
   the deficit at T for about a quarter more cells at N = 64. It needs one tolerance and a
   residual of the fit on a mesh with several levels: a candidate for the supervisor, not
   built.
5. **The cost of an adapted step** (MEASURED). The graded run with the finest cell 1/128
   has 226 000 cells and takes 1363 s on 16 cores; one cell and step costs about 18 times
   that of the static mesh, so this run costs more than the uniform mesh N = 128. In a
   9 s sample of the log, more than half of the time is the construction and the update
   of the two reconstruction objects (advection and mesh transfer) after every change of
   the mesh. Two remedies: (a) adaptation in every third step, which the travel layer of
   the band covers at CFL 0.3 (token `AMR_ADAPT_INTERVAL`, study `amrGradedIntervalB32`,
   queued; `initialAdaptation.H` advances the time index to the next multiple of the
   interval); (b) one shared reconstruction object, a change of two composition roots:
   roadmap.
6. **New code since F**: band `interfaceGradedAndWalls` (hook `raiseTargets` of the graded
   band; identity gate `gradedHookIdentityB16` queued); `characteristicProfile` traces
   its characteristics again when the faces of a patch change; the mesh dictionary
   `blastAMRgraded` is a template with the token `AMR_ADAPT_INTERVAL` (default 1).

**H. The graded band with walls, the adaptation interval, the complete configuration, the
pre-print** (2026-12-01, 03:15Z to 03:45Z).

1. **The dynamic mesh at base 32, quadratic** (MEASURED). Deformation, finest 1/128, shape
   error at T/2 | T (ratio to uniform 3.52e-1 | 5.81e-2), mean cells: band `interface`
   6 layers 4.58e-1 | 1.49e-1 (1.30, 2.57), 297 000; 12 layers 3.87e-1 | 8.87e-2 (1.10,
   1.53), 505 000; band `interfaceGraded` 4.44e-1 | 1.12e-1 (1.26, 1.92), 250 000 (12 %).
   N3 PASS (12 layers: 0.595 of the 6-layer error at T). H2 FAILS for the graded band on
   both profiles at this rung; the graded band has 0.75 of the error of the band
   `interface` at T with 0.84 of its cells. The gap to the uniform mesh at T grows with
   the resolution (1.34 to 1.92, quadratic).
2. **Shear flow, graded band, finest 1/128, quadratic** (MEASURED, `amrGradedShear3D`):
   5.20e-2 | 1.06e-2 at T/2 | T against uniform 5.26e-2 | 7.80e-4: 0.99 and 13.6 times. The
   uniform error at T of this flow is 67 times below its error at T/2; the adapted mesh
   adds about 1e-2 at T and nothing visible at T/2.
3. **The graded band with the wall layers** (MEASURED, `wallGradedRotationAmr3D`): the
   adapted rotation along the walls has 4.0346e-5 (uniform 4.0307e-5) with 349 000 cells
   in the mean; the first band with walls had 690 000 to 1 034 000. B3, B4 PASS. The hook
   of the graded band is inert (`gradedHookIdentityB16`: field and cell counts equal).
4. **Adaptation in every third step** (MEASURED, `amrGradedIntervalB32`): quadratic
   4.44e-1 | 1.10e-1 in 672 s against 4.44e-1 | 1.12e-1 in 1573 s; distance
   3.41e-1 | 5.64e-2 in 610 s against 3.41e-1 | 5.74e-2 in 1363 s. The same errors, 2.2 to
   2.3 times faster. Y1 to Y3 PASS. The value floor(1/CFL) follows from the travel layer.
5. **The complete configuration on the shear flow, base 16** (MEASURED,
   `amrWallGradedShear3D`: wall treatment, exact inflow data, graded band with wall
   layers): quadratic 2.13e-1 | 2.27e-2 (1.35 and 4.1 times the uniform wall-treated run),
   distance 2.31e-1 | 1.93e-2 (0.98 and 1.09 times), 96 000 cells (37 %). Against the
   graded band with the unit-cube fit the error at T falls by 1.9 and 1.4 times. The base
   32 rung is running.
6. **The kept-inflow rule at N = 256** (MEASURED, the run continues): at t = 0.63 the
   largest band gradient over the run is 3.5 and the largest error of psi 0.88; the
   destroyed run had 2.9e4 and 2.6e2 at these times. The instability of the boundary that
   the flow enters is removed. The run with exact data is at t = 0.41 with 2.4.
7. **The deformation flow at N = 256, gradient error against the exact gradient at T**
   (MEASURED, `gradError.csv`): quadratic 1.10e-1 (order 0.96 from N = 128), distance
   5.87e-2 (0.98).
8. **A level indicator from face neighbours is NEGATIVE** (prototype): 1.32 times the
   uniform error at 0.36 of the cells, worse than the graded band. The indicator must be
   the residual of the fit. The class `interfaceResidual` computes that residual from
   the 26-neighbour stencil of the reconstruction (91bfe961, a candidate with one
   tolerance); its studies `amrResidualDeformationB16/B32` are running.
9. **The pre-print draft is updated as a proposal** (f9ff8e81, 908e0653): the shear flow
   with the wall treatment and exact inflow data, a new table of the shape error against
   the exact solution at T/2 and T, the deformation ladder to N = 256, the statement that
   the fit with zero-gradient data is unstable where the flow enters. `make
   article-sl-amr` builds (19 pages, no undefined reference). To return to the text of
   2026-11-30, revert f9ff8e81.
10. **Cost note** (MEASURED): the wall-treated run takes 5 times the wall clock of the
    unit-cube fit at N = 64 (145 s against 28 s) and about 2 times at N = 256 (6 s
    against 3.2 s per step). A performance item of `cubicLatticeWallTensor` (the boundary
    state is collected for every cell in every step).

**I. The residual band, the complete configuration at base 32, identity gates, the loan**
(2026-12-01, 03:45Z to 04:55Z).

1. **The band `interfaceResidual` is measured and NOT adopted** (MEASURED,
   `amrResidualDeformationB16`, `amrResidualDeformationB32tol1`). Finest 1/64, tolerance 1:
   quadratic 1.19 times the uniform error at T with 42 % of the uniform cells (graded
   1.34 with 26 %), distance 1.20 with 40 % (graded 1.16 with 22 %). Finest 1/128,
   quadratic: 1.13 | 1.45 at T/2 | T with 28 % (graded 1.26 | 1.92 with 12 %; band
   `interface` with 12 layers 1.10 | 1.53 with 24 %). The error at T falls slowly with the
   cell count, and no band that was built beats that trend. The prototype had 1.02: it
   evaluated the residual at the coarse spacing from the fine field; the class predicts
   it from the own size.
2. **The band `interface` on the shear flow with the corrected time-step law** (MEASURED,
   `exactAmrShear3D`): finest 1/64 quadratic 2.37e-1 | 4.23e-2, distance 2.33e-1 | 2.68e-2;
   finest 1/128 quadratic 6.33e-2 | 3.57e-2 (1.20 and 45.8 times uniform), distance
   8.42e-2 | 8.02e-3 (0.92, 3.82). The graded band is equal at 1/64 and 3.4 (quadratic) and
   1.26 (distance) times lower at T at 1/128.
3. **The complete configuration on the shear flow, base 32, distance** (MEASURED,
   `amrWallGradedShear3D`): 8.30e-2 | 5.82e-3, 1.02 and 2.76 times the uniform wall-treated
   run, 397 000 cells (19 %). The quadratic arm is running.
4. **Identity gates** (MEASURED): `initialAdaptIdentityB16` PASS (the initial adaptation
   and the template of the mesh dictionary are inert at the interval 1);
   `gradedHookIdentityB16` PASS. In both, the report columns MAX_CFL (1e-12) and
   MAX_ABS_SUM_VOL_FLUXES (2 to 29 %) differ between two runs of one case on a dynamic
   mesh while the field errors and the cell counts are equal: OPEN, not followed up.
5. **Two small solver changes** (9e76300b, compiled, not yet used by a run): each report
   row is flushed (with reports at write times the rows of a long run stayed in the
   buffer to its end, so the T/2 values of the two running N = 256-class runs cannot be
   read before they end); the log names the characteristic reference.
6. **Cores.** The loan of cores 160 to 191 ended at 04:52Z, before its limit of 05:10Z; I
   told the lending session. Running at 04:55Z on my own cores: `exactShearWallN256`
   and `shearKeptInflowN256` (0 to 31), `amrWallGradedShear3D` quadratic base 32 (32 to
   47), `amrGradedDeformationB64` (80 to 95).
7. **Not run, stated**: the deformation ladder on one binary state (rule D2),
   `deformationDtScan3D`, `deformationN128Dt3D`, `amrWallDeformation3D`, the base 64 arms
   of `exactAmrDeformation3D` and `exactAmrShear3D`, the 24-layer arm at base 32, the
   tolerance-2 arm of the residual band at base 32, `paperShearUnitCubeN256q`.

**J. The linear line against the quadratic fit, matched; the complete configuration at base
32** (2026-12-01, 04:55Z to 05:45Z).

1. **The reconstruction of the linear line has the same error at T/2 and a much smaller
   error at T** (MEASURED, `linearQuadraticMatched3D`: `quadraticTaylor` without its clip,
   on the meshes, the Courant number 0.3 and the exact reference of
   `exactDeformation3D`). Shape error at T/2 | T, N = 32, 64, 128: quadratic
   3.58 | 1.57e-1, 1.32 | 3.11e-2, 3.46e-1 | 4.84e-3 (unit-cube least-squares fit:
   3.50 | 3.79e-1, 1.32 | 1.53e-1, 3.52e-1 | 5.81e-2); distance 2.43 | 8.94e-2,
   1.06 | 2.13e-2, 3.03e-1 | 3.35e-3 (fit: 2.37 | 2.62e-1, 1.06 | 1.02e-1, 3.14e-1 | 3.68e-2).
   Orders at T: 2.33, 2.68 and 2.07, 2.67 (fit: 1.31, 1.40 and 1.36, 1.47). My hypothesis
   M2 (the linear line has the larger error) is FALSIFIED.
2. **The cause** (DERIVED, `docs/analysis-amplification-sl/numpy/taylor_step_symbol.py`):
   the step with the Taylor reconstruction has |G|^2 = 1 + theta^4/4 for every mode,
   theta = the Courant vector times the symbol of the least-squares gradient. No mode is
   damped, and every mode grows a little (1.0e-3 per step at Co 0.3 along an axis, 5.3e-3
   for an oblique Courant vector, 7.8e-3 at Co 0.5): the step is linearly unstable, which
   is why the linear line needs its clip. The least-squares value fit has |G| <= 1 and
   damps. The error at T of a reversed flow measures the damping.
3. **Reading for the supervisor's question of 2026-11-30.** The higher order of the linear
   method on the deformation flow is real, and it is the missing damping of a step that
   is not stable. At the largest deformation the two methods have the same accuracy. The
   quadratic least-squares fit is the stable one, not the more accurate one on this flow.
   The stable step with little damping on record is `pointValueBackAndForth` (2.8e-4 at
   T, N = 128). DECISION NEEDED: whether the pre-print states this comparison. Running:
   `linearQuadraticMatchedClip3D` (the linear line with its clip).
4. **The complete configuration on the shear flow, base 32, quadratic** (MEASURED,
   `amrWallGradedShear3D`): 3.54e-2 | 8.54e-3 at T/2 | T, 0.93 and 10.8 times the uniform
   wall-treated run; 397 000 cells (19 %). At T/2 the adapted wall-treated run equals the
   uniform run on both profiles; at T it does not (10.8 and 2.76 times).
5. **The long runs at 05:45Z**: `shearKeptInflowN256` at t = 2.1 of 3 with a largest band
   gradient of 6.0 over the run (no growth); `exactShearWallN256` at t = 1.1 with 5.2;
   `amrGradedDeformationB64` at t = 2.3 with 1.08 million cells in the mean (6.4 % of the
   uniform mesh N = 256).

**K. The finest cell 1/256 on the dynamic mesh, the corrected step on the adapted mesh, the
clip of the linear line; the state at the end of the sitting** (2026-12-01, 05:45Z to 06:20Z).

1. **The deformation flow with the finest cell 1/256** (MEASURED, `amrGradedDeformationB64`,
   graded band, quadratic): shape error 1.25e-1 at T/2 and 5.89e-2 at T, 4042 steps,
   1.04 million cells in the mean (6.2 % of the uniform mesh N = 256), 11 371 s on 16
   cores. At T/2 this is 0.35 times the uniform mesh N = 128 with half its cells (X2
   PASS); the adapted runs have the orders 1.64 and 1.83 at T/2. At T it equals the
   uniform mesh N = 128 and is 3.4 times the uniform mesh N = 256 (X3 FAILS); the adapted
   runs have the orders 0.87 and 0.92 at T.
2. **The corrected step on the adapted mesh does not help** (MEASURED,
   `amrGradedBackAndForthB32`, distance, finest 1/128): 3.57e-1 | 8.91e-2 at T/2 | T
   against 3.41e-1 | 5.64e-2 of the plain step on the same mesh rule; quadratic
   5.13e-1 | 2.36e-1 against 4.44e-1 | 1.10e-1. P2 FALSIFIED in both arms. The
   deficit of the adapted mesh at T is not the damping of the fit on the coarse cells; it
   is information that the coarsening loses, as the prototype with a projection alone
   says. No change of the step repairs it. NEXT CANDIDATE (not built): a merge criterion
   from the residual at the coarser spacing (prototype: 1.02 times the uniform error at
   0.42 of the cells, N = 64).
3. **The linear line with its clip** (MEASURED, `linearQuadraticMatchedClip3D`, one arm,
   N = 128, quadratic): 3.28e-1 at T/2 and 2.50e-1 at T (volume error 2.45e-1). The clip
   raises the error at T by 52 times; C3 FALSIFIED. A clip to the bounds of the stencil
   cannot hold the minimum of the quadratic level set inside the sheet.
4. **Running when the sitting ended** (06:20Z, my own cores): `exactShearWallN256`
   (t = 2.2), `shearKeptInflowN256` (t = 2.6, largest band gradient 6.0 over the run),
   the quadratic arm of `amrGradedBackAndForthB32`, then the remaining arms of
   `linearQuadraticMatchedClip3D`. Their RESULT blocks are to be written by the next
   sitting from the CSVs on the FE host (clones `leia-amr-f` and `leia-amr-l`).
5. **Documents**: technical report `docs/sl-amr/sl-amr-technical-report/` (`make
   report-sl-amr`, 10 pages); the pre-print draft with the proposal of f9ff8e81 (`make
   article-sl-amr`, 19 pages).
6. **`shearKeptInflowN256` is complete** (MEASURED, 06:47Z): quadratic, N = 256, shape
   error 1.205e-4 at T (order 2.71 from N = 128; N = 64, 128, 256: 5.48e-3, 7.88e-4,
   1.21e-4), volume error 1.9e-5, largest band gradient 6.0 over the run. K4 and K5
   PASS. The growth that destroyed the unit-cube fit at N = 256 came from the boundary
   that the flow enters, and the kept-inflow rule removes it.

**L. After the supervisor's remarks of 2026-12-01 (07:00Z to 09:00Z): the shear domain, the
influence of the coarse cells, the last runs.** Goal set by the supervisor: the dynamically
adaptive method with blastAMR and Navier-Stokes results until 2026-12-20.

1. **The shear domain is long enough for T = 3** (DERIVED, exact characteristics, 20 000
   points of the sphere and 190 000 points of the phase). The phase stays inside the unit
   cube: at T/2 its extent is x in [0.092, 0.756], y in [0.160, 0.660], z in
   [0.188, 0.769]; no point leaves. Smallest distances from the boundary: 0.231 from z = 1
   (T/2), 0.100 from z = 0 (t = 0), 0.092 from x = 0 (T/2). At N = 32 these are 7.4, 3.2
   and 2.9 cells: the coarsest rung has the interface within 3 cells of two boundaries.
   The standard domain of this test is [0,1]^2 x [0,2] with the sphere at (0.5, 0.75, 0.25);
   our sphere is at (0.35, 0.75, 0.25), where the vertical velocity is at most 0.51.
2. **`exactShearWallN256` is complete** (MEASURED): 9.53e-3 at T/2 and 1.21e-4 at T
   (orders 2.00 and 2.70 from N = 128), band gradient at most 6.0. V5 to V7 PASS. The rung
   is in the tables and the text of the pre-print draft (218fddd2).
3. **The linear line with its clip, all arms** (MEASURED, `linearQuadraticMatchedClip3D`):
   signed distance 2.23 | 5.75e-1, 1.03 | 1.34e-1, 3.03e-1 | 5.67e-2 at T/2 | T
   (least-squares fit: 2.37 | 2.62e-1, 1.06 | 1.02e-1, 3.14e-1 | 3.68e-2): at T the linear
   line as published has 2.2, 1.3 and 1.5 times the error of the fit, with the orders 2.10
   and 1.25. The quadratic level set does not return with the clip (0.995, 0.637, 0.250).
   C3 FALSIFIED in every arm.
4. **The supervisor's statement: "coarsening should have no impact on any error of the
   volume fraction, because the interface is within the uniformly refined region."** Four
   results, and a CORRECTION of items F3 and K2 above.
   (a) IS the interface within the uniformly refined region? NOT in every step (MEASURED,
   `bandMarginDiagnostic3D`, base 32, quadratic, graded band, adaptation in every third
   step; a new log line of the band class). From t = 0.86 on, in 86 of 2050 steps,
   interface-layer cells are below the finest level (up to 117 cells), and in 414 steps
   the nearest cell below the finest level is closer than 4.5 finest sizes (base 16: 9 of
   1046 steps, up to 27 cells). Before t = 0.86 there is no such step. Z1 FAILS: the band
   has a defect where the sheet is under-resolved: new zero crossings of psi appear in
   cells outside the band. With the adaptation in every step the same event starts at
   the same time (t = 0.862; 19 steps up to t = 1.89, up to 115 cells;
   `bandMarginDiagnosticInterval1`): the interval of three steps is not the cause.
   (b) Where the premise holds, the VALUES next to the interface still depend on the
   coarse cells, without any compression (MEASURED, prototype, translation of a
   signed-distance sphere, N = 64, the field outside 6 layers replaced by its coarse
   representation): 64 steps (Co 0.3) 0.0121 against 0.0121 of the uniform run; 256 steps
   (Co 0.075) 0.0640 against 0.0130 (4.9 times).
   (c) The cause of (b) is DERIVED (`docs/analysis-amplification-sl/numpy/
   band_edge_upstream_mode.py`): the step with a centred quadratic reads the downstream
   neighbour, and a disturbance held at the downstream edge of the band decays upstream by
   q = (1 - c)/(1 + c) per cell, c = the LOCAL Courant number. After 6 layers: 0.024 at
   c = 0.3, 0.16 at 0.15, 0.41 at 0.075, 0.70 at 0.03. The band shields the interface only
   where the local Courant number is near the largest one. The translation ladder of
   2026-11-23 (STATUS 11.44: AMR 1.80e-2 against uniform 2.31e-3) is the same effect.
   (d) The compression adds a second path (DERIVED, `band_material_history.py`): at T/2
   of the deformation flow 13 to 16 % of the first neighbours and 33 to 35 % of the second
   neighbours of the interface hold material that started more than 6 cells away (median
   compression 2.4). A band that also follows the material (|psi| <= 6 h) does NOT help in
   the prototype (0.211 against 0.188): NEGATIVE.
   CORRECTION. Items F3 and K2 name "the compression of the flow carries level sets from
   the coarse region" and "information that the coarsening loses" as the cause of the
   deficit. The measured part stands (a projection outside the band reproduces the
   deficit; the corrected step does not repair it). The named path was a HYPOTHESIS and is
   incomplete: the influence exists without compression, through the upstream mode of the
   centred stencil, and in 3 % of the steps the interface is not inside the finest cells.
   CONSEQUENCE for the Navier-Stokes goal: near a droplet at rest the local Courant
   number is near zero, so the band gives no shielding by itself; the disturbance at the
   band edge must be small (a quadratic level set of a sphere is exact on the coarse
   cells: the adapted rotation equals the uniform run), or the edge needs a treatment.


**M. The band by the rule of the supervisor: class `interfaceStencil`, the static curvature
gate, translation and deformation** (2026-12-01, 09:00Z to 10:00Z; commits abc94fcf,
8772e47a, ea2993b2, 4fb85ade, fa92a906 and the commit of this part).

Rule of the supervisor (2026-12-01): the interface must stay in the uniformly refined
region. The seed is the set of cells with a sign change of psi across a face. Layers of
neighbours follow, with an efficient exchange across processor boundaries. The stencil of
the curvature of the balanced force gives the count of layers. A longer adaptation
interval needs a thicker band. The accuracy of the surface tension force has priority, and
the accuracy of the stencil at a transition must not be relied on for the force.

1. **The class** (`slInterfaceStencilRefinementBand`, TypeName `interfaceStencil`, a new
   run-time-selectable class; nothing else changed). Seed: sign change across an internal
   face or a coupled face. Layers: a front over point neighbours, one parallel point
   exchange per layer, only the cells at changed points are visited. Count of finest
   layers around the seed (DERIVED from the stencils): 3 (the face curvature is the
   linear interpolation of cell curvatures; the force faces lie between layers 1 and 2;
   the curvature of a layer-2 cell reads psi in layer 3) + 1 (so that the fit of a
   layer-3 cell is complete) + guard (key `refinementBandGuardLayers`, default 1) +
   travel (ceil(refineInterval x maxCo)). A cell is refined when ANY part of it lies in
   the zone of a finer level (the class `interfaceGraded` tests the cell centre and is up
   to two layers narrower than its count). The log line of every step gives the count of
   seed cells below the finest level and the complete finest layers around the seed.
2. **Static gate for the 3 + 1 layers: PASS** (MEASURED, `curvatureSphereBand3D`, sphere,
   signed distance, statically refined meshes with two levels, N = 32, 52, 80, 128 at
   the finest level, band 4, 5, 6, 8 requested, 4.2 to 8.8 measured). The delivered face
   curvature of the force (`solverCellCentreInverse`) has the SAME error in the four band
   arms to every printed digit (E_L2 8.016e-2, 3.107e-2, 1.269e-2, 5.263e-3; order 1.97).
   With matched pre-processing the uniform mesh gives these errors to 10 digits. A band
   of 4 complete finest layers on each side is enough for the curvature of the force on a
   static field; the prediction "a larger error at 4 layers" is FALSIFIED.
   Found on the way: (a) `leiaSetFields` computes the narrow band BEFORE it sets psi, so
   the phase indicator of the cells that the interface cuts at a corner depends on the
   file `0/psi` that it finds (28 cells and 66 active faces at N = 32; 1 % to 3 % in the
   unweighted curvature norms, 1e-5 in the force-weighted norm); (b) OPEN: the
   sign-change narrow band does not hold those cells in a solver run (6.5e-5 of the
   volume at N = 32 against 2.6e-2 of the plane error; the same on every mesh).
3. **Translation, guard layers** (MEASURED, `stencilBandTranslation{,Graded,Uniform}T063D`,
   signed-distance sphere, velocity (1 0 0), T = 0.6, base 16 with two levels, finest
   cell 1/64, 16 ranks; shape error | volume error at T, difference to the uniform
   control N = 64 in percent, mean cell count as a part of the uniform count):

   | arm | Co 0.3 | difference | Co 0.075 | difference | cells |
   |---|---|---|---|---|---|
   | uniform | 1.9721e-2 \| 4.4765e-3 | | 1.9929e-2 \| 5.5911e-3 | | 100 % |
   | `interfaceGraded` | 1.9129e-2 \| 4.0025e-3 | -3.00 \| -10.59 | 1.9390e-2 \| 5.1647e-3 | -2.70 \| -7.63 | 8.8 % |
   | `interfaceStencil`, 1 guard (6 layers) | 2.0061e-2 \| 4.7764e-3 | +1.72 \| +6.70 | 2.0369e-2 \| 5.9625e-3 | +2.21 \| +6.64 | 12.0 % |
   | `interfaceStencil`, 3 guard (8 layers) | 1.9767e-2 \| 4.5321e-3 | +0.23 \| +1.24 | 1.9956e-2 \| 5.6476e-3 | +0.14 \| +1.01 | 15.7 % |
   | `interfaceStencil`, 5 guard (10 layers) | 1.9711e-2 \| 4.4622e-3 | -0.05 \| -0.32 | 1.9904e-2 \| 5.5648e-3 | -0.13 \| -0.47 | 19.7 % |

   S1 PASS: in no step is a seed cell below the finest level; the complete finest layers
   are never below 3 + 1 + guard. S2: shape within 5 % in every arm; volume within 5 %
   with 3 and 5 guard layers, 6.7 % with 1. **S3 FALSIFIED**: at Co 0.075 the arm with
   1 guard layer is 2.2 % above the control, not 1.5 times; the differences do not
   depend on the Courant number. One finest cell size only: no statement on the order.
   CORRECTION of item L4, parts (b), (c) and "CONSEQUENCE": the prototype (a projection
   of the field outside 6 layers onto cells 4 times larger in EVERY step) gave 4.9 times
   the uniform error at Co 0.075, and the derived decay q = (1 - c)/(1 + c) is correct
   for a disturbance HELD at the band edge. The solver does not hold such a disturbance:
   it transports on the coarser cells and has the middle level. MEASURED in the solver:
   no dependence on the Courant number between 0.3 and 0.075. The statement "near a
   droplet at rest the band gives no shielding by itself" was a HYPOTHESIS from the
   prototype and is not supported; a test at a Courant number near zero is still open.
4. **The study with END_TIME 1.0 is VOID, and it found a defect** (MEASURED,
   `stencilBandOutflowWallDiagnostic3D`). With 1 guard layer the level set at the outflow
   wall x = 2 grows without bound from t = 0.954 (Co 0.3) and t = 0.938 (Co 0.075): the
   first 64 cells with a false sign change have their centres in the box
   (1.92 0.03 0.03) (1.97 0.97 0.97), psi is between -0.112 and 1.42 in that step and
   between -3.19 and 3.94 one step later; the band refines the false sign changes, and
   the volume error at T is 62 %. The arms with 3 and 5 guard layers and the controls
   have no event up to T = 1. The unit-cube fit has no treatment of a wall with a
   refinement transition (known: `concepts/sl-wall-boundary-treatment`); a band that
   follows every sign change makes such a growth fatal. OPEN: the refinement levels at
   the wall at the first event, and why only one band width has it. For the two-phase
   solver this is a REQUIREMENT: psi far from the interface must stay stable where a
   transition meets a wall, or the walls keep one level (the wall rule of the classes
   `...AndWalls`).
5. **Deformation flow, base 32, finest cell 1/128, quadratic level set**
   (MEASURED, `stencilBandDeformationB32`, adaptation in every third step): shape error
   4.0109e-1 at T/2 | 8.5160e-2 at T = 1.14 | 1.47 times the uniform mesh
   (`interfaceGraded`: 1.26 | 1.89 times), cells 14 % (mean) and 25 % (largest) of 128^3.
   T1 FAILS by one step: before t = 0.86 no seed cell is below the finest level, but the
   step at t = 0.8148 has 4 complete layers where 5 are required. From t = 0.86, 38 of
   1230 steps have a seed cell below the finest level (`interfaceGraded`: 86), in groups
   of 1 to 59 cells INSIDE the domain (for example near (0.29, 0.555, 0.555) at
   t = 0.87 and (0.90, 0.38, 0.38) at t = 0.96), not at a wall. HYPOTHESIS: the sheet is
   thinner than the cell there, the sign change is lost and comes back in cells that
   the band has coarsened in between. A seed by sign change cannot hold an interface
   that the mesh does not resolve; a droplet case has no such sheet. ALSO SEEN, not
   explained: the minimum of psi falls from -0.075 to -0.36 by t = 1.13 (the exact
   transport keeps it). Running: the arm with the adaptation in every step, and
   `stencilBandDeformationGuardB32` (3 and 5 guard layers; prediction G1 in its header).
6. **What this means for the supervisor's statement.** Where the mesh resolves the
   interface, the band by the rule keeps the interface and the stencils of the force in
   the finest cells in every step (translation: S1). The volume and shape errors then
   differ from the uniform run by 1.2 % and 0.2 % with 8 layers and by 0.3 % and 0.05 %
   with 10 layers. The difference is not zero, because the transport stencil couples a
   cell to its neighbours in every step; it falls with the layer count and does not
   depend on the Courant number. PROPOSED for the decision of the supervisor: the guard
   count 3 (8 finest layers at the adaptation in every step) as the default, because
   the accuracy of the force has priority; the default in `cases/default.parameter` is
   1 until then.

**N. Dynamic AMR in the two-phase solver: the port, its gates, the first coupled runs; two
defects of the start state and of the narrow band** (2026-12-01, 10:00Z to 10:50Z; commits
25239e11, 1ea93b9e, 6770fa30, fa36495f, e7eb5590, 5ace8209 and the commit of this part; FE
host trees `leia-amr-p` (pre-change) and `leia-amr-r`; every run on 4 ranks).

1. **The deformation flow, guard layers** (MEASURED, `stencilBandDeformationGuardB32` and
   `stencilBandDeformationB32`; shape error at T/2 | T as a multiple of the uniform mesh
   N = 128; steps with a seed cell below the finest level; mean cells as a part of 128^3):
   6 layers 1.138 | 1.465, 38 steps, 14.3 %; 8 layers 1.072 | 1.260, 5 steps, 17.0 %;
   10 layers 1.035 | 1.111, 2 steps, 20.9 %. G1 PASS. With the adaptation in every step
   and 6 layers: 1.138 | 1.444. On this flow the width of the band decides most of the
   deficit of the adapted mesh.
2. **The port** (`leiaSemiLagrangianLevelSetTwoPhaseFoam`; a one-time infrastructure
   change, CLAUDE.md "Extension without modification", item 5). Three new includes:
   `initialAdaptation.H` (before any field exists: the start fields are read, the mesh
   is adapted to the band of the start interface, psi is set from the exact profile,
   the volume fraction is computed from psi, mesh and fields are written at the start
   time, and the solver then builds its start state with its own statements);
   `createDynamicMeshFields.H` (the roots `slRefinementBand` and `slMeshTransfer`, on a
   dynamic mesh only); `rebuildAfterMeshChange.H` (psi transferred with second order;
   narrow band, phase indicator, source, advection, velocity extension and surface
   tension objects built again; the pressure reference cell set again). The 3D droplet
   cases have the mesh dictionary as a template (`DYNAMIC_MESH`, `maxRefinement` =
   `REFINE_LEVELS`, so `N_CELLS` is the FINE count) and the keys of the band and the
   transfer. The workflow accepts `REFINE_LEVELS` above 0 on `mesh: hex` for a dynamic
   mesh. The solver compiled at the first build.
3. **Identity gate: PASS** (`twoPhaseStaticIdentity3D` and twins, N = 20, 13 steps,
   pre-change tree against post-change tree, tolerance 0): the translating droplet on
   4 ranks and the stationary droplet in serial are equal in every CSV column. The
   stationary droplet on 4 ranks is equal, digest for digest, in the runs with the same
   decomposition. FOUND, older than the port: the scotch decomposition of this symmetric
   case differs from run to run (5 decompositions in 10 runs; the largest velocity
   follows it by 2e-7 relative), and one run in five differs at round-off on the same
   decomposition.
4. **Stationary droplet on the dynamic mesh** (MEASURED, R/h = 10 at the finest level,
   70 steps; `twoPhaseAmr{Uniform,Null,Stationary}3D`):

   | arm | cells | largest velocity | volume error | Laplace pressure |
   |---|---|---|---|---|
   | uniform N = 60, static mesh | 216 000 | 6.7113e-4 | 8.6989e-6 | 145.61962 |
   | dynamic mesh, no refinement (null) | 216 000 | 6.7516e-4 | 8.6482e-6 | 145.61967 |
   | adapted, 6 finest layers | 57 520 | 6.7518e-4 | 8.6494e-6 | 145.6197 |
   | adapted, 8 finest layers | 71 408 | 6.7517e-4 | 8.6488e-6 | 145.6197 |

   The adapted runs equal the null run to 3e-5 (velocity) and 1.4e-4 (volume error): on
   the droplet at rest the coarsening outside the band has no measurable effect, as the
   supervisor stated. A1 FAILS: the dynamic mesh without any refinement differs from the
   static mesh by 0.6 % (limit 1e-3). HYPOTHESIS, not tested: the switch `correctPhi`
   and the face velocity `Uf` in the pressure equation, which a dynamic mesh turns on.
5. **Translating droplet on the dynamic mesh** (MEASURED, 0.05 m/s, 368 steps, 2 finest
   cells of travel; `twoPhaseAmrTranslating3D` against `twoPhaseAmrTranslatingUniform3D`):
   31 mesh changes; no seed cell below the finest level in any step, 5 to 6 and 7 to 8
   complete finest layers. Last step, difference to the uniform mesh: largest relative
   velocity -0.06 %, volume error -3.1 %, centroid error -0.9 %, curvature error
   -0.12 %, Laplace pressure equal to 6 digits. The adapted run follows the uniform run
   step by step, and a step with a mesh change shows no kick. 26 % and 33 % of the
   cells; wall clock 110 s and 140 s against 357 s.
6. **Two void starts on the way, and what they showed** (the folders are renamed):
   (a) the mesh template of `translatingDroplet3D` rendered `N_CELLS`, not
   `N_CELLS_BASE` (corrected); (b) the first initial adaptation wrote the volume fraction
   MAPPED from the coarse mesh, and the solver builds its start density from that file:
   13 m/s at step 2 of the translating droplet, nothing on the droplet at rest
   (-1.9 % in item 4 before the correction). Discriminators: the dynamic mesh without
   refinement has no kick; the static band has no kick (my written hypothesis, a defect
   of the transition faces, was FALSIFIED). The lesson is the one of CLAUDE.md, "check
   the measurement": a gate at rest does not test a term that scales with the velocity.
7. **FOUND: the start kick and the periodic velocity spikes of the translating droplet
   come from the cells that the interface cuts at a corner** (MEASURED on the UNIFORM
   static mesh; the defect is older than the AMR line).
   (a) `leiaSetFields` computes the narrow band before it sets psi. On its first call
   every cell is in the band and a cell cut at a corner gets a volume fraction between
   0 and 1; the solver uses the band `signChange` (a sign change of psi across a FACE),
   which leaves that cell at 0 or 1. With a second call of `leiaSetFields` the largest
   relative velocity at step 2 falls from 1.639e-2 to 3.771e-4 m/s
   (`twoPhaseTranslatingStartAlpha3D`, prediction held).
   (b) In the run itself the largest relative velocity grows by a factor of 9 to 27 in
   one step, four times per cell of travel (steps 47, 83, 118, 140, 232, 267, 302, 325),
   to 1.30e-1 m/s; at each event the phase volume jumps by 30 times its median change
   and `rhoClipL1` rises from 1e-12 to 1e-4.
   (c) CANDIDATE: the new narrow band class `pointSignChange` (the cells that share a
   point with a cell of the other sign; default band unchanged). On the same case: no
   growth event, largest relative velocity of the run 1.135e-3 (115 times smaller), last
   step 3.28e-4 against 5.60e-3, curvature error 2.76 against 3.96, volume error at the
   last step 4.2e-6 against 1.3e-5 (median of the run 4.0e-5 against 3.1e-5)
   (`twoPhaseTranslatingPointBand3D`, P1 to P3 PASS). One case, one resolution, a short
   horizon: NOT a promotion.
8. **Open, in order.** (i) Decisions of the supervisor: the guard count (item M6; the
   deformation supports 3 or more); the candidate band `pointSignChange` through the 2D
   method gate; the order of the two statements in `leiaSetFields`. (ii) The dynamic
   mesh formulation against the static one (0.6 %, item 4). (iii) The velocity is mapped
   with first order in refined cells: not visible in a uniform stream; needs a case
   with a velocity gradient at the band edge (oscillating droplet). (iv) The far field
   at walls (item M4). (v) The ladder: three resolutions, the full horizon of the method
   gate, 16 ranks, the three droplet cases. (vi) Found on the way and given to a
   separate task: the floor of non-orthogonal correctors for perturbed meshes is dead
   code in `workflow/scripts/materialize.py` since ac77c4aa.

### 11.48 The floor of non-orthogonal correctors, and the rule for refined meshes (2026-12-01, laptop)

Branch `fix/perturbed-nonorth-floor` from `feature/slls-amr` (1b495539). The task of the
supervisor: restore the floor of non-orthogonal correctors for `mesh: perturbed`, find
the studies that the defect touched, and record the result. No solver ran.

1. **The defect** (MEASURED by a read of the code and of the history). In
   `workflow/scripts/materialize.py`, `materialize()`, the block that raises
   `N_NON_ORTHOGONAL_CORRECTORS` to `_MIN_PERTURBED_NONORTHOGONAL_CORRECTORS` (8) on
   `mesh: perturbed` had its own header in d8444292 (2026-07-30):
   `if mesh == "perturbed" and "N_NON_ORTHOGONAL_CORRECTORS" in tokens:`. Commit
   ac77c4aa (2026-09-04, static local refinement) inserted the REFINE_LEVELS checks
   and lost that line. The block then sat after a `raise RuntimeError(...)` in the
   check `mesh in ("hex", "perturbed", "poly") and refine_levels != 0`, and never ran.
   The branch `development` (835b8728) has the same defect; it is an ancestor of
   `feature/slls-amr`.
2. **The fix.** The header line is back, after the REFINE_LEVELS checks. Verified by
   a Python call of `materialize()` against the version before the fix (no OpenFOAM
   run): on `stationaryDroplet3D` (a case that reads the token) the values 0, 1, 3 on
   `perturbed` become 8, and 8 and 12 stay; on `hex`, `poly`, `hexRefined`,
   `polyRefined` and a dynamic mesh the rendered case equals the old one file for
   file; on `2Dvortex` (a case that does not read the token) nothing changes on any
   mesh. 48 of 48 combinations pass. The committed check
   `workflow/scripts/check_nonorthogonal_floor.py` (32 render rows and the config
   scan of item 4) gives PASS on the fix and 7 FAIL rows on the version before it
   (the 3 floor rows of `perturbed` and the 4 refusal rows of item 4).
3. **The studies that the defect touched: none in their data** (MEASURED). The token
   grid of a case holds only the tokens that its templates read
   (`foam_param.build_token_grid`), so the floor reaches only the six cases that read
   `N_NON_ORTHOGONAL_CORRECTORS`: `oscISTDroplet2D`, `transISTDroplet2D`,
   `oscillatingDroplet3D`, `stationaryDroplet3D`, `popinetTranslating2D`,
   `popinetTranslating3D` (every ref, every commit: `git log --all -S`). Every
   workflow study with `mesh: perturbed` on any branch tip uses another case:
   `2Dvortex` (`benchVortexSLimprovedPerturbed`, 2026-09-28 the last edit), and
   `davof/ellipsoidNormal3D`, `planeNormal3DLadder`, `sphereNormal3D` (2026-10-12/13),
   `planeTranslation3D`, `sphereTranslation3D` (2026-10-14 and 10-25, also
   `*Warped`, `*WarpedApex`), `isoDeformation3D`, `isoRotation3D`, `isoShear3D`
   (2026-11-06). No template of these cases ever read the token, so their rendered
   files and their `case_params.json` are the same with and without the floor. The
   pressure gates (`run_pressure_*_gate.py`, `run_nonorthogonal_correction_sweep.py`,
   `run_variable_curvature_velocity_oracle.py`, `run_curvature_mode_transfer_gate.py`)
   render with `mesh "hex"`, perturb the mesh after that, and keep their own floor of
   8 (the sweep sets 0 to 64 on purpose); the defect did not reach them. The local
   `case_params.json` files with `"mesh": "perturbed"` (laptop, 6 files) are all
   `benchVortexSLimprovedPerturbed` without the token. The study folders on
   Lichtenberg were not read; the argument above does not need them. **No data is
   void.**
4. **The rule of the supervisor** (2026-12-01): as soon as a mesh has refinement, the
   run uses the non-orthogonal correction, because a refined hexahedron at a level
   change is a polyhedron with non-orthogonal face connectors (25.2 degrees at a 2:1
   change in 3D, 18.4 degrees in 2D, DERIVED). Written in `CLAUDE.md` and `AGENTS.md`
   (section "A refined mesh is non-orthogonal: correct every Laplacian"). The renderer
   now refuses a case that reads the token with a value below 1 on `perturbed`
   (after the floor), `poly`, `hexRefined`, `polyRefined` or a dynamic mesh. Inert
   (MEASURED): the token grids of the 124 committed configs of the six cases have 75
   variations on such meshes, and none is below 1.
5. **Known violations of the rule, not changed** (MEASURED by a read of the
   templates; a change of them is not inert and needs its own gate):
   (a) `cases/2Dvortex` runs the `-fluxCorrection` projection on `perturbed` meshes
   with `Gauss linear orthogonal` and one solve. The projected flux is divergence-free
   with any consistent Laplacian, but the correction it removes is not the corrected
   one. (b) The kinematic templates `3Dtranslation`, `3Ddeformation`, `3Dshear`,
   `3DsphereRotation`, `ellipsoidDroplet3D` have `orthogonal` Laplacian and snGrad
   schemes and 0 correctors, and run on `hexRefined` and dynamic meshes (the AMR line
   of 11.47). Which operator of `leiaSemiLagrangeLevelSetFoam` reads these schemes in
   the default configuration is OPEN. (c) The count of correctors for refined meshes
   is not measured; the two-phase templates use the default 1 with `corrected`
   schemes (`stationaryDroplet3D`, `oscillatingDroplet3D` by the token,
   `translatingDroplet3D` fixed at 1).
6. **Open, for the supervisor.** (i) Merge `fix/perturbed-nonorth-floor` into
   `feature/slls-amr`, and the fix into `development` (cherry-pick; one conflict in
   adjacent lines expected). (ii) A sweep 1 / 3 / 8 of the correctors on the
   stationary droplet with static and dynamic refinement, as for the polyhedral rung
   (`polyDroplet3D_r13p8_nonOrth`). (iii) The violations 5 (a) and (b).

**O. Decisions of the supervisor (2026-12-01, 11:10Z) and what followed** (commits d3241c97 to
6426a0a4; FE host trees `leia-amr-s` (before), `leia-amr-t` (f8d65ce6), `leia-amr-v`
(e6bd699e); cores 96-143 lent by another session until about 15:54Z).

The supervisor decided: (1) the guard default 3; (2) the candidate band `pointSignChange`
through the 2D method gate; (3) `leiaSetFields` computes the narrow band after psi, with its
own gate; (4) the ladder of the three droplet cases; (5) the velocity is transferred with
the quadratics that are reconstructed there. Asked: what the 0.6 % is; what to do at walls.

1. **Guard default 3** (`SL_REFINEMENT_BAND_GUARD_LAYERS 3`, `METHOD.md` 8.1): 3 + 1 + 3 +
   travel finest layers around the seed. The key is read only by the band `interfaceStencil`.
2. **`leiaSetFields`**: `narrowBand->calc()` after `setField`. Gate: one call of the new
   binary writes the same start fields as two calls of the old binary (identical
   `0/alpha.water` and `0/psi`); the serial twin is equal in every CSV column at tolerance
   0 (`twoPhaseSetFieldsOrderSerial3D`, O3 PASS). Its effect on the 2D method gate is
   measured by the baseline before and after; the run on the old binaries was stopped for
   the deadlock diagnosis (item 5) and is to be run again.
3. **Quadratic velocity transfer** (`slQuadraticFitMeshTransfer::storeAverage/applyAverage`,
   inert in the base class): every component of the velocity and of its old time levels
   (BDF2) is fitted with the quadratic of the reconstruction, and a child of a refined cell
   gets u_child = u_parent + g.d + d.H.d/2 - (h_c^2/8) tr(H): the mean of the eight
   children equals the parent value (momentum is conserved), and the form is exact for the
   cell averages of a quadratic field. A merged cell keeps the mean of its children (the
   exact average). The face velocity `Uf` and its old levels are set from the corrected
   cells on their faces; `correctPhi.H` then makes the flux divergence-free. 4-rank smoke
   (translating droplet, 31 mesh changes): the transfer corrects the same children as the
   transfer of psi; in this uniform stream the result changes in the 6th digit. The
   oscillating droplet of the ladder is the case that tests it.
4. **The 0.6 % (dynamic mesh without refinement against the static mesh): CAUSE OPEN.**
   What it is: on a mesh that is dynamic but never refines, the stationary droplet has the
   largest velocity 29.5 % below the static mesh at step 1, then +1.3 % at step 5, -1.2 %
   at step 10, +0.6 % at step 70: a start transient that decays into the capillary
   oscillation. It is not `correctPhi` (MEASURED, `twoPhaseAmrCorrectPhi3D`, six arms). I
   then stated it was the face velocity `Uf` in `ddtCorr`, and I was WRONG: with `Uf` from
   the corrected start flux (f8d65ce6, kept: it is correct and harmless) the difference is
   the same to 2e-5, and the two `ddtCorr` forms of the backward scheme are equal and zero
   in step 1 for a droplet at rest. The first number that differs is the initial residual
   of the first pressure solve. Next: `twoPhaseAmrNullCause3D` (transfer object on or off,
   mesh update in the loop or not), when cores are free.
5. **A deadlock after a mesh change, found by the ladder and fixed** (e6bd699e). The
   adapted droplet at N = 104 on 16 ranks hung after the initial adaptation, all ranks at
   100 % CPU. Per-rank markers located it: the plane fit of the phase indicator reads
   `mesh.geometricD()` in band cells only; OpenFOAM clears that cache at a topology change,
   and its first evaluation reduces over all ranks, so only the 8 ranks with band cells
   entered the reduction. 4-rank runs passed because every rank had band cells. The caches
   are now filled on every rank after every mesh change (both solvers, both initial
   adaptations, `coupledFaceNeighbours`). Inert: equal at tolerance 0 (serial twin). The
   hanging case completes. The three adapted ladder studies on f8d65ce6 are VOID
   (`_VOID_deadlock_2026-12-01`) and run again on e6bd699e. This is the class of defect
   that CLAUDE.md "Run it on 4 ranks" describes, and 4 ranks did not show it: a collective
   call in a branch that depends on the local data needs a rank WITHOUT that data.
6. **Candidate PB0 (band `pointSignChange`)**: the 2D smoke completes in every arm
   (baseline and PB0, 20 steps; no effect over that horizon, as expected). The full 2D
   gate runs (tree `leia-amr-t`, 0-47).
7. **Running**: the full 2D gate (baseline + PB0); the ladder: uniform controls on
   `leia-amr-t` (stationary 80-95, oscillating 96-111, translating 120-135), adapted arms
   on `leia-amr-v` (112-119 and 136-143). The two binary states differ only by the
   deadlock fix, which is equal at tolerance 0 on a static mesh.

**P. Walls on the adapted mesh (the supervisor: "proceed with your suggestions", 2026-12-01
13:20Z), and the 2D gate of candidate PB0.**

1. **Step 1, diagnosis** (MEASURED, `wallTransitionDiagnostic3D`, serial, every step
   written). The outflow-wall event of the translation case is the same in serial as on 16
   ranks (t = 0.954, 64 cells, the same psi range). Up to t = 0.907 every wall cell at
   x = 2 is at the base level; from t = 0.912 the level-1 zone of the band reaches the
   wall, and a level transition runs along the wall. The error of the base-level wall
   cells next to it grows 6.7e-3, 1.3e-2, 4.8e-2, 0.16 (t = 0.926, 0.931, 0.945, 0.950):
   about 3.4 times per step at the end, an instability of the unit-cube fit at an outflow
   wall cell with a transition in its stencil. One step later the band refines the false
   sign changes.
2. **Step 2, the band `interfaceStencilAndWalls`** (new RTS class, f5478693): the cells
   within two base-cell sizes of a domain boundary (derived: the wall cell and the layer
   its stencil reads) form a wall zone, and the whole zone takes the highest target level
   of any zone cell (one reduction). No wall cell then has another level in its stencil.
   MEASURED on the failing setup (`wallZoneTranslation3D`, T = 1, 16 ranks): no false sign
   change with 1 or 3 guard layers; shape and volume error at T +0.4 % and -4.0 % (guard 1),
   +0.9 % and -6.8 % (guard 3) against the uniform mesh N = 64; the control
   (`interfaceStencil`, guard 1) has the event again (volume error 62 %). Cost here: the
   zone is at level 1 from t = 0 (the level-1 zone around the sphere touches the side
   walls), +17 % cells against `interfaceStencil` with guard 3. W2 as registered fails for
   guard 3 on the volume error (6.8 % LOWER than the uniform mesh; the criterion was two-
   sided).
3. **Step 3, the wall treatment on the dynamic mesh** (`wallTensorZoneTranslation3D`):
   `cubicLatticeWallTensor` (boundary points as advected unknowns, the 27-point tensor
   interpolant) runs on the adapted mesh with the wall zone without a change of code:
   every one of the 9 736 wall cells uses the tensor interpolant in each of 442 rebuilds,
   none falls back, the wall cells never change level after the initial adaptation, no
   false sign change. The errors equal those of the unit-cube fit to 4 digits, because
   the interface of this case stays far from the walls. OPEN: a case with the interface
   at a wall (a droplet that reaches a wall, the inflow of the shear case) to measure the
   wall treatment itself on the adapted mesh; the cost of the zone in a large domain (the
   zone takes the level of the band on every wall).
4. **Candidate PB0 (band `pointSignChange`), 2D method gate: VERDICT FAIL** (baseline and PB0
   on f8d65ce6). Oscillating arm: gradient band error at N = 200 6.80 against 4.27, order
   -6.02 against -5.35 (both negative), volume error 0.465 times the baseline; shear,
   stationary and translating unchanged (ratios 0.988 to 1.001); target FAILED (translating
   spurious current ratio 1.000). Reading: the defect that PB0 removes in 3D does not show
   in the 2D translating arm, so the target was registered on the wrong arm; and the
   gradient band error is computed over the band, so a candidate that changes the band
   changes the set the metric is computed on. By the rules PB0 is not promoted and the 3D
   gate does not run. Decision of the supervisor: reject, or re-register (a band-free
   gradient metric, the target on the 3D translating arm) and run the 3D gate.
5. Running at 13:40Z: the ladder (uniform controls on `leia-amr-t`, adapted arms on
   `leia-amr-v`), the 2D baseline on the binaries before the `leiaSetFields` change
   (`leia-amr-s`, 0-31).

**Q. The 0.6 % found: the first time step of every dynamic two-phase run was a BDF2 step**
(2026-12-01, 14:45Z to 15:10Z; commits 3c9ea82e, 25ce7d80; blastAMR e0c8e00 on the
local branch `fix/update-once-per-time-index` of tmaric/blastAMR, applied on the FE host).

1. **Discriminators** (MEASURED). `twoPhaseAmrNullCause3D` (N = 60, 4 ranks, 8 arms): every
   dynamic arm, with the transfer object on or off and with or without a mesh update in the
   loop (interval 1 or 1000), has the same -29.5 % at step 1 and +0.60 % at step 70; the four
   static arms agree to 7e-7. `twoPhaseAmrNullFields3D` (N = 20, serial): every field at time
   0 is equal; after step 1 U differs by 32 %. With a debug build: the interface step of step
   1 is identical in both runs; in the pressure equation of step 1 the sum of rAU is 0.345636
   (static) against 0.234888 (dynamic), ratio 1.471.
2. **Cause** (from the code, confirmed by the numbers). OpenFOAM's backward scheme takes its
   start-up Euler step only while `timeIndex < 2` (`backwardDdtScheme.C`, `deltaT0_(vf)`).
   The initial adaptation of the two-phase solver advanced the time index (the mesh updates
   once per time index), so step 1 of every dynamic run had index 2: a BDF2 step with both
   old levels equal to the start state, which is the Euler step with dt/1.5. The momentum
   diagonal grows by 1.5 in that step (1/1.471). My two earlier explanations (`correctPhi`,
   then `Uf` in `ddtCorr`) were wrong (item O4 and the retraction log).
3. **Fix.** The initial adaptation sets the time index back to its start value. blastAMR
   then must update once per distinct time index (`adaptiveFvMesh::firstUpdate`: `==` in
   place of `>=`; equal for an increasing index). GATE F1 PASS (`twoPhaseAmrNullFields3D`,
   serial): static and dynamic run equal in every field at step 1; at step 2 U differs by
   7e-12 (round-off of the two `ddtCorr` forms; before the fix 32 %). F2 (4 ranks) runs.
4. **VOID**, renamed `_VOID_bdf2FirstStep_2026-12-01`: the adapted arms of the ladder
   (`amrLadder{Stationary,Translating,Oscillating}Amr3D`), because their first step differed
   from that of their uniform controls (a second variable). They run again on the fixed
   binaries (tree `leia-amr-x`). The two-phase smoke results of items N4 and N5 (stationary
   and translating droplet on the adapted mesh, 4 ranks) carry the same defect: their
   comparison with the static uniform mesh is not valid; the comparison of the adapted arm
   with the dynamic arm without refinement (equal to 3e-5) stands, because both had it.
   The kinematic solver also advances the time index in its initial adaptation; it has no
   time scheme for psi, so its results are not affected.

**R. The wall zone with the wall treatment on the shear flow (interface near the walls);
the return of the lent cores; F2** (2026-12-01, 16:10Z).

1. `amrWallZoneShear3D` (band `interfaceStencilAndWalls`, guard 3, `cubicLatticeWallTensor`,
   exact inflow data, quadratic and distance level set, finest 1/64 and 1/128): every wall
   cell uses the tensor interpolant, no seed cell below the finest level. Ratio to the
   uniform wall-treated run at T/2 | T: 1/64 quadratic 1.01 | 1.10, distance 0.99 | 1.01;
   1/128 quadratic 1.00 | 4.47, distance 1.00 | 1.28 (the graded wall band:
   4.14, 1.09, 10.8, 2.76 at T). Prediction Z3 holds at every rung. Cost: 44 % of the
   uniform cells at 1/128 (the graded wall band 19 %), because the wall zone takes the
   finest level along all six walls when the band reaches one of them. OPEN: a zone
   local to the part of the wall that the band reaches.
2. Gate F2 of the time-index fix: the dynamic arms are within 4.5e-5 of the static arm at
   every step (3e-9 at step 70; before the fix 6e-3), and the static arms differ from each
   other by the same 4.5e-5: the decomposition floor at N = 60 over all steps. The
   registered 1e-5 fails; the floor I assumed (2e-7) was wrong.
3. The lent cores 96-143 were returned at 15:51Z; the oscillating uniform rungs N = 60 and
   80 ran on my cores (`amrLadderOscillatingUniformLow3D`). The adapted ladder arms run on
   the fixed binaries (`leia-amr-x`, chains M1 to M3).

**S. The local wall zone (the supervisor, 2026-12-01: "use the same narrow band propagation on
the patch, that we use in the bulk")** (commit b2ed04d0; tree `leia-amr-y`).

1. New band `interfaceStencilAndWallBand`: in the wall zone of two base sizes a level L is
   taken only where the bulk band brings it, and it grows along the zone by
   3 + 1 + guard + travel cells of level L, with the front of point neighbours of the bulk
   band and one parallel point exchange per sweep. The zone stays coarse where no band is
   near a wall.
2. MEASURED on the outflow-wall translation (`wallBandTranslation3D`): the local zone is NOT
   stable there. False sign changes start at the outflow wall in the same box as in the
   diagnosis, and earlier (t = 0.608 with guard 3, t = 0.781 with guard 1, against 0.954
   without a wall zone), because the local zone puts level edges on the outflow wall sooner.
   Guard 3 recovers (errors at T equal to the uniform zone to 3 digits, 12 % more cells);
   guard 1 does not (volume error 8.2 %). The uniform zone has no event in either arm. My
   prediction written before the run (the edge on the outflow wall stays unstable) held.
3. CONSEQUENCE. A refined region on a wall has an edge, and an edge on an outflow wall is
   unstable with the unit-cube fit when the outflow faces are not data (inflowOnly). The
   local zone therefore needs a wall operator that is stable at a level edge: the wall cell
   at the edge must get its 27 points at its own level (restricted values from the finer
   side, ghost values from the coarser side, as the bulk fit already builds them), so that
   the tensor wall treatment applies there too. Until then the uniform zone is the stable
   choice. The shear test of the local zone (`wallBandShear3D`) runs.
4. Gate B0 (the refactoring of the zone distance): equal at tolerance 0 in every column
   except the volume error, 3.7e-12 relative in one row: the 16-rank decomposition changes
   between runs and the volume is a sum over ranks.
5. **The local zone with the tensor wall treatment** (`wallBandTensorTranslation3D`): D1
   FALSIFIED. The same false sign changes at the same steps (t = 0.781 with guard 1, 0.608
   with guard 3, up to 940 cells) as with the unit-cube fit; up to 960 wall cells per rebuild
   are rejected by the tensor treatment ("other cell size") and take the base fit. The events
   start at the outflow wall near its edges: the level region grows along the zones of the
   side walls (touched by the level-1 zone of the band from t = 0) around the corner onto the
   outflow wall. Level edges on the side walls (no flow through them) had no event in any run.
6. **Two routes, for the decision of the supervisor.** (a) Per wall patch: a patch with flow
   out of the domain keeps the uniform zone (one level on the whole patch zone), every other
   patch takes the local zone. Reason from the stencil: with `inflowOnly` the outflow faces
   are not data, so a wall cell at an outflow wall has a one-sided stencil, and a level edge
   there is extrapolated; at an inflow wall the boundary data are in the stencil, and at a
   wall without flow nothing crosses the edge. Cheap (about one hour, the shear flow and the
   translation as tests); measured on one case only, so the inflow wall is the open part.
   (b) A stable treatment of the wall cell at a level edge: its 27 points at its own level from
   the restricted and ghost data of the bulk fit, and its boundary points from the neighbours
   of the other size (restricted or interpolated along the wall). General, several hours,
   and the risk is in the boundary points. My recommendation: (a) now, because it keeps the
   cost of the zone local on the walls the band reaches without flow through them, and (b)
   when a case needs a local zone on an outflow wall.

**T. The resolution ladder of the two-phase solver on the adapted mesh** (MEASURED, 2026-12-01;
three droplet cases of the 3D method gate, N = 60, 80, 104 at the finest level, R/h = 10 to
17.3, full horizon, 16 ranks; Uniform on `leia-amr-t`, Amr on `leia-amr-x` with the time-index
fix; band `interfaceStencil` with guard 3, quadratic transfer of psi and of the velocity;
`workflow/scripts/make_amr_ladder_table.py`; result block in
`config/slAmr/amrLadderStationaryAmr3D.yaml`).

1. **Stationary droplet: the adapted mesh equals the uniform mesh** in every metric at every
   rung to 0.1 % (shape, gradient band, volume at T and T/2, spurious current L1 and L2,
   pressure jump, curvature), and every observed order equal to 0.00 (shape 2.14, pressure
   jump 2.35, curvature 1.87).
2. **Oscillating droplet: equal to 0.4 %**, with the same period against Lamb (-1.4 %, -2.1 %,
   -2.5 %), the same damping rate and the same orders. This case tests the quadratic,
   conservative velocity transfer (77 to 264 mesh changes).
3. **The supervisor's statement holds where the method is stable**: with the interface inside
   the uniformly refined region, coarsening has no effect on any error of the volume fraction
   or of the force. In no step of any adapted case is a seed cell below the finest level.
   Cost: 33 %, 24 %, 17 % of the uniform cells; 4.1 to 4.3 times faster at N = 104.
4. **Translating droplet: not evaluable, and a finding.** Both arms agree to 1 % in every step
   up to 76 % (N = 60) and 42 % (N = 104) of the run, with the corner-cell velocity spikes at
   the SAME steps in both. Then both develop a growing disturbance (at T, 3.05 m/s uniform and
   0.097 m/s adapted at N = 60, on a stream of 0.05 m/s), which amplifies their small
   difference. The baseline method is not stable on the 3D translating droplet over one radius
   of travel at R/h = 10 to 17. Diagnostic running: the same ladder with the narrow band
   `pointSignChange` (`amrLadderTranslatingPB0*`, prediction P1 to P3 in the header).
7. **The local zone on the shear flow** (`wallBandShear3D`, one case: finest 1/128, signed
   distance): DESTROYED. Shape error 0.53 at T/2 and 1.72 at T (uniform 0.081 and 2.1e-3;
   the uniform zone 0.081 and 2.7e-3); 6 steps with seed cells below the finest level; up to
   1 327 wall cells per rebuild at a level edge. The walls of this flow are crossed by the
   flow, so the result agrees with the outflow wall of the translation. NEGATIVE: the local
   zone is not usable with the present wall operators on walls that the flow crosses. Route
   (a) of item 6 (local zone only on walls without flow through them) stays possible; route
   (b) (a stable treatment of the wall cell at a level edge) is the general one.
5. **The PB0 diagnostic of the translating ladder** (`amrLadderTranslatingPB0*`): the band
   `pointSignChange` removes the corner-cell spikes in every case (no step with a growth above
   5), but NOT the late growth: largest velocity relative to the stream 4.42, 0.79, 0.97 m/s
   (uniform N = 60, 80, 104) and 0.11, 0.05, 0.10 m/s (adapted). At T the largest disturbance
   of the uniform N = 60 run sits in the air on the axis 0.15 mm ahead of the droplet front and
   0.85 mm from the outlet: the 3D translating arm starts the droplet at the box centre, so its
   front ends 1 mm from the outlet after one radius of travel (the 2D arm starts upstream for
   this reason since 2026-09-01). The 3D template now takes the droplet x from
   `DROPLET_CENTRE_X` (same rendered entry with offset 0), and the discriminator with the
   droplet 1.5 mm upstream runs (`amrTranslatingUpstream*`, prediction U1 in the header).
6. **The cause of the late growth: the outlet** (MEASURED, `amrTranslatingUpstream*`, droplet
   started 1.5 mm upstream, N = 60 and 80 complete, N = 104 running). The late growth is gone:
   largest velocity relative to the stream at T 7.9e-3 (N = 60) and 1.5e-2 m/s (N = 80), the
   same in both arms (centred: 3.05 m/s). Adapted against uniform within 3.1 % in every metric,
   orders equal to 0.06 (U2 PASS). U1 as written fails, because the corner-cell spikes (up to
   0.14 m/s in single steps all through the run) were not excluded from its threshold.
   RETRACTED: item 4 above ("the baseline method is not stable on the 3D translating droplet
   over one radius of travel"): the growth was the setup. VOID (renamed
   `_VOID_outletProximity_2026-12-01`): the translating arm of the ladder and the three PB0
   translating studies. The ladder's translating rung is now the upstream study.
   ALSO MEASURED: with the band signChange the shape, pressure-jump and travelled-fraction errors
   grow from N = 60 to 80 in both arms (orders -0.97, -1.39, -1.95): the translating droplet does
   not converge there; the corner-cell spikes are the candidate cause.
   FOR THE SUPERVISOR: the translating arm of `config/gates/methodGate3D.yaml` has the same setup
   (centred droplet, END_TIME 0.02 s): its front ends 1 mm from the outlet. Proposed: the arm
   takes `DROPLET_OFFSET_X -1.5e-3`, as the 2D arm has done since 2026-09-01; every 3D gate
   verdict on the translating arm before this change is then void.
7. **The translating rung N = 104, droplet upstream** (MEASURED 2026-12-02): adapted against
   uniform at T: shape 1.61, curvature 1.60, volume 0.70, spurious current L2 0.87 (U2 fails at
   this rung; it passed at N = 60 and 80). The arms agree to 1 % up to step 1 762 of 4 202, then
   separate and both fluctuate (the shape error swaps between the arms from step to step). The
   centred run separated at the same step: the 1.5 mm offset is exactly 26 cells, so the lattice
   phase and the corner-cell spikes are the same. HYPOTHESIS: a corner-cell spike amplifies a
   small difference (two coarsening events just before). Next: the same pair with the band
   `pointSignChange`. The 4.2 times speed-up holds (2 277 s against 9 543 s, 16 % of the cells).
8. **The N = 104 translating pair with the band `pointSignChange`** (MEASURED 2026-12-02): the
   hypothesis of item 7 is FALSIFIED. Without spikes the arms separate even earlier (velocity
   from step 661), and at T the adapted mesh has 1.63 times the shape error and 1.60 times the
   curvature error of the uniform mesh, as with `signChange` (1.61, 1.60). A systematic effect
   of the adapted mesh on the translating droplet at N = 104 (N = 60 and 80: within 3 %).
   OPEN; suspects: the coarsening outside the band, the velocity transfer, the travel of the
   droplet relative to the band.
9. **The 2:1 faces are not the cause of the N = 104 gap** (MEASURED 2026-12-02, the supervisor's
   question on the non-orthogonal correction). The cases use `Gauss linear corrected`,
   `snGrad corrected`, `nNonOrthogonalCorrectors 1`; the adapted mesh has max non-orthogonality
   25.24 deg (mean 5.26) and max skewness 0.333 on its 2:1 faces, the uniform mesh none. Arm C
   (3 correctors) and arm S (`skewCorrected linear` for the flow terms) leave the gap at 1.609
   (shape) and 1.597 (curvature) to 4 digits, and all runs separate from the uniform run at
   step 1 762. The 3D translating template had `nNonOrthogonalCorrectors 1` hard-coded (the
   first start of arm C was the baseline; now a token with default 1). Next suspect: the
   coarsening outside the band (two events just before step 1 762).
10. **Coarsening is not the cause either** (`amrTranslatingNoUnrefineN104`, no unrefinement):
    separation at step 1 820 / 1 792, shape 1.92 and curvature 1.76 times the uniform error at T.
    FOUND: every adapted run separates after the same travel, 6.4, 7.8 and 7.3 cells (N = 60,
    80, 104), with a band of 8 finest layers ahead of the interface. HYPOTHESIS: the separation
    starts when the interface reaches the first cells refined during the run (psi and U from the
    transfer of a coarse parent). Test running: guard 5 (10 layers ahead), prediction G1:
    separation at 9.3 +- 0.7 cells.
11. **Guard 5 closes the N = 104 gap** (MEASURED 2026-12-03, `amrTranslatingGuard5N104`): with
    10 finest layers ahead of the interface the adapted run equals the uniform run at T within
    0.4 % (shape 1.004, curvature 1.002, volume 1.001, spurious current L2 1.003; volume at T/2
    1.022). The velocity separates only after 10.27 cells of travel and the shape never by 1 %
    (guard 3: 7.27 and 7.41 cells, shape 1.61 and curvature 1.60 at T). The separation moves
    with the edge of the band: the cells refined during the run carry a transfer error into the
    interface region when the band ahead is too narrow. Cost: 21.5 % of the uniform cells
    (guard 3: 16 %), 3.2 times faster than the uniform run (guard 3: 4.2). PROPOSED for the
    supervisor: `SL_REFINEMENT_BAND_GUARD_LAYERS 5` as the default, and the translating and the
    deformation rungs repeated with it; the stationary and the oscillating rungs agree with
    guard 3 already (0.1 % and 0.4 %).

**U. Load balancing, the guard-5 reruns, and the deformation deficit** (2026-12-03 22:30Z to
2026-12-04, FE host; the supervisor: "make sure that the SLLS method in this form with blastAMR
is working with load balancing on advection and on the Navier-Stokes solution"; guard 5 as the
default, decision log 2026-12-03)

1. **Guard 5 on the translating droplet** (MEASURED, `amrTranslatingGuard5Amr3D` + `amrTranslatingGuard5N104`,
   tree leia-amr-x, binaries 25ce7d80, 16 ranks): adapted / uniform at T within 1.039 in every
   gated metric at N = 60, 80, 104; orders within 0.06 (shape 1.91 against 1.92); 1.3, 2.1 and
   3.2 times faster. T1 and T2 PASS. Both arms: the volume error at T does not converge (order
   -0.55) and the curvature converges at order 0.64 only.
   Stationary and oscillating droplet with guard 5 (`amrLadder{Stationary,Oscillating}Guard5Amr3D`):
   within 0.1 % and 0.31 % of the uniform mesh in every metric at N = 60, 80, 104, orders equal;
   1.4 times the wall clock of guard 3 at N = 104.
2. **Guard 5 on the deformation flow** (MEASURED, `amrDeformationGuard5B16B32`, `amrDeformationGuard5B64`):
   shape error at T 1.018, 1.111 and 1.771 times the uniform mesh at finest 1/64, 1/128, 1/256;
   order 1.17 against 1.57. D1, D2 FAIL; D3 PASS (base 32 gives 6.4599e-2 again). The interface
   appears in coarser cells in bursts (25 steps at base 64). Field output at base 16 against the
   exact psi: a coarser cell far from the interface, in a valley of psi with exact value 0.18,
   drifts to zero (the uniform mesh has 0.24 there): a FALSE zero crossing, which the band then
   refines. Mean |psi - exact| adapted 8.3e-3, uniform 3.5e-3. The sheet-thinner-than-a-cell
   hypothesis is falsified. Discriminators (MEASURED): one level at finest 1/256
   (`amrDeformationOneLevelB128`): 1.140 (from 1.771), no false crossing, 18 % of the cells;
   NO COARSENING at finest 1/64 and 1/128 (`amrDeformationNoUnrefineB16B32`): 1.0009 and 0.9999
   (from 1.018 and 1.111), 58 % and 30 % of the cells, the same wall clock. The deficit on this
   reversed flow is the coarsening: a merged region loses its fine-scale psi and the interface
   comes back into it. The band with fit-residual targets (`interfaceStencilResidual`) made it
   worse (1.184 at 1/128; negative log). The translating droplet without coarsening (guard 5,
   N = 104, `amrTranslatingGuard5NoUnrefineN104`) equals the uniform run within 0.52 % (C1 PASS) at
   27 % of the cells: no coarsening is safe for the two-phase solver. No coarsening at finest
   1/256 (`amrDeformationNoUnrefineB64`): 1.0000 times the uniform shape error (from 1.771), order
   1.565 against 1.565, 16 % of the cells on average, 4 066 s against 12 864 s uniform.
   DECISION NEEDED (supervisor): the coarsening rule of the AMR line. The measurements say: no
   coarsening gives the uniform result on all flows tested; the cost is the cells that the
   interface has swept (23 % of the uniform cells at T at 1/256, 30 % at 1/128, 27 % for the
   translating droplet at N = 104).
3. **Load balancing, two-phase** (MEASURED, `amrBalance{Stationary,Oscillating,Translating}3D`, N = 60,
   16 ranks, four cases each: balance yes/no x imbalance 0.2/0.02): with balancing every metric
   at T equals the run without within 2e-5 relative (B2 PASS); 43 and 59 forced redistributions
   in the time loop of the oscillating and translating droplet (B1; the stationary mesh does not
   change after the start, so B1 fails there by construction); speed-up of the default 1.17,
   1.15, 1.45 (B4 passes only for the translating droplet).
   **Advection** (`amrBalanceDeformation3D`, base 32, 16 ranks): 444 forced and 63 default
   redistributions change no metric (differences at most 1e-11 relative over every step); the
   default balancing is 1.65 times faster (1 155 s against 1 906 s).
4. **Two identical runs were not identical (B3), and the cause is Scotch** (MEASURED): the first
   pressure solve before step 1 differed (34 against 36 GAMG iterations). Two runs with the
   `hierarchical` decomposition are bit-identical over 50 steps, on the static and on the adapted
   mesh; three `decomposePar` runs with Scotch 7.0.4 (several threads) gave three different
   `cellDist`; with `SCOTCH_PTHREAD_NUMBER=1` three equal. The variable is now exported by
   `etc/leia-env.sh`; with it, two runs with forced balancing are bit-identical over 150 steps.
   The balance studies ran again with one thread (the first results are kept as
   `*_scotchThreads_2026-12-04`): B3 PASSES for all three droplets (the two runs without
   balancing are identical in every column at every step); B2: balancing changes no metric beyond
   5.8e-6 (stationary), 2.0e-8 (oscillating), 1.6e-6 (translating) relative; B4: 1.12, 1.19,
   1.43 times faster, against a wall-clock noise of 5 to 11 % between identical runs.
   **48 ranks** (`amrBalanceTranslatingN104np48`, translating droplet N = 104, guard 5, cores
   0-47 with cpu-list binding): L1-L3 PASS. Both runs complete 4202 steps; balancing changes no
   metric beyond 1.8e-6 relative (pressure-jump error 3.4e-5); 1 208 s against 3 548 s without
   balancing (2.94 times faster); 8 redistributions, largest imbalance 24 %. Against 16 balanced
   ranks (2 989 s): parallel efficiency 0.82. Without balancing, 48 ranks are slower than 16
   balanced ranks. Most of the 48 ranks hold no interface cell (the condition of the 16-rank
   deadlock of 2026-12-01): no deadlock.
5. **Reconstruction after a redistribution** (MEASURED): `reconstructPar` stopped on every
   redistributed case (no `*ProcAddressing`); `workflow/scripts/reconstruct_time.sh` runs
   `reconstructParMesh` first (86 612 cells = the sum of the processor meshes). OPEN: an
   intermediate time at which only some processors have a new mesh still fails in
   `reconstructPar` (seen in the 4-rank deformation diagnostic); the workflow reconstructs only
   time 0 and the last time.
6. **PB0 re-registered for the 3D gate** (supervisor 2026-12-03): new metric
   `gradPsiL2ErrorDistBand` (cells with |psi|/|grad psi| < 2 cbrt(V)), `notScored:
   [gradientBandError]`, target l2MagUPrime <= 0.9 at N = 102 (translating arm, droplet 1.5 mm
   upstream, earlier verdicts of the arm VOID). The 4-rank smoke (tree leia-amr-z, a87a4628)
   completes and reports the metric; the full 3D gate is not started (two candidates, 24 heavy
   cases).
7. **Wall route (b)** (laptop, update-matrix model, `docs/analysis-amplification-sl/data/wall_level_edge_summary.md`):
   the rule B3 is exact and adds at most +3.1e-3 of growth at outflow, but the model does not
   reproduce the solver event (production +1.22e-3 at outflow in 3D). Next: a static adapted mesh
   with a level edge on the outflow wall, in the solver.
8. **The coarsening rule: R1 and R2 pre-registered** (supervisor 2026-12-04: "We must develop a
   coarsening rule that keeps the fine-scale information"; on the uniform mesh the errors of the
   forward half cancel in the backward half, so the adapted mesh must have an asymmetry in the
   forward-backward integration). The merge map of `quadraticFit` is already exact for a
   quadratic psi (mean of the children - (h_c^2/8) tr H). R then P is not the identity on a field
   that is not quadratic at the coarse scale, so the operator sequence of a parcel is not
   reversible where it was merged and refined again.
   **R1** (diagnostic, FE host, tree leia-amr-x, binaries 25ce7d80): the deformation flow at finest
   1/128 (base 32, two levels, coarsening on) and the uniform N = 128, 16 ranks each, psi written
   every 20 steps by function objects, both with the SAME FIXED time step dt = 3/3200 (amendment
   before the data: with the CFL law the two meshes take different steps, and a first test showed
   that interpolating the uniform parcel errors in time biases them low; those two runs were
   stopped and renamed `_VOID_unmatchedTimes_2026-12-04`), analysed by
   `workflow/scripts/amr_reversibility_r1.py` along parcel trajectories against the exact psi.
   Read-outs in the script header: R1-0 control (the shape-error ratio at T with the fixed step is
   reported; R1 is meaningful only if it is >= 1.05); R1-B PREDICTION: at
   least 80 % of the excess error at T is on parcels whose 7^3 neighbourhood was coarse at some time
   (G1), and the parcels that never saw a coarse cell (G0) have ratio <= 1.02; R1-C PREDICTION: the
   error change per interval on coarse cells is >= 3 times the uniform one, and a merge interval
   adds at most 1.5 times that (FALSIFIED, "the map dominates", if R_merge > 3 R_coarse); R1-A,
   R1-D, R1-E reported.
   **R2** (`config/slAmr/amrCoarsenDetailB16B32.yaml`, not runnable before the class exists): a
   group of eight children merges only if its children are one quadratic within a fraction of its
   sign margin: max |d_i| <= c_D min |psi_i|, with d_i = psi_i - (psi_P + g_P.d_i + d_i.H_P.d_i/2)
   from the stored fit (zero for a quadratic psi), and no merge across a sign change. One global
   constant c_D, swept 0.03, 0.1, 0.3. Read-outs in the config header.
   **R1 RESULT** (MEASURED 2026-12-04, FE host, binaries 25ce7d80; files
   `docs/sl-amr/sl-amr-technical-report/data/r1/`; 161 written times per run, time mismatch 0;
   two earlier read-outs are VOID: different time steps, then writes 15 steps apart because the
   initial adaptation advances the time index by 15 and `foamDictionary -set` had expanded the
   `fobjects` include into `controlDict`):
   - R1-0: shape error at T 1.313 times the uniform mesh with the fixed step (1.111 with the CFL
     law); at T/2 the adapted run equals the uniform one (shape 1.0015, volume 0.992, gradient band
     0.991). R1 is meaningful.
   - R1-A: the mesh is nearly symmetric in time: level(t) differs from level(T - t) on 0.18 %
     (finer forward) and 0.76 % (finer backward) of the volume on average, 4.6 % at most.
   - R1-B FAILED (the prediction is falsified): the near-interface parcels whose 7^3 neighbourhood
     never had a coarse cell at a written time (G0, 53 419 of 54 596) carry 95.6 % of the excess
     at T, with 1.553 times the uniform error (prediction <= 1.02); G1: 1.727.
   - R1-C: error change per interval against the uniform mesh: far parcels fine 1.45, coarse 4.96,
     merge 11.3, refine 11.4; near parcels fine 1.149. The merge adds 2.3 times the coarse rate per
     interval (prediction <= 1.5 missed; the falsification "map dominates" at > 3 not reached).
     In total the coarse transport carries most of the far excess (sum 2.21e4 against 4.45e3
     uniform; merge and refine intervals 9.6e2 and 9.5e2 against 85 and 83).
   - R1-D: the cancellation fails in the backward half: |e(T)|/|e(T/2)| (median) near the
     interface 0.042 adapted against 0.013 uniform; far 0.049 against 0.0064.
   - R1-E: false signs in the far field (|psi_e| > 4 h_f) at some time: 478 adapted parcels, 460
     uniform: false crossings are not specific to the adapted mesh at this resolution.
   READING: the user's asymmetry is confirmed in the result (the forward half is equal, the
   backward half does not cancel) but it is not in the mesh (R1-A). The coarse regions (coarse
   transport, merge, refinement) commit 5 to 11 times the uniform error per interval, and that
   error does not reverse: a merge followed by a prolongation is a projection, and the coarse
   transport of a field that the coarse level does not resolve is dominated by the dissipative
   part. The error reaches the interface by a path that the local neighbourhood test of R1-B does
   not see (HYPOTHESIS: through the overlapping fit stencils from the band edge inward, the
   mechanism of the H-band failure of 2026-11-25). R2 removes the source (no merge, so no coarse
   transport, where the field is not one quadratic); the path is not localised.
   **R1g pre-registered** (supervisor 2026-12-04: R2 and the path discriminator in parallel): the
   R1 adapted case with `refinementBandGuardLayers 9` (from 5; the band is 4 finest layers wider),
   psi, C and V written at the run times k 0.01875 (= every 20 steps, independent of the time
   index), the same uniform reference and `amr_reversibility_r1.py`. PREDICTION if the error
   enters through the fit stencils from the band edge: the shape-error ratio at T falls from 1.313
   to <= 1.15 and the G0 ratio of R1-B from 1.553 to <= 1.25. FALSIFIED (the band-edge path) if the
   shape-error ratio stays >= 1.25. Between the two: the band width matters but does not explain
   the excess alone. Reported: mean cells, wall clock, the R1-C ratios. A wider band is not a
   candidate (a tuned width); this run only localises the path.
   **R1g RESULT** (MEASURED 2026-12-04, guard 9): shape error at T 1.319 times the uniform mesh
   (guard 5: 1.313), G0 ratio 1.519 (1.553), at 7.91e5 mean cells (6.01e5) and 3 768 s (3 132 s).
   The band-edge stencil path is FALSIFIED (limit 1.25): a band 4 layers wider changes nothing.
   **R1h pre-registered** (analysis of the R1 data only, header of `amr_reversibility_r1.py`): the
   path is ADVECTION of merged fluid. A flag "was in a finest cell, then in a coarser cell" is
   carried with the exact flow map; such fluid is fine again when the band returns, so R1-B did not
   see it. PREDICTION: near-interface parcels that had flagged fluid within 3 cells at some write
   carry >= 80 % of the excess, the others have ratio <= 1.05, and the ratio grows with the number
   of writes with flagged fluid in the 3^3 stencil block. FALSIFIED if the parcels without
   exposure are >= 20 % of all and have ratio >= 1.25.
   **R2 code** (87581687): family `slCoarseningRule` (inert default `always`) and the candidate
   `detail`; the group centre is found from `cellLevel` and `pointLevel` (the corner farthest from
   the anchor of all eight children). Composition root in both semi-Lagrangian solvers; tokens
   `SL_COARSENING_RULE always`, `SL_COARSENING_DETAIL_RATIO 0.1`. INERTNESS GATE PASS (MEASURED,
   trees leia-amr-r2pre 31adfce5 and leia-amr-r2 87581687, 16 ranks): the deformation flow at base
   16 (1046 steps) and the translating droplet at N = 60 (368 steps) are bit-identical in every
   CSV (`config/slAmr/amrCoarsenInertGate{Deformation,Translating}.yaml`).
   **CORRECTIONS (2026-12-05).** (a) RETRACTED: "at T/2 the adapted run equals the uniform one (shape
   1.0015)". The R1 cases ran with `endReference none`, so the solver's shape error at T/2 is the
   difference to the initial sphere and says nothing about the error. The parcel data hold the
   correct quantity (R1-T below). (b) The R1g verdict was too strong: the fit couples a cell to its
   neighbours with weights of the order of the Courant number, which spreads a perturbation over
   about 18 cells in 1 600 steps; a band edge at 14 instead of 10 cells then lowers the excess by
   about 15 % only. R1g falsifies a stencil path with a SHORT decay length, not every path from
   the edge. (c) R1-D is not a measure of cancellation: |e| at T/2 is large because |grad psi| is.
   **R1h RESULT** (MEASURED, `data/r1/`, `data/r1g/`): FALSIFIED as pre-registered. The near-interface
   parcels that never had merged fluid within 3 cells (22.3 % of all) have 2.05 times the uniform
   error (limit 1.25); exposure bins 1.38 / 1.31 / 1.47 / 2.35, correlation 0.31. With guard 9
   the same analysis is monotone (58.5 % without exposure: 1.26; bins 1.25 / 1.94 / 2.06 / 2.91).
   The flag "was fine, then coarse" does not select the affected parcels.
   **R1-T, the time history** (MEASURED, `r1_timeseries.csv`): mean |e_a| / mean |e_u| of the
   near-interface parcels is 1.002 (t = 0.30), 1.005 (0.75), 1.035 (1.20), 1.047 (T/2), 1.002
   (2.25), 1.071 (2.70), 1.168 (2.85), 1.559 (T); guard 9: 0.999, 1.001, 1.010, 1.017, 1.001,
   1.061, -, 1.508. The excess appears in the last tenth of the run: the uniform error falls from
   1.66e-3 (2.70) to 1.46e-3 (T), the adapted error rises from 1.78e-3 to 2.27e-3. In that phase
   the coarse share of the volume rises from 67 % (T/2) to 89 % (T). The far parcels in coarse
   cells have 4.4 to 17 times the uniform error at every time.
   **Where the late excess is** (MEASURED, `workflow/scripts/amr_reversibility_late.py`,
   `r1_late.txt`): the difference psi_a - psi_u of the near parcels is ordered by the distance to
   the nearest coarse cell. At t = 2.82: 3.1e-3 at 4 to 7 cells, 9.2e-4 at 7 to 10, 2.8e-4 beyond
   10 cells. From t = 2.85 a front moves inward: the level beyond 10 cells rises to 1.3e-3 (10 to
   13 cells, from 2.85), 1.2e-3 (13 to 17, from 2.89), 9.7e-4 (beyond 17, from 2.93), about 0.1
   cell per step. At T the 10 % largest differences have their centroid at (-0.56, 0.44, 0.44) R
   from the sphere centre, and the difference is rough at cell scale in y and z (lag-1 correlation
   0.27; x: 0.63). Guard 9 at T: every near parcel is 13 cells or more from a coarse cell, and the
   difference is the same (1.2e-3 at 13 to 17 cells, 1.0e-3 beyond), with the same centroid
   (-0.62, 0.43, 0.43) R and the same roughness (0.22 in y and z, 0.81 in x): streaks along x
   that vary from cell to cell across x. READING (HYPOTHESIS for the mechanism of the front): the level edge and the
   coarse region carry an error of 3e-3; where the flow compresses the fluid normal to the
   interface late in the run, that fluid comes within the fit stencils of the interface cells. The
   three data-path predictions that failed (R1-B, R1g as stated, R1h) each named a narrower path.
   **R2 RESULT** (MEASURED, `config/slAmr/amrCoarsenDetailB16B32.yaml`): FALSIFIED. Shape error at T
   against the uniform mesh at finest 1/128: 1.192, 1.209, 1.125 for c_D = 0.03, 0.1, 0.3 (plain
   coarsening 1.111); at 1/64: 1.013, 1.044, 1.042 (1.018). The rule delays merges (88 % of the
   tested groups blocked at c_D 0.03, mean cells +6 %) and does not keep the region fine. The
   4-rank smoke equals the 16-rank case (D5 PASS). `detail` is not adopted; the family stays.
   OPEN: what the level edge must satisfy so that its error does not reach the interface (the
   2:1 transition has a growth factor above 1 for the tensor point set, negative log 2026-11-12),
   or a band that follows the fluid that the normal compression will bring to the interface.
9. **The oracle runs, pre-registered** (supervisor 2026-12-05: "Agreed, do this"). A diagnostic of
   `leiaSemiLagrangeLevelSetFoam` (fvSolution `oracle`, default `none`, inert; never a method,
   because it needs the exact solution) replaces psi by the exact field of the prescribed flow:
   `belowFinest` in every cell below the finest level after each transport step and after each
   mesh change; `newCells` in every newly refined cell after a mesh change (an exact
   prolongation); `belowFinestAndNewCells` both. Case: the R1 case (deformation, base 32, two
   levels, guard 5, coarsening on, fixed step 3/3200, 16 ranks), four arms in a new tree, the
   uniform reference of R1, psi, C and V at the run times k 0.01875, analysed by
   `amr_reversibility_r1.py`. BASELINE (R1): shape error at T 1.313 times the uniform mesh, near
   parcels 1.559; excess 0.313.
   PRE-REGISTERED (before the build):
   - O0 control: the arm `none` reproduces the R1 adapted run (the solver CSV bit-identical; if
     the trees differ in round-off, the shape ratio within 0.5 %).
   - O1 PREDICTION (the coarse-region DATA are the cause): `belowFinest` removes at least 80 % of
     the excess: shape ratio <= 1.06 and near-parcel ratio <= 1.11. FALSIFIED if it removes less
     than 20 % (shape ratio >= 1.25).
   - O2 PREDICTION (the PROLONGATION is the cause): `newCells` gives shape ratio <= 1.06.
     FALSIFIED at >= 1.25. O1 and O2 are rival hypotheses; both may be partial.
   - O3: `belowFinestAndNewCells`. If O3 <= 1.06 while O1 and O2 are between 1.06 and 1.25, both
     parts contribute. If O3 >= 1.25, the cause is inside the band with exact data outside it:
     the fit at the 2:1 edge (a growth factor above 1 at the transition, negative log 2026-11-12).
   - EFFECT SIZE: the coarse cells carry 4 to 17 times the uniform error; the oracle sets it to 0,
     so a cause in these data must lose most of the excess, not a fraction.
   - HOW IT COULD MISLEAD: an exact coarse value next to a fine value with its own error (about
     the uniform error at that place) is a jump at the level edge. If an arm is WORSE than 1.313,
     the consistency of the two fields at the edge matters more than the accuracy of the coarse
     one; that is reported as its own result, not as a pass or a fail of O1.
   - Reported: the time history of the near ratio, the difference by distance to the coarse cells,
     the oracle cell counts, the wall clock.
   **ORACLE RESULT** (MEASURED 2026-12-05, FE host, tree leia-amr-o 3b508e4b, 16 ranks per arm;
   `docs/sl-amr/sl-amr-technical-report/data/oracle/`, read-out `or_post.txt` and the per-arm
   files):

   | arm | shape error at T / uniform | near parcels at T | near ratio at t = 2.70 | wall clock |
   |---|---|---|---|---|
   | `none` (control) | 1.313 | 1.559 | 1.069 | 3 226 s |
   | `belowFinest` | **1.041** | 1.033 | 1.119 | 7 658 s |
   | `newCells` | 1.350 | 1.370 | 1.495 | 3 261 s |
   | `belowFinestAndNewCells` | **1.036** | 1.020 | 1.038 | 7 644 s |

   - O0 PASS: the arm `none` is bit-identical to the R1 adapted run in every column at every step.
     The switch is inert, and the new tree equals the old one.
   - O1 PASS: exact psi below the finest level removes 87 % of the excess (1.313 to 1.041; limit
     1.06) and brings the near parcels to 1.033 (limit 1.11). THE COARSE-REGION DATA ARE THE CAUSE.
   - O2 FALSIFIED: an exact prolongation alone leaves the shape ratio at 1.350 (limit 1.25). It
     lowers the near-parcel error at T (1.559 to 1.370), but it RAISES it before (near ratio at
     t = 2.40 / 2.55 / 2.70 / 2.85: 1.144 / 1.342 / 1.495 / 1.407 against 1.006 / 1.016 / 1.069 /
     1.161 of the control): exact new cells next to coarse cells with their error are a jump at
     the level edge (the case "how it could mislead" of the pre-registration). 1 605 928 new
     cells got the exact value in 1 106 mesh changes.
   - O3: both together 1.036. With exact data outside the band, the band reproduces the uniform
     mesh within 3.6 %: the fit at the 2:1 edge and the transfer are not the cause.
   - With the oracle the far parcels have the uniform error rate in fine cells (0.99, 0.93), and
     the difference psi_a - psi_u at T is 2e-4 to 4e-4 at every distance (control: 1e-3 to 1.7e-3)
     and smooth along x (lag-1 correlation 0.91 and 0.94).
   - The remaining 3.6 to 4.1 % are not explained (merge and refinement intervals still show 1.0
     to 3.2 times the uniform rate near the interface).
   - The oracle costs 2.4 times the wall clock (137 000 cells per step, each with a Runge-Kutta
     trace). This is a property of the diagnostic.
   READING: the adapted mesh loses accuracy at T because psi in the cells below the finest level
   is wrong by 4 to 17 times the uniform error, not because of the merge map, the prolongation or
   the edge fit. A fix must make the coarse-region psi accurate where the fine stencils and the
   returning interface read it, or keep those cells fine. OPEN (supervisor decision): which.
10. **Route 2, pre-registered** (supervisor 2026-12-07: "Route 2, pre-register it and run"): psi
   in the cells below the finest level is not transported; it is the extension of the psi of the
   finest cells. New family `slFarField` (inert default `transported`; composition root in both
   semi-Lagrangian solvers, before the band) and the candidate `bandExtension`: layer by layer
   outward from the finest cells (cell-point-cell layers, point sums synchronised over the
   processors), each cell takes the mean of the Taylor values of the cells of the layer before;
   `farFieldOrder 1` linear (gradient carried), `2` quadratic in the first layer and linear
   beyond; `farFieldInterval` 1 (every step) or 3 (the adaptation steps); a sign guard with a
   counter. The finest cells are not changed. The oracle arm `belowFinest` is the ideal of this
   candidate: the same cell set with the exact psi (1.041).
   DERIVED before the run (1D, three-point quadratic interpolation at the upwind foot, Courant
   number 0.3): where the flow ENTERS the band, a coarse value that is an extrapolation of the
   fine cells makes the edge cell an extrapolating update. Its gain of the cell-to-cell mode is
   2.38 (quadratic extrapolation), 1.60 (linear), 1.21 (constant); the interior gain is 0.82.
   This is the inflow boundary without data of the negative log (2026-11-30, 2026-12-01). In the
   candidate the extension uses the derivatives of the weighted least-squares fit, and the fit
   gradient of the cell-to-cell mode is zero by symmetry, so order 1 feeds that mode back with
   about zero amplitude, while order 2 feeds its fitted curvature back.
   Case: the R1 / oracle case (deformation, finest 1/128, guard 5, coarsening on, fixed step
   3/3200, 16 ranks), four arms: order 1 or 2, interval 1 or 3; control and oracle from U9.
   BASELINE: shape error at T 1.313 times the uniform mesh (near parcels 1.559); oracle 1.041.
   PRE-REGISTERED (before the build):
   - E0 inertness: the default `transported` is bit-identical to the tree before the change, on
     the kinematic and the two-phase gate case.
   - E1 PREDICTION (stability): the arms of order 1 complete with a near-parcel ratio <= 1.10 at
     every written time up to t = 2.25 (control: at most 1.047); the arm (order 2, interval 1)
     does not (noise from the inflow part of the level edge).
   - E2 PREDICTION (accuracy): the best arm has a shape ratio at T <= 1.10 (two thirds of the
     excess removed; the oracle bound is 1.04). EFFECT SIZE: the extension makes one extrapolation
     error over at most two fine cells per layer and event, O(h^3) for order 2 and O(h^2) for
     order 1, instead of a transport error that accumulates at 5 times the uniform rate.
   - FALSIFIED (route 2 in this form): every arm has a shape ratio >= 1.25, or no arm is stable.
     If order 1 is stable but >= 1.25 and order 2 is accurate until it becomes noisy, the result
     is "the extension needs a stable second-order inflow closure" (the wall treatment is the
     pattern), not "route 2 fails".
   - HOW IT COULD PASS FOR THE WRONG REASON: one case, one fixed step. A pass is repeated with the
     CFL law on the ladder 1/64, 1/128, 1/256 against the uniform mesh, and on the three droplets
     (their psi stays close to a distance; the extension must not change them beyond 1 %).
   - Reported: the time history of the near ratio, the difference by distance to the coarse
     cells, the counters (cells, layers, sign guards), the wall clock.
   **ROUTE 2 RESULT** (MEASURED 2026-12-07, FE host, tree leia-amr-ff 109ec5d6, 16 ranks per arm;
   `docs/sl-amr/sl-amr-technical-report/data/route2/`): FALSIFIED in this form; all four arms are
   destroyed.

   | arm | first step with a refined far field | cells at the end | shape error at T / uniform |
   |---|---|---|---|
   | order 2, every step | 15 | stopped after the blow-up | - |
   | order 2, adaptation steps | 39 to 42 | 2.10e6 (full mesh 2 097 152) | 259 |
   | order 1, every step | between 201 and 300 | 2.05e6 | 92 |
   | order 1, adaptation steps | between 201 and 300 | 2.02e6 | 135 |

   - E0 PASS: the default `transported` is bit-identical to the tree before the change (the
     deformation gate, 1046 steps, and the translating droplet gate, 368 steps, every CSV).
   - E1 for order 2 as predicted: the far field is refined after 14 to 15 APPLICATIONS in both
     arms (step 15 with every step, step 39 to 42 with every third step). The gain is per
     application of the extension, as the 1D derivation says (2.38 per application is a factor of 4e5 in 15
     applications; the sign guards rise from 0 to 253 within three applications).
   - E1 for order 1 FAILED (my prediction "stable" was wrong): no fast noise, but a DRIFT. The
     mean error of the finest cells is negative and grows from 5.5e-4 (t = 0.056) to 2.7e-2
     (t = 0.244), about 50 times the control, in both arms at the same times. The exact psi grows
     quadratically away from the interface; the linear extension gives coarse values that are too
     low (level 0: mean error -0.62 at a mean exact value of 1.53); the fine cells at the band
     edge read them and sink, and the next extension starts from the lower values. At t = 0.2625
     23 632 cells have the wrong sign where the exact psi is up to 2.8 (centroid (0.23, 0.86,
     0.86), the corner opposite the sphere), and the band refines them.
   - E2 not reached by any arm.
   READING (DERIVED and MEASURED): an extension from the band has no information where the flow
   ENTERS the band. A second-order extension is then an extrapolating inflow closure and unstable
   (gain above 1 per application); a first-order one is stable against noise but inconsistent at
   second order, and its error is fed back every step. This is the inflow boundary without data of
   the negative log, now at the level edge. The transported far field is the correct source of
   inflow data; its defect is its accuracy on coarse cells, not its principle. Route 2 is closed.
   The family `slFarField` stays with the inert default; `bandExtension` is not adopted.
   REMAINING ROUTES: (1) keep the cells fine (`AMR_UNREFINE false` equals the uniform mesh; a
   cheaper rule needs to know which fluid returns); (3) a more accurate transport on the coarse
   cells (one level instead of two: 1.140 instead of 1.771 at finest 1/256).
11. **Route 3, first test, pre-registered** (supervisor 2026-12-07: "Continue with route 3, one
   refinement level first"): base 64 with ONE level against base 32 with two levels, the same
   finest size 1/128. (a) The study `config/slAmr/amrDeformationOneLevelB64.yaml` with the CFL law
   (read-out K1 in its header: shape ratio <= 1.05, falsified at >= 1.09). (b) The parcel
   diagnostic of the same mesh with the fixed step 3/3200 against the uniform reference of R1
   (`amr_reversibility_r1.py --base-n 64 --levels 1`), tree leia-amr-ff, 16 ranks.
   BASELINE of (b), two levels: shape ratio 1.313, near parcels 1.559; error change per interval
   of the far parcels against uniform: coarse 4.96, merge 11.3, refine 11.4; oracle 1.041.
   PRE-REGISTERED for (b), before the run:
   - K2 PREDICTION: shape ratio at T <= 1.15 and near-parcel ratio <= 1.28 (at least half of each
     excess removed). FALSIFIED at a shape ratio >= 1.25 (less than 20 % removed).
   - K3 PREDICTION: the coarse rate of the far parcels falls to <= 2.5 (from 4.96). EFFECT SIZE:
     the fit error per step is of the order h_c^3; most coarse volume of the two-level mesh is at
     4 finest sizes, all of the one-level mesh at 2: a factor of up to 8. If the coarse rate stays
     >= 4, the coarse error is not an interpolation error of the cell size, and route 3 has no
     basis.
   - Reported: the time history of the near ratio, the merge and refinement rates, the mean
     cells, the wall clock.
   **ONE-LEVEL RESULT** (MEASURED 2026-12-07, tree leia-amr-ff 109ec5d6, 16 ranks;
   `docs/sl-amr/sl-amr-technical-report/data/oneLevel/`): K1 and K2 FALSIFIED.

   | quantity | two levels (base 32) | one level (base 64) |
   |---|---|---|
   | shape error at T / uniform, CFL law | 1.111 | 1.149 |
   | shape error at T / uniform, fixed step | 1.313 | 1.355 |
   | near parcels at T, fixed step | 1.559 | 1.582 |
   | far parcels, error change per interval / uniform: coarse, merge, refine | 4.96, 11.3, 11.4 | 3.85, 4.92, 4.79 |
   | mean cells, CFL law / fixed step | 4.45e5 / 6.01e5 | 5.28e5 / 6.49e5 |

   - K1 FALSIFIED (limit 1.09): 1.149. K2 FALSIFIED (limit 1.25): 1.355.
   - K3: the coarse rate falls to 3.85 (prediction <= 2.5; "no basis" at >= 4), and the merge and
     refinement rates fall by more than half. The excess at T does not follow these rates.
   - The time history is the same as with two levels: near ratio 1.00 to 1.04 until t = 2.25,
     1.069 at 2.70, 1.582 at T; the same inward front from the level edge after t = 2.85.
   MEASURED across the rungs (CFL law), excess of the shape error over the uniform mesh: one
   level 0.149 (1/128) and 0.140 (1/256); two levels 0.018, 0.111, 0.771 (1/64, 1/128, 1/256),
   with 7, 2 and 25 steps that find seed cells below the finest level (one level: 0 and 0).
   READING (HYPOTHESIS): the excess has two parts. (A) About 0.11 to 0.15 with any coarsening at
   1/128 and finer. It does not depend on the size of the cells beyond the first coarse level
   (this test), on the band width (guard 9) or on the merge rule; in a 2:1 hierarchy the cells
   next to the band have twice the finest size in both meshes. (B) A part of the two-level mesh
   at 1/256 (0.771 against 0.140), which one level removes together with the 25 steps with seed
   cells below the finest level. The gain of 2026-12-04 was the removal of (B); it was wrongly
   read as "smaller coarse cells are more accurate". The seed-step count alone does not order
   the rungs (7, 2, 25), so (B) is not explained by it.
   CONSEQUENCE: route 3 in the form "smaller coarse cells" has no lever on (A): a 2:1 mesh cannot
   have a coarse cell below twice the finest size. A higher-order fit on the first coarse level
   would need two neighbour layers for a cubic (x^3 equals x on the nodes -1, 0, 1), which is not
   a compact stencil. No coarsening is cheaper than one level at 1/256 (16 % against 18 % of the
   uniform cells) and has no excess.
12. **Why the excess shows at T, and the decision on coarsening** (supervisor 2026-12-08:
   "derefinement should only be turned off for reversed flows and turned on for any other flow").
   The step of the method is the evaluation of an interpolant at the departure point. Per mode
   its factor has a phase part, which is odd in the displacement, and an amplitude part, which
   is even. When the flow reverses, the phase errors of the way out are undone on the way back;
   the amplitude factors multiply. The error at T of a reversed flow is therefore the DAMPING of
   the scheme, not its accuracy (`concepts/sl-marginal-structure-damping`, 2026-12-01: the linear
   reconstruction has the same error at T/2 and a 12 times smaller error at T at N = 128 because
   its step does not damp, |G|^2 = 1 + theta^4/4; it is linearly unstable, not more accurate).
   On the uniform mesh at N = 128 the shape error against the exact field is 3.524e-1 at T/2
   and 5.813e-2 at T (`config/slAmr/exactDeformation3D.yaml`): five sixths cancel. A merge is a
   projection, and the transport on cells of twice the finest size damps much more; both are
   amplitude errors and do not cancel. They are small against the error at T/2 and visible
   against the error at T.
   MEASURED at finest 1/128, CFL law, shape error against the exact field over the uniform mesh:

   | mesh | at T/2 | at T |
   |---|---|---|
   | two levels, coarsening | 1.035 (3.6466e-1) | 1.111 |
   | one level, coarsening | 1.023 (3.6036e-1) | 1.149 |
   | two levels, no coarsening | 1.009 (3.5556e-1) | 0.9999 |

   The parcel errors of R1 (fixed step) say the same: near ratio 1.047 at T/2, 1.002 at
   t = 2.25, 1.559 at T. The translating droplet (one way) is within 3.9 % with coarsening.
   So on a one-way read-out the coarsening costs 2 to 4 %; the 11 to 77 % at T are the same
   error measured against a reference that has cancelled by a factor of 6.
   DECISION (supervisor): coarsening stays ON by default (`AMR_UNREFINE true`). It is turned off
   only for a reversed flow that is scored at T. An AMR result of a reversed flow is also read at
   T/2 against the exact field (`END_REFERENCE characteristic`). The coarsening line is closed:
   routes 1 to 3 and the rules on the merge decision are in the negative log.
13. **The open point at 1/256, and the sign guards** (supervisor 2026-12-08: "Look at this point,
   and let us spend 1-2 days max more to fix the refinement/derefinement").
   CORRECTION: the read-outs at T/2 against the exact field exist for the 1/256 runs. The table
   script took "the first row with TIME >= T/2"; the T/2 write of these runs is at 1.4986, so it
   reported the row at T as the value at T/2. Fixed (the row nearest to T/2).
   MEASURED (finest 1/256, shape error against the exact field, CSVs of the studies of 2026-12-04):

   | mesh | at T/2 | at T | steps of the time loop with seed cells below the finest level |
   |---|---|---|---|
   | two levels, no coarsening | 9.446e-2 | 1.750e-2 (= uniform) | 13 |
   | one level, coarsening | 9.467e-2 (1.002) | 1.995e-2 (1.140) | 0 |
   | two levels, coarsening | 9.986e-2 (1.057) | 3.100e-2 (1.771) | 25 |

   The two-level mesh is 5.7 % worse at T/2 already, and its excess grows on the way back
   (5.4e-3 at T/2, 1.35e-2 at T). Its seed events cluster at t = 2.82 to 2.97 (7, 1, 1, 7, 7, 7,
   7, 14, 114, 114, 114, 4 cells), in the box (0.22 to 0.32, 0.46 to 0.57, 0.46 to 0.57), the
   side of the returning sphere where R1 found the largest excess at 1/128. One step before
   such an event the band reports 0 seed cells below the finest level and 8 to 9 complete finest
   layers around the interface. So the sign changes are FALSE ZEROS in coarse cells, 8 or more
   finest cells from the interface; the band then refines them as if they were interface.
   CANDIDATES (2026-12-08, two classes in existing families, selected by existing tokens, no
   setting): `SL_VALUE_BOUND signPreserving` (a one-signed stencil keeps its sign: a bound toward
   zero at the stencil value nearest to zero; never on a stencil with both signs, never away from
   zero, so it cannot flatten the minimum inside the sheet, which the two-sided clip did) and
   `SL_MESH_TRANSFER quadraticFitSignPreserving` (a new or merged cell whose neighbourhood had one
   sign before the mesh change keeps the sign of its mapped value). The exact psi is constant on
   trajectories and the departure point lies inside the stencil, so a new value of the other sign
   than every stencil value is not a solution of the transport.
   PRE-REGISTERED in `config/slAmr/amrDeformationSignGuardB64.yaml` (S0 to S3: no seed step, shape
   ratio at T <= 1.25, at T/2 <= 1.02; falsified if the false zeros are gone and the ratio stays
   >= 1.6) and `amrDeformationSignGuardB16B32.yaml` (G0 to G3: no harm within 2 % at 1/64 and
   1/128, the counters). After a pass: the three droplets with the guards (the counters must be
   0 and the results unchanged), then the decision on the defaults.
14. **A diagnostic of refinement and coarsening without strain, pre-registered** (supervisor
   2026-12-08: an oscillating translating sphere in its own study). Case `3Dtranslation` with
   `OSCILLATION on`, T = 1.9 (travel 0.605 and back), the exact psi at every write
   (`END_REFERENCE characteristic`, patch value `characteristicProfile`), two profiles. Configs
   `config/slAmr/amrDiagOscTranslation{Uniform,TwoLevel,OneLevel}3D.yaml`, read-outs X0 to X3 in
   their header: X0 the quadratic sphere is exact on every mesh (a defect of the transfer or of
   the edge fit shows as a non-zero error); X2 the distance sphere on the adapted mesh is within
   5 % of the uniform mesh at T/2 and T (a rigid translation has no strain, so the refine and
   coarsen cycle is tested alone). Queued behind the cheap rungs of the sign guards.
   **SIGN-GUARD RESULT** (MEASURED 2026-12-08, RESULT blocks in the two configs): the value bound
   `signPreserving` removes every false zero (no seed step at 1/64, 1/128, 1/256). At 1/256 it
   lowers the shape error at T from 1.771 to 1.548 times uniform (prediction <= 1.25: FAIL); at
   1/64 and 1/128 it makes T 4 to 4.5 % worse and T/2 1 to 2 % better (G1 FAIL). The false zeros
   carry 29 % of the excess at 1/256. Not adopted.
15. **The translation diagnostic and its localization** (MEASURED 2026-12-08, tree leia-amr-sg).
   (a) The uniform reference runs (static mesh) blew up after the reversal (largest psi error
   4e9 to 5e24). Cause read from the code: with `stencilBoundaryFaces inflowOnly` the
   reconstruction decides once, at its first call, which boundary faces are outflow and drops
   them; on a static mesh it is never built again, so after the flow reverses the new outflow
   wall keeps its datum and the new inflow wall has none. A dynamic mesh builds it again after
   every mesh change. PRE-EXISTING DEFECT for every reversed flow through a boundary on a static
   mesh; the uniform arms of `amrDiagOscTranslationUniform3D` are VOID.
   (b) Two levels, base 16 and 32, quadratic and distance sphere. The solver's band error of psi
   (largest over the writes), quadratic: coarsening 3.2e-4 / 4.0e-5, no coarsening 9.0e-6 /
   2.3e-6, one level 2.1e-5 / 2.3e-6. Distance sphere, shape error at T: coarsening 1.371e-3 /
   1.694e-4, no coarsening 1.385e-3 / 1.797e-4, one level 1.368e-3 / 1.664e-4 (no seed step in
   any arm).
   (c) Localization (`workflow/scripts/amr_translation_exactness.py`, base 16, quadratic, psi
   every step, `diag/loc/loc_{on,off}`): the error near the interface (|r - R| < 0.05) is the SAME
   with and without coarsening until t = 1.67 (2.9e-6 against 2.6e-6; 1.7e-6 both at t = 1.53).
   From t = 1.18 coarse cells at the x = 0 wall (the outflow wall after the reversal), next to the
   y and z walls, grow: 1.3e-2, 5.4e-2 (t = 1.64), 0.18 (1.66), 0.68 (1.68, level 1 after the
   band refined them). Then the error near the interface rises to 6.7e-5 (1.79) and 5.5e-4 (T),
   70 times the run without coarsening (7.9e-6). The run without coarsening keeps level 1 at that
   wall and shows no growth there.
   READING: in the interior the refine and coarsen cycle is exact for a quadratic field (MEASURED
   to t = 1.67). The damage of coarsening in this flow enters from an outflow wall where the
   coarsened mesh puts a level transition into the stencils of the wall cells: the defect of
   `config/slAmr/wallTransitionDiagnostic3D.yaml` (2026-12-01, growth 3.4 per step), for which the
   band `interfaceStencilAndWalls` was built and which route (b) of 2026-12-03 targets. The
   deformation flow has no outflow wall; its excess is the coarse data under strain (oracle).
   NEXT (pre-registered, `config/slAmr/amrDiagOscTranslationWalls3D.yaml`, W1 to W3): the same
   cases with `interfaceStencilAndWalls`.
   **WALL-ZONE RESULT** (MEASURED, `amrDiagOscTranslationWalls3D.yaml`): W1 FAIL as written. Base 16:
   band error of psi 2.0e-5 (2.2 times no coarsening; before 3.2e-4), shape at T 1.28 times. Base
   32: the zone was never triggered (cells and metrics identical to `interfaceStencil`), and the
   excess stays (4.0e-5 against 2.3e-6).
   **Base-32 localization** (`diag/loc/loc32_{on,off}`, psi every 2 steps): no wall blow-up; the
   near-interface error is equal until t = 1.63 and 30 times the run without coarsening at T
   (1.4e-4 against 4.5e-6). The first cell layer at the walls carries 3.7e-3 in BOTH runs (the unit-
   cube fit at a wall; 1024 cells at the box edges fall back to a linear fit in both). With
   coarsening the region at x = 0 is coarse while the sphere is away, the wall error reaches
   farther into it (interior coarse cells at x = 0.2: 1.3e-3 to 2.0e-3), and the band reads it
   when it returns. CORRECTION of my first reading: the fit at a level edge is exact for a
   quadratic (the row of a child mean carries the second moment of the children, since
   2026-11-23); the fallback counters are equal in both runs.
   **WALL-TENSOR RESULT** (MEASURED, `amrDiagOscTranslationWallTensor3D.yaml`, V1 and V3 PASS): with
   `SL_RECONSTRUCTION cubicLatticeWallTensor` and `SL_REFINEMENT_BAND interfaceStencilAndWalls`
   the quadratic sphere has the SAME band error with and without coarsening (8.544e-6 and 2.289e-6
   at base 16 and 32, equal to four digits) and the same shape error at T; the distance sphere is
   0.99 and 0.94 times the run without coarsening, at 0.79 and 0.66 of its cells.
   READING (MEASURED): on the oscillating translation, refinement and coarsening are exact once the
   walls are treated exactly. The damage of coarsening in this flow came from the walls: the
   unit-cube fit at a wall makes an error of its own, and a coarse region next to a wall carries it
   farther; a level transition at an outflow wall grows. The deformation flow has no flow through
   its walls; its excess is the coarse data under strain (oracle), with the false zeros as 29 % of
   it at 1/256.
16. **The curvature of the translating droplet** (supervisor 2026-12-11: "run the curvature accuracy
   study, try to figure out what is wrong with curvature"). MEASURED from existing runs (FE host,
   uniform, 6 mm box): the band curvature error is second order at t = 0 (order 1.98 over N = 60,
   80, 104) and grows 10 to 30 times during the run as noise (the band standard deviation), from
   t = 0.010 to 0.0125 s on every rung at the same rate per unit time; at T its order is 0.64. At T
   (N = 80) the error on the upstream cap is 18 times the downstream cap, and psi near the inflow
   patch is wrong by up to 9.8e-4 m (13 cells). psi has zeroGradient on the inflow, and the droplet
   surface starts 0.5 mm from it (the 1.5 mm offset of 2026-12-03 moved it there); a particle
   from the inflow reaches it at t = 0.010 s. HYPOTHESIS: the inflow makes the far-field error and
   the stream carries it to the upstream cap. Pre-registered on Lichtenberg:
   `config/slAmr/curvTranslatingLongInlet3D.yaml` (8 mm box, surface 1.5 mm from the inflow, four
   rungs at the cell sizes of the 6 mm ladder; K1 to K4) and `curvTranslatingControlN136.yaml`.
   **NOT EVALUABLE (MEASURED 2026-12-14):** all five solver jobs (58522010, 58522011, 58522029,
   58522054, 58522139, 96 cores each) ended with TIMEOUT at 10 h, at t = 0.0004 to 0.0042 s of
   0.02 s (N = 80: 274 steps, N = 107: 198, N = 139: 94, N = 181: 1254). A step took 130 to 180 s;
   the same N = 80 droplet takes about 1 s per step on 16 cores of the FE host. The linear
   solvers converge in 1 to 9 iterations, the build is linux64GccDPInt32Opt. N = 80 and the
   control N = 136 shared the node mpse0020 (CPU time 36 % of the wall time for N = 80), but
   N = 107 ran alone on mpse0016 and was as slow. Cause OPEN. K1 to K4 are not evaluated.
17. **Pre-print version 2 written** (2026-12-14, `docs/sl-amr/sl-amr-article/ms.tex`, supervisor:
   "write a complete new version with my writing skill, THEN start review"). New sections:
   dynamic adaptive mesh refinement (band, fit at the level edge, transfer, initial
   adaptation), coupling to the Navier-Stokes equations, and four verification subsections
   (oscillating translation, deformation flow on adapted meshes, stationary and oscillating
   droplets, load balancing). Tables from `workflow/scripts/make_sl_amr_v2_tables.py` (FE host,
   trees leia-amr-t, leia-amr-x, leia-amr-ff, leia-amr-sg, leia-amr-d, leia-amr-e). The droplet
   tables are the guard-5 ladders with the per-cell fit (uncachedQuadraticWeightedLeastSquares);
   the twelve `dropDec*` runs with the unit-cube fit (N = 80) are COMPLETED and not yet read (FE
   host unreachable on 2026-12-14). The translating droplet is out of version 2 (item 16).
   OPEN: the blastAMR branch `fix/update-once-per-time-index` (e0c8e00), which every AMR run
   used, is not on GitHub; the data-availability section names it.
18. **The droplet decision runs** (MEASURED 2026-12-14, `config/slAmr/dropDec*.yaml`, RESULT in every
   header): P1 PASS, P2 PASS (stationary and oscillating adapted / uniform within 0.02 % in both
   configurations; the unit-cube fit, the wall tensor and the older per-cell fit give the same
   gated errors to five digits at N = 80), P3 FALSIFIED (translating droplet: curvature error at T
   19.7 / 20.2 times t = 0 with and without the kept inflow; the inflow datum is not the cause),
   P4: Wall by the written rule. The pre-print's droplet tables can be repeated with the unit-cube
   fit at N = 60 and 104 (two reviewers name the different fit as a major point).
19. **Three agent reviews of version 2** (2026-12-14, `docs/sl-amr/sl-amr-article/agent-review/`,
   analysis in `analysis.md`): all three MAJOR REVISION. NEW HYPOTHESIS for item 16, from reviewer 1:
   the parallel-surface curvature (ii) is first order when psi is not a distance, and the droplets
   transport a signed distance with the fluid velocity and no extension. MEASURED (dropDecTransUniInt,
   N = 80): band L2 of (|grad psi| - 1) 1.2e-3 at t = 0, 8.2e-3 at 0.012 s, 1.4e-2 at T, while the
   curvature error grows 20 times; the stationary droplet keeps 1.2e-3 and its curvature error falls.
   Supports, does not prove (the curvature jump at 0.012 to 0.016 s is not matched by the gradient).
   Proposed discriminator (not run): N = 80 with the foot-point curvature (i), and with a velocity
   extension; prediction: growth below 3 times in at least one.

### 11.49 Pre-print version 3: one method for every case, the quadratic level set (2026-12-15, FE host)

Supervisor, 2026-12-15: "make sure we are everywhere using quadratic level set function and our
best curvature model. we need to have the same setup of the method for all verification cases,
and not method parameters adjusted for a study"; at most 25 pages; review with sub-agents until
it stops improving; 9000 CPUh on Lichtenberg available.

1. **One method definition.** `workflow/scripts/make_sl_amr_v3_configs.py` writes every study
   `config/slAmr/qv*.yaml` from one dictionary (`--check` verifies it): the quadratic level set
   (PROFILE quadraticSphere, or the new profile `quadraticEllipsoid`), the class
   `cubicLatticeWallTensorKeptInflow` (on a patch that fixes psi it runs the code of
   `cubicLatticeWallTensor`), `inflowOnly` face data, foot `taylorCellGradient`, Detrixhe-Aslam,
   CFL 0.3 (the global default), on adapted meshes `blastAMRgraded`, two levels, the band
   `interfaceStencilAndWalls` with guard 5, adaptation in every step, coarsening and load
   balancing on. Before, the deformation flow used the unit-cube fit without the wall treatment
   and an adaptation every third step, the translation and rotation ran at CFL 0.5, and the
   droplets used the signed distance with `cellCentreInverse`.
2. **Code** (commits 86adf5c3, eb6a0864): the profile `quadraticEllipsoid`
   (psi = (R/2)(sum (x_i - c_i)^2/a_i^2 - 1), R = (a1 a2 a3)^(1/3)); the token PROFILE in the
   three 3D droplet templates with the inert default signedDistance (the rendered system/ and
   constant/ of dropDec{Stat,Osc,Trans}AmrInt equal the rendered cases of the FE runs except one
   comment line); three droplet-metric columns `kErrL2ForceFaces`, `kappaMeanForceFaces`,
   `kappaStdDevForceFaces`.
3. **A measurement defect found** (2026-12-15): `kErrL2Band` and `kappaMean/StdDevActiveFaces`
   score the CELL field kappa. With the foot-point deliveries that field is the curvature of the
   level set through the cell centre (MEASURED: 135 1/m = 6.8 % of 2/R on the quadratic sphere at
   t = 0, while the face field the force uses is exact to 1.3e-7). The new columns score the face
   field the force uses. The first decision runs were stopped after 4 minutes and moved aside
   (`_VOID_noDeliveredCurvatureMetric_2026-12-15`). For `cellCentreInverse` (corrected in place)
   the old columns did score the delivered field, so the earlier droplet numbers are not affected.
4. **Identity of the kept-inflow class where psi is prescribed** (MEASURED, qvShear against
   exactShearWall3D, `compare_metrics_csv.py --tol 0`): N = 32 PASS in every column; N = 64 every
   column equal except one report row of L_INF_E_PSI (6.2e-12 relative). The pre-print therefore
   takes the shear rung N = 256 from exactShearWallN256, and (after `qvRotationDtIdentity`) the
   time-step study from wallTensorRotationCellGradDt3D. MEASURED: qvShear N = 128 also equal in
   every column but L_INF (3 rungs); qvRotationDtIdentity (Lichtenberg) against the FE run:
   E_L1 2.5908730266232e-4 against 2.5908730266214e-4, E_ALL_L2 equal to 11 digits (two
   machines, round-off).
5. **Runs** (FE host, tree `leia-amr-qv`, commit 4514efaf; chains qv-A 4-19, qv-B 20-35, qv-C
   80-95, qv-D 0-3,36-47; logs `$R/logs/qv-chain-*.log`): the six decision runs
   `qvDrop{Stat,Osc,Trans}N80{Cell,Face}` (read-out D1-D4 in their headers) and the kinematic
   studies. DEVIATION from the pre-registration: D2 compares the curvature error at T with its
   value at t = 0; with the quadratic level set the t = 0 value is the exactness of the fit
   (1.3e-7 relative), so the ratio says nothing, and the decision compares the absolute errors at T.
6. **Lichtenberg for the static-mesh runs** (clone `leia-kappa`, rebuilt at 60117359, job
   58639042; ids in its `.my_jobs`): qvDeformation, qvDeformationN256 (96 ranks, slurm-fat),
   qvRotationN72/N102/N144, qvRotationDtIdentity (drivers 58639067-72, staggered by one minute,
   the concurrent-start race), and the uniform droplets qvDrop{Stat,Osc,Trans}UniN{80,60}
   (58639538-43). The static-mesh kinematic runs run at the expected speed.
7. **The blastAMR build on Lichtenberg** (`$HOME/OpenFOAM/blastAMR-v2606`) is at 9c4f667 and lacks
   the fix e0c8e00 (FE: 89675c7), which every FE run has. RETRACTED the same hour as a cause of
   the slow coupled runs there: the fix changes `firstUpdate` from `>=` to `==` of the time index,
   so without it the mesh does not update in the first steps after the initial adaptation (the
   solver sets the index back); it does not update the mesh more often. The slowness (130-180 s
   per step) stays unexplained. The Lichtenberg AMR runs of 2026-12-13 are still a different
   method in their first steps. The change is now in the leia repository as
   `etc/blastAMR/0001-adaptiveFvMesh-update-once-per-time-index.patch`. A separate
   fixed build (`blastAMR-v2606-fix`, job 58639101) FAILED (mpi.h not found, mpicc PMIx symbol
   error in the build job's module environment); the three adapted-deformation drivers that
   depended on it (58639114-16) launched against no library, failed at the solver launch, were
   cancelled by id and moved aside (`_VOID_blastAMRbuildFailed_2026-12-15`). The adapted runs
   stay on the FE host.
8. **FE follow-up chains** (waiters qv-wC2, qv-wD2, qv-wAB2 in `jobs.tsv`): after the decision
   runs, the adapted deformation B16B32 with and without coarsening, the droplet ladders
   qvDrop*AmrN60, *AmrN104 (translating on 32 ranks) and the balance controls, all with the
   PROVISIONAL curvature cellFootPointEvaluatedFace (started before D4 to fit the 8 hours; void
   if D4 selects the per-face arm). The adapted deformation at N_f = 256 (B64) does not fit.
9. **RESULTS of version 3** (MEASURED 2026-12-15; tables `docs/sl-amr/sl-amr-article/data/tables/`
   from `make_sl_amr_v3_tables.py`; RESULT blocks in every `config/slAmr/qv*.yaml`):
   - Curvature decision: the per-face delivery (`footPointEvaluatedFace`) DIVERGED in all three
     droplets; the per-cell delivery completed. D2 not applicable (exact start), D3 fails on E_R
     (measurement bias h^2/(8R^2) of the zero crossings of a quadratic) and on the oscillating
     damping; by D4 the supervisor decides. Version 3 uses the per-cell delivery.
   - Stationary droplet: curvature 1e-8, parasitic currents 1e-10 to 6e-9 m/s, volume 1e-11:
     round-off. Translating: curvature 1.0e-3 to 1.4e-3, NOT converging; 9 times below the
     signed distance at N_f = 80 (same face norm; 16 times against the band norm of the
     signed-distance run, which mixed two norms, corrected after the round-2 review). OSCILLATING DROPLET OVER-DAMPED: 44, 27, 20 1/s at N_f = 60, 80,
     104 against Lamb 5 1/s and 5.6 1/s of the signed distance (kinetic-energy peaks confirm).
   - Adapted / uniform within 0.1 % on all droplets; load balancing changes the errors by at most
     2.5e-7. Static ellipsoid: per-cell curvature second order (9.0e-4 at N = 128), per-face
     exact (1.5e-9). Adapted deformation: coarsening ratio 1.114 at N_f = 128, 2.2 to 5.6 times
     the wall clock of the uniform mesh on the FE host. Rung N_f = 256 not run.
   - Lichtenberg: coupled static-mesh runs differ in speed by up to 18 times between jobs of the
     same size (cause open).
10. **Pre-print version 3** (25 pages, `ms.tex`) and the **technical report**
   (`docs/sl-amr/sl-amr-technical-report/slAmrTechnicalReport.tex`, supervisor 2026-12-15: "Keep
   the pre-print very short, and place the rest in a longer technical report"). Next experiment:
   signed distance with the per-cell foot-point curvature at N_f = 80, to separate the level-set
   function from the curvature delivery as the cause of the over-damping.
11. **Review rounds of version 3** (agent reviews in `docs/sl-amr/sl-amr-article/agent-review/v3-round*`):
   round 1 (technical, style) and round 2 (technical, style) applied; round 3 (independent referee
   and style, 2026-12-15): style findings fell to small items, the referee found claims that the
   CSVs contradict (E_g at T/2 of the deformation flow normalized by an under-resolved reference:
   50/75/90 % of the volume at N = 32/64/128; "within 0.1 %" only above 1e-7; translating E_R 42 %
   above the bias at N_f = 104; the wall-symbol table mixed two analysis models, the omitted row
   faceUnknownsTensorI grows 4.9e-3) and asked for clean comparison runs. Running on the FE host
   (chains qv-E..H, 2026-12-15 12:24Z): qvDrop{Stat,Osc,Trans}N80SD (signed distance on the current
   commit), qvDropOscN80SDCell (the over-damping discriminator), qvAmrTranslationUniform.
   The stationary curvature error of 1e-7 at t = 0 against 1e-11 in the static test is
   UNEXPLAINED (both use footPointTolRel 1e-6).
12. **Supervisor decisions and the over-damping matrix** (2026-12-15): (a) version 3 waits for the
   over-damping experiment; (b) placeholder tag `sl-amr-preprint-v3` and placeholder FigShare DOI in
   the data availability; (c) blastAMR branch `fix/update-once-per-time-index` (e0c8e00) PUSHED to
   github.com/tmaric/blastAMR. MEASURED before the matrix: the outer-iteration residuals of the
   three oscillating arms are equal (median remainder after outer iteration 3: Ux 5e-9, p_rgh 1e-7;
   step 1: Ux 1e-4, p_rgh 2e-5; the initial pressure projection gives the stationary droplet a first
   p_rgh residual of 3e-8), so the outer loop does not distinguish the damped from the undamped arm.
   Running (FE host, chains qv-O1..O4 from 14:36Z): qvDropOscN80CellLLV, qvDropOscN80SDLLV,
   qvDropOscN80CellConv (residual control 1e-7, up to 30 outer iterations), qvDropOscN80CellLU; the
   read-out is pre-registered in their headers. A separate agent builds the fixed blastAMR on
   Lichtenberg (`blastAMR-v2606-fix`) and runs qvAmrDeformationB64 and qvAmrDeformationNoCoarseningB64
   (report: docs/sl-amr/sl-amr-technical-report/b64-investigation.md).
13. **The over-damping matrix** (2026-12-15, FE host, N_f = 80, 3544 steps each, read-out
   pre-registered in the config headers). MEASURED: the damping rate of the quadratic + per-cell arm
   is 26.9 1/s with upwind, 25.9 with limitedLinearV 1, 27.5 with linearUpwind, and 26.9 with the
   outer loop converged to 1e-7 (4 to 10 outer iterations in 3470 steps, 74 steps at the cap of 30;
   every printed digit equal to 3 iterations). The convection scheme and the outer loop do NOT cause
   the over-damping. On the signed-distance + parallel-surface arm, limitedLinearV 1 lowers the rate
   5.6 -> 4.0 1/s (upwind adds about 1.6 1/s; prediction +-20 % missed). DERIVED: the excess over
   Lamb (39.2, 21.9, 15.0 1/s at N_f = 60, 80, 104) falls at orders 2.0 and 1.5, but dt ~ h^1.5 in
   that ladder. Running (chains qv-T1, qv-T2 from 15:34Z): qvDropOscN80CellDtHalf and
   qvDropOscN80SDDtHalf, the time-step discriminator (pre-registered: excess change >= 30 % = time
   discretization, <= 10 % = spatial error of the delivery).
14. **The time-step discriminator** (2026-12-15, FE host, N_f = 80, half capillary time step, 7088
   steps). MEASURED: quadratic + per-cell 25.6 1/s (full step 26.9), signed distance +
   parallel-surface 4.4 (5.6). The excess of the per-cell arm over Lamb changes 21.9 -> 20.6 1/s
   (-6 %, pre-registered limit for a spatial error 10 %): the over-damping is a SPATIAL error of the
   per-cell curvature delivery. The control missed its prediction (-21 %). DERIVED: about 1.2 to
   1.3 1/s of damping is a time-discretization part common to both arms. Next (needs code, waits for
   the supervisor): the exact curvature prescribed at the faces, and a record of the work of the
   capillary force against d(sigma A)/dt.
15. **The adapted deformation at N_f = 256 and the slow runs on Lichtenberg** (2026-12-15, agent
   report `docs/sl-amr/sl-amr-technical-report/b64-investigation.md`). MEASURED: shape error at T,
   coarsening / uniform = 1.014, 1.114, **1.716** at N_f = 64, 128, 256 (pre-registered limit 1.3
   FAILS; the excess grows with the resolution); without coarsening 1.001, 1.000, 1.0001. Refinement
   alone is exact; the defect is in psi of the cells that become coarse (hypotheses H1 restriction
   error, H2 semi-Lagrangian error on the coarse level, with their deciding experiments in the
   report). The fixed blastAMR is built in `$HOME/OpenFOAM/blastAMR-v2606-fix` (job 58666732): the
   default module tree changed to spmodules_2026_02, and `run-studies.sbatch`, `build-kappa.sbatch`
   and the `env_preamble` of `profiles/slurm` load no compiler or MPI module any more. MEASURED: the
   slowness of Lichtenberg runs is the rank placement. Without binding, 48 ranks ran on 44 CPUs (four
   on one CPU), 8 to 17 s per step; with `--cpu-bind=cores` 1.0 to 1.1 s per step. On the FE host,
   a core set across two NUMA nodes stalled an AMR droplet run in the same way (two runs voided:
   `qvDropOscN80SDE_VOID_*`). Whether `profiles/slurm` gets `--cpu-bind=cores` is for the supervisor.
   Found on the way: 3Dshear, 3Ddeformation and ellipsoidDroplet3D did not render
   SL_STENCIL_BOUNDARY_FACES, so their studies ran with `include`, not with `inflowOnly`; the token
   is rendered since today, and the A/B qvShearBf{Include,InflowOnly} decides whether those studies
   stand.
16. **The mechanism of the over-damping** (2026-12-15, FE host, N_f = 80). MEASURED: (i) the energy
   record (new columns of the droplet metrics, bit-identical reruns) places the excess loss in the
   capillary force: the viscous work and the momentum loss of the damped arms are not larger than
   those of the undamped arm; (ii) the per-face foot-point delivery damps the drop as strongly in its
   first cycle, so evaluating at the foot point is the common factor; (iii) the Hessian corrected by
   grad H at the foot point (`cubicLatticeHessianFoot`, a geometry fit) passes its static gate (first
   -> second order on the signed distance) and makes the drop gain energy (negative log); (iv) the
   quadratic level set with the parallel-surface delivery (`cellCentreInverse`, evaluation at the cell
   centre) does not over-damp: first cycle oblate extreme -0.952, KE peaks 3.416 and 3.422e-9 J
   (signed distance: -0.917). Running: the stationary and translating droplets and the oscillating
   ladder N_f = 60, 104 with that delivery (qvDrop{Stat,Trans}N80QuadPS, qvDropOscAmrN{60,104}QuadPS).
   Also MEASURED: the boundary-face A/B on the shear flow is bit-identical (the earlier kinematic
   studies stand).
17. **The parallel-surface delivery with the quadratic level set** (2026-12-15, FE host, N_f = 80
   unless stated; RESULT blocks in `config/slAmr/qvDrop*QuadPS.yaml`). MEASURED:
   - Oscillating droplet: damping rate 2.70 1/s (per cell 26.9, Lamb 5.0), period -2.1 %. The screen
     passes (below 10 1/s). The drop now damps LESS than Lamb.
   - Oscillating ladder: N_f = 60 gives 4.27 1/s, period -1.3 %. The rate falls with refinement
     (4.27, 2.70). N_f = 104 runs.
   - Stationary droplet: curvature error 4.9e-8, parasitic currents 7.6e-9. P1 passes.
   - Translating droplet: curvature error 1.57e-3 against 1.14e-3 per cell (+38 %). P2 FAILS on the
     curvature. Shape +5 %, volume lower. Pressure-jump error 3.1 times the per-cell value.
   - Static quadratic ellipsoid: the parallel-surface map has a relative curvature error of 3.6e-2 at
     N = 80, order 0.9. The per-cell foot point has 1.9e-3, order 1.6 to 2.6. The level sets of the
     quadratic ellipsoid are not parallel, so the map is first order on any non-spherical interface.
   - Energy record: S = W_cap/(a0^2 - a^2) is the capillary work per unit fall of the squared mode
     amplitude. At 0.5, 1 and 2 ms: per cell 0.599, 0.591, 0.585; signed distance 0.610, 0.613, 0.643;
     quadratic + parallel surface 0.615, 0.617, 0.657. The per-cell force does 2 to 9 % less work for the
     same fall of the amplitude. That is the over-damping, and it starts in the first quarter period.
   Assessment. The evaluation away from the fit centre causes the over-damping (MEASURED, the screen).
   The parallel-surface delivery does not fix it for the quadratic level set: it is first order on the
   ellipsoid, under-damps, and fails P2. No delivery is adopted. The decision is the supervisor's.
   HYPOTHESIS for the next step: the discriminator is the capillary power on a FROZEN ellipsoid with the
   exact Lamb mode-2 velocity, per delivery, against the exact rate of the surface energy. This static
   gate separates an error of the force at t = 0 from an error that the transport builds up.
   CORRECTION (2026-12-15, supervisor): the translating "P2 FAILS" is a formal fail of a relative
   criterion ("not worse than per cell"). Both curvature errors (1.57e-3 and 1.14e-3) and both
   pressure-jump errors (2.6e-4 and 8.4e-5) are small; they are not an argument against the
   parallel-surface delivery. The arguments that stand are the first-order static error on a
   non-spherical quadric and the damping below Lamb's. Ladder N_f = 104: 3.06 1/s, period -2.5 %; the
   ladder 4.27, 2.70, 3.06 1/s passes its read-out on every rung.
18. **The field runs of the oscillating droplet** (2026-12-15, FE host, uniform N = 80 to 3 ms,
   `config/slAmr/qvDropOscN80{Cell,QuadPS}Fields.yaml`, RESULT blocks there; figures and the report in
   `docs/sl-amr/sl-amr-technical-report/data/figures/osc_fields_*`). MEASURED:
   - R1 passes: the uniform runs reproduce the energy record of the adapted runs in every printed digit.
   - R2 passes: on the t = 0 state the per-cell capillary power under a prescribed mode-2 flow is
     0.13 % below the exact curvature. The force is right at t = 0.
   - R3 as written is falsified: per cell and per face stay within 4.4 % of each other on the same
     transported psi. The gap grows between the foot-point deliveries and the cell-centre deliveries.
   - Against a curvature that does not come from the fit (a Legendre series fitted to the zero
     crossings of psi; its own error 1e-3 to 2e-3 at t = 0), the per-cell power error is -0.2, -0.4,
     -2.1, -6.9, -9.4 % of the t = 0 power at 0, 0.5, 1, 2, 3 ms. The parallel-surface error is +0.1,
     +1.9, +2.5, +2.2, +0.4 %. The foot-point deficit grows as the deficit of S grows.
   - Fields: from 0.5 ms the per-cell curvature alternates by +-100 1/m (5 %) between neighbouring cells
     on the oblique part of the interface. At the same place the velocities of the two arms differ by
     0.03 m/s, half the largest mode velocity. The band vorticity per unit mode strength stays at 4.0
     to 4.8 per cell and falls from 5.2 to 3.1 with the parallel surface.
   Assessment. MEASURED: the deficit is built by the transport, not by the force at t = 0, and it is
   a property of the evaluation at the foot point (per cell and per face alike) on the transported
   psi. HYPOTHESIS: the flow makes psi non-quadratic in the band; the fit of a cell, evaluated up to
   1.5 h from its centre, then carries an error that is proportional to the velocity gradient, and a
   curvature error in phase with the velocity damps the mode. The next discriminator is a fit
   centred at the foot point (`footAnchoredQuadraticWeightedLeastSquares` exists) on the same states.
19. **One method setting for every case: the audit and the face viscosity** (2026-12-15, supervisor:
   "the same settings for the method and its models everywhere, no case-specific viscosity or temporal
   scheme"). MEASURED (the solver banners and the rendered dictionaries of qvDrop{Osc,Stat,Trans}N80Cell):
   the three droplet runs use the same method in every line. But the 3D droplet templates did not render
   `VISCOSITY_FACE_MODEL`, so they ran the solver default `geo_lin`, while the 2D templates rendered the
   repository default `alg_lin`; `translatingDroplet3D` did not render `SL_CLIP`, the value bound and its
   cone entries, `SL_QUAD_PIVOT_TOL`, `SL_WRITE_FIT_ORDER`; `3Dtranslation` and `3DsphereRotation` did not
   render `SL_STENCIL`; the droplet templates hard-coded the phase indicator and relied on code defaults
   for the scheme, the slope limiter and the stencil. Every value that ran equals the method value.
   DECIDED (supervisor): `geo_lin` for every case and as the repository default (decision-log).
   Changes: the templates render every method token; METHOD_NS of the config generator carries the face
   viscosity; `--check` fails when a case does not render a method token of its config
   (NOT_READ_BY_SOLVER lists the exceptions: ADVECTION for the coupled solver, the transport tokens for
   the static curvature gate). Inertness gate `config/slAmr/qvGateTpl{Osc,Stat,Trans,Transl,Rot}{Before,After}`
   (pre-registered: every CSV column equal at tolerance 0); Before runs on the templates of 4d1ad82e.
   Every 2D study before 2026-12-15 ran `alg_lin`; none is part of the pre-print.
   Five more 2D templates (ellipseDroplet2D, osc/trans ISO/IST droplets) ran the code default `geo_lin`
   and now render the token with the same value; they are not part of the pre-print and are NOT gated
   until their next use.
   RESULT (MEASURED, FE host): the gate passes; every column of every CSV is equal at tolerance 0 in the
   five cases; the banners differ only in the label of the same value ("geo_lin (default)" -> "geo_lin",
   "none (from clipToStencilBounds false)" -> "none"). No study of the pre-print is re-run.
20. **The foot-centred fit test** (2026-12-15, pre-registered before the run). CORRECTION first: the class
   `footAnchoredQuadraticWeightedLeastSquares` that I named as this test moves the weights of the
   TRANSPORT fit to the departure point; its curvature queries stay on the cell-centre fit, so it does
   not test the hypothesis. The test is done in Python on the five written states of
   qvDropOscN80CellFields (`workflow/scripts/foot_centred_fit_test.py`). Arms, the same fit (10
   coefficients, cells within 1.8 h of the centre, weights 1/(d^2 + h^2)), differing only in its centre:
   A centred at the cell centre and evaluated at the foot point (the per-cell delivery), B re-centred at
   the foot point. Scored by `axisym_reference_curvature.py` (prescribed mode-2 flow, the
   fit-independent reference). PRE-REGISTERED READ-OUT:
   - F0 (control of the replica): A reproduces the per-cell power error of the solver (-0.4, -2.1,
     -6.9, -9.4 % of P0 at 0.5 to 3 ms) within 30 % of each value at 1, 2 and 3 ms; otherwise the
     replica does not represent the delivery and no conclusion is drawn.
   - F1: if the evaluation away from the fit centre causes the deficit, B stays within 2.5 % of P0 at
     every instant (as the cell-centre evaluation does).
   - FALSIFIED if B loses at least half of A's deficit at 2 and 3 ms: then the cause is in the
     transported psi itself, not in where the fit is evaluated.
   RESULT (MEASURED, FE host): F0 FAILS, so no conclusion from F1. Arm A gives -0.2, -2.4, -4.0, -5.1,
   -2.7 % of P0 at 0, 0.5, 1, 2, 3 ms against the solver's -0.2, -0.4, -2.1, -6.9, -9.4 %: the Python fit
   (10 coefficients, weights 1/(d^2+h^2), Newton projection) is not the production fit (anchored at
   psi_c, 9 coefficients, 26 neighbours, weights 1/d, closest point). Observation only: within the
   replica, moving the centre to the foot (B) raises the power by 2.1, 5.2, 7.4, 5.4 % of P0, and B stays
   within +2.7 %; B has the lowest force-weighted L2 curvature error of all deliveries at 0.5 to 2 ms.
   RE-RUN, pre-registered before it: arm A2 = the production fit replicated exactly (anchored at psi_c,
   the 26 neighbours, weights 1/|d|, the closest point by alternating projection); arm B2 = the same
   weight law and basis plus the constant, centred at the closest point found by A2, over the 27 cells
   around the cell that contains it (the anchor needs a datum, so B2 is unanchored: this is the only
   second difference, and it is tied to the centre). F0': A2 equals the solver's per-cell column to
   0.1 1/m rms at every state (else stop). F1': B2 stays within 2.5 % of P0 at every instant. FALSIFIED
   if B2 loses at least half of A2's deficit at 2 and 3 ms.
   RESULT (MEASURED, FE host, 9499a219): F0' PASSES, A2 equals the solver's per-cell delivery to 1e-4
   1/m at every state. Power error in % of P0 at 0, 0.5, 1, 2, 3 ms: A2 -0.24, -0.35, -2.1, -6.9, -9.4;
   B2 -0.24, +3.6, +5.5, +1.2, -3.3; parallel surface +0.1, +1.9, +2.5, +2.2, +0.4. Force-weighted
   relative L2 curvature error at 0.5, 1, 2, 3 ms: A2 8.9e-3, 1.17e-2, 1.73e-2, 2.42e-2; B2 7.8e-3,
   1.08e-2, 1.07e-2, 1.64e-2. F1' FAILS as written (B2 exceeds 2.5 % at 0.5, 1 and 3 ms). The
   falsification does NOT trigger (B2 loses none of A2's deficit at 2 ms and a third at 3 ms).
   Assessment: centring the fit at the foot point removes most of the growing deficit (at 3 ms -9.4 ->
   -3.3, at 2 ms -6.9 -> +1.2) and lowers the curvature error by 1.1 to 1.6 times, so the evaluation
   away from the fit centre is the larger part of the deficit (MEASURED on the same states). It is not
   all of it: the foot-centred fit has its own power error of +3.6 to +5.5 % at 0.5 to 1 ms, of the
   sign that under-damps. Both statements are about a prescribed-flow proxy; only a coupled run with
   a foot-centred delivery decides the damping.
21. **Which foot-centred fit can be built with a compact stencil** (2026-12-15, Python on the same five
   states, `foot_centred_fit_test.py` arms C and D; supervisor: "implement cellFootCentredFit"). B2 fits
   the 27 cells around the cell that CONTAINS the foot point: data up to two layers from the cell,
   wider than the cell-point-cell stencil of the reconstruction. Two compact forms, MEASURED, power
   error in % of P0 at 0.5, 1, 2, 3 ms and force-weighted L2 curvature error:
   - C, the production fit of the stencil neighbour nearest to the foot point (its coefficients are
     already exchanged per stencil entry): +7.1, +10.9, +2.9, -7.8 %; L2 1.22e-2 to 2.48e-2, worse
     than the production delivery. Discarded.
   - D, the cell's own 27 data, unanchored, weights from the foot point: +2.1, +2.6, -2.7, -7.1 %;
     L2 7.8e-3 to 1.73e-2 (better than production) but three quarters of the deficit at 3 ms remain.
   DERIVED from B2 against D: the gain comes from moving the DATA stencil to the foot point, not from
   the weights or the expansion point. A faithful B2 in the solver needs a stencil centred at the foot
   point: either a two-layer stencil, or two exchanges over the cell-point-cell map (each cell sends
   its foot point to its neighbours; the cell that contains a foot point fits there with its own 27
   data and sends the curvature back). Both are compact and MPI-decomposable, and both are new
   infrastructure. Decision for the supervisor before any C++.
22. **The geometry fit `cubicLatticeFootCentred`** (2026-12-15, supervisor: "build option 1 and run the
   droplet screens"). Built as a geometry-fit class (`GEOMETRY_FIT`), because the curvature extension of
   the coupled solver is an if chain over dictionary words and takes no new branch. The 27 lattice data
   of every regular cell and its lattice are exchanged once per update over the cell-point-cell map; the
   cell that contains the foot point is found in the stencil, and its 27 data are fitted about the foot
   point (10 coefficients, weights 1/|d|). The base class gained read-only accessors only. Gates
   (MEASURED, FE host, configs `qvGateFc*`):
   - G0 PASSES: the rebuild is inert, every CSV of the short oscillating and translating configs equal
     at tolerance 0.
   - G3 FAILED on the first build (634f22b3): serial and 4 ranks 1e-4 apart from step 1 and up to 11 %
     in the curvature error; the base delivery (control `qvGateFcSerialBaseOsc`) agrees to 2.5e-8.
     Cause: the 27 data of a neighbour were placed with the receiving cell's lattice; the lattice frame
     follows the point numbering of each cell. Fixed in cc7e3dce (the sender's lattice is exchanged
     too); the defective runs are renamed `_VOID_latticeFrame_2026-12-15`. After the fix G3 PASSES:
     8e-8 at most, the level of the base control; 0 fallbacks to the base fit on both decompositions.
   - G1 PASSES: at t = 0 the class equals the base delivery to 6.8e-8 relative.
   - G2 FAILS as written (1 1/m rms against the Python arm B2): 0.2, 1.2, 2.1, 1.7 1/m at 0.5 to 3 ms,
     confined to at most 96 of 12 700 faces (cells whose foot point lies outside the cells of their
     stencil, where the class falls back to the base fit and Python reached one cell further). The
     capillary power and the L2 curvature error equal those of B2 to three or four digits.
   Screens started 2026-12-15 ~23:00 UTC: `qvDrop{Osc,Stat,Trans}N80FootC` (read-outs in the headers).
23. **The screens of `cubicLatticeFootCentred` FAIL: the coupled loop with this delivery is unstable**
   (MEASURED 2026-12-16, FE host, cc7e3dce, 16 ranks, `workflow/scripts/foot_centred_screen_eval.py`,
   RESULT blocks in `qvDrop{Osc,Stat,Trans}N80FootC`). All three runs complete. 1.1 to 1.3 % of the
   foot-point curvatures come from the base fit (limit 5 %), so the arms test the class.
   - S2, stationary droplet, FAILS. kErrL2ForceFaces/kappa at T is 1.78e-1 (per cell 6.9e-8). The
     parasitic currents l2|U'| are 1.05e-2 m/s (per cell 6.5e-9). Pressure-jump error 2.4e-2 (6.3e-5),
     shape error 1.6e-2 (5.4e-4), volume error 1.2e-3 (1.9e-10).
   - The time history shows the mechanism class. The curvature error and l2|U'| grow together by a
     factor 10 per 250 steps (1.76 ms, rate 1.3e3 1/s, factor 1.0093 per step) from step 300 to step
     1500. They saturate near 300 1/m and 1e-2 m/s after step 2000. The per-cell arm stays at 1e-9 m/s.
     The fallback count stays at 79 for the whole run, so the fallbacks do not drive the growth.
   - The end state has no cell-to-cell pattern: 39 % of the neighbour pairs in the interface layer
     have opposite error signs, and the correlation with (-1)^(i+j+k) is below 0.01
     (`workflow/scripts/curvature_error_pattern.py`). It has no low spherical mode either
     (correlations below 0.08). That state has saturated, so the linear mode is NOT observed: the run
     wrote no fields during the growth.
   - S3, translating droplet, FAILS. kErrL2ForceFaces/kappa at T is 1.70e-1 (per cell 1.14e-3), the
     shape error 6.5e-2 (5.5e-4, 119 times), the volume error 3.3e-3 (7.4e-5).
   - S1, oscillating droplet, is NOT READ. The damping rate is 11.5 1/s, between the support limit 10
     and the falsification limit 20. The period is -7.3 % and fails the 3 % of a delivery pass. The run
     carries the same instability (l2|U| over the run 1.3e-2 against 3.7e-3 per cell), so the rate is
     not a measurement of the damping.
   - The energy record up to 2 ms, where the instability is still small: S = Wcap/(a0^2-a^2) is 0.597,
     0.599, 0.593 at 0.5, 1, 2 ms (per cell 0.599, 0.591, 0.585; parallel surface 0.615, 0.617, 0.657).
     The foot-centred delivery does not bring back a large part of the missing capillary power in the
     coupled run. The static test on the same kind of states (item 20, arm B2) predicted more.
   - Assessment. G1 passed at t = 0, so the class evaluates a quadratic psi correctly. The defect is in
     the response of the delivered curvature to a psi that is not quadratic, inside the coupled loop.
     HYPOTHESIS: the curvature of cell c comes from the 27 data of another cell j, unanchored, and the
     selected cell j changes when the foot point crosses a face. The force at c then does not respond
     to a local perturbation of psi with the restoring sign that the per-cell anchored fit has. The
     cell-to-cell form of this hypothesis is not supported at the saturated end state.
   - Not adopted. Next discriminator (proposed, not run): the stationary screen to t = 8 ms with fields
     written every 0.5 ms during the growth, on the adapted and on the uniform N_f = 80 mesh, to see the
     linear mode and to exclude the adaptation.
24. **Diagnostic of the `cubicLatticeFootCentred` instability** (MEASURED 2026-12-16, FE host, binaries
   cc7e3dce, `config/slAmr/qvDiagStatFootC{Adapted,Uniform}.yaml`, scripts `foot_centred_diag_post.sh`
   and `face_curvature_pattern.py`). The stationary screen to 8 ms, fields every 0.5 ms.
   - W1 PASSES: the adapted arm equals the screen's first 1134 rows at tolerance 0.
   - W2: the uniform arm grows like the adapted arm. l2|U'| doubles every 0.5 ms from t = 1 ms on, at
     1.30e3 1/s (adapted) and 1.35e3 1/s (uniform). The mesh adaptation is NOT the cause.
   - W3, on the delivered face curvature of the uniform arm (the growing part, about 12 900 active
     faces): not cell-to-cell (at most 40 % opposite-sign neighbours) and not a low mode (all
     correlations 0.23 or less). The largest 1 % of the faces carry 49 to 55 % of the error, at the
     limit of LOCALIZED.
   - Located: 51 % of the active faces join a cell that uses its own 27 data with a cell whose foot
     point lies in another cell and that uses that cell's data. These faces carry 60 to 81 % of the
     error, with an rms 2.1 to 2.5 times that of the faces whose two cells use their own data.
   - Assessment (HYPOTHESIS, supported by the location): the face-to-face difference of the curvature,
     which is the only part of the force that reaches the velocity, grows where two neighbouring cells
     take their curvature from different data sets. The difference then responds to the difference of
     two fits and not with the restoring sign of one fit.
   - The written cell field `kappa` is the cell-centre curvature without extension, not the delivered
     value. A first W3 run on it was not a read-out.
25. **The level-set-family map of the curvature: static test on the transported states, PRE-REGISTERED**
   (2026-12-16, supervisor: "yes"; script `workflow/scripts/level_set_family_map_test.py`, its header holds
   the derivation and the read-out). DERIVED: between the level sets of psi the mean curvature changes as
   d kappa/ds = -(Delta_s V + |A|^2 V) with V = 1/|grad psi|. The distance model (parallel surface) keeps
   |A|^2 V and drops Delta_s V, the tangential variation of |grad psi|, which is not zero on a non-spherical
   quadric. Checked on an exact ellipsoid before the run (numpy, laptop): the first-order general map is
   second order (relative error 4.15e-3 at offsets up to h, 9.8e-4 up to h/2), the first-order distance
   map is not (6.2e-3, 2.3e-3), the solver's parallel-surface map is first order (4.5e-3, 2.1e-3), and the
   trajectory map equals the closest-point curvature to 4e-5. Arms on the five states of
   `qvDropOscN80CellFields`: pyCentreNoExt, pyPs1, pyLsf1, pyPsExact (control against the solver's
   parallel surface), pyLsfTraj (control against the per-cell replica A2). Read-out C1, C2, M, D, T in the
   script header: M decides whether the general map behaves like the per-cell delivery (predicted) or like
   the parallel surface.
   RESULT (MEASURED 2026-12-16, FE host, `level_set_family_map_test.py` + `axisym_reference_curvature.py
   --lmax 8`, report `docs/sl-amr/sl-amr-technical-report/data/figures/lsf_map_static_power_report.txt`).
   Power error in % of the initial power at 0, 0.5, 1, 2, 3 ms (relative L2 of the face curvature at 2 ms):

   | arm | 0 | 0.5 | 1 | 2 | 3 ms | L2 at 2 ms |
   |---|---|---|---|---|---|---|
   | per-cell replica A2 (the method) | -0.24 | -0.35 | -2.12 | -6.87 | -9.43 | 1.73e-2 |
   | pyLsfTraj, all orders of the fitted quadric | -0.23 | -0.34 | -2.11 | -6.85 | -9.40 | 1.73e-2 |
   | pyLsf1, first-order general map | -0.04 | +0.10 | -1.09 | -4.26 | -5.34 | 1.65e-2 |
   | pyPs1, first-order distance map | -0.47 | +1.50 | +2.31 | +2.54 | +1.42 | 1.16e-2 |
   | pyPsExact = solver parallel surface | +0.12 | +1.94 | +2.49 | +2.19 | +0.35 | 1.13e-2 |
   | pyCentreNoExt, no extension | -0.26 | +1.38 | +1.97 | +2.00 | -0.17 | 2.75e-2 |

   - C1 PASSES: the replica of the parallel surface equals the solver row (rms 0.0000 1/m).
   - C2 PASSES: the trajectory map is within 0.03 %-points of A2 at every state (rms 0.08 to 0.78 1/m).
     The full map of the fitted quadric IS the per-cell delivery, as derived.
   - M: NEITHER outcome as written. The first-order general map is not within 1.5 %-points of A2 at 2 and
     3 ms (-4.26 against -6.87, -5.34 against -9.43), and it is not within 2.5 % of zero. It keeps 51 to
     62 % of the per-cell deficit. Not a candidate.
   - D: pyPs1 is within 1.5 %-points of the solver's parallel surface at every state (largest gap 1.07 at
     3 ms). pyPs1 and pyLsf1 differ only by the Delta_s V term. That term alone carries 62 to 77 % of the
     gap between the distance map and the per-cell delivery (3.40 of 4.43 %-points at 1 ms, 6.80 of 9.41
     at 2 ms, 6.76 of 10.85 at 3 ms). The rest is in the higher-order terms of the same map (pyLsfTraj
     minus pyLsf1: -1.0, -2.6, -4.1 %-points).
   - T: the truncation floor of the first-order maps at t = 0 is -0.04 % (general) and -0.47 % (distance).
   - Assessment (DERIVED from C2 and D): the power deficit of the per-cell delivery enters through what the
     fitted quadric says about the level sets AWAY from the zero set, above all the tangential variation of
     |grad psi| (Delta_s V), which the fit takes from H. The distance model discards that information and
     keeps the power, at the price of first order on a non-spherical quadric. Even the curvature of the
     level set through the cell centre, with no extension at all, keeps the power (within 2 %), with an L2
     error 1.6 times larger. HYPOTHESIS: on the transported psi the fit's Delta_s V is biased. The question
     for the theory is the true tangential variation of |grad psi| after transport, and how a compact
     estimate of it behaves.
26. **Delta_s V from the velocity gradient along the trajectory: static test, PRE-REGISTERED** (2026-12-16,
   supervisor: "Estimate Delta_s V from the velocity gradient along the trajectory"; script
   `workflow/scripts/trajectory_vtan_test.py`, its header holds the derivation and the read-out).
   DERIVED: D ln V/Dt = +n.(grad u).n with V = 1/|grad psi|, and exactly grad psi(x, t) = G^T grad psi0(X0)
   with the inverse deformation gradient G = dX0/dx of the backward characteristic. The test integrates the
   characteristics backward through the written velocity fields of `qvDropOscN80CellFields` (every 0.25 ms,
   RK4), takes V_traj = 1/|G^T grad psi0(X0)| on every cell, fits V_traj (not psi) for Delta_s V, and puts it
   into the first-order general map (arm pyLsf1Traj, one variable against pyLsf1 of item 25). Read-out C0,
   C1, H in the header: H is SUPPORTED if the power error stays within 2.5 % at every state with an L2 not
   above pyLsf1's, and FALSIFIED if pyLsf1Traj stays within 1.5 %-points of pyLsf1 at 2 and 3 ms.
   RESULT (MEASURED 2026-12-17, FE host, report
   `docs/sl-amr/sl-amr-technical-report/data/figures/trajectory_vtan_static_power_report.txt`).
   Power error in % of the initial power at 0, 0.5, 1, 2, 3 ms (relative L2 at 3 ms):
   general map with the fit's Delta_s V -0.04, +0.10, -1.09, -4.26, -5.34 (2.3e-2); with the trajectory's
   Delta_s V -0.05, +10.7, +14.1, +0.1, -16.5 (5.0e-2); the variant with V_traj also in |A|^2 V is equal
   within 0.2 %-points.
   - C0 PASSES (-0.05 against -0.04 at t = 0). C1 PASSES (the rms of Delta_s V_traj changes by 0.000 % with
     half the substep).
   - H: neither outcome as written. The power error moves away from the fit arm in BOTH directions and the
     L2 error doubles. The trajectory estimate is not usable as it stands.
   - Why (MEASURED): V_traj agrees with 1/|g| of the fit within 0.7 to 2.0 % rms, and the discrete psi stays
     within 0.007 to 0.021 h of the characteristic solution. But Delta_s V_traj is 3 to 4 times larger in rms
     than the fit's (2.1e6 against 4.4e5 at 1 ms) and nearly uncorrelated with it (0.41, 0.30, 0.14, 0.18 at
     0.5 to 3 ms). Sampling the velocity every 0.5 ms instead of 0.25 ms changes Delta_s V_traj little
     (correlation 0.97 and 0.98), so the content is not aliasing of the write interval. It is grid-scale
     spatial content of the strain of the coupled velocity, which the exact characteristic map keeps and
     the production transport (one 27-point fit per step) does not.
   - Assessment: the exact characteristic V belongs to another field than the discrete psi whose zero set
     the force needs. The consistent estimate is V transported with the production SL operator itself;
     that is the next test (item 27).
27. **Delta_s V from V transported with the production SL operator: static test, PRE-REGISTERED** (2026-12-17,
   script `workflow/scripts/sl_transported_v_test.py`, derivation and read-out in its header). An offline
   emulator of the solver's step (the anchored 27-point fit, the Taylor departure point with the cell
   velocity gradient, the fixed step 7.05443e-6 s, the written U interpolated in time) transports psi and
   V = 1/|grad psi| with its source D ln V/Dt = n.(grad u).n from t = 0 to 3 ms. Arm pyLsf1SLV: the general
   map with Delta_s V from the fit of the transported V. Read-out E1 (the emulated psi is closer to the
   written psi than the characteristic solution is, and its fit-based map reproduces pyLsf1 within
   1 %-point) and H2 (SUPPORTED within 2.5 % at every state with an L2 not above pyLsf1's; FALSIFIED within
   1.5 %-points of pyLsf1 at 2 and 3 ms).
   FIRST RUN, trace velocity U (MEASURED 2026-12-17): E1 FAILS, so the test arm is NOT READ. The emulated psi
   departs from the written psi by 0.0079, 0.0173, 0.0271, 0.0291 h at 0.5 to 3 ms, more than the
   characteristic solution does, and the fit-based map on it gives -11.9, -23.6, -11.4, -4.0 % of the
   initial power (L2 up to 1.2e-1) against +0.10, -1.09, -4.26, -5.34 on the written psi. The emulated psi
   is much rougher than the solver's (the fit's Delta_s V of it is 1.7 to 2.3 times the written one).
   The likely cause: the solver traces with reconstruct(phi) (`traceVelocity projectedFlux`), the emulator
   with the cell-centred U, which carries more of the grid-scale force imbalance. Item 26 also used U, so
   its conclusion holds for U only. Both tests are re-run with reconstruct(phi) (on the uniform hex mesh:
   u_x = (phi_west + phi_east)/(2 h^2)), the read-out unchanged. Report of the first run:
   `docs/sl-amr/sl-amr-technical-report/data/figures/sl_transported_v_U_static_power_report.txt`.
   RE-RUN, trace velocity reconstruct(phi) as in the solver (MEASURED 2026-12-17, report
   `docs/sl-amr/sl-amr-technical-report/data/figures/sl_transported_v_phi_static_power_report.txt`).
   - E1 PASSES. The emulated psi equals the written psi within 0.0023, 0.0025, 0.0029, 0.0038 h at 0.5 to 3 ms.
     The fit-based Delta_s V of the emulated psi correlates 0.991 to 0.999 with that of the written psi, and
     its map reproduces pyLsf1 within 0.58 to 0.87 %-points. The emulator represents the solver's transport.
   - Power error in % of the initial power at 0.5, 1, 2, 3 ms (relative L2 at 2 and 3 ms):
     general map with the fit's Delta_s V +0.10, -1.09, -4.26, -5.34 (1.65e-2, 2.30e-2); with Delta_s V of the
     SL-transported V +5.04, +6.70, +0.84, -8.14 (1.62e-2, 2.22e-2); with Delta_s V of the exact characteristics
     through reconstruct(phi) +4.83, +5.73, +0.10, -8.02 (1.58e-2, 2.11e-2). Parallel surface +1.94, +2.49,
     +2.19, +0.35 (1.13e-2, 1.34e-2).
   - H2: NEITHER outcome as written. Not within 2.5 % (5.0, 6.7, -8.1); not within 1.5 %-points of the fit
     arm (0.84 against -4.26, -8.14 against -5.34). The L2 error at 2 and 3 ms is 2 to 8 % below the fit arm.
   - The two trajectory estimates AGREE cell by cell: the correlation of Delta_s V from the SL-transported V
     and from the exact characteristics is 0.998, 0.983, 0.898, 0.929 at 0.5 to 3 ms, with rms within 8 to
     47 % of each other. Both correlate only 0.27 to 0.40 with the Delta_s V of the psi fit, and their rms is
     close to it (0.95 to 1.6 times). Two independent routes give one tangential variation of |grad psi|;
     the quadratic fit of psi gives another.
   - POST HOC, NOT PRE-REGISTERED: the power error integrated over 0 to 3 ms is -13.4 (per cell, damping
     26.9 1/s), -7.7 (general map, fit), +2.8 (characteristics), +4.3 (SL-transported V), +5.2 %P0 ms
     (parallel surface, damping 2.7 1/s). The one-signed drift of the per-cell delivery is gone in the
     trajectory arms; their power error changes sign. HYPOTHESIS: if the damping depends linearly on this
     integral (two points only), the trajectory arms would give about 4 to 6 1/s (Lamb 5.0). Only a coupled
     screen can test it.
   - Limit (DERIVED and MEASURED): the map is first order in psi_c. At t = 0 its L2 error is 3.5e-3, against
     1.2e-3 for the per-cell delivery (the all-orders map of the fitted quadric). At N = 80 the truncation is
     as large as the parallel surface's error on the static ellipsoid.
   - RETRACTION of item 26 (written 2026-12-17 earlier the same night): "the grid-scale strain of the coupled
     velocity, which the exact characteristic map keeps" was a property of the cell velocity U that the test
     used, not of the velocity the solver transports psi with. With reconstruct(phi), V_traj agrees with
     1/|g| of the fit within 0.15 to 0.63 % rms (U: 0.7 to 2.0 %), the characteristic solution stays within
     0.0025 to 0.0089 h of the written psi (U: 0.007 to 0.021 h), and Delta_s V_traj has the rms of the fit's.
     The trace velocity matters: the SL step driven by U makes psi much rougher (E1 of the first run).
   POST HOC (derived arms, power is linear in kappa_f): the parallel-surface map plus the first-order
   non-parallel correction psi_c Delta_s V has the L2 error 1.28e-3 (fit) and 1.29e-3 (transported V) at
   t = 0, against 3.54e-3 for the parallel surface alone and 1.21e-3 per cell: the Delta_s V term is exactly
   what makes the parallel surface first order on a quadric. After transport the same arms have 1.60e-2 to
   1.65e-2 at 2 ms against 1.13e-2 for the parallel surface alone. Every arm that uses the structure of psi
   away from its zero set, by any estimate, is less accurate after transport than the arm that ignores it.
   Report: `docs/sl-amr/sl-amr-technical-report/data/figures/lsf_hybrid_static_power_report.txt`.
28. **Curvature from the zero set only: static test, PRE-REGISTERED** (2026-12-17, script
   `workflow/scripts/zero_set_fit_test.py`, read-out in its header). Per support cell: the zero crossings of
   psi on the segments between face neighbours in the 5 x 5 x 5 block (quadratic root through three collinear
   cell values), a weighted paraboloid fitted to the crossings within 2.5 h of the foot point in the frame of
   the fit normal, and the mean curvature of the paraboloid there. No Hessian of psi and no structure away
   from the zero set enter. Z0: L2 at t = 0 below 1e-2. Z1 SUPPORTED if the L2 at 2 and 3 ms is below the
   parallel surface's (1.13e-2, 1.34e-2) and the power error stays within 2.5 %; FALSIFIED if the L2 at 2 and
   3 ms is at or above the per-cell delivery's (1.73e-2, 2.42e-2).
   RESULT (MEASURED 2026-12-17, FE host, report
   `docs/sl-amr/sl-amr-technical-report/data/figures/zero_set_fit_static_power_report.txt`; static ladder by
   `workflow/scripts/zero_set_fit_static_gates.sh`). No cell had fewer than 10 crossings.
   - Power error in % of the initial power at 0, 0.5, 1, 2, 3 ms: +0.94, +0.94, +0.61, +0.00, -0.98. The only
     arm within 1 % at every state (per cell -0.24 to -9.43, parallel surface +0.12 to +2.49).
   - Relative L2 at the same states: 7.75e-3, 8.25e-3, 9.14e-3, 1.15e-2, 1.27e-2 (per cell 1.21e-3 to 2.42e-2,
     parallel surface 3.54e-3 to 1.34e-2). The error grows 1.6 times from 0 to 3 ms (per cell 20 times,
     parallel surface 3.8 times).
   - Z0 PASSES (7.75e-3 below 1e-2). Z1: NOT supported as written by 2 %: the L2 at 2 ms is 1.15e-2 against
     1.13e-2 for the parallel surface (at 3 ms 1.27e-2 against 1.34e-2); the power criterion holds. Not falsified.
   - The angular bins show a uniform bias of +12 to +17 1/m (0.7 % of kappa) at every angle and time. The
     projection removes a uniform curvature error (a property of the balanced force, written before this
     run). POST HOC, the relative L2 about the force-weighted mean, all arms, at 0, 0.5, 1, 2, 3 ms:
     per cell 1.11e-3, 8.91e-3, 1.17e-2, 1.72e-2, 2.37e-2; parallel surface 3.51e-3, 9.88e-3, 1.22e-2, 1.13e-2,
     1.32e-2; general map with the fit 2.14e-3 ... 2.30e-2; zero-set fit 1.61e-3, 3.51e-3, 5.29e-3, 9.00e-3,
     1.05e-2. After transport the zero-set fit is the most accurate arm at every state (2.8 times below the
     parallel surface at 0.5 ms, 2.3 times below the per-cell delivery at 3 ms).
   - Static order (exact face curvature, unit box): sphere L2 6.57e-2, 2.49e-2, 9.47e-3, 3.68e-3 at N = 32, 50,
     80, 128 (orders 2.17, 2.06, 2.01; per cell and parallel surface exact, 1e-11); ellipsoid 1.68e-1, 6.27e-2,
     2.38e-2, 9.43e-3 (orders 2.21, 2.06, 1.97; per cell 1.34e-2 ... 6.82e-4, orders 2.1 to 2.4; parallel surface
     5.50e-2 ... 1.42e-2, orders 0.86 to 1.07). Second order with a large constant: 14 times the per-cell error
     on the static ellipsoid at N = 80. Most of it is the uniform bias (about the mean 1.33e-2).
   - Assessment: the curvature of the zero set alone is robust to what the transport does to psi away from
     the zero set, and it keeps the capillary power. Its static constant is large, because a paraboloid over
     a disc of radius 2.5 h does not represent a curved quadric. Caution: the reference curvature is also built
     from the zero crossings (linear, global fit). It is the right target, because the force needs the
     curvature of the zero set that also defines alpha, but the agreement of two zero-set constructions is not
     independent evidence of a smaller force error. Only a coupled screen measures that.
29. **Zero-set curvature from an implicit quadric fitted to the crossings: PRE-REGISTERED** (2026-12-17,
   `zero_set_fit_test.py --model quadric`, read-out in its header). The same crossings as item 28; an
   implicit quadric (10 coefficients, algebraic fit) instead of the paraboloid in the normal frame. Exact for
   a quadratic psi. ZQ0: static ladders below 1e-6, droplet at t = 0 equal to per cell within 5 %. ZQ1: after
   transport the L2 about the mean at most 1.2 times the paraboloid's and the power within 2.5 %;
   FALSIFIED at or above the per-cell delivery at 2 and 3 ms.
   RESULT (MEASURED 2026-12-17, FE host, report
   `docs/sl-amr/sl-amr-technical-report/data/figures/zero_set_quadric_static_power_report.txt`).
   - ZQ0: static sphere 2.8e-12 to 6.3e-12 at N = 32 to 128 (exact); droplet at t = 0 1.20e-3 against 1.21e-3 per
     cell (within 1 %). Static ellipsoid 1.70e-2, 6.72e-3, 2.35e-3, 9.07e-4: NOT below 1e-6 as written. I was wrong
     in the threshold: every cell is exact at its foot point, but the face value is the mean of two cells and
     carries the same second-order face error as the per-cell delivery (1.34e-2 ... 6.82e-4). Equal to it within
     1.3 times.
   - ZQ1 FALSIFIED. L2 about the mean at 0.5, 1, 2 ms: 9.84e-3, 1.73e-2, 2.82e-2, at or above the per-cell delivery
     (8.91e-3, 1.17e-2, 1.72e-2). At 3 ms the algebraic quadric degenerates in some cells: L2 9.8, power error
     -1045 %. The free quadric (10 coefficients) brings the noise back; the paraboloid in the normal frame
     (6 coefficients, a graph over the tangent plane) does not.
30. **The geometry fit `cubicLatticeZeroSetParaboloid`: built, gates and screens PRE-REGISTERED** (2026-12-17,
   supervisor: "yes, build the zero-set paraboloid class and run the gates"). The curvature at the foot point
   from a paraboloid fitted to the zero crossings of psi (item 28), as a geometry-fit class derived from
   `cubicLatticeFootCentred`, which already exchanges the 27 data and the lattice of every cell over the compact
   stencil. The values of c, its 26 neighbours and theirs are placed on the 5 x 5 x 5 lattice of c in the lattice
   coordinates of c (with the sender's lattice), so the block does not depend on the stencil order or on the
   decomposition. `cubicLatticeFootCentred`'s members became protected (access only). Gates G0, G3, G1 and
   screens P1 to P3 pre-registered in the headers of `config/slAmr/qvGateZs*.yaml` and
   `config/slAmr/qvDrop{Osc,Stat,Trans}N80ZsP.yaml`.
   GATES (MEASURED 2026-12-17, FE host, tree `leia-amr-zs` at 1bc93844; RESULT blocks in `qvGateZs*.yaml`):
   - G0 PASSES: every CSV of the short oscillating and translating configs equal to the pre-change runs at
     tolerance 0.
   - G3 PASSES: the curvature columns identical between serial and 4 ranks, l2|U'| within 5.7e-9 and the m2
     coefficient within 1.4e-10 relative; every evaluation from the zero-set paraboloid on both decompositions.
     The columns that differ differ as much in the base delivery's own control.
   - G1 FAILS AS WRITTEN on power by 0.02 and 0.12 %-points (0.32 and 0.42 against the threshold 0.3 at 1 and
     3 ms); the L2 about the mean equals the Python arm within 2 % at every state. The class reproduces the
     accuracy of the arm; it keeps the power closer to zero at 3 ms (-0.56 against -0.98 %).
   Screens `qvDrop{Osc,Stat,Trans}N80ZsP` started 2026-12-17 (read-outs P1 to P3 in the headers).
   SCREENS STOPPED (MEASURED 2026-12-17, 08:40 UTC, my own runs, stopped by their session ids): all three are
   destroyed by 5.6 to 7 ms. Stationary: l2|U'| 2.1e-3 at step 200, 0.23 m/s at step 1000, kErrL2ForceFaces/kappa
   5.0, the sphere deformed (m2 -6.2e-5, as large as the oscillating drop's initial amplitude 7.4e-5).
   Oscillating and translating: the same growth (0.23 and 0.15 m/s, curvature errors 6.2 and 4.0). P1 to P3 FAIL.
   The class is not a delivery for the coupled solver. The three runs were stopped to free the cores for the
   resolution ladder (item 31); nothing more could be read from them.
31. **The oscillating droplet at higher resolution: PRE-REGISTERED** (2026-12-17, supervisor: "We should test also
   higher resolutions"). Per cell at N_f = 136 and 176 (R/h = 22.7 and 29.3), the parallel surface at N_f = 136, and
   the control re-run of N_f = 60 in the same tree; the parallel surface at N_f = 176 added the same day (supervisor). Read-out L1 to L3 in the headers of
   `config/slAmr/qvDropOscAmrN{136,176}.yaml`. The plot of the existing ladder against Lamb's solution:
   `docs/sl-amr/sl-amr-technical-report/data/figures/osc_ladder_vs_lamb.png` (script
   `workflow/scripts/plot_osc_ladder_vs_lamb.py`, data `docs/sl-amr/sl-amr-technical-report/data/tables/osc_ladder_histories.csv`).
   MEASURED from it: the per-cell delivery loses 22.5, 21.8, 20.4 % of the amplitude in the first half period at
   N_f = 60, 80, 104 (Lamb 2 %, parallel surface about 5 %, of which 3 to 5 % is the prolate/oblate asymmetry of the
   mode-2 measure at 10 % amplitude) and then decays at 41, 24, 21 1/s (Lamb 5.0).
   MEASURED 2026-12-17: the control re-run of N_f = 60 in the tree leia-amr-zs equals the earlier run in every
   common column of the three metrics CSVs at tolerance 0 over 2302 steps (the new run adds the eight energy columns).
   Momentum convection stays `Gauss upwind` (supervisor 2026-12-17). Its share of the damping is item 13: about
   1 to 1.6 1/s at N_f = 80.
   RESULT N_f = 136 (MEASURED 2026-12-17, the FE host, tree leia-amr-zs, both runs COMPLETED to 25 ms; script
   `workflow/scripts/osc_ladder_vector.py` = `make_gate_summary.case_vector` with the 3D gate's oscillating arm; histories in
   `osc_ladder_histories.csv`, figure updated). Per cell at N_f = 60, 80, 104, 136: damping 44.2, 26.9, 20.0,
   17.6 1/s; excess over Lamb 39.2, 21.9, 15.0, 12.6 with observed orders 2.02, 1.45, 0.64; first-half-period loss
   22.5, 21.8, 20.4, 18.2 %; period error -3.7, -5.3, -5.9, -6.3 %; volume error 2.39e-3, 2.45e-3, 2.14e-3,
   1.66e-3 (orders -0.09, 0.52, 0.94). Parallel surface at the same rungs: damping 4.27, 2.70, 3.06, 3.94 1/s
   (difference to Lamb -0.73, -2.30, -1.94, -1.06, not monotone); first-half-period loss 1.5, 4.8, 5.7, 7.0 %;
   period error -1.3, -2.1, -2.5, -3.0 %; volume error 4.66e-3, 3.56e-3, 2.83e-3, 1.88e-3 (orders 0.94, 0.87, 1.53).
   L1 (decided at N_f = 176, interim): 17.6 1/s at N_f = 136 lies above all three predictions (15.2 for Lamb at
   order 1.45, 13.8 at order 2, 16.7 for the free-fit limit). The order of the excess falls at every rung, and
   the free-limit fit of the three finest rungs moves from 14.1 1/s (60, 80, 104) to 16.5 1/s (80, 104, 136,
   fitted order 4.2; it predicts 16.9 at N_f = 176). DERIVED from these four rungs: the data support a limit of
   the per-cell delivery above Lamb, at about 3 times Lamb's rate; HYPOTHESIS until N_f = 176 lands. L2 (interim):
   18.2 % at N_f = 136, above the 15 % threshold; the order of (loss - 2 %) rises 0.12, 0.28, 0.47. L3: the period
   moves away from Lamb in both arms with refinement; the per-cell period stays 2.4 to 3.4 % below the parallel
   surface's at every rung, so this part of its period error does not fall with h. HYPOTHESIS: the period limit of
   this set-up is not Lamb's linear value (10 % amplitude, 6 mm box), so the period is compared between arms.
   RESULT N_f = 176, per cell (MEASURED 2026-12-17, tree leia-amr-zs, COMPLETED 11564 steps to 25 ms): damping
   14.83 1/s, excess over Lamb 9.83 1/s; the observed orders of the excess over the five rungs are 2.02, 1.45,
   0.64, 0.98. L1 as pre-registered: 14.83 lies above 14.5, so the reading is "supports a limit above Lamb", by a
   margin of 0.3 1/s; the predictions were 12.0 (Lamb at order 1.45), 10.2 (order 2) and 15.3 (free-fit limit).
   I was wrong that the data pointed to a limit near 16.5 1/s, about 3 times Lamb: the interim fit predicted 16.9
   at N_f = 176 and the measurement is 14.83. The fall from 136 to 176 (2.81 1/s) is larger than the fall from
   104 to 136 (2.35 1/s) at nearly the same h ratio, so the three finest rungs do not form a converging sequence
   and no limit can be extrapolated from them. DERIVED: the ladder is not in the asymptotic range at R/h = 29; the
   pre-registered reading holds by its rule, but the limit is undecided. L2: the first-half-period loss is 16.4 %,
   above 15 %, so L2 is not falsified; the order of (loss - 2 %) is 0.46 (before 0.12, 0.28, 0.47). L3: period
   error -5.8 % (-6.3 % at 136), volume error 1.29e-3 (order 0.98). The parallel surface at N_f = 176 is running
   (13 ms of 25 at 20:30 UTC). `workflow/scripts/osc_ladder_vector.py` has the N_f = 176 rungs; the histories CSV
   and the figure `osc_ladder_vs_lamb.png` include N_f = 176.
   RESULT N_f = 176, parallel surface (MEASURED 2026-12-18, COMPLETED): 3.91 1/s, period -2.50 %, volume error
   1.34e-3, first-half-period loss 7.0 %. The parallel-surface ladder 4.27, 2.70, 3.06, 3.94, 3.91 1/s levels off about
   1.1 1/s BELOW Lamb (differences -0.73, -2.30, -1.94, -1.06, -1.09); with the energy gain at half amplitude (item 35,
   A2) this is a linear anti-damping defect of the parallel surface on the quadratic level set, not a converging rate.
   RESULT N_f = 224, per cell (MEASURED 2026-12-19 read-out, FE host, tree leia-amr-zs, COMPLETED 16604 steps to
   25 ms on 2026-12-18 20:02 UTC; screen_vector_eval.py): damping 11.92 1/s, excess over Lamb 6.92 1/s, period
   -4.79 % against Lamb, volume error 9.8e-4, |grad psi| band error 0.103. The per-cell ladder N_f = 60, 80, 104, 136,
   176, 224 is 44.2, 26.9, 20.0, 17.6, 14.83, 11.92 1/s; the observed order of the excess between 176 and 224 is 1.45.
   The excess still falls, at about first order.
32. **The Hessian interpolated at the foot point: PRE-REGISTERED** (2026-12-17, supervisor: "Do the C++
   implementation change and test that", on the theory note "Interpolate the Hessian at the interface",
   `C:\workspace\SLLS-Curvature\slls-curvature.tex`). New geometry fit `cubicLatticeHessianTrilinear`: the
   per-cell foot-point curvature with the trilinear interpolation of the fitted centre Hessians of the eight lattice
   centres around the foot point, and the gradient of the cell's own fit. The reference calculation of the note
   reproduces (curvature error 7.98e-3 without and 2.27e-4 with the interpolation at h = 1/64, orders 1.03 and
   2.00). The route is close to `cubicLatticeHessianFoot` (negative log 2026-12-15: second order on the static
   gates, energy GAIN on the oscillating droplet); the new reasons to re-open are the convex weights and the
   unchanged gradient. Read-out H0 to H3 in the headers of `config/slAmr/qv*HT.yaml` and `qvGateHt*.yaml`.
   MEASURED 2026-12-17 (FE host, tree leia-amr-ht at 9042a03d): H0 PASS (bit-identical when not selected). H1 PASS:
   relative L2 at N = 128 of the signed-distance sphere 4.73e-4 (order 1.88; base 3.03e-2, HessianFoot 1.36e-3) and
   of the signed-distance ellipsoid 2.53e-3 (order 1.98; base 4.89e-2, HessianFoot 5.11e-3); the quadratic
   ellipsoid equals the base. H2 PASS: serial against 4 ranks within 8.2e-9 on the gated columns. In the 4-rank
   gate, 22 % of the evaluations have an extrapolating direction (foot point more than h from the centre in one
   direction). The first static launch stopped at the lookup of phi (inflowOnly in a test without flux; folders
   `*_VOID_launchFailureNoPhi_2026-12-17`); the static configs use include, as the base and HessianFoot rows.
   RESULT H3 (MEASURED 2026-12-17, the FE host, tree leia-amr-ht at 9042a03d): all three screens FAIL; the class
   is FALSIFIED as a fix. Stationary: the maximum velocity grows exponentially from the first millisecond, by a
   factor of about 4.4 per ms (rate about 1.5e3 1/s): 1.9e-7, 8.4e-6, 2.9e-3 and 8.2e-2 m/s at 1, 5, 9 and 11 ms,
   against 2.1e-8 m/s in qvDropStatN80Cell at 11 ms; no mesh adaptation at the onset; stopped by me at 18.5 ms
   (maximum velocity 34 to 86 m/s), the verdict was decided (l2|U'| 4e-4 m/s at 11 ms against the threshold 1e-5
   at T). Oscillating (16 ranks): the history follows the per-cell arm until 5.1 ms (one kinetic-energy peak,
   3.43e-9 J at 2.1 ms); at step 730 (5.16 ms) the maximum velocity jumps from 9.0e-2 to 1.3e-1 m/s, one step
   after kErrL2ForceFaces jumps from 154 to 174; DIVERGED at step 1567 (11.05 ms, sigFpe). Translating: maximum
   velocity above 0.1 m/s at 5.71 ms, above 1 m/s at 7.75 ms, DIVERGED at step 2312 (16.25 ms); the per-cell arm
   completes 20 ms at 5.1e-2 m/s. The prediction (energy gain as cubicLatticeHessianFoot) HELD, in a stronger
   form: a growing mode at rest. About 22 % of the evaluations extrapolate throughout (1504 of 6976 at 5.1 ms).
   The HC screens (item 33) decide between the extrapolating weights and the interpolated Hessian as the cause.
33. **The convex variant of the Hessian interpolation: PRE-REGISTERED** (2026-12-17, supervisor: "yes, build the
   convex variant now in a new tree"). DERIVED: the extrapolating evaluations of item 32 belong to the full or empty
   support cells, whose centres lie up to 1.53 h from the interface (lattice sphere at R/h = 13.3: 30 % of them,
   none of the 2776 cut cells, 17 % of all support cells). New geometry fit `cubicLatticeHessianConvex`: the
   interpolation runs on the box corner k closest to c, a stencil entry of c whose 27 entries hold every corner, so
   the weights are convex at every foot point; a remote k gets a query and returns the Hessian (two exchanges per
   update). Read-out C0 to C3 in the headers of `config/slAmr/qv*HC.yaml` and `qvGateHc*.yaml`.
   RESULT C0 to C2 (MEASURED 2026-12-17, the FE host, tree leia-amr-hc at a8eebfd1, script
   `workflow/scripts/hessian_convex_gates.sh`). C0 PASS: qvGateHcInert{Osc,Trans} equal qvGateZsInert in every
   column of the four CSV files at tolerance 0. C1 PASS: the signed-distance sphere L2 6.80e-3, 2.95e-3, 1.16e-3,
   4.84e-4 at N = 32, 50, 80, 128 (order 1.87 between the two finest rungs, the parent 4.73e-4); the signed-distance
   ellipsoid 8.84e-2, 1.62e-2, 6.36e-3, 2.50e-3 (order 1.99, the parent 2.53e-3); the quadratic ellipsoid equal to
   the parent and the base in L1 and L2 at all four rungs. C2: serial against 4 and 8 ranks (scotch) within
   6.9e-10 relative in the four columns at every one of 46 steps, and the convex cache gives 2480 of 2480
   evaluations. But both parallel runs show 0 remote evaluating cells in every update, so C2 does NOT test the
   exchange. DERIVED: scotch cuts the centred droplet into near-octants whose seams pass through the droplet
   centre; next to such a seam the foot-point direction is radial and lies in the seam plane, so the corner cell
   k never crosses it. PRE-REGISTERED C2b (2026-12-17, before the run, header of
   `workflow/scripts/hessian_convex_remote_gate.sh`): the serial gate case on 5 ranks with method simple,
   n (5 1 1), seams at x = 1.2, 2.4, 3.6 and 4.8 mm, so the droplet is cut 0.6 mm from its centre and ranks 0 and
   4 hold no interface cell; PASS needs remote cells > 0 in every update after the first, the four columns within
   1e-7 of the serial run at every step, all 46 steps, and at least 99 % from the convex cache. The HC droplet
   screens start after C2b passes.
   RESULT C2b (MEASURED 2026-12-17): 46 steps, the four columns within 7.7e-9 of serial, 100 % from the cache,
   ranks 0 and 4 without interface cells, but again 0 remote cells in all 138 updates: FAIL on the read-out that
   matters. I was wrong that the seams through the centre were the only reason. A remote corner cell needs a
   seam within about one cell of the interface where the interface normal is nearly normal to the seam, because
   the foot-point distance of the evaluating cells stays below about 1.5 h. The droplet is a prolate spheroid
   (poles at x = 1.9 and 4.1 mm), and the 2.4 and 3.6 mm seams cross it at n_x = 0.5 to 0.6. PRE-REGISTERED C2c
   (header of the same script, NX = 6): seams at x = 1 to 5 mm, the seams at 2 and 4 mm 0.8 h inside the poles,
   ranks 0 and 5 without interface cells, the same five criteria. The HC screens start after C2c passes.
   RESULT C2c (MEASURED 2026-12-17): PASS. 46 steps on 6 ranks, 48 to 80 remote evaluating cells in every one of
   138 updates, three columns equal to serial and l2MagUPrime within 8.7e-9, 100 % from the cache, ranks 0 and 5
   without interface cells. The exchange gives the serial result. The HC screens started at 15:01 UTC (translating
   and oscillating) and 15:06 UTC (stationary, after the HT stationary screen was stopped, item 32).
   RESULT C3, part 1 (MEASURED 2026-12-17, tree leia-amr-hc at a8eebfd1): the convex variant does NOT remove the
   growth. Oscillating (16 ranks, 81 remote evaluating cells in the last update): maximum velocity above 0.1 m/s at
   5.64 ms (HT 5.16 ms), 3.3 m/s at 7.5 ms, DIVERGED at step 1435 (10.0 ms); the kinetic-energy peaks are 3.50e-9 J
   at 2.0 ms and 4.46e-9 J at 6.0 ms, so they grow: FALSIFIED as a fix. Stationary: flat at 5 to 9e-8 m/s until
   5 ms, then exponential growth by a factor of about 1.8 per ms (rate about 580 1/s; HT 4.6 per ms, 1.5e3 1/s):
   1.35e-7, 2.38e-7, 4.32e-7, 5.77e-7 m/s at 6, 7, 8, 8.5 ms; kErrL2ForceFaces 4.2e-5 at 0.5 ms, 5.6e-4 at 8.5 ms.
   Translating: no growth at 3.7 ms (HT grew from 5.4 ms); still running. Read-out of the header: the parent and
   this class both gain energy, so the interpolated Hessian itself carries the growing mode; the extrapolating
   weights make it about 2.6 times faster and start it earlier. The stationary and translating screens continue
   to T.
   RESULT C3, part 2 (MEASURED 2026-12-17): both screens COMPLETED, both FAIL. Stationary (T = 25 ms): the growth
   holds at a factor of 1.8 per ms from 6 to 23 ms (maximum velocity 1.35e-7 m/s at 6 ms, 5.8e-4 at 20 ms, 2.3e-2
   at 25 ms); l2|U'|(T) 2.29e-4 m/s against the threshold 1e-5 and 6.47e-9 per cell; l2|U'|(T)/l2|U'|(T/2) 2157
   against 2.01 per cell; kErrL2ForceFaces/kappa at T 5.5e-3 against 6.9e-8; pressure-jump error 2.2e-4 against
   6.3e-5; shape error 5.70e-4 against 5.43e-4; volume error 7.6e-7 against 1.9e-10. Translating (T = 20 ms):
   kErrL2ForceFaces/kappa at T 8.55e-3 against 1.14e-3 per cell (7.5 times higher; a fall of 2 times was needed);
   l2|U'| 4.52e-4 against 1.23e-4; shape error 7.58e-4 against 5.48e-4 (38 % higher; within 10 % was needed);
   volume error 9.1e-6 against 7.4e-5; the force-face curvature error rises after 14 ms (2.1 to 8.3), the start of
   the same growth.
34. **Linear response of the curvature deliveries: PRE-REGISTERED** (2026-12-17, supervisor: "do both, start
   N_f = 224 and the linear-response derivation ... investigate this until the morning and try to solve it").
   Script `workflow/scripts/curvature_linear_response.py` (laptop, numpy, no solver): the production 27-point fit,
   foot point and deliveries (per cell, parallel surface, HT, HC) on a frozen quadratic sphere, linearized about a
   prescribed displacement xi_r of mode l; the read-out is the stiffness ratio S of the delivered face curvature
   against the exact (l-1)(l+2)/R^2 response, with the CSF face weight. HYPOTHESIS H-kink: the two phases strain
   the band differently (inside -(l-1)/R, outside +(l+2)/R times the displacement), the level set gets a kink of
   d|grad psi|/dn at the interface, and the per-cell delivery turns it into a curvature error that does not fall
   with h while h exceeds the viscous layer (0.051 mm on the water side). Read-out K1 to K4 in the script header.
   The sixth rung `qvDropOscAmrN224` (per cell, 24 ranks, FE host, started 21:35 UTC, about 20 h) runs; its
   read-out L1 to L3 is in its config header.
   RESULT (MEASURED 2026-12-17, laptop, table `docs/sl-amr/sl-amr-technical-report/data/tables/
   curvature_linear_response_l2.csv`, R/h = 10 to 37.3, mode l = 2). Every delivery reproduces the quadratic sphere to
   1e-14 (the base state is exact). K1 PASSES: on the smooth field |S - 1| falls at about second order for every
   delivery (per cell 1.7e-3 at R/h = 10, 1.0e-4 at 37.3; the parallel surface carries an O(h) rest of 5.3e-2 to
   1.4e-2 against 2.5e-3 to 1.8e-4 per cell). K2 FALSIFIED: on the kinked field every delivery has a large error that
   GROWS with R/h (per cell S = 1.07, 1.23, 1.40, 1.60, 1.83, 2.10; the rest 0.65 to 2.2 of the signal), and
   S_cell - S_ps is -0.08 to -0.03, the opposite sign to the prediction: the kink acts on every delivery in the same
   way and does not explain the per-cell over-damping or its period gap. K3 FALSIFIED: with the kink spread over the
   water-side layer the per-cell |S - 1| is 0.11, 0.24, 0.31, 0.32, 0.29, 0.24; it does not halve from R/h = 13.3
   to 29.3. K4: the gauge mode (zero set fixed) gives a rest of 5.3e-2 to 1.4e-2 per cell and parallel surface
   (order 1) and 6.6e-3 to 4.9e-4 for HT and HC (order 2): the two unstable classes are the LEAST sensitive to a
   change of psi away from the zero set, so this sensitivity is not the stability criterion either.
   Assessment: about the sphere, the per-cell delivery is the most accurate of the four on every linear field, and the
   parallel surface is the noisiest; the dynamic difference (per cell over-damps, the parallel surface does not) is
   not a linear property about the sphere. HYPOTHESIS for item 35: the over-damping comes from the non-spherical base
   state (the drop starts as a 10 % quadratic ellipsoid), so its excess rate scales with the amplitude.
35. **The amplitude discriminator: PRE-REGISTERED** (2026-12-17; configs `config/slAmr/qvDropOscN80{Cell,QuadPS}HalfAmp.yaml`,
   `qvDropOscN80CellQuarterAmp.yaml`, read-out A1 and A2 in their headers): the N_f = 80 per-cell arm at a0 = 5 % and
   2.5 % and the parallel surface at 5 %, at the same volume; only the semi-axes differ from qvDropOscN80{Cell,QuadPS}.
   FE host, tree leia-amr-zs: per cell 5 % on 16 ranks (cores 80-95), 2.5 % on 8 ranks (cores 0-3, 20-23), the
   parallel surface 5 % on cores 4-19 after the N_f = 176 parallel-surface run.
   RESULT A1, part 1 (MEASURED 2026-12-17, tree leia-amr-zs, COMPLETED 3544 steps): per cell at a0 = 5 %: damping
   32.1 1/s (excess 27.1 1/s), period -4.97 %, volume error 7.2e-4, kinetic-energy peaks fall monotonically; at 10 %
   26.9 1/s (excess 21.9), -5.35 %, 2.45e-3. rho = 1.24, above 0.75: the excess damping does NOT fall with the
   amplitude, the mechanism is linear. I was wrong in the prediction (rho about 0.5): the over-damping is not a coupling
   of the non-spherical base state. A linear mechanism agrees with the jump of item 36, which grows with the
   displacement. rho above 1 suggests a further part that does not scale with the amplitude (HYPOTHESIS; the 2.5 % arm
   tests it). A2, per cell: the period error does not fall to a quarter (-5.35 to -4.97 %); the parallel-surface arm
   at 5 % is queued.
   POST HOC (2026-12-17, outside the pre-registered K1 to K4): with the jump spread over 0.1 R and 0.2 R the per-cell
   delivery has 1.6 to 3.6 times the grid-scale rest of the parallel surface (0.1 R: 0.25/0.16, 0.20/0.08, 0.14/0.04 at
   R/h = 13.3, 22.7, 37.3; per cell order about 0.6, parallel surface about 1.4); S is within 7 % of 1 for both.
36. **The jump of |grad psi| across the interface: MEASURED, and the extension intervention PRE-REGISTERED** (2026-12-17).
   DERIVED: the mode-l potential flows have the normal strain -(l-1)/R (inside) and +(l+2)/R (outside) times the normal
   velocity at the interface, and D ln|grad psi|/Dt = -n.grad(u).n, so the transported level set gets a jump of
   ln|grad psi| across the zero set of (2l+1)(eta(t) - eta(0))/R. Script `workflow/scripts/gradient_jump_test.py`
   (pre-registered in its header: the P2 part follows 5 dm2/R within a factor 2), output
   `docs/sl-amr/sl-amr-technical-report/data/tables/gradient_jump_fields.txt`. RESULT (MEASURED on
   qvDropOscN80{Cell,QuadPS}Fields, uniform N = 80): the jump exists. Per cell, J_P2 = -0.055, -0.197, -0.335 at 1, 2,
   3 ms against -0.093, -0.318, -0.549 predicted (ratio 0.59 to 0.65); the water side follows its prediction within 7 to
   16 %, the air side reaches about half (the air Stokes layer of 0.2 mm overlaps the 1.5 to 4 h of the fit). By 3 ms
   |grad psi| differs by 40 % across the zero set. The parallel-surface arm has the smaller jump (ratio 0.44 to 0.50,
   air side 0.3 of its prediction). PASSES as pre-registered. Assessment (HYPOTHESIS): every curvature delivery reads a
   quadric fitted across this jump; the per-cell delivery turns it into more grid-scale noise (item 34, post hoc), and
   the noise drives the band vorticity that strains the air side further.
   PRE-REGISTERED intervention (configs `config/slAmr/qvDropOscN80{Cell,QuadPS}FieldsExt.yaml`, read-out E1 to E3 in the
   headers): the trace with the closest-point extension (n.grad(Uext) = 0 in the band), so no jump can form; control
   qvDropOscN80CellFields re-run in the same tree (leia-amr-zs).
   Third arm added before any run: the steadyUpwind extension (`qvDropOscN80CellFieldsExtSU`), decomposition-consistent
   by construction. FAILED ROUTE (2026-12-17, laptop, `curvature_linear_response.py --kinds jump`, JTERMS): a jump-aware
   per-cell fit (the quadric of the cell's own side plus terms H(d)(b0 d + b1 (t1.xi) d + b2 (t2.xi) d + c d^2) beyond the
   cell's own plane) keeps the quadric exact (4e-12) but does not reduce the error at R/h = 13.3: all four terms give
   S = 0.44 and rest 1.14 on the sharp jump (per cell 1.23, 0.83), the slope term alone S = 0.62, 0.84, 0.89 and rest
   0.61, 0.23, 0.10 on the sharp, 0.1 R and 0.2 R jumps (per cell 1.23/0.83, 1.07/0.25, 0.98/0.09). A sharp kink on the
   cell's plane does not represent a jump that is smoothed over cells and varies along the interface.
   RESULT, closestPoint arm (MEASURED 2026-12-17, tree leia-amr-zs, COMPLETED 425 steps): E1 FAILS. |J_P2| at 2 ms is
   0.109 with the opposite sign (control 0.197); the extension does not remove the jump. The coupled loop with this
   trace is destabilized at the interface: the largest velocity grows from 0.31 m/s at 0.5 ms to 3.4 and 5.9 m/s at 1
   and 2 ms, in cells at psi/h = 0.5 to 2.4 on the air side next to the zero set (per cell without extension 0.05 m/s);
   S = 0.68, 0.80, 3.41 at 0.5, 1, 2 ms (the force injects energy); volume change -0.63 % at 3 ms (control +0.08 %).
   The arm is not a valid instrument and gives no verdict on the mechanism; the parallel-surface arm with closestPoint
   was therefore not run (the chain was stopped by me after the control). The steadyUpwind arm decides E1 and E2.
37. **Screens with the steadyUpwind extension in the trace: PRE-REGISTERED, conditional** (2026-12-17; configs
   `config/slAmr/qvDrop{Osc,Stat,Trans}N80CellExtSU.yaml`, read-out in their headers). They start only if the
   intervention arm qvDropOscN80CellFieldsExtSU supports E2 of item 36.
   NOT RUN: the steadyUpwind arm did 13 steps in 54 min (about 110 s of CPU per step against about 1 s without the
   extension; the Uext solve itself takes 34 iterations), so it could not give E1 and E2 in the night; I stopped it.
   The conditional screens do not start. FAILED ROUTE (laptop, `curvature_linear_response.py --kinds os`): an own-side
   weighted per-cell fit (weights 1/|xi|^2 times 0.05 + 0.95 (1 + tanh(s_c d_j/0.5))/2) keeps the quadric exact but
   raises the rest on the smoothed jump (0.1 R: 0.31 against 0.25 at R/h = 13.3; sharp: S = 1.60 against 1.23); a
   one-sided quadric extrapolated to the foot point amplifies the jump.
   RESULT A1, part 2 (MEASURED, quarter amplitude, COMPLETED): per cell at a0 = 2.5 %: 36.0 1/s (excess 31.0), period
   -3.62 %, kinetic-energy peaks fall monotonically. The excess is 21.9, 27.1, 31.0 1/s at a0 = 10, 5, 2.5 % (rho 1.00,
   1.24, 1.41): the over-damping is a LINEAR defect whose small-amplitude limit is about 35 1/s at N_f = 80; a larger
   amplitude saturates it. The per-cell period error falls with the amplitude (-5.35, -4.97, -3.62 %) but not as a0^2.
38. **The signed-distance level set with the parallel surface: ladder PRE-REGISTERED** (2026-12-18; configs
   `config/slAmr/qvDropOscAmrN{60,104,136}SDPS.yaml`, read-out S1 and S2 in their headers; N_f = 80 is qvDropOscN80SD,
   5.6 1/s). FE host, tree leia-amr-zs: N_f = 60 and 104 on cores 80-95, N_f = 136 on cores 4-19 after the N_f = 176
   parallel-surface run; the parallel-surface half-amplitude arm of item 35 moves to cores 0-3, 20-23 (8 ranks).
   INCIDENT (2026-12-18, 01:05 UTC): the N_f = 60 rung did 33 steps in its first hour. Cause: when I stopped the
   extension chain at 23:05 (item 36), its next study (the parallel surface with closestPoint) was still meshing; the
   snakemake inside the image survived the session kill and started the 16-rank solver as an orphan on cores 80-95,
   where it ran for 2 h. Stopped by its mpirun id; the study is `qvDropOscN80QuadPSFieldsExt_STOPPED_orphan_2026-12-18`
   (not read), the steadyUpwind arm `qvDropOscN80CellFieldsExtSU_STOPPED_tooSlow_2026-12-18`. Shared cores change the
   speed, not the result, of the N_f = 60 rung. Rule in `decisions/process-operating-rules`.
   THE h_nn CHANNEL (DERIVED and checked, 2026-12-18, `workflow/scripts/curvature_hnn_channel.py`): to first order in
   the offset d, the per-cell foot-point curvature is kappa_level(x_c) (1 + d h_nn/|g|) plus tilt terms, and the
   parallel surface is kappa_level(x_c) + d |A|^2 + O(d^2); h_nn = n.H.n of the cell's fit enters the parallel surface
   only through d at second order. In the linear-response model the cell-level difference per cell minus parallel
   surface correlates with kappa0 d delta(h_nn)/|g| at 0.984 to 1.000 (smoothed jumps 0.1 R and 0.2 R and the smooth
   field, R/h = 13.3 and 22.7; slope 0.71 to 0.87 on the jumps, 1.49 on the smooth field). Consequence: the term that
   makes the per-cell delivery exact for a quadratic psi (h_nn/|g| = 1/r on the quadratic sphere) is the term through
   which the jump of |grad psi| across the zero set enters, because h_nn comes from a quadric fitted across that jump.
   With a local fit the two cannot be separated; the parallel surface gives up the first and is robust to the second.
   RESULT A2 (MEASURED 2026-12-18, parallel surface at a0 = 5 %, 8 ranks, COMPLETED): damping -2.05 1/s, the kinetic-
   energy peaks RISE (9.2e-10 to 1.05e-9 J): the quadratic level set with the parallel surface GAINS energy at half
   amplitude (2.70 1/s at 10 %). Its excess over Lamb is -2.3 and -7.05 1/s at 10 and 5 %, the mirror of the per-cell
   +21.9 and +27.1: both deliveries carry a linear defect on the quadratic level set, of opposite sign. Its period error
   falls from -2.1 to -0.62 % (about a quarter): A2 supports L3 for the parallel surface (the period error at 10 % is the
   a0^2 shift of the finite amplitude); the per-cell period error (-5.35, -4.97, -3.62 %) is a stiffness error of the
   delivery. I retract my assessment of this night (01:20 UTC, chat) that the quadratic level set with the parallel
   surface is the stronger candidate: it is not robust at small amplitude.
   RESULT S1, N_f = 60 (MEASURED): the signed-distance pair 6.94 1/s, period -1.37 %, kinetic-energy peaks falling;
   with N_f = 80 (5.6 1/s) the excess over Lamb is 1.94 and 0.62 1/s.
   PRE-REGISTERED S3 (header of `config/slAmr/qvDropOscN80SDPSHalfAmp.yaml`): the signed-distance pair at a0 = 5 %.
   RESULT S1, N_f = 104 (MEASURED 2026-12-18 03:20 UTC, 16 ranks, COMPLETED, 5253 steps): 4.93 1/s, period -2.55 %,
   kinetic-energy peaks falling, volume error 2.6e-3. The excess over Lamb is 1.94, 0.62, -0.07 1/s at N_f = 60, 80, 104:
   S1 passes on three rungs; N_f = 136 runs (4.8 ms at 03:30 UTC). The period error grows with refinement (-1.37, -2.1,
   -2.55 %); HYPOTHESIS: it converges to the finite-amplitude shift of a0 = 10 %, not to zero (see S3).
   RESULT S3 (MEASURED 2026-12-18 03:30 UTC, 8 ranks, COMPLETED, 3544 steps): 1.58 1/s, period -0.95 %, kinetic-energy
   peaks 8.92, 8.97, 8.83, 8.92, 8.80, 8.82e-10 J (1 % lower after 2.5 periods; Lamb predicts 18 % lower). S3 FAILS: the
   rate is below 2.5 1/s. The signed-distance pair is not robust at small amplitude either: it damps at 1.58 against
   5.6 1/s at 10 %, in the same direction as the quadratic level set with the parallel surface (-2.05 against 2.70).
   Every delivery measured so far has a damping rate that depends on the amplitude; a linear defect gives a rate that
   does not. The period error falls from -2.1 to -0.95 % (factor 2.2; a pure a0^2 shift gives 4).
   PRE-REGISTERED S4 (header of `config/slAmr/qvDropOscN80SDPSQuarterAmp.yaml`, 03:35 UTC): the pair at a0 = 2.5 %,
   cores 0-3, 20-23. Model A (an error of fixed absolute size) predicts -6.5 1/s.
   PRE-REGISTERED S5 (header of `config/slAmr/qvDropOscAmrN104SDPSHalfAmp.yaml`, 03:50 UTC): the pair at a0 = 5 % on
   N_f = 104, 16 ranks on cores 80-95 after the two arms of item 39. At N_f = 80 the axis moves by 1.33, 0.67, 0.33 h_f
   at a0 = 10, 5, 2.5 % (R/h = 13.3): the small amplitudes move the interface by less than one cell. S5 asks whether the
   gap between the 5 % and the 10 % rate (4.0 1/s at N_f = 80) falls under refinement (below 2.4 1/s for second order).
   RESULT S4 (MEASURED 2026-12-18 04:56 UTC, 8 ranks, COMPLETED, 3544 steps): -1.53 1/s, period -0.96 %, kinetic-
   energy peaks RISE from 2.30e-10 to 2.52e-10 J (+9 %): the signed-distance pair GAINS energy at a0 = 2.5 %. Model A
   predicted -6.5 1/s (supported within -10 to -3, falsified above 0): neither supported nor falsified; the rate falls
   by 4.0 and 3.1 1/s per halving of a0 (5.6, 1.58, -1.53 at 10, 5, 2.5 %), nearly linear in ln a0. For comparison the
   per-cell rate RISES by 5.2 and 3.9 1/s per halving (26.9, 32.1, 36.0), and the parallel surface on the quadratic
   level set falls by 4.75 (2.70, -2.05). Volume error 3.1e-4.
   PRE-REGISTERED S6 (header of `config/slAmr/qvDropOscN80SDPSQuarterAmpDtHalf.yaml`, 05:00 UTC): the a0 = 2.5 % pair
   with half the capillary time step, cores 0-3, 20-23 (about 07:50 UTC). If the temporal part is a damping that does
   not depend on the amplitude (5.6 -> 4.4 1/s at 10 %), the rate falls to -2.7 +- 0.6 1/s.
   RESULT S1, N_f = 136 (MEASURED 2026-12-18 ~08:10 UTC, 16 ranks, COMPLETED, 7855 steps): 5.71 1/s, period -3.01 %,
   volume error 1.7e-3. The excess over Lamb is 1.94, 0.62, -0.07, +0.71 1/s at N_f = 60, 80, 104, 136: every rung lies
   within 2.5 to 7.5 1/s and |rate - 5.0| grows from N_f = 80 to 136 by 1.15 times (< 2): S1 PASSES. The three finest
   rungs scatter within +-0.7 1/s of Lamb without a monotone trend, and the period error keeps growing with refinement
   (-1.37, -2.1, -2.55, -3.01 %); the period does not converge on this ladder.
   RESULT S6 (MEASURED 2026-12-18 ~07:40 UTC, 8 ranks, COMPLETED, 7088 steps): -2.41 1/s (full time step -1.53),
   period -1.14 %, kinetic-energy peaks rise 15 % (2.32 to 2.66e-10 J). Inside the predicted -2.7 +- 0.6: S6 SUPPORTED.
   Halving the time step lowers the rate by 0.9 1/s at 2.5 % and by 1.2 1/s at 10 %: the temporal error is a damping
   of about the same size at both amplitudes, and the energy gain at small amplitude is a spatial error.
   RESULT S5 (MEASURED 2026-12-18 ~09:45 UTC, 16 ranks, COMPLETED, 5253 steps): 0.56 1/s at a0 = 5 % on N_f = 104
   (4.93 at 10 %), period -1.52 %, kinetic-energy peaks flat (8.88, 9.07, 9.02, 9.08, 8.96, 8.98e-10 J). The gap is
   4.37 1/s against 4.0 at N_f = 80: S5 FALSIFIED. The amplitude dependence of the signed distance with the parallel
   surface does not fall from N_f = 80 to 104; with S6 it is a spatial error that this refinement does not remove.
39. **The quadratic-distance profile, a diagnostic: PRE-REGISTERED** (2026-12-18; read-out Q1, Q2 in the header of
   `config/slAmr/qvDropOscN80SDPSUniform.yaml`). psi0 = phi + phi^2/(2 R), phi the signed distance to the ellipsoid,
   R = 1 mm: parallel level sets (the parallel surface is exact on it) and equal to the quadratic sphere for a sphere.
   Two uniform N = 80 arms to 25 ms on 8 ranks each: the signed distance with the parallel surface (workflow) and the
   same case with psi0 transformed by f after leiaSetFields (`workflow/scripts/run_quadratic_distance_profile.sh`;
   a diagnostic outside the workflow, the proper form is a new class of the profile family).
   RESULT Q1 (MEASURED 2026-12-18 05:40 UTC, COMPLETED, 3544 steps): the uniform reference 5.62 1/s, period -2.13 %
   (adapted 5.6, -2.1 %): PASS. RESULT Q2 (MEASURED, COMPLETED, 3544 steps; the transform was applied, `q39.log`: 512000
   values, min -4.95e-4): 2.38 1/s, period -2.12 % (equal to the reference within 0.01 %), kinetic-energy peaks nearly
   flat (3.37, 3.39, 3.41, 3.36, 3.38, 3.32e-9 J), volume error 3.9e-3, |grad psi| band error 0.105. Q2 FALSIFIED: the
   rate is below 2.5 1/s, close to the quadratic ellipsoid with the parallel surface (2.70). The hypothesis was that the
   energy gain comes from the non-parallel level sets of the quadratic ellipsoid; a profile with parallel level sets and
   the same |grad psi| growth in the normal direction (h_nn = 1/R) gains the same. What separates the signed distance
   (5.6) from both quadratic profiles at a0 = 10 % is h_nn of the profile, not the parallelism of its level sets.
40. **The damping rate per period and the memory of |grad psi| (MEASURED 2026-12-18, read-only diagnostic on the
   finished N_f = 80 runs; `workflow/scripts/osc_local_rate_and_gradient.py`, output
   `docs/sl-amr/sl-amr-technical-report/data/tables/osc_local_rate_and_gradient.txt`).** Not pre-registered: it reads
   finished data only. The rate of each full period is the mean of two successive half-period rates of |m2| (the half
   periods alternate because the prolate and the oblate peaks differ at O(a0^2): the alternation in ln|m2| is 0.08 at
   10 % and 0.033 at 5 %, a factor 2.4 for a factor 2 in amplitude).
   | delivery, profile | a0 | rate, period 1 (1/s) | rate, period 2 (1/s) |
   |---|---|---|---|
   | per cell, quadratic | 10 % | 24.9 | 32.0 |
   | per cell, quadratic | 5 % | 30.7 | 39.3 |
   | per cell, quadratic | 2.5 % | 34.6 | 41.5 |
   | parallel surface, quadratic | 10 % | 3.6 | 2.2 |
   | parallel surface, quadratic | 5 % | -1.2 | -2.0 |
   | parallel surface, signed distance | 10 % | 5.3 | 5.8 |
   | parallel surface, signed distance | 5 % | 2.1 | 1.6 |
   | parallel surface, signed distance | 2.5 % | -1.8 | -1.2 |
   (Lamb 5.0 1/s.) The per-cell rate rises by 7 to 9 1/s from period 1 to period 2 at every amplitude, and it is not a
   function of the instantaneous amplitude alone: at |m2|/R = 0.043 (10 % run, period 2) it is 32.0, at 0.026 (5 % run,
   period 1) 30.7. So the per-cell over-damping grows with TIME in every run (HYPOTHESIS: with a property of the
   transported psi that accumulates). The band error of |grad psi| on the signed distance has such a part: it oscillates
   with the motion (the strain mechanism of item 36), and its minimum within each period (part 3 of the script, within
   +-T/4 of k T) grows linearly: 0.0013, 0.018, 0.031, 0.048 at k = 0 to 3 for a0 = 10 % and 0.0012, 0.011, 0.020, 0.030
   for 5 %, 0.0012, 0.0062, 0.0093, 0.0131 for 2.5 % (added 05:00 UTC). (CORRECTED the same hour: my first numbers were samples at 8, 16, 24 ms, which drift in phase against the
   period of 8.06 ms; the true minima grow too.) The decay of the amplitude explains part of it at 10 %: the jump of
   item 36 at a prolate peak is 5 (eta - eta0)/R, about 5 a0 (1 - exp(-gamma t)) = 0.042 after three periods at 10 %,
   but only 0.008 at 5 % (gamma = 1.85 1/s), where 0.030 is measured. Each period leaves a change of |grad psi| near the interface that does not return. HYPOTHESIS: this
   ratchet is the memory through which the deliveries change with time; its cause (the semi-Lagrangian interpolation
   off the interface, or a strain that is not reversible over a period because the flow near the interface is not
   potential) is open. The parallel-surface rates are steady within each run, but differ between amplitudes; with less
   than 7 % amplitude change per run, these runs cannot separate amplitude from history.
   PRE-REGISTERED P1 (2026-12-18 03:45 UTC, before the fields exist): which side carries the part that does not return.
   `gradient_jump_test.py` now prints the P0 part of ln|g| per side (fit over 1.5 h < |d| < 4 h, extrapolated to the
   zero set, change from t = 0); P0 has no first-order response to the l = 2 motion. Data: psi of the two uniform arms
   of item 39 (every 2.5 ms to 25 ms), reconstructed on cores 80-95 when they end. HYPOTHESIS H-air: the part sits on
   the air side, where the Stokes layer (0.2 mm = 2.7 h) makes the flow near the interface rotational: |dP0_out| >
   2 |dP0_in| at 25 ms. H-water: the reverse. FALSIFIES the ratchet as a P0 effect if both |dP0| < 0.005 at 25 ms.
   RESULT P1 (MEASURED 2026-12-18 05:45 UTC; output `docs/sl-amr/sl-amr-technical-report/data/tables/
   gradient_jump_p0_qdps.txt`). DEVIATION from the pre-registration: the workflow's lean output removed the intermediate
   states of the reference arm (only 0 and 25 ms are left, so its reconstruction found no times); only the quadratic-
   distance arm (run outside the workflow) has the 11 states. On that arm the water-side P0 of ln|g| drifts down nearly
   monotonically, -0.0003, ..., -0.0154 (15 ms), -0.0207, -0.0253 (25 ms); the air-side P0 oscillates with the phase of
   the motion (+0.0214 to -0.0050) and ends at -0.0019. |dP0_in| = 0.025 > 2 |dP0_out|: H-water SUPPORTED, H-air
   FALSIFIED on this arm. The part that does not return sits on the water side, where the flow is close to potential;
   its cause (second-order Lagrangian drift of the strain, or the semi-Lagrangian step) is open.
41. **The kinematic potential-flow test of the drop oscillation: PRE-REGISTERED** (2026-12-18; supervisor: "yes, build
   the kinematic potential-flow test"). New case `cases/oscillatingStrain3D` (a copy of 3Dtranslation: unit cube,
   sphere R = 1/6 at the centre, the existing `linearFlow` model with oscillation on, so no new class): the water-side
   flow of the l = 2 oscillation, u = A0 cos(pi t/tau) (2x, -y, -z), A0 = 0.115296, tau = 1 (shape amplitude 0.0734 as
   the 10 % droplet), fixed time step (376, 576, 852 steps per tau at N = 60, 80, 104; dt ~ h^1.5 as the coupled runs;
   144 in the control qvStrainOscN80Dt4), three periods, zeroGradient psi on the walls; profiles quadraticSphere and
   signedDistance. Configs `config/slAmr/qvStrainOsc{N60,N80,N104,N80Dt4}.yaml` (read-out K1 to K4 in their header);
   read-out script `workflow/scripts/strain_gradient_drift.py` (numerical minus the exact psi of the same instant, the
   same measurement on both; checked on a synthetic exact case: num - exact 4e-12). New tokens OSC_STRAIN_A, _TAU, _DT,
   _WRITE_STEPS in `cases/default.parameter`, rendered by this case only. DERIVED: the quadratic sphere stays a
   quadratic under the linear map, and the foot and the time samples cancel over a whole period, so K1 expects the
   quadratic arm back at psi0 to about 1e-12 at t = 2, 4, 6 tau. K2: if the semi-Lagrangian step made the water-side
   drift of the coupled run (item 40, P1), the quadratic arm drifts by at least 0.005 in P0; below 0.0025 the drift
   comes from the coupled velocity near the interface. FE host, tree leia-amr-zs, 8 ranks per config.
   RESULTS (MEASURED 2026-12-18, all eight cases COMPLETED; output
   `docs/sl-amr/sl-amr-technical-report/data/tables/strain_gradient_drift_linear.txt`), at t = 6 tau:
   | N | profile | L2(psi - exact)/h | dP0 water, num - exact | dP0 air, num - exact |
   |---|---|---|---|---|
   | 60 | quadraticSphere | 3.0e-8 | +1.9e-9 | +2.0e-9 |
   | 80 | quadraticSphere | 9.7e-9 | +5.4e-10 | +5.4e-10 |
   | 104 | quadraticSphere | 3.6e-9 | +1.6e-10 | +1.7e-10 |
   | 80 (dt x 4) | quadraticSphere | 6.2e-7 | +3.5e-8 | +3.4e-8 |
   | 60 | signedDistance | 1.2e-5 | -2.2e-8 | -4.6e-7 |
   | 80 | signedDistance | 5.9e-6 | -1.8e-7 | -1.9e-7 |
   | 104 | signedDistance | 3.1e-6 | -6.9e-8 | -8.4e-8 |
   | 80 (dt x 4) | signedDistance | 2.4e-5 | -6.8e-7 | -7.4e-7 |
   K1 PASSES (quadratic sphere at 2, 4, 6 tau: psi error at most 3.0e-8 h, P0 at most 2e-9). Not the 1e-12 that I
   derived: the residual grows linearly in time, and it falls by 64 times when dt falls by 4 times, so it is an
   O(dt^4) per-step (O(dt^3) per-period) error of the foot, as the derivation gives for the order, with a larger
   constant. K2: the water-side drift of the quadratic arm at N = 80 is 5.4e-10, against 0.025 in the coupled run:
   H-SL FALSIFIED. The semi-Lagrangian step does not make the drift on the exact water-side flow. K3: the signed
   distance drifts by -2.2e-8, -1.8e-7, -6.9e-8 on the water side (N = 60, 80, 104), not monotone, so no order; its
   psi error falls at order 2.4 in units of h (3.4 absolute). The drift is five orders below the coupled one, so K3 is
   not decided at this size and does not matter for the question. K4 FAILS as worded: with 4 times fewer steps the
   signed-distance drift is 3.8 times LARGER (-6.8e-7), so it is a time-integration error, not a loss per step.
42. **The piecewise potential flow of the drop oscillation: PRE-REGISTERED** (2026-12-18; supervisor: "build the
   piecewise potential-flow velocity class next"). New velocityModel class `dropOscillationPotential` (libleiaCore,
   `src/leiaLevelSet/velocityModel/prescribedVelocityModels.{H,C}`, inert unless selected): inside the mean sphere
   r = R the strain A0 (3 e e - I)(x - c) of item 41, outside the l = 2 potential B r^-3 P2, B = -2 A0 R^5/3 (Lamb,
   art. 275). Checked in Python before the build: divergence 1e-12 on both sides, the normal velocity continuous at
   r = R, the tangential jump 5 A0 R sin(theta) cos(theta) to round-off; compiled on the laptop without warnings.
   The switch is the MEAN sphere: the solvers compute U once and scale it by cos(pi t/tau), so a switch that follows
   the interface needs a per-step update of the base interface (not built). Case token OSC_STRAIN_MODEL (default
   linearFlow) in `cases/oscillatingStrain3D`. The interface crosses the mean sphere by about 1 h at N = 80; the water
   band of the read-out stays inside it, where the closed form of item 41 is exact. Configs
   `config/slAmr/qvPotOsc{N60,N80,N104}.yaml` and the control `qvStrainOscN60PF.yaml` (read-out P1 to P4 in their
   header): P1 H-jump predicts a water-side drift of at least 0.005 at 6 tau (quadratic sphere, N = 80), falsified
   below 0.0025; P4 the linear arm on the new tree and template is bit-identical to qvStrainOscN60. FE host, new tree
   leia-amr-pf (leia-amr-zs stays untouched while its binaries run).
   RESULTS (MEASURED 2026-12-18, tree leia-amr-pf at eadd4765, built 11:59 UTC with Allwmake rc 0; all eight cases
   COMPLETED; output `docs/sl-amr/sl-amr-technical-report/data/tables/strain_gradient_drift_potential.txt`).
   P4 PASSES: qvStrainOscN60PF equals qvStrainOscN60 at tolerance 0 in every CSV of both profiles (the new class, the
   new template entries and the new tree change nothing for linearFlow). The prescribed face flux of the piecewise
   flow is not solenoidal in the cells cut by the mean sphere: max |div(phi)| = 2.5 1/s (22 A0), max |sum phi_f| /
   sum |phi_f| = 0.52 (log line of the solver), because the face-centre value of a field with a tangential jump is
   taken on one side only. At t = 6 tau, water side (num - exact) and air side (change from t = 0, no exact form):
   | N | profile | L2(psi - exact)/h, water half | dP0 water, num - exact | dP0 air |
   |---|---|---|---|---|
   | 60 | quadraticSphere | 4.0e-4 | +1.6e-4 | +3.1e-5 |
   | 80 | quadraticSphere | 4.5e-4 | +1.1e-4 | +1.1e-4 |
   | 104 | quadraticSphere | 4.2e-4 | +2.3e-5 | +1.1e-4 |
   | 60 | signedDistance | 3.9e-4 | +1.8e-5 | +1.2e-4 |
   | 80 | signedDistance | 4.5e-4 | +3.7e-5 | +1.5e-4 |
   | 104 | signedDistance | 4.1e-4 | +4.5e-5 | +1.9e-4 |
   P1: the water-side drift of the quadratic arm at N = 80 is +1.1e-4, five orders above the linear arm but 230 times
   below the coupled -0.025 and of the opposite sign: H-jump FALSIFIED. The inviscid structure of the drop flow (the
   outer flow and the tangential jump inside the stencils of the water band) does not make the coupled drift. P2: the
   water-side drift of the quadratic arm falls (1.6e-4, 1.1e-4, 2.3e-5; order 1.5 from N = 60 to 80, and the N = 104
   value changes sign during the run), the signed-distance arm grows (1.8e-5, 3.7e-5, 4.5e-5): no consistent order.
   The water-half psi error is 4e-4 h at every rung and grows linearly in time: a first-order error from the jump next
   to the band. At t = tau/2 the water-side P0 departs by 1e-3 to 8e-3 and returns at the whole periods. P3: the air
   side drifts by 3e-5 to 2e-4 (no exact form). CONSEQUENCE: neither the transport (item 41) nor the inviscid flow
   structure makes the water-side drift of the coupled run. The remaining candidates are in the coupled step: the
   velocity that the coupled solver gives the foot (its viscous layers, the capillary force in the momentum and
   pressure solution, the time level of the trace velocity, the outer correctors that re-advect psi). HYPOTHESIS; the
   decisive test replays the velocity of the coupled run in the kinematic solver.
43. **The recorded-velocity replay: PRE-REGISTERED, MEASURED 2026-12-18 (G1, G2, R1 pass; H-lag falsified)** (2026-12-18; supervisor: "yes, build the recorded-velocity
   replay"). Code: (a) `slAdvectionRecorder.H` in the coupled solver, a diagnostic that is inert unless fvSolution
   levelSet.recordAdvection is true; it writes, per advect call, the trace velocity of the new slot and (once per
   step) of the old slot in binary to slRec/<timeIndex>/ and one row per call to slRecord.csv (timeIndex, time,
   deltaT, pass, dtScale, oldSame); (b) the new application `applications/utilities/leiaReplaySLAdvection`, which
   replays the recorded calls with the same slAdvection object and no momentum equation, in three modes: `exact`
   (all calls, psi restored between the passes, as the coupled step), `final` (one call per step with the last
   pass's pair), `clean` (one call per step with the converged pair (u^{n+1}, u^n)). Both compile on the laptop.
   Scripts: `workflow/scripts/run_recorded_oscillation.sh`, `run_sl_replay.sh`, and the inertness gate
   `gate_recorder_inert.sh` (50 coupled steps with the recorder off, the tree before and after the change, CSVs at
   tolerance 0). Config `config/slAmr/qvDropOscN80CellRec.yaml` (the per-cell field arm to 25 ms, uniform N = 80, 8
   ranks; read-out G1, G2, R1, R2 in its header). Disk: about 49 MB per step, 175 GB for the run (deleted after the
   analysis). DERIVED FROM THE CODE (2026-12-18), a defect of every coupled run with psiOuterCorrectors yes:
   `cubicLatticeWallTensorReconstruction::advanceBoundary` writes the new wall unknowns into the registered fields
   wallTensorState1..7 on every advect call, and `slAlphaEqn.H` restores psi (psi == psiN) but not these states
   before the passes 2 and 3; with nOuter 3 the wall points therefore advance three time steps per step. Its size
   is not measured; the arm `final` measures its effect on the interface of the oscillating droplet (walls 27 cells
   away). The translating droplet, with flow through its walls, is the case where it can matter; not yet tested.
   BUILD AND GATES (2026-12-18, tree leia-amr-rp, Allwmake rc 0 at 15:44 UTC): the inertness gate PASSES (50 coupled
   steps, recorder off, leia-amr-pf against leia-amr-rp: every CSV equal at tolerance 0). The first short test
   (`test_sl_replay_short.sh`, 50 recorded steps) FAILED as a test of the instrument: regIOobject::writeObject puts a
   field into the time directory of the call whatever instance it is given, so the recorder wrote into
   processorN/<time>/ and not into slRec/<timeIndex>/, and the replay found nothing (FATAL, rc 1). Corrected: the
   recorder documents the time directories, and the replay reads the recorded fields by absolute path from the
   recorded case (-record), finding each time directory by its value, so it writes nothing into the recorded case.
   After the correction (commit a906bc1f, the two programs rebuilt in leia-amr-rp): the inertness gate PASSES again
   (every CSV equal at tolerance 0), and the short test PASSES: 150 recorded calls (50 steps, 3 passes), the exact
   replay reproduces the written psi of all 8 processors at the three write times as text (writePrecision 12). The
   recorded run started 2026-12-18 at about 16:00 UTC on cores 0-7 (1.6 s per step, about 190 GB); the three
   replays follow on cores 0-23.
   RESULT (MEASURED 2026-12-18, FE host, tree leia-amr-rp; outputs
   `docs/sl-amr/sl-amr-technical-report/data/tables/sl_replay_gradient_p0.txt` (gradient_jump_test.py) and
   `sl_replay_psi_difference.txt` (`workflow/scripts/compare_replay_psi.py`)). The recorded run COMPLETED: 3544
   steps to 25 ms, 10632 recorded calls, 190 GB (corrected 2026-12-19: first written as 3542 and 10626). The first start of the three replays FAILED as an instrument: the
   time directories carry timePrecision 8 digits (0.0010017291 for the recorded 0.00100172906), the replay matched
   them with a relative tolerance of 1e-10, and all three stopped at step 142, the first rounded name (the 50-step
   test had no rounded name). Corrected in leiaReplaySLAdvection.C: the nearest directory, within a quarter of the
   smallest recorded time step; the utility alone rebuilt; the replays re-run 17:55 to 19:10 UTC.
   - G1 PASSES: the `exact` replay reproduces the written psi of the coupled run identically at all 10 write times.
   - G2 PASSES: the coupled dP0 is -0.0164 on the water side, +0.0023 on the air side at 25 ms.
   - R1 PASSES as predicted: `final` differs from the coupled psi only outside the band |psi| < 4 h (L1 there 0
     exactly at every write time; RMS over the domain 1.7e-7 h to 4.3e-7 h, in the wall cells); dP0 water equal in all
     four printed digits. The triple advance of the wall states does not reach the interface of this case in 25 ms.
   - R2: `clean` (the converged pair, one call per step) differs in the band by 1.1e-7 h to 3.6e-7 h (L1), while the
     coupled psi moves 0.18 h to 0.69 h from its initial state in the same band; dP0 water -0.0164, equal to the
     coupled value in all four digits (well within the 20 % of H-field). H-LAG FALSIFIED. H-FIELD SUPPORTED: the
     recorded velocity field carries the drift; the use of the previous outer iterate does not contribute.
   - Assessment (HYPOTHESIS): items 41 and 42 showed that the SL step on smooth exact fields does not make the
     drift, so the source is a property of the discrete coupled velocity near the interface (a grid-scale normal
     strain or divergence of the trace velocity), or of the viscous flow itself. Next discriminators proposed to the
     supervisor: the strain budget from the recording (the P0 and P2 parts of -n.grad(u).n per side, integrated over
     the steps) and a static gate psi = d exp(b P2) on the sphere for the per-cell error against 6 d b / R^2
     (DERIVED order of magnitude of the curvature that a cell at distance d reads from a tangential variation of
     ln|grad psi|). The recording is kept for the strain budget.
44. **The static gate for the angular variation of |grad psi|: PRE-REGISTERED, MEASURED 2026-12-19 (the jump of |grad psi| across the zero set gives a curvature error that grows with refinement)** (2026-12-19; supervisor: "yes, run
   the static gate first, then the strain budget"). Question: the per-cell delivery evaluates each support cell's
   own quadratic fit at its foot point, and every support cell lies within about 1.5 h of the zero set, so the value
   that the force uses is computed from psi on both sides of the zero set; is it spoiled by the angular variation of
   ln|grad psi| (the P2 part, up to 0.24 in the coupled run, item 43) or by its jump across the zero set, and by how
   much? Gate: the rungs of qvCurvatureSphere (quadratic sphere, R/h = 4.8 to 19.2) with psi multiplied by
   exp(b_in P2) inside and exp(c + b_out P2) outside, alpha unmodified (the zero set and the active faces do not
   change); leiaTestMeanCurvature evaluates every delivery; the face error is projected on P2. Script and read-out
   (C0, M1, M2, M3, DERIVED estimate C = e2 R^2/(b h) about 3) in the header of
   `workflow/scripts/static_gradient_variation_gate.sh`; helpers `modify_psi_gradient_variation.py`,
   `static_gradient_variation_eval.py`. The strain budget from the recording follows after this gate.
   RESULT (MEASURED 2026-12-19, FE host, tree leia-amr-rp, test binary of 2026-12-18; 40 serial jobs, all rc 0;
   output `docs/sl-amr/sl-amr-technical-report/data/tables/static_gradient_variation.txt`; the active faces are the
   same in all ten arms on every rung: 1608, 3852, 9984, 26751). Relative L2 with the force weight, e2 = the P2 part
   of the face error, rel400 = e2 against the restoring curvature of a 10 % l = 2 mode; per cell (parallel surface
   in brackets) at N = 32, 50, 80, 128 (R/h = 4.8, 7.5, 12.0, 19.2):
   | arm | L2 | observed L2 order (50-80, 80-128) | rel400 at N = 80, 128 |
   |---|---|---|---|
   | ctrl | 3.6e-12 ... 8.2e-12 | round-off | 0 |
   | s20 (exp(0.2 P2) both sides) | 1.85e-2, 1.23e-2, 7.69e-3, 4.78e-3 | +1.00, +1.01 | +0.003, +0.001 (-0.001, -0.001) |
   | o20 (outside only) | 1.51e-2, 1.74e-2, 2.85e-2, 4.43e-2 | -1.05, -0.94 | +0.076, +0.195 (+0.080, +0.194) |
   | i20 (inside only) | 2.62e-2, 2.49e-2, 3.16e-2, 4.57e-2 | -0.51, -0.78 | -0.070, -0.191 (-0.084, -0.198) |
   | cpl (+0.08 in, -0.19 out) | 2.34e-2, 2.62e-2, 3.98e-2, 6.05e-2 | -0.89, -0.89 | -0.098, -0.258 (-0.118, -0.270) |
   | k02 (jump J = 0.02) | 3.88e-3, 5.24e-3, 7.72e-3, 1.16e-2 | -0.83, -0.87 | 0 (uniform bias e0 0.054, 0.088 1/length) |
   | k20 (jump J = 0.2) | 3.87e-2, 5.24e-2, 7.72e-2, 1.16e-1 | -0.82, -0.87 | 0 (e0 0.55, 0.90) |
   - C0 PASSES (control at round-off).
   - M1 PASSES: e2(o20)/e2(o10) = 2.003 at N = 80 and 2.003 at N = 128.
   - M2 FAILS AS WRITTEN, in a direction that neither pre-registered mechanism predicted: the error of o20 does not
     converge; |e2| grows by 2.55 from N = 80 to 128 (order -1.99) and changes sign between N = 50 and 80; the L2 grows
     at order -1. I was wrong about the mechanism: I derived a first-order reading of non-parallel level sets at the
     distance of the support cell. The symmetric arms (the same smooth variation on both sides, no jump) are the test
     of that mechanism, and their error is small (rel400 at most 0.008) and converges at order 1.00. What gives the
     large error is the JUMP of ln|grad psi| across the zero set: the 27-point fit of a support cell straddles the
     zero set and fits a quadratic to a kinked psi. A uniform jump (k02, k20) gives a uniform bias proportional to
     J/h (e0 grows at order -1, no P2 part); a jump that varies along the interface (o, i, cpl) gives a P2 error
     that grows with refinement.
   - M3 SUPPORTED: |C| = 1.84 and 7.48 for o20 at N = 80 and 128 (rel400 0.076 and 0.195). For the jump of the
     coupled run at 2.5 ms (cpl) the P2 error is 9.8 % of the restoring curvature at N = 80 and 25.8 % at N = 128.
   - The parallel surface has the same error within 20 % in every arm: the jump spoils both deliveries alike, so
     this gate does not explain why the per-cell delivery damps and the parallel surface does not.
   - Assessment (DERIVED, continuum): in the viscous flow the velocity is continuous across the interface, so its
     tangential derivatives are continuous and, by div u = 0, so is n.grad(u).n; no jump of ln|grad psi| develops.
     The inviscid limit has the jump (5 Delta m2/R, item 36). The Stokes layer of the water (0.051 mm) is about h at
     N_f = 80 (0.075 mm), so the discrete velocity carries a large part of the inviscid jump (the measured P2 jump is 0.3
     to 0.6 of the inviscid prediction, item 43 table). HYPOTHESIS: the jump plus the 27-point fit across it is the
     curvature error behind the over-damping; open: its phase against the motion, and why the parallel surface
     does not damp with the same static error.
45. **The strain budget of the recorded droplet: PRE-REGISTERED, MEASURED 2026-12-19 (B1 passes; B2: H-step)** (2026-12-19; supervisor: "yes, run the static gate
   first, then the strain budget"). Item 43 showed that the recorded velocity field carries the water-side drift of
   ln|grad psi|; items 41 and 42 showed that the SL step on smooth exact fields follows D ln|grad psi|/Dt = -n.grad(u).n.
   Question: is the drift the normal strain of the recorded velocity acting on the band (H-strain: the source is in
   the velocity), or does the SL step on this velocity change |grad psi| differently from its strain (H-step: the
   source is in the transport of a velocity that is rough on the grid scale)? Instrument: leiaReplaySLAdvection
   -strainBudget (mode clean, 3542 steps; per step the binned s = n.grad(u).n and div(u) of the step's mean velocity,
   side x distance x cos t, written to slStrainBudget.csv), evaluated by `workflow/scripts/strain_budget_eval.py`
   (P0 and P2 per side, extrapolated to the zero set over 1.5 h to 4 h as for ln|grad psi|, integrated in time).
   PRE-REGISTERED READ-OUT (2026-12-19, before the run):
   - B0 (instrument): 3542 rows; no empty bin in the distance bins k = 2 ... 6 on either side. FAIL = not read.
   - B1 (the first-order part): the budget's P2 per side follows the measured P2 of ln|grad psi| of the coupled run
     at the 10 write times: RMS(budget - measured)/RMS(measured) at most 0.3 on each side. A failure says that the
     SL step does not follow the strain law on this velocity even at first order (it favours H-step).
   - B2 (the question): H-STRAIN if the budget's P0 on the water side at 25 ms lies within 30 % of the measured
     -0.0164 (in [-0.0213, -0.0115]); H-STEP if its magnitude is below 0.005 or its sign is positive; between: both.
   - Reported without a prediction: the air side, and the integral of the P0 of div(u) per side (a divergence of the
     trace velocity at the interface enters the strain budget directly).
   - How it could pass for the wrong reason: the band average at a fixed distance from the moving zero set is not
     the material derivative; the difference is second order in the amplitude (a0 = 10 %) and is the same for the
     measured ln|grad psi|, which uses the same bins and the same extrapolation.
   RESULT (MEASURED 2026-12-19, FE host, tree leia-amr-rp, the replay utility rebuilt 08:06 UTC; output
   `docs/sl-amr/sl-amr-technical-report/data/tables/sl_strain_budget.txt`, the 18 MB CSV stays on the FE host).
   - B0 PASSES in substance: 3544 rows, one per recorded step, no empty bin in k = 2 ... 6. The criterion said 3542
     rows; that number was my error (the record has 3544 steps, see item 43).
   - B1 PASSES: RMS(budget - measured)/RMS(measured) of the P2 part is 0.073 on the water side and 0.164 on the air
     side over the 10 write times. The first-order response of ln|grad psi| follows -n.grad(u).n of the velocity.
   - B2: H-STEP by the pre-registered rule. At 25 ms the budget's P0 on the water side is -0.0044 against the
     measured -0.0164 (|budget| below 0.005): the normal strain of the velocity explains about a quarter of the
     water-side drift. On the air side the budget gives -0.0113 and the measurement +0.0023. The non-returning
     (P0) part of the change of |grad psi| is not the strain of the velocity; the semi-Lagrangian step makes it on
     this velocity, at second order in the amplitude. The integral of the P0 of div(u) is +0.0070 (water) and
     +0.0016 (air) at 25 ms.
   - Assessment (HYPOTHESIS): items 41 and 42 gave no drift on smooth velocities; here the velocity carries a
     near-jump of the normal strain across the interface (item 44, Stokes layer about h), psi develops a kink of
     |grad psi| at the zero set, and the 27-point fit of the SL step then interpolates across that kink, as the
     curvature fit does in item 44. The same kink would then spoil the transport (the P0 drift) and the curvature
     (the P2 error that grows with refinement).
46. **interFlow on the same oscillating droplet: PRE-REGISTERED, MEASURED 2026-12-19 at N = 60 and 80 (H-HISTORY FALSIFIED)** (2026-12-19; supervisor: "Run interFlow on the same
   case and cross-compare on the FE machine"). TwoPhaseFlow 865555a, built in the OpenFOAM v2606 image on the FE host
   (plicRDF.C from upstream master; the contact-angle library not built). The case is built from qvDropOscN80CellRec:
   the same mesh dictionary (n_cells = N), fluids, initial ellipsoid (leiaSetFields), fvSchemes (BDF2, Gauss upwind),
   PIMPLE settings, linear solvers, fixed time step of the level-set ladder and end time; isoAdvector with plicRDF and
   the RDF curvature (`workflow/scripts/run_interflow_oscillation.sh`, uniform N = 60, 80, 104, 8 ranks each). m2 from
   alpha by `alpha_m2_metric.py`, checked against the solver's m2 by `alpha_m2_gate_I0.sh`. Read-out I0, I1 and
   H-HISTORY (interFlow at N = 80 within 3 to 8 1/s; falsified at 15 1/s or more) in the header of the run script.
   The level-set reference at uniform N = 80: 26.93 1/s (qvDropOscN80Cell and the recorded run agree to 1e-5).
   - I0 PASSES (MEASURED 2026-12-19, `docs/sl-amr/sl-amr-technical-report/data/tables/interflow_alpha_m2_gate_I0.txt`):
     m2 from alpha agrees with the solver's m2 from psi within 1.4 % of |m2(0)| at the 10 write times.
     The damping rate that the file also prints comes from those 11 samples only and is not a result.
   - Two starts were LAUNCH FAILURES, not results: the level-set fvOption semiImplicitCapillaryForce (form off,
     inert in the level-set runs) is unknown to interFlow, and interFlow reads maxCapillaryNum from controlDict. Both
     fixed in the script (c785510f, e28dbc5d). The runs started 2026-12-19 about 09:20 UTC: N = 60 about 0.65 s per
     step, N = 80 about 2 s, N = 104 about 5 s on 8 cores each.
   - INTERIM, N = 60 (MEASURED 2026-12-19, COMPLETED 2302 steps; `docs/sl-amr/sl-amr-technical-report/data/tables/
     interflow_osc_m2_N60.csv`, 232 samples): interFlow damps at 27.6 1/s, period +5.8 % against Lamb; the liquid
     volume is constant to 1e-10 relative. At the same finest resolution the level-set arms give 44.2 (per cell,
     adaptive mesh), 4.27 (parallel surface, quadratic psi) and 6.94 1/s (parallel surface, signed distance); Lamb 5.0.
     interFlow exits with signal 6 after `End` (a dictionary destructor at library unload); the fields and the volume
     record were written before it. The pre-registered verdict is read at N = 80.
   - RESULT N = 80 (MEASURED 2026-12-19, COMPLETED 3544 steps, 356 samples; `docs/sl-amr/sl-amr-technical-report/data/
     tables/interflow_osc_m2_ifOscN80.csv`): interFlow damps at 20.7 1/s, period +3.7 % against Lamb, liquid volume
     constant to 1e-10. I1 PASSES (N = 60, 80 COMPLETED; N = 104 running). H-HISTORY FALSIFIED (20.7 >= 15): a
     curvature from a distance field rebuilt from the interface at every step over-damps as well (Lamb 5.0; per cell
     26.9 at the same mesh, time step and schemes). The excess over Lamb falls from 22.6 to 15.7 1/s between N = 60 and
     80 (order 1.27). I was wrong that the memory of psi separates our per-cell delivery from RDF: both over-damp, and
     the parallel surface (2.7 1/s, below Lamb) is the arm that differs. Upwind momentum convection is not the common
     cause of the per-cell excess (item 13 of 2026-12-15: 26.9, 25.9, 27.5 1/s with upwind, limitedLinearV 1,
     linearUpwind); for interFlow it was not varied.
47. **The equal-viscosity droplet: PRE-REGISTERED, MEASURED 2026-12-19 (Q1, Q2 pass; Q3 fails)** (2026-12-19; supervisor: "Yes" to the equal-mu case at N = 80 with
   the per-cell delivery, the parallel surface and interFlow side by side). The water kinematic viscosity is set to
   1.8240e-8 m^2/s, so mu_water = 998.2 x 1.8240e-8 = 1.8207e-5 Pa s = mu_air: no viscosity jump, the density ratio
   unchanged. Arms on 8 ranks each, uniform N = 80, tree leia-amr-rp: per cell and parallel surface with equal
   viscosities (`workflow/scripts/run_equal_mu_levelset.sh` on copies of qvDropOscN80Cell and qvDropOscN80QuadPS), the
   parallel surface with the real viscosities on 8 ranks (control), and interFlow with equal viscosities
   (`run_interflow_oscillation.sh` with the water nu). Read-out Q1 (control within 1 %), Q2 (per cell at 15 1/s or more;
   falsified at 8 1/s or less) and Q3 (interFlow at most half of the per-cell rate) in the header of
   run_equal_mu_levelset.sh. No closed-form reference: the water part of Lamb's rate is 0.09 1/s, the air part is not
   derived.
   RESULT (MEASURED 2026-12-19, all four COMPLETED 3544 steps, 8 ranks, tree leia-amr-rp; screen_vector_eval.py and
   alpha_m2_metric.py; interFlow volume constant to 1e-10):
   | arm | real viscosities | equal viscosities | change |
   |---|---|---|---|
   | per cell, quadratic psi | 26.93 | 21.79 (period -6.8 %) | -5.1 |
   | parallel surface, quadratic psi | 2.70 (control) | -1.74 (period -3.2 %) | -4.4 |
   | interFlow (RDF) | 20.68 | 18.65 (period +3.6 %) | -2.0 |
   - Q1 PASSES: the control on 8 ranks gives 2.6966019 1/s, the 16-rank run 2.6966019 (equal to 1e-9).
   - Q2 PASSES: the per-cell arm damps at 21.8 1/s without a viscosity jump; the over-damping does not need it.
   - Q3 FAILS: interFlow damps at 18.65 1/s, not at most half of the per-cell rate (10.9).
   - The level-set arms lose 5.1 and 4.4 1/s, close to the water part of Lamb's rate that the change removes (5.0 to
     0.09 1/s); interFlow loses 2.0 1/s. The parallel surface turns to an energy GAIN (-1.74 1/s): its near-Lamb rate
     with the real viscosities is the physical damping minus an anti-damping defect (item 31).
   - CORRECTION (2026-12-19): the level-set arms of this item copied qvDropOscN80Cell and qvDropOscN80QuadPS, which are
     adaptive meshes (finest level 80, base 20); interFlow ran on the static uniform 80^3 mesh. "The same mesh" was
     wrong for this item (it holds for item 46, whose level-set reference is the static run). For the per-cell delivery
     with the real viscosities the two meshes agree (26.9340 against 26.9337 1/s); for the other arms the mesh
     difference is not measured.
   - Assessment (HYPOTHESIS): interFlow and the per-cell delivery share an excess damping of about 15 to 20 1/s at
     N = 80 that does not depend on the viscosity jump or on the memory of psi; the parallel surface carries an
     anti-damping of a few 1/s instead. What the two damping methods share is a curvature that is not constant along
     the interface at the grid scale (RDF is first order and noisy; the per-cell value reads the jump); whether grid-scale
     curvature noise drains energy from the mode is the next question.
48. **The quadratic closest-point velocity extension on the recorded velocity: PRE-REGISTERED, MEASURED 2026-12-19 (X1 FALSIFIED)** (2026-12-19; supervisor:
   "yes, build the extension option into the replay / but the extension should also be higher order, not the PDE
   based extension ... we need consistency also between advection and navier stokes"). leiaReplaySLAdvection
   -extension: u_ext(c) = Q_c[u](x_c + delta_c), delta_c the closest point of the cell centre on the zero set of the
   cell's own quadratic of psi^n (alternating projection and normal alignment), Q_c the 27-point quadratic fit
   (cubicLatticeQuadraticWeightedLeastSquares, the interior operator of the production fit) applied to each component
   of the recorded trace velocity; exact for a quadratic u; band |psi/|grad psi|| < 6 h; equal to the trace velocity on
   the zero set (consistency with the momentum equation). The earlier closestPoint class (2026-09-27, order 1.38)
   located the foot point and sampled u by cell-point (linear) interpolation; this one uses the quadratic fits for
   both. A diagnostic of the replay utility only, no library change. Script and read-out (X0 exact-solution gate, X1
   jump and drift at most 0.2 of the plain replay, falsified above 0.5; X2 zero set within 2 % of |m2(0)|):
   `workflow/scripts/run_sl_extension_replay.sh`.
   - X0 (MEASURED 2026-12-19, FE host, tree leia-amr-rp, replay utility of c28c3caf): the extended cells are exact,
     relative L2 error 7.3e-15 serial and 7.2e-15 on 8 ranks (largest 5.8e-14), 27672 band cells in both. The log of
     c28c3caf also reported 6536 "band cells without a converged closest point", which fails X0 as written. A
     separately built copy that counts the cases apart (leiaReplaySLAdvectionCounts, the message split committed
     after c28c3caf; the running replay binary was not rebuilt) gives 0 cells without convergence and 6536 cells with
     a converged closest point beyond 6 h: the candidate filter psi/|grad psi| < 6 h admits, outside the quadratic
     sphere, cells up to a true distance of 7.3 h (DERIVED: about 6400 cells in that shell). X0 passes in substance;
     the wording of the criterion was mine.
   - RESULT X1, X2 (MEASURED 2026-12-19, COMPLETED 11:50 UTC, 3544 steps, 8 ranks;
     `docs/sl-amr/sl-amr-technical-report/data/tables/sl_extension_replay.txt`). X1 FALSIFIED: J_P2 at 2.5 ms +0.448
     against -0.274 without the extension (ratio 1.63, opposite sign); water-side P0 at 25 ms +0.0376 against -0.0164
     (ratio 2.3, opposite sign); air-side P0 -0.073 against +0.0023. X2 PASSES narrowly: m2 within 1.8 % of |m2(0)| of
     the plain replay at the 10 write times. The extension makes the jump of ln|grad psi| larger, with the opposite sign,
     as the closestPoint arm of item 36 did. Caveat: this replay ran the binary of c28c3caf, whose count of "band cells
     without a converged closest point" (6640 per call) mixes non-converged cells with converged cells beyond the band.
   - Assessment (HYPOTHESIS): every band cell evaluates ITS OWN velocity quadratic at its closest point; a cell inside
     and a cell outside with the same interface point use two different fits, each across the interface, and the trace
     velocity has a strong kink there (the tangential shear in the air is about mu_water/mu_air = 55 times the water's).
     The extended velocity is then two-valued at the interface and jumps across the zero set, which shears psi on one
     side against the other. An extension must be single-valued: one velocity per interface point, shared by every cell
     whose closest point it is. The exact-solution gate X0 cannot see this (a smooth quadratic velocity has no kink).
     Falsified: this per-cell evaluation; not the velocity extension as such.
49. **interFlow with the height function, and the kinetic-energy budget: PRE-REGISTERED, MEASURED 2026-12-20 (the capillary-pressure work carries the excess damping)** (2026-12-19; supervisor: "Run
   interFlow with heighFunction, that is the most accurate model, at N=80" and "We are incompressible, can we not use
   fvc:: operators and compute each term in the kinetic energy equation, and see which term grows? ... As
   post-processing?" / "and do the kinetic energy post-processor").
   Build: TwoPhaseFlowHF on the FE host = TwoPhaseFlow 865555a with heightFunction.C of upstream master ba10702 (the
   upstream fix 8f499e1 "heightFunction implementation gives wrong results in parallel and with non-uniform mesh" is
   not in the branch 865555a); RDF is the same code in both builds. Runs at uniform N = 80, real viscosities, 8 ranks
   each, the budget fields written every 20 steps (KE_FIELDS=1): per cell and parallel surface
   (`run_equal_mu_levelset.sh` with nu unchanged), interFlow RDF and interFlow heightFunction
   (`run_interflow_oscillation.sh` with STF_MODEL). The post-processor `applications/utilities/leiaKineticEnergyBudget`
   reads the decomposed fields and writes per write time, with the discrete operators of the solvers:
     E_k = sum 1/2 rho |U|^2 V;  E_s = sigma sum |grad alpha| V;
     P_conv  = -sum [U.div(rhoPhi,U) - 1/2 |U|^2 div(rhoPhi)] V   (the case's div(rhoPhi,U) scheme);
     P_mass  = -sum 1/2 |U|^2 (drho/dt + div(rhoPhi)) V          (drho/dt by central differences of the writes);
     P_press = -sum U.reconstruct(snGrad(p_rgh) |S_f|) V;
     P_visc  = sum U.(viscous operator of the solver) V, and the dissipation -sum 2 mu D:D V;
     P_sigma = sum U.reconstruct(sigma kappa_f snGrad(alpha) |S_f|) V  (kappa_f: kappaStableFootFace, or interFlow's Kf_);
     R = dE_k/dt - (P_conv + P_mass + P_press + P_visc + P_sigma)  (dE_k/dt by central differences).
   PRE-REGISTERED READ-OUT (2026-12-19, before the runs):
   - HF1: interFlow heightFunction at N = 80 damps at 8 1/s or less: the accuracy of the curvature decides the damping
     of interFlow. 15 1/s or more: it does not. Between: partial.
   - B0 (instrument): for the level-set runs, E_k equals the solver's kineticEnergy within 1e-6 relative at the write
     times, and P_sigma its capillaryPowerCell within 1 %.
   - B1 (closure): the time integral of R over 25 ms is at most 20 % of the loss of E_k + E_s of the run; otherwise the
     budget misses a term and B2 is read with that caveat.
   - B2 (the carrier): the term whose time-integrated work differs most between the per-cell and the parallel-surface
     run, and accounts for at least 50 % of the difference of their losses of E_k + E_s, is the carrier of the excess
     damping; the same comparison for interFlow RDF and heightFunction against the parallel surface. Candidates:
     the capillary mismatch (W_sigma + Delta E_s), the viscous work, the pressure work, the convective work, R.
   - The level-set runs also re-run the real-viscosity cases on 8 ranks: per cell must give 26.93 1/s and the parallel
     surface 2.70 1/s (items 43 and 47).
   - CORRECTION AND LAUNCH RECORD (2026-12-19): the level-set source cases qvDropOscN80Cell and qvDropOscN80QuadPS are
     ADAPTIVE meshes (blastAMRgraded, N_CELLS_BASE 20, REFINE_LEVELS 2: finest level 80, about 150000 cells, balanced
     every step); only qvDropOscN80CellRec is the static uniform 80^3 mesh (512000 cells). Measured agreement of the two
     per-cell runs: 26.9340 (adaptive, 16 ranks) and 26.9337 1/s (static, 8 ranks). The budget needs a static mesh
     (cell-wise differences in time) and the interFlow mesh, so the two level-set arms run on copies of the static
     qvDropOscN80CellRec (keOscN80CellStatic; keOscN80QuadPSStatic with curvatureExtension cellCentreInverse and
     faceCurvatureSource model; the recorder off). Three earlier starts of these arms were stopped by their pids before
     any result: no functions dictionary in the controlDict (no fields written), the adaptive mesh, and a script switch
     that used foamDictionary -found, which v2606 does not have (nothing was set: recorder on, wrong face-curvature
     source). The control is now: per cell on the static mesh reproduces 26.9337 1/s. The parallel surface on the static
     mesh has no earlier value; its adaptive-mesh rate 2.70 1/s is a comparison, not a control.
   - The post-processor runs (tested on the first 2 ms of the interFlow heightFunction run: 14 times, the identity of
     the mechanical energy closes to 4e-23 J, |W_R|/|Delta M| = 0.07 on that window).
   RESULT (MEASURED; runs COMPLETED 3544 steps each on 2026-12-19, tree leia-amr-rp, 8 ranks; budget
   `docs/sl-amr/sl-amr-technical-report/data/tables/ke_budget_N80.txt` and `ke_budget_N80_{cell,ps,rdf,hf}.csv`):
   - Damping rates: interFlow heightFunction 12.81 1/s (period +0.48 %); interFlow RDF 20.68 (reproduces item 46);
     per cell on the static mesh 26.934 (control: the recorded run 26.9337, PASSES); parallel surface on the static mesh
     2.6965 (adaptive mesh 2.6966). HF1: between 8 and 15 1/s, PARTIAL: the most accurate interFlow curvature halves the
     excess over Lamb (15.7 to 7.8 1/s) and removes most of the period error (+3.7 to +0.5 %), but does not reach Lamb.
   - The first post-processing of the level-set arms ran before those runs ended (the driver waited for a "KE49C DONE"
     line that a stopped session had written); repeated after the runs ended. Two defects of the evaluation, fixed in
     ke_budget_eval.py before any reading: (1) with faceCurvatureSource model the force's face curvature is not the
     written kappaStableFootFace (zeros were read, P_sigma = 0 and W_R = 2.6 Delta M); P_sigma of the parallel surface
     is taken from the solver's capillaryPowerCell (the same definition; B0 of the per-cell arm: 4e-8); (2) the level-set
     volume errors (+2.45e-3 per cell, +3.56e-3 parallel surface at 25 ms) change E_s by 1.2e-9 to 1.5e-9 J without any
     force work, as large as the differences read; E_s is taken at constant volume, E_s (V0/V)^(2/3) (interFlow's volume
     is constant to 1e-10).
   - B0 PASSES for the per-cell arm (E_k 2.6e-9, P_sigma 3.9e-8 against the solver); for the parallel surface P_sigma IS
     the solver's (no independent check). B1 PASSES: |W_R|/|Delta M| = 0.016, 0.163, 0.006, 0.001.
   - Works over 0.28 to 24.8 ms, 1e-9 J (Delta M = change of E_k + E_s at constant volume):
     | run | rate (1/s) | Delta M | W_visc | W_conv | W_cap + W_press | W_R |
     |---|---|---|---|---|---|---|
     | parallel surface | 2.70 | -0.35 | -1.17 | -0.53 | +1.32 | +0.06 |
     | interFlow heightFunction | 12.81 | -1.25 | -1.36 | -0.39 | +0.51 | -0.00 |
     | interFlow RDF | 20.68 | -1.77 | -1.10 | -0.31 | -0.37 | +0.01 |
     | per cell | 26.93 | -2.25 | -0.98 | -0.38 | -0.91 | +0.04 |
   - B2: the capillary-pressure work W_cap + W_press (W_cap = W_sigma + Delta E_s) carries the difference: 1.18, 1.19 and
     0.91 of the difference of Delta M for per cell, RDF and heightFunction against the parallel surface; the viscous
     work 0.10, 0.05, -0.21; the convective work 0.08, 0.16, 0.17; the residual at most 0.07. Its sign follows the
     damping rate monotonically: a source (+1.32) for the parallel surface, which nearly cancels the dissipation, a
     sink (-0.91) for the per-cell delivery. The viscous and convective works are about the same in all four runs
     (-1.4e-9 to -1.7e-9 J together; the upwind convection about a third of the viscous work in every run).
   - Assessment (DERIVED from the identity): in the continuum the capillary force does exactly the work that the surface
     energy releases and the pressure does no work, so W_cap + W_press = 0; every scheme here violates it, with a sign
     and size set by the curvature delivery. A capillary force that is the variational derivative of the discrete
     surface energy (f = -sigma dA_h/dpsi, CLAUDE.md "No filtering in the production method") makes W_cap zero by
     construction; that is the route the budget points to. HYPOTHESIS until built and measured.
50. **The walls of the oscillating-droplet case, and the split of the capillary-pressure work: PRE-REGISTERED**
   (2026-12-20; supervisor: "If we have no-slip, are we not dissipating energy there? If the walls are not far enough
   away, won't this impact droplet oscillation?", and "Yes, and gather data, then try to find the reason for the
   dissipation and suggest solutions").
   - Setup difference found (MEASURED from the case files and from arXiv 2212.02904, section 3.3.6): the benchmark of
     Lippert, Tolle, Doerr and Maric uses slip walls and a box edge of 10 R; this case uses noSlip on all six walls and a
     box edge of 6 R (the nearest wall is 2 R from the interface).
   - Reference (DERIVED, the low-viscosity two-fluid formula of Miller and Scriven 1968 as used by Marston 1980 and
     Prosperetti 1980, written from memory and NOT yet checked against the papers): for l = 2, water in air, R = 1 mm,
     the decay rate is 0.38 1/s (boundary-layer term) + 5.01 1/s (bulk term) = 5.39 1/s; Lamb's rate with the water
     alone is 4.99 1/s. The air adds 8 %.
   - DERIVED estimates before the runs: the l = 2 velocity at the nearest wall is (1/3)^4 = 1.2 % of the interface
     velocity; the dissipation in the air layer on a noSlip wall is about 3e-3 of the dissipation in the water; the
     confinement changes the frequency by about (R/L)^5 = 0.4 %.
   - Arms (tree leia-amr-rp, `run_equal_mu_levelset.sh` with the new switches U_WALL and BOX_CELLS; one variable each;
     baseline: the adaptive per-cell run qvDropOscN80Cell, 26.9340 1/s):
     W1 `wallOscN80CellSlip`: U `slip` on all walls.
     W2 `wallOscN80CellBox12`: noSlip, a cube of 40 base cells (12 mm, edge 12 R) with the same base cell size 0.3 mm
     and the same finest cell size 0.075 mm, shifted so that the droplet and the cells around it stay in place.
   - PRE-REGISTERED READ-OUT:
     W-a each arm changes the damping rate by less than 1 1/s and the period by less than 0.5 %. FALSIFIED if an arm
     changes the damping rate by more than 3 1/s: the walls then carry a relevant part of the excess, the earlier
     comparisons stay valid as comparisons (all arms shared the box), and the reference rate needs the wall term.
     W-b (wrong-reason check) each arm's log shows the intended setup: the U wall type, the bounding box, the cell count.
   - The split of W_cap + W_press (new columns of `leiaKineticEnergyBudget`, on the four runs of item 49, no new run):
     P_sigma,face = sigma sum_f kappa_f phi_f (alpha_N - alpha_P) is the capillary power on the FACE FLUX; with
     div(phi) = 0 the face pressure power sum_f phi_f (p_N - p_P) is zero. The cell-based W_cap + W_press then splits into
     (i) W_sigma,face + Delta E_s: the curvature is not the derivative of the surface energy that the transport changes;
     (ii) the rest: the cell velocity and the face flux are different fields in the collocated arrangement.
     Also: the P2 moment of the delivered face curvature, k2(t), the quadrupole shape amplitude eps(t) from alpha and
     the P2 moment of the normal face velocity; the regression k2 = c0 + ca eps + cv deps/dt. Linear theory: ca = 4/R
     (per unit eps), and a velocity-proportional part cv adds the damping rate omega^2 R cv/8.
     PRE-REGISTERED: S1 the face pressure power is below 1 % of |P_sigma,face| (the check of the identity).
     S2 part (i) carries at least 2/3 of the difference of W_cap + W_press between per cell and the parallel surface
     (HYPOTHESIS H-CURV: the delivery error has a part in phase with the normal velocity). FALSIFIED if part (ii)
     carries more than 2/3: the carrier is then the collocated coupling of force and pressure, not the curvature value.
     S3 the measured cv of each run gives a rate omega^2 R cv/8 within 30 % of that run's excess of W_cap + W_press
     expressed as a rate. A failure of S3 with a pass of S2 means the error is not in the l = 2 moment.
   INTERIM RESULT of the split (MEASURED 2026-12-20, FE host, tree leia-amr-rp, the per-cell static run and the two
   interFlow runs of item 49; the parallel-surface run did not write its curvature and runs again with the cell field
   kappa written, `keOscN80QuadPSStaticK`; table `docs/sl-amr/sl-amr-technical-report/data/tables/ke_split_N80.txt`,
   script `workflow/scripts/ke_split_eval.py`, the budget CSVs `ke_budget_N80_{cell,rdf,hf}.csv` with the new columns,
   the old columns equal at tolerance 0):
   - CORRECTION of item 49. The diffuse area sigma sum |grad alpha| V is not accurate enough for the change of the
     surface energy: the area excess of the 10 % mode is 0.36 % of the area. On the heightFunction run it gives
     dE_s = -1.16e-9 J where the l = 2 moment gives -1.5e-9 J or more. I was wrong to read W_cap + W_press of item 49 as
     measured to the digits given: its values contain this error (several 1e-10 J). The split now uses a window between
     two zero crossings of the shape amplitude eps (2.3 to 21.7 ms or 23.8 ms), where the surface-energy excess is zero
     and no area measure enters: dE_k = W_visc + W_conv + W_mass + W_sigma + W_press, closed to 0.1 to 0.9 % of dE_k.
     A Basilisk session of the supervisor found the same defect with the PLIC area (0.2 to 0.5 % of the area), relayed
     2026-12-20. The order of item 49 holds (per cell a sink, heightFunction a source); the sizes change.
   - Rates gamma_x = -W_x/(4 int E_k dt) in 1/s (their sum is the decay rate of E_k at the crossings; reference
     5.39 1/s, the two-fluid formula above):
     | run | sum | viscous | convection | capillary + pressure on the cell velocity | of it: face flux (i) | cell minus face (ii) |
     |---|---|---|---|---|---|---|
     | per cell | 27.2 | 11.9 | 4.7 | +10.7 | +6.9 | +3.8 |
     | interFlow RDF | 14.9 | 10.1 | 2.8 | +1.9 | -3.1 | +5.0 |
     | interFlow heightFunction | 13.6 | 12.0 | 3.4 | -2.0 | -7.2 | +5.2 |
     (The decay rate of E_k at the crossings of the RDF run is 15.4 1/s; the rate 20.68 1/s of item 46 is the fit of the
     amplitude of alpha's mode 2. The two measures differ for this run; open.)
   - S1 PASSES: the face pressure power is 2e-8 to 7e-8 of the face capillary power; the interpolated sums equal the
     cell sums to 4e-13.
   - S2 against the heightFunction run (the pre-registered reference, the parallel surface, is not available yet):
     part (i) carries 1.26 of the difference of the capillary-pressure work between per cell and heightFunction, and
     1.16 between RDF and heightFunction; part (ii) is a sink of 3.8 to 5.2 1/s in all three runs. DERIVED: the flux has
     the term rAU_f F_f of the face force F_f itself, so (i) holds a positive work of the force on its own flux and (ii)
     removes it for the cell velocity; the two parts are not independent and their sum is the quantity to read.
   - S3 FAILS: the velocity-proportional part of the l = 2 moment of the delivered curvature gives omega0^2 cv/8 =
     -2.9 1/s (per cell), +4.2 (RDF), +1.1 (heightFunction); the per-cell sink of 10.7 1/s is not in the l = 2 moment.
     The stiffness of the moment agrees with the period: ca = 4.74 (per cell, period -4.4 %), 3.61 (RDF, +6.3 %),
     3.95 (heightFunction, +1.6 %), theory 4. The face-flux work of the smooth part of the curvature (the fit with
     P0, P2, P4) is -3.7 1/s for per cell (a source); the rest of the curvature, its grid-scale part (rms 2.3 % of
     kappa; RDF 1.5 %, heightFunction 0.8 %), is a sink of 10.6 1/s. Per half period this sink is irregular
     (+17.3, +3.1, -0.4, +9.3, -0.9 1/s for part (i)); the source of the heightFunction run is regular (-5.7 to -9.1).
   - NEW, not pre-registered (MEASURED): the viscous dissipation 2 mu D:D by region, as rates in 1/s:
     | run | water (alpha >= 0.99) | interface cells | air within 1.3 R | air beyond |
     |---|---|---|---|---|
     | per cell | 5.6 | 5.1 | 0.26 | 0.09 |
     | interFlow RDF | 4.7 | 2.8 | 0.38 | 0.20 |
     | interFlow heightFunction | 4.7 | 3.7 | 0.48 | 0.21 |
     The water carries Lamb's rate (5.0). The one layer of interface cells adds 2.8 to 5.1 1/s where the two-fluid theory
     has 0.4 for the air boundary layer; per half period this part is proportional to the mode energy (3.4 to 4.0 for
     heightFunction, 4.3 to 6.2 for per cell), so it belongs to the mode flow and is not a constant parasitic power.
     HYPOTHESIS: the tangential velocities of the two fluids differ at the interface (potential flow: by 5/3 of the
     water's tangential velocity); the one-field velocity carries this difference across the interface cells, where the
     arithmetic viscosity is 14 to 27 times the air's. The convection term (Gauss upwind) is a sink of 2.8 to 4.7 1/s
     in all three; in the continuum it is zero.
   - DERIVED from the table: with a capillary force that does no net work, the three other sinks give 15 to 17 1/s at
     N = 80 in this discretization; the heightFunction run reaches 13.6 1/s with a capillary source of 2 1/s. The
     Basilisk runs of the supervisor's other session (relayed, not run here: uniform grid, R/h = 13.3, slip walls,
     9.6 mm box) damp at 4.3 1/s with a viscous work that matches the theory and a convective work near zero.
   - interFlow RDF at N = 104 (item 46, MEASURED, COMPLETED): 7.42 1/s, period +3.7 %, six zero crossings; the ladder
     27.6, 20.7, 7.4 1/s at N = 60, 80, 104 is not regular. Not examined further.
   RESULT of the wall arms (MEASURED 2026-12-20, FE host, tree leia-amr-rp, both COMPLETED 3544 steps; screen_vector_eval.py):
   - W1 slip walls: damping 26.975 1/s, period -5.352 % (baseline 26.934 1/s, -5.348 %). W2 12 mm box: 26.961 1/s,
     -5.352 %. W-a PASSES: each arm changes the damping rate by 0.04 1/s or less and the period by 0.004 %-points.
     W-b: the logs show U `slip` on both wall entries, and the bounding box (-3 mm, 9 mm)^3 with 64000 base cells.
   - The walls of this case are not a cause of the over-damping, and the box of 6 R is wide enough. The Basilisk session
     reports the same for its solver (6 mm against 12 mm box at equal h: equal to 0.01 um in the peaks; relayed, not
     run here).
   FINAL RESULT of the split with the parallel surface (MEASURED 2026-12-21; `keOscN80QuadPSStaticK` COMPLETED, control
   2.6965 1/s PASSES; table `docs/sl-amr/sl-amr-technical-report/data/tables/ke_split_N80_item51.txt`): rates in 1/s
   between zero crossings: sum 0.55 (decay of E_k at the crossings; the amplitude fit gives 2.70), viscous 7.2,
   convection 3.3, capillary + pressure on the cell velocity -9.8 (face flux -12.9, cell minus face +3.2). S2 as
   pre-registered (per cell against the parallel surface): part (i) carries 1.08 of the difference, part (ii) -0.08:
   PASSES. The parallel surface damps at Lamb's rate only because a capillary source of 10 1/s cancels the other sinks.
51. **The face viscosity at the interface of the oscillating droplet: PRE-REGISTERED, MEASURED 2026-12-21 (P1 FALSIFIED)** (2026-12-20; follows the
   regional split of item 50: the interface cells dissipate 5.1 1/s in the per-cell run).
   - HYPOTHESIS H-MU: the excess is the shear between the two fluids carried across the interface cells with the
     arithmetic face viscosity (`geo_lin`: 14 to 27 times the air viscosity on the faces of an interface cell). Across
     a face whose normal is the interface normal the two fluids are in series, and the harmonic mean is the consistent
     face viscosity for the tangential shear.
   - Arms (tree leia-amr-rp, copies of the static uniform qvDropOscN80CellRec, per-cell delivery, the budget fields
     written; one variable: `levelSet.massFlux.viscosityFaceModel`; baseline keOscN80CellStatic, geo_lin, 26.934 1/s):
     M1 `muOscN80CellGeoBlend` geo_blend (harmonic along the interface normal, arithmetic along the tangent; 16 ranks),
     M2 `muOscN80CellGeoHarm` geo_harm (8 ranks), M3 `muOscN80CellAlgLin` alg_lin (the 2D default; 8 ranks).
   - PRE-REGISTERED READ-OUT: P1 with geo_blend the dissipation rate of the interface cells falls from 5.1 to below
     2.0 1/s and the damping rate falls by at least 3 1/s (to 23.9 1/s or less). FALSIFIED if the damping rate changes
     by less than 1 1/s or the interface-cell dissipation stays above 4 1/s: the excess is then not set by the face
     viscosity. P2 geo_harm lowers the interface-cell dissipation at least as much as geo_blend. P3 (reported, no
     prediction): alg_lin; the water dissipation (5.6 1/s), the capillary-pressure work and the convective work of
     each arm; the spurious-current level is not available on this case. Wrong-reason check: a lower damping with a
     HIGHER kinetic energy in the air or a growing parasitic velocity is no gain; the regional kinetic energy is read.
   RESULT (MEASURED 2026-12-21, FE host, tree leia-amr-rp, all three COMPLETED 3544 steps; table `ke_split_N80_item51.txt`).
   Rates in 1/s between zero crossings; damping = the amplitude fit of screen_vector_eval.py:
   | arm | damping | period | viscous work | 2 mu D:D, interface cells | convection | capillary + pressure |
   |---|---|---|---|---|---|---|
   | geo_lin (baseline) | 26.93 | -5.35 % | 11.9 | 5.1 | 4.7 | +10.7 |
   | geo_blend | 25.22 | -5.88 % | 11.7 | 7.6 | 6.5 | +6.6 |
   | geo_harm | 22.63 | -6.09 % | 9.7 | 10.5 | 8.9 | +3.4 |
   | alg_lin | 26.35 | -4.76 % | 10.1 | 2.8 | 4.0 | +11.3 |
   - P1 FALSIFIED: geo_blend lowers the damping by 1.7 1/s (3 was needed) and the dissipation of the interface cells
     RISES from 5.1 to 7.6 1/s (below 2.0 was predicted). I was wrong about the mechanism: a lower face viscosity
     raises the shear in the interface cells by more than it lowers the viscosity. P2 holds for the damping only
     (geo_harm -4.3 1/s) and fails for the interface-cell dissipation (10.5 1/s).
   - What changes with the face viscosity is the capillary-pressure work (10.7, 6.6, 3.4 1/s), while the convective
     work rises (4.7, 6.5, 8.9 1/s) and the period error grows. The wrong-reason check applies: geo_harm is no clean
     gain. alg_lin has the lowest interface-cell dissipation (2.8 1/s) with the same damping as geo_lin.
   - The dissipation of the interface cells is not a fixed property of the one-field viscous term: it is 1.9 1/s with
     the parallel surface, 2.8 with alg_lin and with interFlow RDF, 3.7 with interFlow heightFunction, 5.1 per cell with
     geo_lin, and 0.49 in Basilisk (relayed). It follows the curvature delivery and the face viscosity. Open.
52. **The delivered face curvature against the exact curvature of the fitted ellipsoid: MEASURED 2026-12-20/21** (supervisor:
   "we know for Lamb exact curvature, which can be extended to a family of ellipsoids, and compared to our own values
   we got at face centers so that we see what is happening"). A read-only diagnostic on finished runs, not
   pre-registered. `leiaKineticEnergyBudget` writes `kappaError.csv` and, with -dumpEvery, the interface faces; scripts
   `workflow/scripts/kappa_error_eval.py` and `kappa_faces_harmonics.py`; tables `kappa_error_N80.txt`,
   `kappa_error_harmonics_N80_{cell,hf}.txt`. Reference: the ellipsoid with the second moments of alpha, its mean
   curvature at the closest point of the face centre; dk = delivered - exact.
   - The reference is validated by an independent method: the interFlow heightFunction curvature has an l = 2
     stiffness error of -0.000 and a velocity-proportional part of +0.4 1/s against it.
   - The exact curvature does almost no net work on the face flux of the level-set runs between zero crossings:
     -0.8 (per cell), -0.7 (parallel surface), -0.4 1/s (geo_harm). The CSF force with the exact curvature is
     energy-neutral on the solver's own fluxes; the face-flux capillary defect IS the curvature error. (interFlow:
     -3.4 and -2.6 1/s.)
   - Per cell, the error has three parts. (a) A uniform bias that grows in time, +0.2 % of kappa at 2.5 ms, +1.1 % at
     22.5 ms; it does no work (the pressure absorbs it). (b) The l = 2 part: stiffness +17 % (the period error), its
     velocity-proportional part +3.2 1/s. (c) A grid-scale part: rms 2.0 to 3.3 % of kappa from 2.5 ms on. Smooth
     functions on the sphere up to degree 12 (non-axisymmetric included) remove 6 % of its rms: it is grid-scale, and
     it carries the sink (+7.5 1/s on the dumped times, +10.6 1/s in the budget). Its correlation with the signed
     distance of the face centre from the interface grows from 0.07 to 0.42: the delivered curvature rises by about
     2 % of kappa per cell from the water side to the air side.
   - Parallel surface: the l = 2 moment has a velocity-proportional part of -15 1/s (the curvature lags the shape) and
     a stiffness error of +12 %; the smooth part of its error is a source of 17.6 1/s, its grid-scale part a sink of
     5.3 1/s. Its good damping rate is the sum of a lagging curvature and the other sinks.
   - The grid-scale part is a sink in every level-set run (5.3 to 12.2 1/s) and a source in both interFlow runs
     (-4.3, -4.5 1/s).
53. **The side-scaled fit and the wide fit: static tests, MEASURED 2026-12-20 (T1 FALSIFIED)**. Laptop linear response
   (`curvature_linear_response.py --kinds sp1,sp2,w5,w5s`) and the transported fields of keOscN80CellStatic at 0 to
   22.5 ms (`side_scaled_fit_test.py`, read-out T0 to T2 in its header, written before the run on transported data;
   table `side_scaled_fit_N80.txt`).
   - Side-scaled fit: the zero set is invariant under psi -> F(psi); the inverse map on the positive side is written
     with the data, q = psi + gamma1 psi+ (+ gamma2 (psi+)^2), linear in the gammas, one least-squares problem on the
     same 26 neighbours. Linear response on a SHARP kink at R/h = 13.3 and 22.7: per cell S = 1.23, 1.60 (rest 0.83,
     1.38, growing); one term 0.77, 0.84 (rest 0.21, 0.17); two terms 0.92, 0.97 (rest 0.12, 0.10); equal to the
     per-cell fit on a smooth field and exact on a quadric.
   - On the transported fields: T0 PASSES (equal at t = 0). T1 FALSIFIED: the one-term fit removes the uniform bias
     (+0.0039 to +0.0218 becomes -0.0010 to +0.0012 in dk R) and halves the gradient across the interface, but the
     grid-scale rms does not fall (0.039 to 0.065 against 0.038 to 0.048), and the stiffness error is irregular. The
     two-term fit is not robust (rms 0.037 to 0.071, no value at 17.5 and 22.5 ms). The bias is the kink of |grad psi|;
     the grid-scale part is not.
   - Wide fit (the anchored quadric on the 5 x 5 x 5 block, 124 neighbours; NOT pre-registered): grid-scale rms 0.033
     to 0.048, as the 27-point fit. A fit with a much lower noise gain reads the same error, so the grid-scale part is
     not noise of the estimator; it is in the transported field next to the zero set.
   - DERIVED: a curvature error of 2 % of kappa at a wavelength of 4 h is a position error of the zero set of 1e-3 h
     at R/h = 13.3. Assessment: another quadric fit of the same psi does not remove the capillary sink. Open, in this
     order: (1) the coupled run with the exact ellipsoid curvature (an oracle switch): does the closed loop then lose
     the 7 to 11 1/s; (2) psi written every 20 steps, so that any curvature can be scored by its face-flux work on the
     recorded trajectory; (3) whether the zero set itself is corrugated (the zero-set paraboloid of item 28 against the
     ellipsoid reference).
   - NOT DONE: the session stopped at about 22:00 UTC on 2026-12-20 and resumed at 07:45 UTC; the oracle run and the
     coupled tests planned for the night did not start.
54. **The oracle run with the exact ellipsoid curvature, and psi every 20 steps: PRE-REGISTERED, MEASURED 2026-12-21 (the oracle run DIVERGED; R1 to R3 void)** (2026-12-21; supervisor:
   "yes, start the oracle run and the psi re-run").
   - Oracle: a diagnostic branch of the delivery switch, `curvatureExtension fittedEllipsoid`
     (`fittedEllipsoidCurvature.H`): per support cell the mean curvature of the ellipsoid with the centroid and the
     second moments of alpha (frame of the coordinate axes) at the closest point of the cell centre; the face value is
     the linear interpolate, as the per-cell delivery. Not a method: it holds for this symmetric case only. It follows
     the existing switch of the solver (an if-chain, a known break of the extension rule); inert unless selected.
   - Tree `leia-amr-or` = the sources of leia-amr-rp plus the four solver files; leia-amr-rp is not rebuilt (its
     binaries run `keOscN80CellStaticPsi`).
   - Arms (static uniform N = 80, copies of qvDropOscN80CellRec, the budget fields written):
     O0 control `orOscN80CellCtl`: per cell in the new tree, 8 ranks, to 1.5 ms; every column of the solver CSV equal
     to keOscN80CellStatic at tolerance 0 (timing columns excluded).
     O1 `orOscN80Oracle`: fittedEllipsoid, 16 ranks, to 25 ms.
     P `keOscN80CellStaticPsi` (tree leia-amr-rp, 8 ranks): the per-cell run again with psi and kappa every 20 steps;
     control: the solver CSV equal to keOscN80CellStatic at tolerance 0.
   - PRE-REGISTERED READ-OUT of O1 (baseline per cell: damping 26.93 1/s, sum of the rates 27.2, face-flux capillary
     work +6.9, capillary + pressure on the cell velocity +10.7, viscous 11.9, convection 4.7, period -5.35 %):
     R1 the face-flux capillary work lies within +-2 1/s and the capillary-pressure work on the cell velocity between
     +2 and +6 1/s (the cell-minus-face part alone).
     R2 the damping rate lies between 17 and 22 1/s (27.2 minus the curvature-error work of 7.7; the three other sinks
     stay). FALSIFIED above 24 1/s: the closed loop then makes the capillary sink by another path than the value of the
     curvature at the faces. Below 14 1/s: the viscous work of the interface cells or the convective work was driven
     by the curvature error too (read from the regions).
     R3 the period lies within 1.5 % of Lamb (the l = 2 stiffness is exact).
     Wrong-reason check: the oracle gives no restoring force to any shape but the fitted ellipsoid, so a corrugation
     of the zero set can grow freely; the largest velocity, the volume error and the band error of |grad psi| are read
     against the per-cell run, and a growth of the largest velocity by more than 10 times voids R1 to R3.
   RESULT (MEASURED 2026-12-21, FE host; table `docs/sl-amr/sl-amr-technical-report/data/tables/oracle_fitted_ellipsoid_N80.txt`):
   - Build: Allwmake rc 0, the binary holds the oracle strings. O0 PASSES: 213 rows, every column equal as text to
     keOscN80CellStatic. P (psi every 20 steps): COMPLETED 3544 steps; control PASSES: 3544 rows, every column equal
     as text to keOscN80CellStatic (the timing columns excluded); 21 GB on the FE host.
   - O1 DIVERGED at step 2443 (17.2 ms, sigFpe). The wrong-reason check applies, so R1 to R3 are VOID: the interface is
     not held. The phase volume rises by 1.1 % by 16.9 ms (per cell 0.2 %), the support cells rise from 6960 to 8384,
     and the product of the fitted semi-axes ends 16 % above R^3 (1.103, 1.026, 1.026 mm): the second moments of alpha
     grow because the zero set corrugates. The largest velocity is 1.2 to 2.5 times the per-cell run's from 1.4 ms on.
   - Readable before that, between the crossings at 2.1 and 14.1 ms, with this caution: the kinetic-energy peaks are
     3.02, 2.68, 2.70, 2.28e-9 J (decay rate 10.5 1/s, per cell 25.5); viscous 10.4, convection 4.2, capillary +
     pressure -3.4 1/s (the grid-scale part of the curvature -0.2); period -1.8 % (per cell -4.4 %).
   - DERIVED: the exact curvature of the fitted ellipsoid gives no restoring force to a grid-scale deformation of the
     zero set, and such a deformation then grows until the run stops. So the transport (or the flow near the
     interface) excites grid-scale deformations of the zero set all the time, and in the per-cell run the grid-scale
     part of the curvature is at least partly the response to a real corrugation, not only an error of the estimator.
     The capillary sink of the per-cell run is then the work that holds the zero set smooth. This agrees with item 53
     (a fit with a lower noise gain reads the same grid-scale curvature).
   - HYPOTHESIS H-TRANSPORT-KINK (not tested): the semi-Lagrangian step interpolates psi with a smooth quadric across
     the jump of |grad psi| at the zero set (40 % at 3 ms, item 36). The fitted gradient is then a blend of the two
     sides that depends on where the zero set lies in the stencil, so the zero set moves with a speed error that is
     locked to the mesh. DERIVED size: over a displacement of one cell the position error is of the order J h times
     the relative variation of the blend, about 0.4 x 0.05 h = 2e-2 h, against the 1e-3 h that the measured grid-scale
     curvature needs. Test: the side-scaled fit of item 53 in the transport (exact for a quadric with a different
     scale on each side), first on the recorded velocity with `leiaReplaySLAdvection`, read-out the grid-scale rms of
     the curvature against the fitted ellipsoid.
55. **The benchmark's own oscillating-droplet setup: examined 2026-12-22; its case with our interFlow build PRE-REGISTERED, MEASURED (V1 PASSES)**
   (supervisor: "if our version of interFlow overdamps similarly to the SLLS solver, then the semi-lagrange advection is
   not the reason. Pull the zip archive from the benchmark pre-print and examine the test case setup").
   - Archive: TUdatalib doi:10.48328/tudatalib-989, sepMultiphaseFoam.tgz (36.8 MB, fetched on the FE host); the
     OpenFOAM/TwoPhaseFlow template `Setups/OpenFOAM-TwoPhaseFlow-setups/cases/hydrodynamic/oscillatingDroplet3D` and
     the published curves `benchmark-vof-evaluation/data/hydrodynamic/oscillatingDroplet3D/*.csv`.
   - MEASURED differences between the archive's setup and our interFlow and level-set runs (no error found in ours):
     | | archive | ours |
     |---|---|---|
     | momentum time scheme | Euler | backward |
     | div(rhoPhi,U) | Gauss limitedLinearV 1 | Gauss upwind |
     | outer / pressure correctors | 1 / 3 | 3 / 2 |
     | time step | the capillary limit sqrt((rho1 + rho2) h^3/(2 pi sigma)), scale 1 | 0.23 of that value |
     | walls, box edge | slip, 10 R | noSlip, 6 R (item 50: no effect) |
     | radius, initial amplitude | 0.5 mm, 5 % | 1 mm, 10 % |
     | R/h | 5, 10, 20 | 10 to 37 |
     | interFlow curvature | fitParaboloid, RDF | RDF, heightFunction |
     | measure | interfaceHeight along x through the origin (a mesh edge) | mode 2 of the interface |
     Two inconsistencies of the archive that do not touch water-air: sigma of gearoil-air is 32.9e-3 in the time-step
     rule and 30.0e-3 in transportProperties; the header comment of setAlphaFieldDict notes that the origin of the
     ellipsoid is not read (the droplet is at the origin of the mesh, so it has no effect).
   - MEASURED from the published curves (water-air; fit a = c + A exp(-g t) cos(w t + phi), t > 0.5 ms; Lamb 20.0 1/s,
     two-fluid formula 21.3 1/s), the damping rate over Lamb's at R/h = 5, 10, 20:
     Basilisk 0.17, 1.31, 0.98; interFlow-RDF 5.7, 2.9, 1.67; interFlow-fP 11.5, 3.8, 1.42; interIsoFoam 6.2, 3.0,
     -0.7 (the amplitude grows at resolution 200); interFoam 6.6, 13.7, 5.1. The RDF curve of the paper's figure 14a
     does decay (58 1/s); it has the largest amplitude (A/R = 0.075 for an initial 0.05) and a mean 2.8 % below R.
     Ours, as rate over Lamb: interFlow RDF 4.1 (R/h = 13.3, amplitude fit) and 1.5 (17.3); interFlow heightFunction
     2.6 (13.3); per cell 5.4, 3.5, 3.0, 2.4 at R/h = 13.3, 22.7, 29.3, 37.3; parallel surface 0.5 to 0.8.
   - DERIVED: the over-damping of interFlow at R/h of 10 to 13 by a factor of 3 to 4 is in the published data too; our
     interFlow runs agree with it in size and in the fall with resolution. The per-cell delivery is worse than interFlow
     at equal R/h and converges more slowly (3.5 at R/h = 22.7 against 1.4 to 1.7 at R/h = 20).
   - PRE-REGISTERED run (`workflow/scripts/run_benchmark_oscillating_droplet.sh`, read-out V1 in its header): the
     archive's template rendered without change (water-air, resolution 100, RDF and fitParaboloid, 18 ranks, simple
     (2 3 3)) with our interFlow build; V1: the fitted rate within 15 % of the published curve (58.1 and 75.6 1/s),
     c/R within 0.005, the period within 1 %-point.
   RESULT V1 (MEASURED 2026-12-22, FE host, tree leia-amr-rp, both runs COMPLETED 1210 steps; the template needed no
   edit; `workflow/scripts/benchmark_osc_fit.py`): V1 PASSES.
   | curve | rate (1/s) | c/R | A/R | period against Lamb |
   |---|---|---|---|---|
   | published interFlow-RDF | 58.1 | 0.9722 | 0.0750 | +2.26 % |
   | ours, RDF | 58.1 | 0.9722 | 0.0750 | +2.26 % |
   | published interFlow-fP | 75.6 | 0.9927 | 0.0510 | -4.92 % |
   | ours, fitParaboloid | 77.7 | 0.9927 | 0.0509 | -4.83 % |
   Our RDF run equals the published curve to 4e-10 R at every one of the 1210 steps; fitParaboloid differs by at most
   3.2e-3 R (rms 8e-4 R). Our TwoPhaseFlow build is the benchmark's interFlow, so the over-damping of our interFlow
   runs is not an error of the build or of the setup.
56. **One semi-Lagrangian step across the jump of |grad psi|: static test, PRE-REGISTERED, MEASURED 2026-12-22 (D1 SUPPORTED)**
   (`workflow/scripts/sl_step_kink_defect.py`, read-out D1, D2 in its header, committed before the run; psi and U of
   keOscN80CellStaticPsi at six times; output on the FE host `logs/ke56_kink_defect.txt`, the numbers here).
   - For the cells within one cell of the zero set: the new value at the departure point from the production quadric
     and from the one-term side-scaled quadric of item 53; e = their difference over |grad psi| times the normal
     displacement of the step.
   - RESULT: rms of e over the cells with |d| < 0.5 h: 0.95, 1.07, 2.37, 2.50, 2.04 % at 1.0, 2.5, 5.2, 10.0, 14.7 ms
     (4.5 % at 20.0 ms, where the displacement of the step is 6 times smaller); rms of gamma 0.027 to 0.112. D1
     SUPPORTED (1 % or more after 2.5 ms). D2: the mean of e has opposite signs on the two sides of the zero set
     (+0.0184 at -0.5 h to 0, -0.0189 at 0 to 0.5 h, at 5.2 ms) and changes sign with the phase of the motion.
   - DERIVED: a speed error of +-e0 on the two sides gives the zero set a position error e0 (1 - 2 s) per unit
     displacement, s the position of the zero set between the two cell centres; over the crossing of a cell this is a
     ripple of amplitude e0 h/4 = 5e-3 h for e0 = 0.02, locked to the mesh. The measured grid-scale curvature needs
     1e-3 h at a wavelength of 4 h. The test compares two fits; it does not show which one is right (item 53: the
     side-scaled fit removes the uniform curvature bias, so it represents the jump).
   - The kinematic piecewise potential flow of item 42 (qvPotOscN80, same harness, NOT pre-registered) is not a clean
     discriminator: at the largest deformation the per-cell curvature has a grid-scale rms of 1.2 to 1.3 in dk R,
     because the prescribed velocity has a tangential jump on the fixed mean sphere, which the zero set crosses; at the
     whole periods the rms is 0.0018, 0.0026, 0.0052, 0.0078 (t = 1, 2, 4, 6 tau), a part that does not return and
     grows by 0.0013 per tau.
57. **The side-scaled fit in the transport on the recorded velocity: PRE-REGISTERED, MEASURED 2026-12-22 (Y1 FALSIFIED, with the caution of the confound)** (2026-12-22; supervisor: "Do this
   with a separate answer"). New reconstruction class `cubicLatticeSideScaled` (libleiaSemiLagrangian, derived from
   `cubicLatticeWallTensorKeptInflow`, selected by its word, inert otherwise): only evaluateRaw() changes, in the cubic
   cells whose 27-point lattice holds both signs of psi (3 points or more on each side, 0.2 < 1 + gamma < 5, counted in
   the log); walls, level changes and 2D keep the production fit. Tree leia-amr-or (Allwmake rc 0; the library holds
   the class). Runs: `workflow/scripts/run_sl_side_scaled_replay.sh` (read-out Y0 to Y3 in its header), the control
   `qvDropOscN80CellReplay_cleanOr` and the arm `qvDropOscN80CellReplay_sideScaled`, 8 ranks each.
   RESULT (MEASURED 2026-12-22, FE host, tree leia-amr-or, both replays COMPLETED in 15 min; table
   `docs/sl-amr/sl-amr-technical-report/data/tables/side_scaled_replay_N80.txt`; the one-step table of item 56 is
   `sl_step_kink_defect_N80.txt`):
   - Y0 PASSES: the control equals the clean replay of item 43 in psi at all ten write times (difference 0).
   - Y1 FALSIFIED as written: the grid-scale rms of the per-cell curvature of the side-scaled replay is HIGHER than the
     control's at every write time, and the gap grows: 0.058, 0.062, 0.123, 0.101, 0.123, 0.182, 0.215, 0.302, 0.240,
     0.251 against 0.050, 0.057, 0.062, 0.055, 0.069, 0.057, 0.071, 0.083, 0.071, 0.083 (dk R, at 2.5 to 25 ms). The
     uniform bias falls (+0.005 against +0.026 at 25 ms). psi of the two replays differs in the band by an rms of
     0.002 to 0.016 h.
   - Y2 PASSES: the shape amplitude eps of the two replays agrees within 0.0008 (0.8 % of the initial 0.1).
   - Y3 PASSES: gamma out of bounds in 0, 8 and 48 of about 6700 cells with both signs (at most 0.7 %); the rms of
     gamma rises to 0.15, its largest value to 0.92. 1350 to 1520 cells with both signs keep the production fit
     (fewer than 3 points on a side).
   - Instrument note: with alpha from psi (a replay stores psi only) the measure reads 0.057 and 0.071 on the coupled
     run where it reads 0.043 and 0.046 with the stored alpha; both replays use the same rule, so the comparison holds
     and the absolute values are high by 30 to 50 %.
   - Assessment. The replay does not support H-TRANSPORT-KINK. The caution written before the run applies and limits
     the verdict: the recorded velocity holds the capillary response to the corrugation of the original run, and a
     transport that makes a different corrugation gets no restoring force in a replay (the oracle run of item 54
     diverged for the same reason). The second reading is a defect of the candidate: the scale gamma is fitted per
     cell and 1 in 5 cells with both signs keeps the production fit, so neighbouring cells copy values from different
     data models. The closed-loop run of item 58 separates the two readings.
58. **The side-scaled fit in the transport of the coupled run: PRE-REGISTERED, MEASURED 2026-12-22 (Z1 FALSIFIED; the period error falls to -0.7 %)** (2026-12-22). One variable against
   keOscN80CellStatic: `levelSet.semiLagrangian.reconstruction cubicLatticeSideScaled` (the curvature functions of
   the class are the production ones). Static uniform N = 80, 16 ranks, tree leia-amr-or (control O0 of item 54: the
   per-cell run of this tree equals keOscN80CellStatic over 213 steps), the budget fields written, `muf` and all
   other settings as the baseline; run `srOscN80CellSideScaled` by `run_equal_mu_levelset.sh` with SL_RECON.
   PRE-REGISTERED READ-OUT (baseline: damping 26.93 1/s, capillary + pressure +10.7 1/s, grid-scale curvature rms
   0.046 in dk R, period -5.35 %, volume error 2.45e-3):
   Z1 SUPPORTED if the damping rate falls to 22.9 1/s or less AND the capillary-pressure work falls to +6 1/s or
   less. FALSIFIED if the run diverges, or the damping rate changes by less than 1 1/s or rises, or the grid-scale
   curvature rms (kRms R of the budget post-processor) is above the baseline's: the side-scaled transport is then no
   fix, and H-TRANSPORT-KINK is closed for this candidate.
   Z2 (reported) the period, the volume error, the band error of |grad psi|, the rms of gamma, the cells out of bounds.
   RESULT (MEASURED 2026-12-22, FE host, tree leia-amr-or, COMPLETED 3544 steps in 57 min; table
   `docs/sl-amr/sl-amr-technical-report/data/tables/side_scaled_coupled_N80.txt`):
   | | production fit | side-scaled fit in the transport |
   |---|---|---|
   | damping rate (amplitude fit), 1/s | 26.93 | 38.29 |
   | decay of E_k at the crossings, 1/s | 25.5 | 34.7 |
   | capillary + pressure work, 1/s | +10.7 | +14.6 |
   | viscous work, 1/s | 11.9 | 14.2 |
   | convective work, 1/s | 4.7 | 5.6 |
   | period against Lamb | -5.35 % | -0.72 % |
   | l = 2 stiffness of the delivered curvature (theory 4) | 4.74 | 4.22 |
   | volume error at 25 ms | 2.45e-3 | 1.13e-3 |
   | band error of |grad psi| | 0.122 | 0.102 |
   | grid-scale curvature rms (kRms R) | 0.046 | 0.046 |
   - Z1 FALSIFIED: the damping rate RISES by 11.4 1/s and the capillary-pressure sink rises. H-TRANSPORT-KINK is closed
     for this candidate: the smooth quadric across the jump of |grad psi| in the transport is not the source of the
     over-damping. I was wrong about the source of the capillary sink.
   - Z2: the period error falls from -5.35 % to -0.72 % and the volume error halves. So the transport across the jump
     IS the source of most of the period error and of half of the volume error: an error in phase with the shape, which
     changes the stiffness and not the damping. gamma: rms 0.03 to 0.18, largest 2.5; out of bounds in at most 32 of
     about 6700 cells; 1300 to 1620 cells with both signs keep the production fit.
   - Assessment: the candidate as built is no method (the damping is worse), but it separates two defects that were
     read as one. The period error is a transport error at the jump and can be removed there. The excess damping is
     not; with item 55 (interFlow over-damps by the same factor in the published data) and item 50 (viscous,
     convective and cell-to-face sinks of 14 to 20 1/s in every OpenFOAM-type run) the remaining candidates are in the
     coupled step near the interface, which the level-set and the VOF runs share.
59. **The benchmark's interFlow case with single changes: PRE-REGISTERED** (2026-12-24; supervisor: "yes, run the benchmark
   interFlow case with single changes with a sub-agent").
   - Baseline: the archive's case of item 55 (water-air, resolution 100, R/h = 10, RDF, 18 ranks, dt = 1.6533e-5 s,
     Euler, limitedLinearV 1, nOuterCorrectors 1, nCorrectors 3), rate 58.1 1/s = 2.9 times Lamb's 20.0 1/s, c/R 0.9722,
     period +2.26 %. `workflow/scripts/run_benchmark_oscillating_droplet.sh` with the new switches BM_DIV, BM_DDT,
     BM_DT_DIV, BM_OUTER, BM_CORR, BM_STF, BM_KE_FIELDS; unset switches leave the archive's case unchanged.
   - Arms, one variable each against the baseline (tree leia-amr-rp, the FE host, 18 ranks as the archive):
     B0 the baseline with the budget fields written. B1 div(rhoPhi,U) Gauss upwind. B2 ddtSchemes default backward.
     B3 the time step divided by 4 (1.6533e-5/4 = 4.1332e-6 s). B4 nOuterCorrectors 3 and nCorrectors 2. B5 B1 to B4
     together (our settings on the archive's case). B6 the baseline with surfaceTensionForceModel heightFunction (the
     TwoPhaseFlow build with that model). B7 (B6 with B1 to B4) only if time allows.
   - DEVIATIONS from the request, decided before any run: (1) B3 divides the step by 4, not by 1/0.2323 = 4.30 (our
     ratio), so that every arm writes its fields at exactly the same instants. (2) The budget fields are written
     every 5 archive steps, not every 10: the powers oscillate at twice the mode frequency (period 1.46 ms), and 10
     steps give 8.8 samples per cycle; 5 steps give 17.6, and the nearest sample to a zero crossing of the shape then
     holds less than 1 % of the mode energy as surface energy.
   - Measures: `benchmark_osc_fit.py` on the interfaceHeight output (rate, c/R, A/R, period); the budget of
     `leiaKineticEnergyBudget -viscous interFlow -kappaf Kf_ -alpha alpha.dispersed` with `ke_split_eval.py` (rates
     -W_x/(4 int E_k dt) between zero crossings) and `kappa_error_eval.py --h=5e-5 --omega0=2158.7`.
   - DERIVED before the runs, the time coupling of interface and momentum as a linear oscillator (x the shape, v its
     rate, theta = omega dt, omega = 2158.7 rad/s, theta = 0.0357 at the archive's step):
     archive (Euler, one outer iteration): x_{n+1} = x_n + dt v_n, v_{n+1} = v_n - omega^2 dt x_{n+1}; the roots
     have |z| = 1: no damping from the coupling at any step.
     backward with one outer iteration: (3 z - 1)(z - 1)^2 = -2 theta^2 z^2, |z| = 1 + theta^2/4: GROWTH at the rate
     omega^2 dt/4 = 19.3 1/s.
     Euler with converged outer iterations (the interface moved with the new flux): |z| = 1 - theta^2/2: damping
     omega^2 dt/2 = 38.5 1/s. backward with converged outer iterations: damping omega^2 dt/4 = 19.3 1/s, and 4.8 1/s at
     a quarter of the step. HYPOTHESIS: three outer iterations are close to converged for this coupling.
   - PRE-REGISTERED PREDICTIONS (a change of the rate below 5 % of the baseline rate, 2.9 1/s, counts as no effect):
     P-B0 the major semi-axis equals the run of item 55 at every step (largest difference below 1e-9 R); the energy
     identity between zero crossings closes to 3 % of dE_k. A failure of the first part voids all arms.
     P-B1 upwind RAISES the rate by 5 to 20 1/s, and at least 60 % of the change is in the convective work (item 50:
     the upwind convective sink is 0.6 Lamb at R/h = 13.3). FALSIFIED if the rate changes by less than 2.9 1/s or falls.
     P-B2 backward LOWERS the rate by 10 to 25 1/s (the growth of 19.3 1/s of the oscillator model). FALSIFIED if the
     rate changes by less than 2.9 1/s or rises.
     P-B3 a quarter of the step with Euler: the oscillator model gives no change; the cell-minus-face part (ii) is
     proportional to the step by the hypothesis of item 50, so the rate FALLS and part (ii) falls by 2 times or more.
     FALSIFIED if part (ii) falls by less than 1.5 times.
     P-B4 three outer iterations RAISE the rate by 20 to 40 1/s (the damping of 38.5 1/s of the converged Euler
     coupling). FALSIFIED if the rate changes by less than 2.9 1/s or falls.
     P-B5 the rate lies between 60 and 90 1/s (upwind 5 to 20, the converged backward coupling at a quarter step 4.8).
     P-B6 heightFunction: the rate is at least 20 % below the baseline's, c/R at least 0.99, the period error below
     1.5 % in size (item 49: 2.6 against 4.1 Lamb at R/h = 13.3).
     The time-coupling changes of B2 and B4 do not appear in a budget term that is evaluated at one instant; they are
     read in the residual of the energy identity between crossings (reported).
   LAUNCH RECORD (2026-12-24): NOT STARTED. The FE host did not answer from 16:35 to 17:10 CET (connection timed out,
   eight attempts); no arm ran and no number exists. The run script with the switches and the pre-registration are
   committed; the chain driver and the evaluation script for the FE host are prepared outside the repository (they
   hold the core sets of the host). Plan: slot 0-17 runs B5; slot 24-41 runs B0, B1, B2, B4, B6, B3; each arm is
   post-processed on its slot and its field dumps are removed (B0 keeps them).
60. **The two parts of the viscous work, Laplacian and transpose: PRE-REGISTERED, MEASURED 2026-12-24 (the transpose part is minor)** (2026-12-24; supervisor: "Basilisk
   does not have the term mu . (grad v)^T, does it? Is this where overdamping in OpenFOAM comes from").
   - MEASURED from the Basilisk source (basilisk.fr, viscosity.h and two-phase-generic.h, read 2026-12-24): Basilisk
     solves div(mu (grad u + grad u^T)) implicitly in the multigrid solve, with the factor 2 on the normal faces and the
     cross terms mu (du/dy + dv/dx) on the transverse faces from the four values around the face, mu on the faces as
     the arithmetic mean in f; no switch removes the cross terms. So the term exists in Basilisk. The difference to
     OpenFOAM and to our solver is the form: here the transpose part is explicit and built from cell gradients that
     are interpolated to the faces (`fvc::div(muf (S_f . dev2(T(interpolate(grad U)))))`; interFlow:
     `fvc::div(S_f . interpolate(mu dev2(T(grad U))))`).
   - HYPOTHESIS H-TRANSPOSE: this explicit wide form of the transpose part, at the jump of mu, makes the viscous
     work of the interface cells (5.6 1/s per cell, 5.9 1/s interFlow heightFunction at N = 80, item 50).
   - Diagnostic on stored fields, no new run: `leiaKineticEnergyBudget` writes the work of the two parts per region
     (columns PviscLap*, PviscT*; option -out keeps the existing CSV). Runs keOscN80CellStatic and ifKeOscN80HF,
     window between zero crossings, rates -W/(4 int E_k dt).
   - PRE-REGISTERED: T1 SUPPORTED if the transpose part carries at least half of the viscous work of the interface
     cells in both runs. FALSIFIED if it carries less than 20 % in both: the excess is then in the Laplacian part
     (the face viscosity and the velocity jump), and the form of the transpose part is not the cause.
     T0 (check) the two parts add up to the written total to round-off.
   RESULT (MEASURED 2026-12-24, FE host; the post-processor built in tree leia-amr-or, the binaries of leia-amr-rp
   untouched; `workflow/scripts/visc_split_eval.py`, table `docs/sl-amr/sl-amr-technical-report/data/tables/visc_split_N80.txt`).
   T0 PASSES (1e-12). Viscous work in 1/s, total = Laplacian part + transpose part:
   | region | per cell | interFlow heightFunction |
   |---|---|---|
   | water | 5.69 = 5.68 + 0.01 | 1.32 = 0.95 + 0.37 |
   | interface cells | 5.63 = 4.82 + 0.82 | 5.93 = 4.28 + 1.66 |
   | air within 1.3 R | 0.57 = 0.58 - 0.01 | 4.59 = 3.89 + 0.70 |
   | all | 11.92 = 11.10 + 0.82 | 11.96 = 9.23 + 2.73 |
   T1 NOT SUPPORTED: the transpose part carries 14 % (per cell) and 28 % (interFlow) of the viscous work of the
   interface cells, below the half that was needed; it is not below 20 % in both, so the read-out is not "falsified"
   as written. The reading is clear all the same: 72 to 86 % of the viscous work of the interface cells is in the
   Laplacian part. The explicit transpose part is a minor contributor (0.8 and 2.7 1/s of 12), not the cause of the
   excess. DERIVED: Basilisk has the same Laplacian part with the same arithmetic face viscosity and 0.49 1/s in the
   interface cells (item 50, relayed), so the difference is the velocity field in the interface cells (a strain rate
   squared 6 to 10 times larger here), not the form of the viscous operator. HYPOTHESIS, open: the cause of that
   strain (the momentum formulation with the density jump, the collocated coupling, or grid-scale velocity from the
   capillary force).

61. **The benchmark drop oscillates about an oblate shape; test of the decomposition: PRE-REGISTERED** (2026-12-24, found
   in the read-out of item 59, before its record).
   - MEASURED (arms B0 to B5 of item 59, `keBudget.csv`, shape amplitude eps = 5 Q20/(4 pi R^5) about the x axis,
     fit eps = c + A exp(-g t) cos(w t + phi)): every arm has c = -0.026 to -0.027 and A = 0.075, with eps(0) = 0.046.
     The drop starts 5 % prolate along x and oscillates about a shape that is 2.7 % oblate along x. The fit of the
     major semi-axis of the function object gives the same (c/R = 0.972, A/R = 0.075), and so does the published
     interFlow-RDF curve of the benchmark (item 55). The published interFlow curve with fitParaboloid does not
     (c/R = 0.993, A/R = 0.051). The level-set runs and the interFlow runs at N = 80 (scotch, 8 ranks) have evenly
     spaced zero crossings (item 50).
   - MEASURED: the l = 2 moment of the face curvature `Kf_` has a constant part, k2 R = 0.102 + 3.84 eps (rms
     5.5e-3; Lamb: 4 eps). It is zero at eps = -0.0266, which is the centre of the oscillation. Gravity is zero, the
     centroid stays within 2e-12 m, the cells are cubes.
   - MEASURED (faces of B0 at t = 0.33 and 0.58 ms against the fitted ellipsoid, `workflow/scripts/benchmark_seam_bins.py`): the error of
     the curvature is a smooth pattern in the polar angle about x, -0.07 to -0.09 over R for |cos theta| < 0.6 and
     +0.03 to +0.04 for |cos theta| > 0.8, at the instant when the shape is a sphere too. It is NOT a step at the
     plane x = 0: the prediction written in the read-out script (bins |x| <= 1.5 h lower by more than 0.05 than
     the next bins) is falsified.
   - The only property of the case that singles out the x axis at the instant of the sphere is the decomposition
     simple (2 3 3): the plane x = 0 is the one processor boundary through the drop.
   - HYPOTHESIS H-DECOMP: the constant l = 2 part of the curvature of the RDF model comes from the decomposition.
   - Arms, each equal to B0 (budget fields every 5 steps, the same rounded time step) but for `BM_DECOMP`:
     D1 simple (3 2 3), 18 ranks, the processor boundary through the drop is y = 0;
     D2 simple (3 3 1), 9 ranks, no processor boundary through the drop.
   - PRE-REGISTERED: H1 (D2) |c| < 0.005, A = 0.045 to 0.055, constant part of k2 R below 0.02 in magnitude.
     H2 (D1) c = +0.013 +- 0.005 about x (oblate about y), and the l = 2 moment of the curvature about y
     (`-axis "(0 1 0)"`) has the constant part 0.10 +- 0.03. FALSIFIED if D2 has c < -0.02: the decomposition is then
     not the cause, and the next test is the same case with the ellipsoid turned to the y axis. A pass of H1 with a
     failure of H2 would point to the rank count (D2 has 9 ranks), which D1 controls.
   - If H-DECOMP holds: the published interFlow-RDF curve of the benchmark at resolution 100 carries this defect,
     and its fitted rate (58.1 1/s) is the rate of an oscillation of amplitude 0.075 about a displaced equilibrium.
     The single-change differences of item 59 stand in any case, because every arm has the same offset.
