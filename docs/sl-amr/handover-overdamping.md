# Handover: the over-damped oscillating droplet of the SLLS two-phase solver

State of 2026-12-26, branch `feature/slls-amr`. This file is an entry point. It does not replace `STATUS.md`
section 11.49 (the numbers) and the knowledge base (the decisions). Marks: MEASURED, DERIVED, HYPOTHESIS.

## 1. Purpose

1. The solver `leiaSemiLagrangianLevelSetTwoPhaseFoam` transports a quadratic level set psi with a
   semi-Lagrangian step and a 27-point quadratic fit. The fit also gives the curvature for the CSF force.
2. MEASURED: the 10 % l = 2 oscillating droplet (uniform N = 80, R/h = 13.3) decays at 31.2 1/s over two half
   periods. The rate of Lamb is 5.0 1/s. The baseline is stable for 25 ms.
3. MEASURED: the semi-Lagrangian transport makes |grad psi| different on the two sides of the interface. The
   two-sided fit reads this difference, and the curvature gets a grid-scale error of about 7 % (kappa R).
4. MEASURED: three arms remove the difference of |grad psi| in three ways (H6, H7, EXT, section 8). Each arm
   grows from grid-scale structures next to the interface and is lost. Two of them halve the damping or the
   curvature error before they are lost.
5. The task of the new agent: find why every arm without the difference of |grad psi| grows, and find a way to
   remove the over-damping with ONE method setup for every case (stationary, translating, oscillating droplet,
   kinematic cases). The supervisor decides each step; the agent proposes, measures and records.

## 2. Read first (about 2 h)

| Order | What | Time |
|---|---|---|
| 1 | `CLAUDE.md`: "Extension without modification", "The research loop", "No free parameters", "No filtering in the production method", "Method constraint: unstructured FVM only", "Nothing is inert until measured", "A wrong setup voids its data", "Reading OpenFOAM logs" (the classifier), "Run it on 4 ranks before it leaves the laptop" | 30 min |
| 2 | The pre-print sections of the table below (the mathematics and the numerics are there, not here) | 30 min |
| 3 | `docs/knowledge-base/concepts/level-set-gradient-jump.md` and `concepts/face-curvature-deliveries.md` (verdicts and logs) | 20 min |
| 4 | `STATUS.md` 11.49, items 68 to 72 in full; the other items by the table of section 2.2 | 40 min |

Query before a proposal: `python3 docs/knowledge-base/.quartz/kb.py negative <words>`, `kb.py search <words>`,
`kb.py show <note>`. A route with a line in `negative-log.md` is re-opened only under the condition of that line.

### 2.1 The pre-print (mathematics and numerics)

File: `docs/sl-amr/sl-amr-article/ms.tex` (one file; last change 188426ad, 2026-12-15). PDF: `ms.pdf` in the
same folder, git-ignored, 25 pages, built by `make article-sl-amr`. The pages below belong to the build of
2026-12-15, the lines to commit 188426ad. Regenerate the map of labels, numbers and pages with

    grep -o 'newlabel{[^}]*}{{[^}]*}{[^}]*}' docs/sl-amr/sl-amr-article/ms.aux | sed -E 's/newlabel\{([^}]*)\}\{\{([^}]*)\}\{([^}]*)\}/\1  \2  p.\3/'

| Question | Label | Number | Page | Line of `ms.tex` |
|---|---|---|---|---|
| The two-phase model that the solver solves | `sec:model` | 2 | 3 | 253 |
| Momentum equation, CSF force | `eq:momentum`, `eq:csf` | (3), (4) | 4 | 347, 354 |
| Level set, normal and curvature, transport equation | `eq:levelset`, `eq:normalcurvature`, `eq:transport` | (5), (6), (7) | 4 | 367, 376, 378 |
| The method in one page | `sec:overview`, `eq:update`, `eq:poly` | 3, (8), (9) | 5 | 404, 415, 417 |
| Semi-Lagrangian step, departure point, velocity gradient | `sec:transport`, `eq:departure`, `eq:lsgrad` | 4, (10), (11) | 6, 7 | 487, 625, 638 |
| The anchored weighted least-squares quadratic, unit-cube operator | `sec:fit`, `eq:lsq`, `eq:unit` | 4.1, (12), (13) | 7 | 646, 658, 675 |
| Exactness and the symbol (stability) of the step | `sec:properties`, `eq:symbol` | 4.2, (14) | 7 | 683, 702 |
| Walls: boundary values as advected unknowns | `sec:walls` | 5 | 8 | 746 |
| Volume fraction (plane per interface cell) | `sec:volume-fraction`, `eq:plane` | 6.1, (18) | 11 | 1036, 1045 |
| Curvature from the fit at the foot point; parallel-surface inverse | `sec:curvature`, `eq:kappa-fit`, `eq:parallel-inverse` | 6.2, (19), (20) | 11, 12 | 1063, 1071, 1106 |
| Dynamic AMR, the band of the finest cells | `sec:amr`, `sec:band` | 7, 7.1 | 12, 13 | 1177, 1200 |
| Coupling to Navier-Stokes, the face force | `sec:coupling`, `eq:face-force` | 8, (24) | 15 | 1364, 1379 |
| Verification; static sphere and ellipsoid | `sec:verification`, `sec:static` | 9, 9.4 | 16, 19 | 1420, 1646 |
| Stationary, oscillating, translating droplets | `sec:droplets`, `eq:ER` | 9.7, (32) | 21, 22 | 1776, 1806 |
| Conclusions and limits | `sec:conclusions` | 10 | 23 | 1917 |

The pre-print does not contain the velocity extension, the continuation of the light side, the element quadric
or the cut-cell delivery. These are research arms; their definitions are in the class headers of section 5.
The technical report is `docs/sl-amr/sl-amr-technical-report/` (tables in `data/tables/`).

### 2.2 The record: `STATUS.md` section 11.49

Section 11.49 starts at line 10518. List the items with `grep -n "^[0-9]\+\. \*\*" STATUS.md`. The campaign is
items 12 to 72. The status words below are those of the titles and result blocks.

| Group | Items | What they decided |
|---|---|---|
| Decisions | 12, 19 | 12: pre-print version 3 waits for the over-damping experiment. 19: one method setting for every case (audit) |
| Not the cause | 13, 14 | 13: the upwind convection scheme is not the cause. 14: the time step is not the cause (half capillary time step) |
| | 47, 50, 51, 60 | 47: equal viscosities, Q1 and Q2 pass, Q3 fails; the over-damping does not need a viscosity jump. 50: noSlip walls and the 6 R box are not a cause. 51: face viscosity, P1 FALSIFIED. 60: the transpose part of the viscous term is minor |
| Mechanism | 16, 18, 35, 40 | 16: the mechanism (energy read-out). 18: field runs. 35: the over-damping is a LINEAR defect (excess 21.9, 27.1, 31.0 1/s at amplitude 10, 5, 2.5 %). 40: damping per period and the memory of abs(grad psi) |
| | 36, 44, 45 | 36: the jump of abs(grad psi) across the interface MEASURED (40 % by 3 ms). 44: the jump gives a curvature error; a smooth angular variation does not. 45: strain budget, B1 passes, B2: H-step |
| | 41, 42, 43 | 41, 42: prescribed potential flows do not make the water-side drift (NEGATIVE). 43: the recorded-velocity replay, G1, G2, R1 pass, H-lag falsified (the replay instrument) |
| | 49 | Kinetic-energy budget: the capillary-pressure work carries the excess damping |
| Estimators | 20 to 24 | Foot-centred fit `cubicLatticeFootCentred`: the screens FAIL, the coupled loop is unstable |
| | 25 to 27 | Level-set-family map of the curvature: NEGATIVE (three forms) |
| | 28 to 30 | Curvature from the zero set only; implicit quadric NEGATIVE; `cubicLatticeZeroSetParaboloid` built (see the item) |
| | 32, 33 | Hessian interpolated at the foot point, and its convex variant: NEGATIVE |
| | 34, 52, 53 | 34: linear response of the deliveries (script). 52: delivered curvature against the fitted ellipsoid, grid-scale rms 2 to 3.3 % of kappa. 53: side-scaled and wide fit, T1 FALSIFIED |
| | 17, 38, 39 | 17: parallel surface on the quadratic level set removes the over-damping (2.70 1/s) and is NEGATIVE (amplitude dependent). 38: signed distance with parallel surface, 5.6 1/s at 10 %, not robust at small amplitude. 39: quadratic-distance profile, NEGATIVE |
| | 64, 65 | Reconstructed distance (static) and the plane model in the solver: NEGATIVE |
| | 69 | Contour-integral curvature: it is the per-cell curvature with the cell's own normals; NEGATIVE as built. The cut-cell delivery is first order on a quadric with varying curvature |
| Resolution | 31 | Higher resolution (excess over Lamb 39.2, 21.9, 15.0 1/s at N_f = 60, 80, 104, item 13); one reading RETRACTED |
| Other solvers, benchmark | 46, 49 | 46: interFlow (RDF) damps at 27.6 and 20.7 1/s at N = 60, 80; H-HISTORY FALSIFIED. 49: interFlow with the height function |
| | 55, 59, 61, 62, 63 | The benchmark's own case: V1 PASSES; single changes are not the cause (59); a processor boundary through the drop displaces the RDF result (61, 62); one loop in RDF.C of TwoPhaseFlow overwrites the processor patches (63) |
| Oracle | 54 | The exact curvature of the fitted ellipsoid as delivery: the run DIVERGED at 17.2 ms (no restoring force at the grid scale) |
| Transport | 56, 57, 58 | 56: one SL step across the jump, D1 SUPPORTED. 57: side-scaled fit on the recorded velocity, Y1 FALSIFIED (confound). 58: side-scaled fit coupled, Z1 FALSIFIED, the period error falls to -0.7 % |
| Continuation and delivery | 66, 67, 68 | 66: the capillary sink by face class; cut-cell delivery (C2 gains energy). 67: element quadric and continuation of the light side (H4 to H7). 68: where the defect of psi starts in H6; diagnostic runs R1 to R3, replays RA, RB |
| Velocity extension | 36, 37, 48 | 36: coupled `closestPoint` arm, not a valid instrument. 37: `steadyUpwind`, 110 s per step, not run. 48: per-cell quadratic extension, X1 FALSIFIED (as a verdict on the kink RETRACTED, item 71) |
| | 70, 71, 72 | 70: cell-point sampling at the closest point; a third of the band without a closest point, no verdict. 71: closest point from the interface cells; the kink is removed in the replay. 72: solver class `closestPointTrace`; coupled run removes the kink and DIVERGED |

## 3. What is known

### 3.1 MEASURED (uniform N = 80, R/h = 13.3)

| Fact | Number | Item |
|---|---|---|
| Baseline decay rate, two half periods; whole run; period | 31.2 1/s; 26.6 1/s; 7.83 ms (Lamb: 5.0 1/s, 8.232 ms) | 72 |
| Baseline kinetic-energy peaks (1e-9 J) | 2.972, 2.192, 1.806, 1.557, 1.239, 1.049 | 72 |
| Jump of ln abs(grad psi), P2 part, fit window 1.5 to 4 h, baseline | -0.274 at 2.5 ms; abs(grad psi) differs by 40 % by 3 ms | 36, 70 |
| Per-cell curvature residual of the baseline (kappa R about 1, P2, P4) | 0.070, 0.076, 0.100, 0.075 at 2.5, 5, 7.5, 10 ms | 68, 72 |
| Response of estimators to a wrinkle of 3.5 cells (stiffness), and to the two-phase mode (grid-scale rest) | per cell 0.59 and 0.83; 3x3x3 element quadric 0.49 and 0.94; 5x5x5 element quadric 0.31 and 0.39; liquid-side contour integral: stiffness below 0.31, rest 0.04 | 68, 69 |
| H6 (element quadric, blended continuation, cut-cell delivery) | 16.4 against 31.1 1/s over two half periods; lost at 11.7 to 12.0 ms | 67 |
| H7 (per-cell curvature on the continued field) | residual 0.004 to 0.017 until 4.5 ms; max abs(U) 0.44 m/s at 5.9 ms | 68 |
| Drift of the liquid layer L1 in H6 | follows the time, not the step count (half time step: 1.02 times); opposite sign with the plain delivery | 68 |
| Cut-cell delivery on the static quadratic ellipsoid | first order (5.0e-3 at R/h = 13.3); mean of two cells second order (2.7e-4) | 69 |
| Velocity extension in the replay (A2, B2) | kink 0.05 of the plain size and less (window 0.5 to 2.5 h), no drift over 25 ms, mode amplitude within 1.0 % | 71 |
| Velocity extension coupled (EXT) | kink 0.04 of the baseline at 2.5 ms; curvature residual 0.47 at 2.5 ms; max abs(U) 0.083, 0.175, 0.467, 1.19 m/s at 2, 3, 4, 7 ms; DIVERGED at step 2208 | 72 |
| EXT, first two kinetic-energy peaks | 3.123 and 2.953 (baseline 2.972 and 2.192); the EXT value includes the energy of the growing disturbance | 72 |

### 3.2 DERIVED

1. A velocity that is constant along the interface normal keeps abs(grad psi) along the normal, and the zero
   set moves as before (items 70, 71).
2. The normal velocity has a continuous normal derivative at the interface (continuity of u and div(u) = 0 on
   each side). Only the tangential velocity has a kink. The measured "jump" of abs(grad psi) is the fast change
   of the normal strain over the Stokes layers (item 70).
3. The per-cell curvature evaluates the cell's quadric exactly at the foot point of the cell centre; the
   linear interpolate to the face is second order for a quadric psi (pre-print `sec:curvature`; item 69).
4. In the estimators of item 69, stiffness at the grid scale and insensitivity to the difference of
   abs(grad psi) exclude each other with a compact two-sided stencil.

### 3.3 HYPOTHESES (open, not tested)

1. H-kink: the difference of abs(grad psi) across the interface is the main source of the grid-scale
   curvature error and of the over-damping. Item 72: FALSIFIED as written, but the criterion was not made
   conditional on stability; at 2.5 ms the data point towards H-kink. Not decided.
2. The coupled loop of the per-cell curvature and the transport has a grid-scale mode next to the interface
   that grows when psi is smooth across the interface. The difference of abs(grad psi) of the plain transport
   holds this mode down and takes the energy of the physical mode by the same mechanism (item 72).
3. The growth of EXT starts as an imbalance of capillary force and pressure on single faces of the cut cells
   at the lattice diagonals (reading of the fields of 2026-12-26, section 4).
4. The level-set motion of the interface cells with the extended velocity is not consistent with the face
   flux, and the gas takes the difference (candidate for the higher gas velocity from step 5, section 4).
5. A recorded velocity holds the level set of its own run smooth and roughens another level set (item 68, RB).

### 3.4 Closed routes and retractions

All closed routes of the campaign are lines 113 to 161 of `docs/knowledge-base/negative-log.md`, each with its
re-open condition. The lines of the last arms:

| Route | Re-open only with | Item |
|---|---|---|
| Per-face foot-point curvature `footPointEvaluatedFace` | a delivery that bounds the face-to-face variation of kappa_f | 9 |
| Nearest-cell continuation `heavySideExtension` (H4, H5) | do not re-open; superseded by the blended donor | 67 |
| Element quadric, blended continuation, cut-cell delivery (H6, H7) | a measured cause of the growth of the psi defect next to the interface, and a 25 ms run as the first gate | 67 |
| The same with the plain delivery (R3) | a reason why the mean of the two element values of a face would be stable | 68 |
| Contour-integral curvature | normals that do not read across the jump, and a derived rule for small patches | 69 |
| Closest point of every band cell on its own quadric | a closest point from the quadrics of the interface cells (done in item 71) | 70 |
| `closestPointTrace` coupled, per-cell curvature, plain delivery (EXT) | a cause of the growth and a change that removes it; first test: the stationary droplet with the extension | 72 |

Retractions of 2026-12-25 (`retraction-log.md`, lines 76 to 80): "candidate H6"; the growth reading of the
residual of H6 between 3 and 10 ms; "the cut-cell delivery keeps the exactness on a quadric"; "the interface
velocity is rough at the scale of one cell"; the verdict "X1 falsified" of items 48 and 70 as a verdict on the
kink.

## 4. The open problem (2026-12-26)

Fields of BASE and EXT (item 72), slices of alpha.water and U every 20 steps, 0 to 9 ms. The two animations
are in the git-ignored folder `studies/item72_fields/` of the supervisor's main checkout; regenerate them with
the scripts of section 6.

1. MEASURED: the large velocities of EXT are in the gas, one to two cells outside the interface. The cell
   with the global maximum has alpha = 0 at every sampled time from 0.56 to 9 ms.
2. MEASURED: they start at places fixed to the lattice, near the diagonals of the y-z plane at x/R = +0.19:
   0.064, 0.102, 0.136 m/s at 1.98, 2.26, 2.54 ms (baseline plane maximum about 0.04 m/s). These cells are
   directly outside the liquid cells with the largest roughness of psi at 3.39 ms, x/R = (0.19, 0.71, -0.64)
   and mirror images.
3. MEASURED: the spots pulse with the oscillation (plane maximum 0.14, 0.10, 0.05, then 0.44 m/s at 3.95 ms).
   The centre plane stays near the baseline until about 5 ms.
4. Observation of the supervisor: rows and columns of gas cells along the grid lines, with the velocity
   towards the interface, form L shapes at the diagonals; arrows of the size of the mode velocity reach four
   to six cells into the gas.
5. MEASURED: max abs(U) of EXT is above the baseline from step 5 (0.091 against 0.058 m/s at step 20). At
   step 20 `kErrL2ForceFaces` is equal in both arms and `driverAcrossSupportL2` is lower in EXT (60 against
   111). The higher gas velocity at the start does not come from a larger curvature error.
6. Observation of the supervisor, not explained: the alpha = 0.5 contour looks kinked also without the
   extension, although psi is a quadratic in each cell.

The momentum equation has no term that depends on psi away from the interface. DERIVED: the gas flow away
from the interface is driven from the interface cells through the pressure.

## 5. Implementation map

### 5.1 Solver `applications/solvers/leiaSemiLagrangianLevelSetTwoPhaseFoam/`

| File | Content |
|---|---|
| `createTransportFields.H` | Composition root of the velocity extension (`slVelExt`); the trace velocity (`traceVelocity`: `projectedFlux` = `fvc::reconstruct(phi)`, the default; `traceFlux physical` or `extension`); `slTraceField` |
| `slAlphaEqn.H` | The interface step. Four advect call sites; each passes its pair of trace velocities through `slVelExt->extendTrace(psi, Unew, Uold, tNew, tOld)` and records the pair. Then narrow band, phase indicator |
| `createSLFields.H` | Selection of `levelSet.curvatureExtension.type` (lines 279 to 305): `footPointEvaluatedFace`, `cellFootPointEvaluatedFace` (baseline), `fittedEllipsoid`, `reconstructedDistance`, `cutCellFootPointEvaluatedFace` |
| `stabilizedFootPointFaceCurvature.H` | The per-cell foot-point delivery and the reason for one value per cell (comment at lines 398 to 440); face field `kappaStableFootFace` |
| `cutCellFootPointEvaluatedFaceCurvature.H`, `footPointCurvature.H`, `reconstructedDistanceCurvature.H`, `fittedEllipsoidCurvature.H` | The other deliveries |
| `slAdvectionRecorder.H` | Records the pair of trace velocities of every advect call (`levelSet.recordAdvection true`) for the replay |
| `writeDropletMetrics.H` | The solver CSV `leiaSemiLagrangianLevelSetTwoPhaseFoam.csv`. Columns used here: `TIME`, `maxMagU`, `kineticEnergy`, `surfaceEnergy`, `phaseVolumeRelError`, `m2CosCoefficient`, `kErrL2ForceFaces`, `kappaStdDevForceFaces`, `kappaStdDevActiveFaces`, `capillaryPowerFace`, `capillaryResidualPower`, `viscousDissipation`, `driverAcrossSupportL2`, `driverAlongInterfaceL2`, `gradPsiL2ErrorBand`, `rhoMassResidualL1` |

### 5.2 Libraries `src/leiaLevelSet/` (nine libraries; a new model goes into the library of its family)

| Folder | Content |
|---|---|
| `semiLagrangian/` | `slAdvection`, `pointValueScheme` (the step). Reconstructions (family `slReconstruction`): `cubicLatticeQuadraticWeightedLeastSquares` (the 27-point fit, `fitDerivatives`, `curvatureAtFootPoint`, `footPointDistance`), `cubicLatticeWallTensorKeptInflow` (transport of the baseline), `cubicLatticeElementQuadric`, `cubicLatticeContinuedElementQuadric`, `cubicLatticeLiquidElementQuadric`, `cubicLatticeSideScaled`, `cubicLatticeFootCentred`, `cubicLatticeHessian{Foot,Trilinear,Convex}`, `cubicLatticeZeroSetParaboloid` |
| `semiLagrangian/foot/` | Foot integrators; `taylorCellGradient` is the baseline |
| `semiLagrangian/source/` | Family `slSource` (a step after the transport): `none`, `heavySideExtension` (nearest-cell continuation of the light side), `heavySideBlendedExtension` (blended) |
| `phaseIndicator/` | `detrixheAslam` (baseline) |
| `surfaceTensionForce/` | `reconstructedCurvature` with `faceCurvatureSource registered` (it consumes `kappaStableFootFace`) |
| `velocityExtension/` | Family `velocityExtension`. Base model `none`. Hook of commit afaf333c: `extendTrace(psi, Unew, Uold, tUnew, tUold)` (base: the two fields themselves) and `actsOnTrace()`. Older models: `closestPoint` (samples the cell-centre `U`, not the trace), `steadyUpwind`, `haloLimited`, others |
| `velocityExtension/closestPointTrace/` | Model `closestPointTrace` and three strategy families, each selected by a sub-dictionary of `levelSet.velocityExtension`: `traceLocator` (family `tracePointLocator`; `interfaceCellQuadric`: entries `fit`, `layers` 6, `trust` 2), `traceSampler` (family `tracePointSampler`; `cellPoint`), `traceProjection` (family `traceProjection`; `normalSpeed` default, `fullVector`). The band reach `layers 6` is NOT derived. The cell size is one value for the mesh |

The dictionary `levelSet.velocityExtension` is shared by all models of the family; `haloLimited` owns the key
`sampler`. This is the reason for the prefix `trace` of the three keys.

### 5.3 Utilities `applications/utilities/`

| Utility | Use |
|---|---|
| `leiaReplaySLAdvection` | Transport of psi with the recorded trace velocities, no momentum equation. `-record <case> -mode exact or final or clean`; `-strainBudget -centre`; `-extension [-extLayers 6] [-extSampling fit or cellPoint] [-extFoot own or interface] [-extNormalOnly]`; `-extensionTest -centre -radius [-testVelocity linear]` (exact-solution gate). `-extFoot interface` calls the library strategies of `closestPointTrace` |
| `leiaKineticEnergyBudget` | The terms of the kinetic-energy equation from the stored fields (`-viscous levelSet`, `-tmax`); evaluated by `ke_budget_eval.py` |

### 5.4 Dictionary entries (`cases/oscillatingDroplet3D/system/fvSolution.template`, dictionary `levelSet`)

| Entry | Token | Baseline |
|---|---|---|
| `semiLagrangian.reconstruction` | `SL_RECONSTRUCTION` | `cubicLatticeWallTensorKeptInflow` |
| `semiLagrangian.scheme`, `.footIntegrator` | `SL_SCHEME`, `SL_FOOT_INTEGRATOR` | `pointValue`, `taylorCellGradient` |
| `semiLagrangian.traceVelocity`, `.traceFlux` | `SL_TRACE_VELOCITY`, `SL_TRACE_FLUX` | `projectedFlux`, `physical` |
| `semiLagrangian.source { type }` | `SL_SOURCE` | `none` |
| `geometryFit.type` (a second fit for the curvature) | `GEOMETRY_FIT` | `none` (the transport fit) |
| `curvatureExtension.type` | `CURVATURE_EXTENSION` | `cellFootPointEvaluatedFace` |
| `surfaceTensionForce.type`, `.faceCurvatureSource` | `SURFACE_TENSION_FORCE`, `FACE_CURVATURE_SOURCE` | `reconstructedCurvature`, `registered` |
| `phaseIndicator.type` | `PHASE_INDICATOR` | `detrixheAslam` |
| `velocityExtension.type` | `VELOCITY_EXTENSION` | `none` |
| `massFlux.viscosityFaceModel` | `VISCOSITY_FACE_MODEL` | see the config |
| `recordAdvection` | (set by the driver) | `false` |

The method tokens of the baseline are in `config/slAmr/qvDropOscN80Cell.yaml`. Momentum uses `backward`.
The three strategies of `closestPointTrace` have no tokens in the templates yet.

## 6. How to run

The case: `cases/oscillatingDroplet3D` with `cases/oscillatingDroplet3D.parameter`. Uniform N = 80, box 6 mm,
drop centre (3, 3, 3) mm, R = 1 mm, semi-axes 1.1, 0.9534626, 0.9534626 mm (mode axis x). Water: rho 998.2,
nu 1e-6. Air: rho 1.19, nu 1.53e-5. sigma 0.07274. Walls noSlip. Fixed time step 7.05443e-6 s; 3544 steps =
25 ms. No solver run on the laptop: runs go to the FE host or to Lichtenberg.

| Script (`workflow/scripts/`) | Use |
|---|---|
| `run_equal_mu_levelset.sh <source case> <out dir> <np> <nu water or ->` | A coupled arm as a copy of a rendered case. Switches (environment): `CURV_EXT`, `FACE_CURV_SRC`, `GEOM_FIT`, `GEOM_FIT_PERCELL=1`, `SL_SOURCE`, `SL_RECON`, `VEL_EXT` with `VEL_EXT_LOCATOR`, `VEL_EXT_SAMPLER`, `VEL_EXT_PROJECTION`, `RECORD=1`, `VISC_FACE`, `AXES`, `END_TIME`, `DT_DIV`, `U_WALL`, `BOX_CELLS`, `KE_FIELDS=1` with `KE_EXTRA=psi` (fields every 20 steps) |
| `run_sl_replay_source.sh <name>` | A replay with a geometry fit and a source model; `REC`, `GEOM_FIT`, `SL_SOURCE` |
| `run_sl_cellpoint_extension_replay.sh gate`; `arm <name> <stop time or 0> [flags]`; `read <name>`; `stats <name>` | The extension replays of items 70 and 71; `REC`, `PLAIN`, `REPLAY`, `GATEFLAGS`, `GATENAME` |
| `sl_psi_defect_locate.py <case> <times> [--track x,y,z] [--worst K] [--ucase <case>]` | Roughness of psi per layer (`ROUGH`), per-cell curvature residual (`KRES`), position residual (`POS`), tracked cell (`TRACK`), worst cells, velocity roughness (`UROUGH`); definitions in the header |
| `GJ_WINDOW=lo,hi gradient_jump_test.py <case> [<case>]` | The jump of ln abs(grad psi) (`J_P2`, side values). Default window 1.5 to 4 h. With an extension band use 0.5,2.5: the default window reads the band edge (item 71) |
| `ke_peaks_rate.py name=<solver csv> ...` | Kinetic-energy peaks, decay rates, period, largest max abs(U) and volume error |
| `ke_budget_eval.py name=<keBudget.csv>[:<solver csv>] ... --ref <name>` | The energy budget per term |
| `sl_psi_axis_profile.py <case> <times>` | The normal gradient of psi per cell on the pole and equator axes |
| `sl_psi_compare_block.py <case A> <case B> <time> <x,y,z>` | The difference of psi of two runs in a 3 x 3 x 3 block |
| `contour_integral_curvature.py --static or --smooth or --response or --case <dir> <times>` | The python replica of the estimators and deliveries (item 69); it imports `curvature_linear_response.py` |
| `compare_metrics_csv.py A.csv B.csv --tol 0 [--skip ...]` | Bit identity of two solver CSV files |
| `foam_log_state.sh <log> [--wait]` | The only way to read the state of a solver log |
| `field_slices_extract.py <case> <out.npz> <t max>`; `field_slices_render_gif.py <A or B> <out.gif>` | Slices of alpha.water and U from the processor fields; the two-panel GIF |

Cost on the FE host: a coupled 25 ms run about 1.5 to 2 h on 16 ranks; a replay about 20 min on 8 ranks; a
read-out of one state about 1 s per script.

## 7. Where the data are

No raw output is in git. Curated tables: `docs/sl-amr/sl-amr-technical-report/data/tables/`
(`psi_defect_*`, `contour_integral_curvature_N80.txt`, `curvature_response_spectrum_rh13.csv`,
`sl_cellpoint_extension_replay*.txt`, `velocity_extension_coupled_item72.txt`).

On the FE host each build is a tree `leia-amr-<x>` with its own binaries and its `studies/slAmr/` folder:

| Tree | Studies |
|---|---|
| `leia-amr-rp` | `qvDropOscN80CellRec` (the rendered source case and the record of the per-cell run), `qvDropOscN80CellReplay_clean` (plain replay), `keOscN80CellStatic` (per-cell run, 8 ranks) |
| `leia-amr-eq`, `leia-amr-eq2` | H5 `oscN80CellHXcut6`; H4 `oscN80CEQHXcut6`, `oscN80CEQHXcut` |
| `leia-amr-eq3` | H6 `oscN80CEQBXcut`; H7 `oscN80CellBXcut6`; `oscN80CEQBXcutRec` (R1), `oscN80CEQBXcutDt2` (R2), `oscN80CEQBXmean` (R3); `replayRA`, `replayRB`; `cpExtReplay_{P,Q,A,B,P2,A2,B2}` |
| `leia-amr-ve0` | `ve0BASE` (the commit before the hook, 142 steps) |
| `leia-amr-ve` | `veBASE`, `veEXT` (fields every 20 steps in the processor folders), `cpExtReplay_B3` |

The supervisor gives the access details of the FE host; they are in no repository. `CLUSTER.md` and `SLURM.md`
describe Lichtenberg. Rules of the shared machine: stop only your own processes, by id; keep a core set
inside one NUMA node; never rebuild a tree that a run uses; a change gets a new binary name or a new tree;
keep a ledger of every job that you start; pull only small files to the laptop.

## 8. Glossary of the arms

| Arm | Definition | Item |
|---|---|---|
| per cell (BASE) | The baseline: per-cell foot-point curvature, plain delivery (mean of two cells), no extension | 13, 72 |
| C2 | Per-cell values with the cut-cell delivery; gains energy | 66 |
| H4 | Two-sided element quadric, nearest-cell continuation, cut-cell delivery; lost at 4.24 to 4.45 ms | 67 |
| H5 | Per-cell curvature, nearest-cell continuation, cut-cell delivery | 67 |
| H6 | `cubicLatticeContinuedElementQuadric`, `heavySideBlendedExtension`, cut-cell delivery; lost at 11.7 to 12.0 ms | 67, 68 |
| H7 | Per-cell curvature on the blended-continued field, cut-cell delivery | 68 |
| K0, K1, K2 | Replays with the velocity of the per-cell run: no continuation, nearest-cell, blended | 67, 68 |
| R1, R2, R3 | H6 with the recorder on; with half the time step; with the plain delivery (DIVERGED at 7.9 ms) | 68 |
| RA, RB | Replays with the velocity of H6: blended continuation (control of the instrument); no continuation | 68 |
| P, Q, A, B | Replays: plain; per-cell quadratic extension of item 48; cell-point full vector; cell-point normal speed (closest point on the cell's own quadric) | 70 |
| P2, A2, B2 | The same with the closest point from the interface cells | 71 |
| B3 | B2 repeated with the library classes; byte-identical to B2 | 72 |
| EXT | Coupled: `closestPointTrace` (interfaceCellQuadric, cellPoint, normalSpeed), per-cell curvature, plain delivery | 72 |

## 9. Traps of this campaign

1. The fit window of the jump read-out (1.5 to 4 h) reads the edge of an extension band. Two "falsified"
   verdicts were this artefact (item 71).
2. A read-out of curvature or damping must be conditional on the stability gate of the run (item 72).
3. A criterion on one cell at one instant is weak: the value can be a zero crossing (item 68, RB).
4. The cut-cell delivery is first order on a surface with varying curvature (item 69).
5. All models of `levelSet.velocityExtension` share one dictionary: a new key can clash (item 72).
6. A gate that starts while its tree is linked is void. Order the jobs so that no run can start in a tree
   under build (item 72).
7. The velocity difference between closest points one cell apart is not a measure of roughness: a smooth
   mode-2 flow has about 15 % per cell (item 71).
8. A replay is a valid test only for a level set that stays near the level set of the recorded run (item 68).
9. The last row of the solver CSV is not complete while the solver runs (item 72).
10. The 25 ms run is the first gate of every new arm: two arms passed 6.6 ms screens and failed later.

## 10. Next steps: proposed, NOT decided

The supervisor decides. In the order of cost:

1. Fields of the stored runs BASE and EXT in the layout of section 4: the face curvature
   (`kappaStableFootFace`), the pressure `p_rgh`, and the extended minus the plain trace velocity in the
   interface cells. They test hypotheses 3 and 4 of section 3.3. No new run.
2. A direct check of the consistency of the level-set motion with the face flux in the interface cells of
   EXT (hypothesis 4).
3. The stationary droplet with EXT (no deformation, no mean flow). Growth there shows a grid-scale
   instability of the loop that does not need the oscillation.
4. A rule for the edge of the extension band (the band must cover every cell whose psi a fit of the transport
   or of the curvature reads, or the far field must be defined by the extension).

Owed before any promotion of `closestPointTrace`: the hook in the kinematic solver
`leiaSemiLagrangeLevelSetFoam` with the advection regression set (its source is unchanged today); tokens for
the three strategies in the case templates; a derived band reach; a local cell size for meshes with
refinement levels; a polyhedral test.

Open decisions of the supervisor: the scope of the oscillating droplet in pre-print version 3 (state the
per-cell delivery with its measured excess damping, or wait); whether a continuation of the light side may
be a method ("No filtering in the production method" names reinitialisation); the RDF fix of item 63 in other
branches of TwoPhaseFlow.

Record every result in the same commit: `STATUS.md` 11.49 (next item: 73), the log of the knowledge-base
note, `negative-log.md` or `retraction-log.md` where it applies; `check_kb.py` must pass; push only to
`feature/slls-amr`.
