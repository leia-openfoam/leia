# Benchmark run 2: the claim graph

Date: 2026-12-31. Tool: `kb.py` with `state`, `route`, `find`, `why`, `num`. The ids omit the prefix `slls-`.
A percentage is the confidence of a verdict. One token is 4 characters.

## 0. Orientation (all questions)

`kb.py --help` and `kb.py state slls`.

Cost: 2 commands, 8606 characters, 2152 tokens.

## 1. Failed remedies

Format: remedy, confidence (unreviewed), overturning test.
- Finer mesh, 90 % (adv-0047): transport without liquid generation.
- Larger time step, 80 % (adv-0049): Courant number above 1.
- Bounded far field, 75 % (adv-0057): profile quadratic across sheets.
- Cubic fit (adv-0056), joint psi and gradient (adv-0054), 60 %: stable symbol.
- Linear step, 60 % (adv-0069): three meshes, turning frame.
- Velocity extension, 85 % (ext-0011, ext-0012): extension smooth across middle surfaces. Physical velocity outside, 85 % (ext-0025): outside field without folds.
- Filled band, 90 % (ext-0024): gain at T/2, N = 128.
- Birth guard, 80 % (ext-0074): plain error reached in shear.
- Bands: quadratic 85 % (ext-0067), bounded continuation; linear 80 % (ext-0068), other owner rule; harmonic 85 % (ext-0069), one-sided stencils.
- `quadricRoots`, 80 % (ind-0001): coupled gain, three meshes.

No remedy is known (adv-0072).

Cost: 5 commands, 10576 characters, 2644 tokens.

## 2. The one configuration

Source: the state page and `config/candidates/OM1.yaml`.
- Transport: `SL_RECONSTRUCTION cubicLatticeWallTensorInteriorStart` (adv-0095); no clip, no bound (adv-0032).
- Foot: `SL_FOOT_INTEGRATOR taylorCellGradient` (adv-0096).
- Extension, coupled cases only (ext-0037): `VELOCITY_EXTENSION movingClosestPointTrace` (ext-0076), `VE_TRACE_LOCATOR gradientLineStiffExact` (ext-0077), `VE_TRACE_SAMPLER forceConjugate` (ext-0079), `VE_TRACE_PROJECTION fullVector`, `VE_TRACE_LAYERS 1000`.
- Curvature: `GEOMETRY_FIT cubicLatticeHessianConvex` (curv-0072), `CURVATURE_EXTENSION cellFootPointEvaluatedFace` (curv-0071), `CURVATURE_TRACE tangentialFit` (curv-0070), `SL_FOOT_POINT_REACH forceSupport`, `FACE_CURVATURE_SOURCE registered`.
- Pressure coefficient: `PRESSURE_FACE_COEFFICIENT meanDensity` (cpl-0039).

Cost: 3 commands, 2484 characters, 621 tokens.

## 3. Cost for each cell and step

Unit: core-microseconds. Source: STATUS 11.49 item 212.
- Plain transport, reversed deformation, 8 ranks: 2.7 (N = 32) and 2.5 (N = 64). Diagnostics only at write times: 1.70 against 2.42 (N = 64, STATUS 11.53 item 13).
- Plain transport, turning frame, 16 ranks: 28.7, 17.1, 7.1 (N = 32, 64, 128).
- interFlow plicRDF, turning frame, 16 ranks: 1.35 (N = 128). isoAlpha: 0.67.
- With the velocity extension, 8 ranks: 12.8 and 14.6 (N = 32, 64).

At equal conditions (turning frame, N = 128) the transport costs 7.1 / 1.35 = 5.3 times plicRDF. These `kb.py num` series have no claim id.

Cost: 2 commands, 2352 characters, 588 tokens.

## 4. AMR: open points and the condition

Supervisor, 2026-12-31: dynamic refinement resolves a thin sheet only after the mesh change is made more efficient (amr-0055).

Open:
- Does a finest cell of 1/256 or 1/512 resolve the sheet? The runs were cancelled (amr-0089).
- The shares of mesh change, transfer and load balancing in the cost (amr-0053).
- A travel band fixed while the mesh settles (amr-0054).
- Mesh change every ceil(1/maxCo) steps as default (amr-0087).
- A smaller wall zone at walls with flow (amr-0088).
- The larger velocity error of the translating droplet (amr-0047).
- Non-orthogonal correctors (amr-0014); static box (amr-0004).

A change in every third step halves the wall clock, 8636 s against 17169 s; this is still 2.3 times the uniform mesh (amr-0050).

Cost: 4 commands, 3022 characters, 756 tokens.

## 5. Orders and shape errors in 3D

Plain transport, one configuration, CFL 0.3, N = 32, 64, 128 (`kinematic_ladders.csv`, adv-0083).

| flow | instant | shape error | order |
|---|---|---|---|
| shear | T | 0.03722, 0.005474, 0.0007876 | 2.77, 2.80 |
| shear | T/2 | 0.7603, 0.1576, 0.03801 | 2.27, 2.05 |
| deformation | T | 0.3789, 0.1532, 0.05813 | 1.31, 1.40 |
| deformation | T/2 | 3.5, 1.322, 0.3524 | 1.40, 1.91 |

With an older wall class, the orders from N = 128 to 256 are 2.70 (T) and 2.00 (T/2) for the shear, and 1.73 (T) and 1.91 (T/2) for the deformation. Read T/2 for the quality of the transport: the reversal cancels errors at T (ver-0012).

Cost: 2 commands, 2790 characters, 698 tokens.

## 6. Narrow band with a harmonic far field

Only the tested form is closed: negative, 85 %, not reviewed (ext-0069). The band does not keep the exact flows: the translation error is 0.3 to 1.9 V0. The shear error at T is 45 to 263 times the plain error. The wrong-sign liquid falls by 31 % (N = 64) and 19 % (N = 128), but the lost liquid grows 2 to 3 times.

Not removed: the band transport still reads cells outside the band. The variant that was not tested is a band transport with one-sided stencils at the band edge, which reads no cell outside the band (ext-0072, open). The estimate for its success is 35 %. This test would overturn the verdict.

Cost: 1 commands, 3980 characters, 995 tokens.

## 7. Pressure tolerance

The method uses `P_RGH_TOLERANCE 1e-9`, absolute (cpl-0045). The supervisor decided it on 2026-12-31; 1e-13 is not used for applications (cpl-0014).

The velocity of the droplet at rest is the residual of the pressure solve. It is proportional to the tolerance (st-0009, 99 %): L2 6.3e-12, 6.3e-13, 6.3e-14 m/s at 1e-9, 1e-10, 1e-11 (N_f = 60). Below 1e-12 it reaches a floor of 4e-15 to 1.6e-14 m/s (L2); 1e-16 is not reachable (st-0011). With tight tolerances there is no exponential growth over 1 s (st-0012). Moving flows do not need a tighter value: 1e-13 changes the translating error by at most 3.7 % (cpl-0045). The claim "round-off with the default tolerance" is retracted (st-0010).

Cost: 2 commands, 2065 characters, 516 tokens.

## 8. psi at a wall

psi at the boundary points of a wall cell is an advected unknown (wall-0008, wall-0009). A wall cell uses a 27-point tensor quadratic on {wall, 0, 1} (wall-0010). A boundary point takes psi from its departure point; an inflow point takes a prescribed datum (wall-0011, wall-0012). The first value is 15/8, -10/8, 3/8 of three cells (wall-0014). Cubic cells only (wall-0006).

Failed:
- zeroGradient values as fit data (wall-0025) or at an inflow (wall-0024);
- a fixed patch value (wall-0029);
- `inflowOnly` (wall-0020, wall-0030);
- a second interior layer (wall-0003);
- a least-squares fit with advected face values (wall-0023);
- the patch value as first value (wall-0035);
- `layerBlended` (wall-0022);
- local wall zones (wall-0048, wall-0049, wall-0050).

Cost: 3 commands, 10144 characters, 2536 tokens.

## 9. Clip and value bound

No. `SL_CLIP` is false and `SL_VALUE_BOUND` resolves to none (adv-0032, adv-0101, adv-0104). The clip costs 30.4 % volume error (translating droplet 2D, N = 64). With the extremum exemption the polyhedral run fails at step 506 against 527. The cone bound is 14.1 times worse (adv-0031, 80 %).

Retracted on 2026-09-09: "the clip's damage is the narrow band" (`retractions/clip-damage-is-the-narrow-band`). The number: `clipRegion outsideBand` gives the same +30.4 % volume error as the global clip, although 144 band cells are withheld. The real mechanism: the clip fires only in the six cells where psi is the extremum of its own stencil (adv-0033, adv-0034).

Cost: 5 commands, 5190 characters, 1298 tokens.

## 10. Time order of `movingClosestPointTrace`

It is first order in time where the interface turns (ext-0017, 95 %). Half the time step gives an error ratio of 1.96; the plain transport gives 4.00. The cause: the model samples the new velocity at the old point moved along the normal.

The two-pass model `movingClosestPointTraceTwoPass` removes the first-order error: 6.14e-3 to 6.68e-4, 9.2 times, in a rigid rotation at N = 32 (ext-0082). A mesh part stays; the plain transport has 4.65e-5 (ext-0019).

The effect in the coupled solver is not measured (ext-0021, open). The same term is in the coupled code path; this was read, not run.

Cost: 3 commands, 3987 characters, 997 tokens.

## Total

| question | commands | lines | characters | tokens |
|---|---|---|---|---|
| 0 | 2 | 76 | 8606 | 2152 |
| 1 | 5 | 71 | 10576 | 2644 |
| 2 | 3 | 32 | 2484 | 621 |
| 3 | 2 | 16 | 2352 | 588 |
| 4 | 4 | 21 | 3022 | 756 |
| 5 | 2 | 19 | 2790 | 698 |
| 6 | 1 | 30 | 3980 | 995 |
| 7 | 2 | 13 | 2065 | 516 |
| 8 | 3 | 63 | 10144 | 2536 |
| 9 | 5 | 34 | 5190 | 1298 |
| 10 | 3 | 22 | 3987 | 997 |
| total | 32 | 397 | 55196 | 13799 |
