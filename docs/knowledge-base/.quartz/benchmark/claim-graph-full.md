# Benchmark record: the claim graph, full run

Date 2026-12-31. The agent used `kb.py` only. Claim ids are short: `adv-0047` is `slls-adv-0047`.
The commands show the part after `kb.py`. One token is taken as 4 characters.
The counts are the characters that the commands printed. One command used `tail` to leave out rows that were read before.

## 0. Orientation

2 commands, 9264 characters, 2316 tokens: `--help`; `state slls`.

## 1. Failed remedies for the thin sheet

Confidence and overturning test (main routes).
- Resolution alone, 85 %: T/2 error 0.602, 0.438, 0.346 V0 at N = 256, 384, 512, order 0.80 (adv-0047). Test: a transport that generates no liquid.
- Velocity extension, 85 % (ext-0011): an extension smooth across middle surfaces.
- Harmonic narrow band, 85 % (ext-0069): one-sided stencils at the band edge.
- Quadratic continuation, 80 % (ext-0067): a bounded continuation, exact for a quadratic.
- Time steps to CFL 0.9, 80 % (adv-0049): Courant above 1.
- Cubic fit, 60 % (adv-0056), and joint psi and gradient transport, 60 % (adv-0054): a form with a stable symbol.
- Bounded far field, 60 % (adv-0057): a profile quadratic across every sheet.

No remedy is known (adv-0072).

Cost: 3 commands, 10382 characters, 2596 tokens: `route thin sheet deformation --method slls -n 10`; `route thin sheet deformation --method slls -n 23 | tail -n +22`; `route outside field fold thin sheet --method slls -n 2`.

## 2. Settings of the one configuration

The one configuration (`METHOD.md` section 0, `config/candidates/OM1.yaml`):
- Transport: `SL_RECONSTRUCTION cubicLatticeWallTensorInteriorStart` (adv-0095); `SL_CLIP false` (adv-0101); no value bound (adv-0104).
- Departure foot: `SL_FOOT_INTEGRATOR taylorCellGradient` (adv-0096); `SL_TRACE_VELOCITY projectedFlux` (adv-0099).
- Extension, coupled solver only: `VELOCITY_EXTENSION movingClosestPointTrace` (ext-0076); `VE_TRACE_LOCATOR gradientLineStiffExact` (ext-0077); `VE_TRACE_SAMPLER forceConjugate` (ext-0079).
- Curvature: `CURVATURE_TRACE tangentialFit` (curv-0070); `CURVATURE_EXTENSION cellFootPointEvaluatedFace` (curv-0071); `GEOMETRY_FIT cubicLatticeHessianConvex` (curv-0072).
- Pressure coefficient: `PRESSURE_FACE_COEFFICIENT meanDensity` (cpl-0039).

The kinematic tests of the pre-print use no extension (ext-0037).

Cost: 1 commands, 3854 characters, 964 tokens: `find --type setting --part advection --method slls -n 12`.

## 3. Cost for each cell and step

The plain transport costs 1.70 core-microseconds for each cell and step (N = 64, 8 ranks, diagnostics at write times only). Diagnostics in every step raise this to 2.42 (cost-0026). plicRDF of interFlow costs 1.35, and isoAlpha 0.67 (N = 128, 16 ranks, turning frame; cost-0027). The ratio is about 1.3 (cost-0022, confidence 40 %). The confidence is low because the two runs differ in machine, mesh and flow, and the plicRDF machine was loaded. The turning-frame values of 28.7, 17.1 and 7.1 (N = 32, 64, 128) include the exact inflow data of the test. They are not a cost of the method.

Cost: 2 commands, 3324 characters, 831 tokens: `num transport cost per cell step plicRDF --method slls -n 8`; `why slls-cost-0022`.

## 4. Open points of the mesh refinement

Condition of the supervisor (2026-12-31): use dynamic refinement for thin sheets only after the mesh change is more efficient (amr-0055). Now a change in every third step takes 8636 s, not 17169 s. The uniform mesh takes 3816 s (amr-0050).

Open:
- the cost shares of mesh change, transfer and load balancing (amr-0053);
- a travel band that stays fixed while the mesh settles (amr-0054);
- the change interval floor(1/maxCo) as default; coupled gates not run (amr-0087);
- a smaller wall zone (amr-0088);
- the larger velocity error of the adapted translating droplet (amr-0047);
- the deformation flow at finest 1/256 (amr-0085);
- level choice from the sheet thickness (amr-0118);
- volume preservation at a level transition (amr-0112).

Cost: 4 commands, 5363 characters, 1341 tokens: `find AMR refinement thin sheet condition supervisor --method slls -n 6`; `find AMR --type question --method slls -n 8`; `why slls-amr-0055`; `find AMR --type open --part amr --method slls -n 12`.

## 5. Orders and shape errors in 3D

One configuration, plain transport, CFL 0.3, N = 32, 64, 128 (`kinematic_ladders.csv`, from `num`; summary adv-0083, adv-0043):

| flow | time | shape error | orders |
|---|---|---|---|
| shear | T | 3.72e-2, 5.47e-3, 7.88e-4 | 2.77, 2.80 |
| shear | T/2 | 0.760, 0.158, 0.0380 | 2.27, 2.05 |
| deformation | T | 0.379, 0.153, 0.0581 | 1.31, 1.40 |
| deformation | T/2 | 3.50, 1.32, 0.352 | 1.40, 1.91 |

From N = 128 to 256 an older wall class gives 2.70 (shear) and 1.73 (deformation) at T, and 2.00 and 1.91 at T/2. Do not judge the transport at T only, because the reversal cancels errors (ver-0012).

Cost: 2 commands, 3899 characters, 975 tokens: `num plain transport reversed shear deformation 3D order shape --method slls -n 10`; `num shape error at T one configuration plain transport 3D CFL 0.3 --method slls -n 8`.

## 6. Narrow band with a harmonic far field

The tested form failed (ext-0069, 85 %). The formal closure is a question to the supervisor (STATUS 11.57 item 10).
- Translation error 0.3 to 1.9 V0 for about 1e-11. Shear at T: 20 to 263 times the plain error.
- Deformation, pad 0, N = 64 and 128: wrong-sign liquid -31 and -19 %; lost liquid 2.3 and 2.9 times.
- Cause: the fit at the band edge reads the first outside layer (ext-0070).

Not tested: a band transport with one-sided stencils at the band edge, which reads no cell outside the band. The estimate of success is 35 % (ext-0072).

Cost: 3 commands, 23526 characters, 5882 tokens: `route narrow band harmonic far field --method slls -n 4`; `why slls-ext-0069`; `src slls-ext-0069 one-sided untested variant`.

## 7. Pressure tolerance

`P_RGH_TOLERANCE` is 1e-9, absolute (cpl-0045). The supervisor decided it on 2026-12-31; 1e-13 is not used for applications (cpl-0014). The velocity of the droplet at rest is the residual of the pressure solve and is proportional to the tolerance (st-0009, 90 %). The L2 velocity is 6.3e-12, 6.3e-13 and 6.3e-14 m/s for 1e-9, 1e-10 and 1e-11 at N_f = 60. Below 1e-12 it reaches a floor of 4e-15 to 1.6e-14 m/s (L2); 1e-16 is not reachable (st-0011). With 1e-11 and 1e-13 there is no exponential growth over 1 s (st-0012). Moving flows do not need a tighter value: 1e-13 moves the translating error by at most 3.7 % (cpl-0045).

Cost: 2 commands, 2362 characters, 590 tokens: `find pressure tolerance droplet at rest --method slls -n 6`; `why slls-cpl-0045`.

## 8. psi at a wall

A wall cell owns psi values at the wall face centre, the edge points and the corner (wall-0009). It evaluates psi with a tensor quadratic on nodes {wall, 0, 1} along the wall axis (wall-0010). A boundary point takes psi^n at its departure point; an inflow point takes the datum where one exists (wall-0011). Inflow needs a prescribed psi (wall-0012). Scope: cubic wall cells (wall-0015).

Failed:
- unit-cube fit with zeroGradient values: 2.44 at T, N = 256 (wall-0025);
- tensor fit with zeroGradient inflow (wall-0024);
- fixed psi at outflow (wall-0029);
- no patch faces: 4 of 4 runs diverge (wall-0066);
- `inflowOnly` (wall-0020, wall-0030);
- least-squares wall cell with advected values (wall-0023);
- local wall zone (wall-0048, wall-0049).

Cost: 3 commands, 8435 characters, 2109 tokens: `route wall psi --method slls -n 8`; `find transport psi at a wall treatment --part walls --status holds --method slls -n 5`; `find --type negative --part walls --method slls -n 14`.

## 9. Clip and value bound

No. `SL_CLIP` is false and `SL_VALUE_BOUND` resolves to none (adv-0032, adv-0101, adv-0104). The global clip stops the polyhedral failure but raises the volume error by 30.4 % (coupled 2D droplet, N = 64 only). With an exemption for extrema the failure returns. The cone bound is 14.1 times worse in translation (adv-0031, 60 %).

Retracted (adv-0034): "the clip damages the interface because it acts inside the narrow band". The number: a clip outside the band, with 144 band cells withheld, moves the volume error by the same +30.4 %. The clip fires where psi is the extremum of its own stencil (adv-0033). Also retracted: the clip is inactive where psi is smooth (adv-0187).

Cost: 4 commands, 5843 characters, 1461 tokens: `find clip value bound psi retracted --method slls -n 8`; `find clip volume polyhedral --status retracted --method slls -n 6`; `why slls-adv-0031`; `why slls-adv-0034`.

## 10. Time order of `movingClosestPointTrace`

First order (ext-0017, 90 %). Half the time step divides the error by 1.96; the plain transport has 4.00 (rigid rotation, N = 32). Cause: the model samples the new velocity at the old point moved along the normal. The two-pass model `movingClosestPointTraceTwoPass` removes this time error: 6.14e-3 falls to 6.68e-4, 9.2 times (ext-0082). A mesh part stays, so the error is still 14.4 times the plain error of 4.65e-5 (ext-0019). The size of the effect in the coupled solver is not measured. The same term is in the coupled code path; this was read, not run (ext-0021, open). The method keeps the one-pass model (ext-0076).

Cost: 5 commands, 17554 characters, 4388 tokens: `find movingClosestPointTrace time order interface turns --method slls -n 7`; `why slls-ext-0082`; `find movingClosestPointTraceTwoPass coupled --method slls -n 5`; `find extension first order in time coupled solver not measured --type open --method slls -n 5`; `src slls-ext-0017 coupled`.

## Cost table

| question | commands | lines | characters | tokens |
|---|---|---|---|---|
| 0 | 2 | 83 | 9264 | 2316 |
| 1 | 3 | 66 | 10382 | 2596 |
| 2 | 1 | 13 | 3854 | 964 |
| 3 | 2 | 19 | 3324 | 831 |
| 4 | 4 | 32 | 5363 | 1341 |
| 5 | 2 | 25 | 3899 | 975 |
| 6 | 3 | 169 | 23526 | 5882 |
| 7 | 2 | 13 | 2362 | 590 |
| 8 | 3 | 45 | 8435 | 2109 |
| 9 | 4 | 34 | 5843 | 1461 |
| 10 | 5 | 123 | 17554 | 4388 |
| total | 31 | 622 | 93806 | 23452 |
