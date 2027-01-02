---
title: "Boundary points as advected unknowns: the wall treatment of the semi-Lagrangian fit"
description: "Decided 2026-11-26: on cubic cells, boundary-face, edge and corner values are advected unknowns and a wall cell uses the 27-point tensor interpolant; exact for a quadratic, no growth at walls in the symbol, and with a cell-value velocity gradient the rotation near the walls is second order in dt."
aliases: [wall tensor, cubicLatticeWallTensor, faceUnknownsTensorI2, boundary face unknowns, taylorCellGradient, advanceBoundary]
kind: concept
status: open
part: advection
tags: [concept, part/advection]
date: 2026-11-26
decided_by: [docs/analysis-amplification-sl/sympy/wall_face_unknowns.py, docs/analysis-amplification-sl/sympy/wall_edges_corners.py, config/slAmr/wallTensorExact3Dserial.yaml, config/slAmr/wallTensorRotationCellGradDt3D.yaml]
code: [src/leiaLevelSet/semiLagrangian/cubicLatticeWallTensorReconstruction.C, src/leiaLevelSet/semiLagrangian/foot/slTaylorCellGradientFootIntegrator.C, src/leiaLevelSet/semiLagrangian/slReconstruction.H]
sources: ["STATUS 11.45", "docs/plan-sl-amr-preprint.md section 6 items 8 and 9"]
---
# Boundary points as advected unknowns: the wall treatment of the semi-Lagrangian fit

> Verdict (2026-11-26, MEASURED). The production boundary data (`stencilBoundaryFaces inflowOnly`) make a wall cell fall back to a linear fit wherever a face is dropped, and that error stays in the domain when the flow is tangential to the wall: the rigid rotation has 9.3e-3 h in the wall cells and an interface error that does not fall with dt ([[concepts/sl-amplification-symbol]], STATUS 11.45 item 3). Boundary-face, edge and corner values as advected unknowns with the wall cell on the 27-point tensor interpolant are exact for a quadratic and have no growth at walls in the symbol. The class `cubicLatticeWallTensor` with the foot integrator `taylorCellGradient` gives second order in dt near the walls (E 2.59e-4, 6.48e-5, 1.62e-5 h). Supervisor's decision for the AMR line on cubic cells; the unstructured form is a roadmap item.

## What it is

- Each wall cell owns the psi value of its boundary points: one face centre per wall, one point on each boundary edge (at the height of the cell centre), the corner. The values are cell fields exchanged through the stencil map, so the treatment works across processor boundaries.
- A wall cell is evaluated with the tensor-product quadratic on the nodes {wall, 0, 1} along each wall axis and {-1, 0, 1} along the others. Every other cell keeps its fit; an interior cell reads no face data.
- `advanceBoundary` (a hook of `slReconstruction`, inert by default) moves every boundary point from its own departure point in the interpolant of psi^n. A departure point outside the domain takes the patch value at the new time; an inflow edge or corner takes the quadratic in the wall plane through patch and cell values.
- The velocity at a boundary point and the dt^2 term of the cell foot must come from cell values: the Gauss gradient of `reconstruct(phi)` reads the adjacent cell value on a wall face.

## Evidence

| claim | number | where |
|---|---|---|
| production inflowOnly is inexact; it grows in tangential flow | linear fallback in 32,256 wall cells; symbol growth 3.7e-2 for Co 0.1 to 0.75 (tangential). RETRACTED 2026-11-30: the growth 1.2e-3 to 3.1e-3 at the inflow wall at small Co (a stencil of the script that the code does not have; [[retraction-log]]) | STATUS 11.45 items 3 and 6 |
| face unknowns with a least-squares wall fit amplify | 4.0e-2 per step at the outflow wall, mode (pi, pi) along the wall | `wall_face_unknowns.py` |
| tensor interpolant + inner cells without face data + inflow from data | no growth at Co >= 0.1 at walls, edges, corners; 2.6e-4 at Co 0.0164, falling with thickness | `wall_face_unknowns.py`, `wall_edges_corners.py` |
| exactness in the solver, sphere leaving through the outflow wall | max error 2.4e-9 h over all cells, serial = 4 ranks | `config/slAmr/wallTensorExact3Dserial.yaml` |
| rotation near the walls | E 2.59e-4 / 6.48e-5 / 1.62e-5 h, wall cells 2.81e-4 / 7.05e-5 / 1.77e-5 h at dt, dt/2, dt/4 | `config/slAmr/wallTensorRotationCellGradDt3D.yaml` |

## Open questions

- Stage B: face values across level transitions along a wall (AMR), and the wall rule of the refinement band.
- The unstructured formulation (plan section 6 item 9).
- A mesh ladder of the rotation near the walls; the corner power bound.
- A contact-angle condition as a normal-derivative row of the same construction.

## Related

[[concepts/sl-amplification-symbol]] · [[concepts/sl-dynamic-amr]] · [[concepts/sl-ghost-cell-reconstruction]] · [[models/sl-reconstruction]] · [[concepts/departure-foot-ab2-centring]]

## Log

### 2026-11-26
Created. Symbol analysis (three candidates, the third decided), the class, the exactness gate and the rotation gates of STATUS 11.45 items 6 and 7.

### 2026-11-30
Retraction of the small-Courant inflow growth of the standard data (see the Evidence table). The implementation gives the boundary datum to boundary points only; a wall cell is always evaluated with its interpolant, which bounds the wall-normal Courant number at an inflow wall by 1/2. Mesh ladder of the rotation near the walls (N = 72, 102, 144, dt proportional to h): order 2.00 and 1.99 of the absolute interface error (`config/slAmr/wallTensorRotationLadderN*.yaml`).

### 2026-12-01
- The unit-cube fit with zero-gradient face values as data is destroyed on the 3D shear flow at N = 256 (largest error of psi 2e8, shape error 2.44); the transient at N = 128 (9.7e3) was the same growth. The shear ladder of the pre-print draft stood on it: retraction log. `config/slAmr/paperShearUnitCubeN256.yaml`, STATUS 11.47 E2.
- A boundary without data: the class `cubicLatticeWallTensorKeptInflow` keeps the value of a boundary point whose departure point is outside the domain. It equals the control from N = 64 on and removes the transient (6.5); it is 2.3 times worse at N = 32 (quadratic), where the sphere starts 3 cells from the inflow boundary. `config/slAmr/shearKeptInflow3D.yaml`. Running: N = 256.
- Exact inflow data: the patch value `characteristicProfile` gives the exact psi of a prescribed flow. With it the wall treatment equals the control at T within 5 % on N = 32, 64, 128, has no transient (largest band gradient 14.7), and the quadratic level set converges with the orders 2.27 and 2.05 at T/2 against the exact field. `config/slAmr/exactShearWall3D.yaml`. Running: N = 256.
- Dynamic mesh: the boundary state lives in the mesh registry and is kept through a change of the mesh; with the band `interfaceAndWalls` the adapted rotation along the walls equals the uniform mesh (4.0299e-5 against 4.0307e-5). `config/slAmr/wallBandRotationAmr3D.yaml`, [[concepts/sl-dynamic-amr]].
- State at 03:45Z: at N = 256 the kept-inflow rule shows no growth (largest band gradient 3.5 at t = 0.63; the destroyed run had 2.9e4 there). The run with exact data is at t = 0.41 with 2.4. `config/slAmr/shearKeptInflowN256.yaml`, `exactShearWallN256.yaml`.
- The complete configuration on a dynamic mesh (wall treatment, exact inflow data, graded band with wall layers), shear flow, finest 1/64: the distance arm has 1.09 times the uniform wall-treated error at T, the quadratic arm 4.1 times. `config/slAmr/amrWallGradedShear3D.yaml`.
- The pre-print draft uses the wall treatment with exact inflow data for the shear flow since f9ff8e81 (a proposal; the supervisor decides).

- State at 06:47Z: the kept-inflow rule at N = 256 is complete (shape error 1.21e-4 at T, order 2.71 from N = 128, largest band gradient 6.0). `config/slAmr/shearKeptInflowN256.yaml`.
- 2026-12-01 · the tensor wall treatment runs on a dynamic mesh when the band keeps a wall zone of one level (`interfaceStencilAndWalls`): 9 736 tensor wall cells, none falls back; a transition in a wall stencil without the zone made the unit-cube fit unstable at the outflow wall · STATUS 11.47 P, [[concepts/sl-dynamic-amr]]
- 2026-12-04 · route (b), update-matrix model of one 2:1 edge on a wall (`docs/analysis-amplification-sl/sympy/wall_level_edge.py`, summary in `docs/analysis-amplification-sl/data/wall_level_edge_summary.md`; MEASURED, laptop): the rule B3 (every wall cell keeps its tensor interpolant; a missing point from the tensor interpolation of the other level; ghost data of interior cells through the coarse wall interpolant) is exact for a quadratic (2.5e-14) and adds at most +3.1e-3 of growth at outflow; the worst mode (+5.05e-3) is the interior 2:1 transition (control: +5.14e-3). The production rule is not exact at the edge (the coarse wall cell at an outflow wall falls back to a LINEAR fit) but grows only +1.22e-3 at outflow in 3D: the model does NOT reproduce the solver event, so it does not show that B3 removes it. Read from the code: the pruning sweeps of `buildWall` remove the tensor treatment from up to 20 wall cells on each side of an edge, which explains why `wallBandTensorTranslation3D` gave the same events as the unit-cube fit. OPEN: the cause of the solver event (mesh change resetting the boundary state, three levels at the wall, corners of a finite patch); next discriminator: a solver run on a STATIC adapted mesh with a level edge on the outflow wall
- 2026-12-08 · on a dynamic mesh with coarsening the walls decide the result of a flow through the boundary: oscillating translation, quadratic sphere, band error of psi 17 to 35 times the run without coarsening with the unit-cube fit, equal to four digits with `cubicLatticeWallTensor` and `interfaceStencilAndWalls` · [[concepts/sl-dynamic-amr]], STATUS 11.47 U15
- 2026-12-08 · OPEN DEFECT (read from the code, MEASURED in its effect): with `stencilBoundaryFaces inflowOnly` the reconstruction decides once, at its first call, which boundary faces are outflow; on a static mesh it is never built again, so a reversed flow through a boundary blows up after the reversal (oscillating translation, uniform N = 64 and 128: largest psi error 4e9 to 5e24). A dynamic mesh builds it again after every mesh change · STATUS 11.47 U15
- 2026-12-18: the wall unknowns advance once per advect CALL, not once per time step: the coupled solver with psiOuterCorrectors yes (nOuter 3) advances them three times per step, because it restores psi but not these states (STATUS 11.49 item 43, DERIVED from the code; size not measured). See [[concepts/psi-outer-correctors]].
- 2026-12-18: the effect of the triple advance on the oscillating droplet MEASURED (STATUS 11.49 item 43, R1): the replay with one call per step changes psi in the wall cells only (RMS over the domain at most 4.3e-7 h, band difference 0); the interface 27 cells away does not see it in 25 ms. The translating droplet, with flow through the walls, is still untested.
- 2026-12-28: the wall unknowns are set back to t^n in every outer iteration (`storeBoundaryState`, `restoreBoundaryState`). Before, a flow through the outflow wall gave an error of 1.1 h in the wall cell after 2 ms and a wave of two cells that travels upstream with the flow speed. Every coupled run with more than one outer iteration and a flow through the boundary is void (STATUS 11.49 item 118). An inflow needs a value of psi: `PSI_BOUNDARY rigidMotionProfile`.
- 2026-12-28: after the correction of the outer iterations the translating droplet runs to 60 ms without failure (N = 80: L2 2.5e-7 m/s at 20 ms, Basilisk 2.6e-4). On an adapted mesh a second defect: a wall cell with a new size takes the patch value of psi as its first value, and the error of psi at the outflow rises from 2e-4 to 3e-2 h. `cubicLatticeWallTensorInteriorStart` takes the quadratic through the three interior cells instead; its runs are pre-registered ([STATUS 11.49 item 118](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-30 · the acceleration of a boundary point with the time difference of the velocity at the point (hook `pointAcceleration`, class `cubicLatticeWallTensorInteriorStartPointAcceleration`, not the default): on the rigid rotation with omega(t) = cos(pi t/T) at N = 32 the wall cells have order 0.90 in the time step without the term and 1.98 with it, and the interface cells 0.70 and 1.89 (error ratio 19 at 2 pi/6400). On `rfWall` the errors at T change by less than 3e-6 relative at N = 32 and 64. The log now gives the largest wall-normal Courant number toward a wall and the cell-steps above 1/2 (0 in every run of that day) · STATUS 11.50 items 2, 5, 6
- 2027-01-01 · contact line: the normal-derivative row for a prescribed angle (open question above) is NOT pursued. With v.n = 0 on the wall the level set equation has no boundary condition (Fricke, Koehne, Bothe, doi 10.1016/j.physd.2019.01.008, Remark 3). The angle is read from psi and acts through the wall velocity (`contactRegionGNBC`, not compiled yet). The transport of a wall point extrapolates the velocity of the first two cells and does not read the wall patch: with no-slip this is a numerical slip · STATUS 11.59 item 38
- 2027-01-01 · RULE (supervisor, checked): with a Navier slip condition the mesh has to resolve the wall shear stress, not the slip length. Channel: relative error of the wall stress 1.61e-3, 4.02e-4, 1.00e-4 at N = 16, 32, 64, the same for lambda from 0.0016 h to 6.4 h. At a moving contact line the stress itself varies over lambda or eps, so a point value there needs smaller cells than the integral · STATUS 11.59 item 39 · `docs/sl-amr/transported-map/slip_length_check.py`
- 2027-01-02: HYPOTHESIS, test pre-registered, not run: next to a contact line with an angle other than 90 degrees the velocity extension gives no interface velocity to a wedge of cells, because their line of grad(psi) meets the wall first. psi then gets two slopes at the contact line and the error of the free angle does not fall with h. Remedy, selectable and off: the locator `gradientLineStiffExactBeyondPatch` (STATUS.md 11.59 items 40 and 41).
