---
title: "Semi-Lagrangian level set on cubic cells with dynamic AMR"
description: "The AMR line of the pre-print, version 1: blastAMR with two levels and a uniform band of finest cells, the unit-cube fit operator, a quadratic mesh transfer; the first 4-rank runs complete and do not depend on the decomposition or on a redistribution."
aliases: [AMR line, SLLS AMR, cubicLatticeQuadraticWeightedLeastSquares, slMeshTransfer, slRefinementBand, amrBand]
kind: concept
status: open
part: advection
tags: [concept, part/advection]
date: 2026-11-23
decided_by: [config/slAmr/amrSmokeTranslation3D.yaml, config/slAmr/amrDecompSerial3D.yaml, config/slAmr/amrDecompNp4_3D.yaml, config/slAmr/amrBalance3D.yaml]
code: [src/leiaLevelSet/semiLagrangian/meshTransfer/slInterfaceGradedRefinementBand.C, src/leiaLevelSet/semiLagrangian/cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C, src/leiaLevelSet/semiLagrangian/meshTransfer/slQuadraticFitMeshTransfer.C, src/leiaLevelSet/semiLagrangian/meshTransfer/slRefinementBand.C, applications/solvers/leiaSemiLagrangeLevelSetFoam/leiaSemiLagrangeLevelSetFoam.C]
sources: ["STATUS 11.44", "STATUS 11.47", "docs/plan-sl-amr-preprint.md"]
---
# Semi-Lagrangian level set on cubic cells with dynamic AMR

> Verdict (2026-12-01, MEASURED). On a flow with strong compression (3D deformation, 3D shear) the band `interface` (6 finest layers, two cells of the middle level) loses accuracy: with the finest cell 1/64 the shape error at T is 1.64 (quadratic) and 1.34 (distance) times the uniform error, and with the finest cell 1/128 it is near the uniform error of N = 64. The adaptation itself is clean (a band that refines every cell equals the uniform run in the printed digits). The cause is the loss of information outside the band: the compression carries level sets from the coarse region into the stencils of the interface cells. The band `interfaceGraded` (the same 6 cell layers at every level) lowers the error to 1.34 and 1.16 times at 0.8 times the cells; a wider finest band is not a remedy. Open: the base 32 rungs, the shear flow, the wall layers together with the graded band.
>
> Verdict (2026-11-23, MEASURED). The kinematic semi-Lagrangian solver runs on a mesh that blastAMR adapts in every step, with two refinement levels and load balancing, and the result does not depend on the decomposition. As built, the line does NOT keep the accuracy of the uniform mesh: on the 3D translation ladder the shape error of the finest rung (1.80e-2) is above the middle rung (1.18e-2), because the error of psi enters the fine band at its leading edge. The algebraic rescaling with the max-deviation trigger does not repair this; it destroys the field.

## What it is

The line builds on the ghost-cell fit ([[concepts/sl-ghost-cell-reconstruction]]). Four new run-time-selectable parts, all inert by default:

- **The unit-cube operator.** On a cube with all 26 lattice positions filled, the anchored weighted least-squares fit is one 9 x 26 matrix, computed once. Cells with a boundary face in the stencil keep the fit per cell.
- **The mesh transfer** `quadraticFit`. A child cell gets the value of the parent's quadratic at its centre. A merged cell gets the mean of its children minus (h_c^2/8) tr(H). Both are exact for a quadratic field. OpenFOAM's default copies the parent value, which is first order.
- **The refinement band.** A field marks the cells within 6 layers of the interface: 3 for the face curvature, 1 for the fit stencil, 1 guard against ghost values, 1 for the travel at CFL at most 1. The count follows from the stencils (no free parameter); the curvature study C2 of the plan must confirm it. A buffer of 2 cells separates the levels.
- **The rescaling** as a source of the `slSource` family ([[concepts/algebraic-rescaling-eulerian]]), with a deterministic trigger. Written, not yet measured.

## The numbers

All numbers are in STATUS 11.44. Base N = 16, finest h = 1/64, T = 0.1, CFL 0.5, 4 ranks: 56 steps, 20 mesh changes, 46104 to 50472 cells, relative volume error 2.03e-5, relative shape error 3.73e-3. The matrix symbol with three cell sizes ([[concepts/sl-amplification-symbol]]) gives the buffer of 2 cells a growth factor - 1 of at most 2.4e-3 in 3D, below the criterion 4.41e-3.

## Open

- The bit-identity run of the inert composition root on the advection regression set.
- The unit gates of the transfer and of the unit-cube operator.
- The advection ladders against the uniform control, without and with the rescaling.
- The restriction of the ghost values is the plain mean of the children; a restriction that is exact for a quadratic is a roadmap candidate.

## Log

- 2026-11-23 · first 4-rank smoke passes; a cell with hanging nodes has no hexahedral shape, so the lattice comes from its 8 anchor points (4768 cells without a lattice before, 0 after) · STATUS 11.44
- 2026-11-23 · serial against 4 ranks and the forced load balancing (15 redistributions against 5): equal cell counts at every mesh change, differences at round-off; both read-outs fail as written, because a relative difference of the volume error is not bounded where the error crosses zero · STATUS 11.44
- 2026-11-23 · ladder A1 (3D translation) falsifies the line as built: AMR shape error 4.82e-2, 1.18e-2, 1.80e-2 against uniform 4.05e-2, 9.64e-3, 2.31e-3; the error of psi enters at the leading band edge. The rescaling with the max-deviation trigger is destructive (it fires in every step after the first event). The unit-cube operator equals the ghost-cell class; the inert root is identical on the hexahedral regression rungs · STATUS 11.44 items 7 to 11
- 2026-11-25 · AMR rotation with exact inflow data fails at a wall: a level-0 wall cell next to the level-1 buffer grows by 2.4 per step, false sign changes refine the mesh to the wall at step 30, volume error 26 %; the band reaches the wall above the sphere. The AMR translation is not exact (E = 8.4e-4 h against 8.4e-11 h uniform) · STATUS 11.45 item 2; the wall treatment: [[concepts/sl-wall-boundary-treatment]]
- 2026-12-01 · DEFECT corrected: after a change of the mesh the flux kept the base amplitude, so the time step of a reversed flow stayed at its first value (1520 steps against 1046); the earlier AMR ladders of the reversed flows have an unmatched time-step law · STATUS 11.47 E5
- 2026-12-01 · the wall rule carries the dynamic mesh: the adapted rotation along the walls (band `interfaceAndWalls`, boundary state in the mesh registry) has 4.0299e-5 against 4.0307e-5 of the uniform mesh · `config/slAmr/wallBandRotationAmr3D.yaml`, [[concepts/sl-wall-boundary-treatment]]
- 2026-12-01 · the cause of the deficit on the deformation flow: a numpy prototype that replaces the field outside the band by its coarse representation reproduces it (1.68 against 1.64 times the uniform error); null arms equal the uniform run · `docs/analysis-amplification-sl/numpy/sl_proto_amr.py`, `config/slAmr/amrBandDeformationB16.yaml`, STATUS 11.47 F1 to F3
- 2026-12-01 · new band `interfaceGraded` with the mesh dictionary `blastAMRgraded`; finest 1/64: 2.05e-1 against 2.51e-1 (quadratic) and 1.18e-1 against 1.37e-1 (distance) at 0.8 times the cells · `config/slAmr/amrGradedDeformationB16.yaml`, STATUS 11.47 F4, F5
- 2026-12-01 · base 32 (finest 1/128), deformation, quadratic: band `interface` 2.57 times the uniform error at T (6 layers) and 1.53 (12 layers, twice the cells); graded band 1.92 with 12 % of the uniform cells. The gap to the uniform mesh at T grows with the resolution; at T/2 against the exact field the adapted runs are within 1 to 30 % · `config/slAmr/amrBandDeformationB32.yaml`, `amrGradedDeformationB32.yaml`, STATUS 11.47 H1
- 2026-12-01 · shear flow: at T/2 the adapted run equals the uniform run (0.99 times, finest 1/128, quadratic); at T it has 13.6 times the uniform error, which the reversal makes 67 times smaller than the error at T/2. The adapted mesh adds an error that the reversal does not remove · `config/slAmr/amrGradedShear3D.yaml`, STATUS 11.47 H2
- 2026-12-01 · band `interfaceGradedAndWalls`: the adapted rotation along the walls equals the uniform mesh (4.0346e-5 against 4.0307e-5) with 349 000 cells against 690 000 to 1 034 000 of the first band with walls · `config/slAmr/wallGradedRotationAmr3D.yaml`
- 2026-12-01 · adaptation in every third step at CFL 0.3 (token `AMR_ADAPT_INTERVAL`, floor(1/CFL) from the travel layer of the band): the same errors within 1.6 %, 2.2 to 2.3 times faster · `config/slAmr/amrGradedIntervalB32.yaml`
- 2026-12-01 · cost: one cell and step of an adapted run costs about 18 times that of a static mesh; more than half is the construction of two reconstruction objects after every change of the mesh. Open: one shared object · STATUS 11.47 G5
- 2026-12-01 · candidate band `interfaceResidual` (a target level from the residual of the 26-neighbour fit, one tolerance): prototype 1.02 times the uniform error at 0.42 of the cells; first solver run (finest 1/64, quadratic, tolerance 1) 1.19 times at T against 1.34 of the graded band · `config/slAmr/amrResidualDeformationB16.yaml`
- 2026-12-01 · the finest cell 1/256 (base 64, graded band, deformation, quadratic): 1.25e-1 at T/2 (0.35 of the uniform N = 128 error) with 6 % of the uniform N = 256 cells; 5.89e-2 at T (3.4 times the uniform N = 256). The adapted runs converge with the orders 1.6 to 1.8 at T/2 and with first order at T · `config/slAmr/amrGradedDeformationB64.yaml`, STATUS 11.47 K1
- 2026-12-01 · the corrected step (no damping) on the adapted mesh raises the error at T (8.91e-2 against 5.64e-2): the deficit at T is information lost by the coarsening, not the damping of the fit on coarse cells · `config/slAmr/amrGradedBackAndForthB32.yaml`, [[negative-log]]
- 2026-12-01 · CORRECTION of the cause ([[retraction-log]]): the coarse cells reach the interface also without compression. A disturbance at the downstream edge of the band decays upstream by (1 - c)/(1 + c) per cell (c = the local Courant number): 0.024 after 6 layers at c = 0.3, 0.41 at c = 0.075. And the band has a defect where the sheet is under-resolved: in 86 of 2050 steps interface-layer cells are below the finest level. The requirement of the supervisor is "coarsening has no impact on the volume fraction" · STATUS 11.47 L4, `docs/analysis-amplification-sl/numpy/band_edge_upstream_mode.py`, `band_material_history.py`, `config/slAmr/bandMarginDiagnostic3D.yaml`
- 2026-12-01 · GOAL (supervisor): the dynamically adaptive method with blastAMR and Navier-Stokes results until 2026-12-20. The two-phase solver has the dynamic mesh root and a stub at the mesh update; the composition of the kinematic solver is to be ported first.

