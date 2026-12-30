---
title: "Damping of a marginally resolved structure by the semi-Lagrangian step"
description: "The error of the 3D deformation flow at T is the damping of a sheet of 2 to 4 cells by the quadratic interpolation at the departure point; it rises with the Courant number, the departure point is not its cause, and the error at T of a reversed flow does not see the error at T/2."
aliases: [deformation flow error, thin sheet, marginal waves, damping symbol, reversed-flow cancellation, endReference characteristic, pointValueBackAndForth, BFECC]
kind: concept
status: open
part: advection
tags: [concept, part/advection]
date: 2026-12-01
decided_by: [config/slAmr/deformationCflProbe3D.yaml, config/slAmr/deformationFootProbe3D.yaml, docs/analysis-amplification-sl/sympy/damping_marginal_waves.py]
code: [workflow/scripts/sl_exact_field.py, src/leiaLevelSet/semiLagrangian/pointValueBackAndForthScheme.C, applications/solvers/leiaSemiLagrangeLevelSetFoam/referenceOnPresentMesh.H]
sources: ["STATUS 11.47"]
---
# Damping of a marginally resolved structure by the semi-Lagrangian step

> Verdict (2026-12-01, MEASURED and DERIVED). In the reversed 3D deformation flow the exact phase at T/2 is a sheet that is 2 to 4 cells thick at N = 128. The step of the method damps a structure of this size, and this damping is the shape error at T: it rises with the Courant number on a fixed mesh, it does not change with the foot integrator, and a prototype of the step with the exact velocity reproduces it. The remedy for the accuracy at T/2 is resolution; a step without damping returns the sphere at T and is no better at T/2.

## What was measured

All numbers are in STATUS 11.47, part A.

- **Location.** At T the error sits in one patch of the sphere (5 % of the interface cells at N = 128, a dent of up to 15 cells); the median displacement of the interface cells is 0.07 cell sizes.
- **The sheet.** From the exact field ([[cases/kinematic-advection-cases]]; the script `sl_exact_field.py` traces the characteristics back): at T/2 only 33 % of the phase volume is at least 3 cells thick at N = 128, and 4.5 % at N = 64.
- **Not the departure point.** Three foot integrators give the same shape error within 0.2 % (`deformationFootProbe3D`).
- **The time step.** N = 64, CFL 0.15 to 0.9: the shape error rises from 8.4e-2 to 3.4e-1 (`deformationCflProbe3D`).
- **The symbol.** A wave of 8 cells keeps 0.31 of its amplitude over 100 cells at Co 0.3, a wave of 12 cells 0.78; the damping is about proportional to Co for Co <= 0.3 ([[concepts/sl-amplification-symbol]], script `damping_marginal_waves.py`).

## The reversed flow hides the error at T/2

The symbol of the step back is the complex conjugate of the symbol of the step forward. A phase error of the way out is undone on the way back; only the damping stays. So the shape error at T of a reversed flow measures the damping, and not the accuracy of the interface at the largest deformation. MEASURED with a numpy prototype of the step (exact velocity, N = 64): the step with the back-and-forth error compensation has a sign-mismatch volume of 5e-4 at T against 1.1e-1 for the plain step, and 1.25 against 1.22 at T/2 against the exact field.

Two tools follow from this:

- `endReference characteristic` in `leiaSemiLagrangeLevelSetFoam`: the reference of the error metrics is the exact field at the report time, on static and dynamic meshes.
- `characteristicProfile`: the exact level-set function of a prescribed flow as a patch value, the inflow datum of the wall treatment in a deforming flow ([[concepts/sl-wall-boundary-treatment]]).

## Candidates

- **Resolution by dynamic AMR** ([[concepts/sl-dynamic-amr]]). Open: `exactAmrDeformation3D`, `exactAmrShear3D`.
- **The back-and-forth corrected step** `pointValueBackAndForth`: |G_c| = |G| (3 - |G|^2)/2, the same phase, three steps per time step, no parameter. It removes the damping (a wave of 8 cells keeps 0.994). Open: its error at T/2 at N = 128 (`exactDeformation3D`), where the sheet is marginally resolved.

## Log

- 2026-12-01 · the error at T is located, the sheet thickness is derived from the exact field, the departure point and the number of steps are excluded, the damping symbol is derived · STATUS 11.47 A1 to A5
- 2026-12-01 · the prototype reproduces the solver; the corrected step returns the sphere at T and does not change the error at T/2 at N = 32 and 64 · STATUS 11.47 A6, A7
- 2026-12-01 · solver, exact reference: the shape error at T/2 is 1.32 and 3.52e-1 at N = 64 and 128 (quadratic; order 1.91), 6 times the error at T; the corrected step has the ratios 1.01 and 0.99 at T/2 and is not a remedy · `config/slAmr/exactDeformation3D.yaml`, STATUS 11.47 E1
- 2026-12-01 · N = 256: the order of the shape error at T rises to 1.73 (quadratic) and 1.82 (distance); the volume error stays at first order · `config/slAmr/paperDeformationUnitCubeN256.yaml`
- 2026-12-01 · the remedy is resolution; the state of the dynamic mesh on this flow is in [[concepts/sl-dynamic-amr]]
- 2026-12-01 · the reconstruction of the linear line ([[concepts/linear-semi-lagrangian]]) has the same error at T/2 and a 12 times smaller error at T at N = 128, because its step does not damp (|G|^2 = 1 + theta^4/4, linearly unstable). The error at T of a reversed flow ranks schemes by their damping, not by their accuracy at the largest deformation · `config/slAmr/linearQuadraticMatched3D.yaml`, STATUS 11.47 J
- 2026-12-08 · the same reading explains the coarsening excess of the dynamic mesh: 1.035 times the uniform shape error at T/2 and 1.111 at T (finest 1/128), because a merge and the transport on coarser cells are amplitude errors that the reversal does not undo · [[concepts/sl-dynamic-amr]], STATUS 11.47 U12
- 2026-12-29 · errors over the CFL number 0.3, 0.6, 0.9 in the solver (shear, deformation, deformation in the turning frame; N = 32, 64, 128): at T/2 and in the turning frame the error changes by at most 18 %, at T of the reversed flows it grows 2.0 to 4.7 times. The time step does not repair the thin sheet · STATUS 11.49 item 168
- 2026-12-29 · a sheet between two planes: the fit reproduces a parabola across the sheet exactly for every thickness, one reconstruction of a sheet with varying thickness has 0.7 % at 2 cells, and the data away from the sheet change this by 16 % at most. The error grows with the distance travelled across the mesh (15 times after 16 cells). A transported distance loses sheets below 2 cells. The volume fractions from one plane for each cell lose 68 % of a sheet of one cell that psi holds · STATUS 11.49 items 170, 171
- 2026-12-30 · the volume fraction of the solver on a sheet between two planes (`leiaSetFields`, 448 fields): a parabola sheet that psi holds exactly loses 11 % of its liquid at 2 cells, 21 % at 1.5 cells and 68 % at 1 cell. The cause is the offset of the plane of the phase indicator, the mean of the cell and its 6 face neighbours: dV = -0.405/w^2 (derived, measured -0.40 to -0.43). The same term makes the initial volume of the sphere 0.91 (h/R)^2 too small. The measure region of the two-plane prototype of 2026-12-29 missed the planes for w >= 3; corrected, the verdicts stay · STATUS 11.49 items 173, 174
- 2026-12-30 · proposal of the supervisor, numpy prototype: the roots of the quadric on the edges of the 24 tetrahedra of a cell, with the closed form of the cut, hold a flat parabola sheet of one cell or more to round-off (the solver loses 68 % at one cell); at half a cell 17 % are lost. The Detrixhe-Aslam formula with the vertex values of the quadric and linear roots keeps 29 % of the loss. Open: a curved interface, a fit that is not exact · STATUS 11.49 items 175, 176
- 2026-12-30 · the phase indicator `quadricRoots` (new class, the default unchanged), static tests in the solver's code path: a flat parabola sheet is held to round-off down to one cell (34 % lost at half a cell, `detrixheAslam` 93 %); the volume error of the sphere and the ellipsoid is one tenth, order 2 (sphere: -0.097 (h/R)^2 for -0.91). Against: with a distance profile in a sheet of 1.5 to 3 cells it is worse than the plane, because the roots follow the fit and the fit rounds the kink. No moving interface yet · STATUS 11.49 items 177, 178
- 2026-12-30 · the deformation flow in the turning frame in the solver at N = 256: shape error 0.986 V0 at T (2.448, 1.936, 1.380 at N = 32, 64, 128), order 0.48, 62 times the value of plicRDF; the prototype has 0.983 · STATUS 11.49 item 179
- 2026-12-30 · the error of one step on the exact deformed field (prototype): the cubic Taylor term explains 0.57 to 0.90 of it where the sheet has 4 cells or more and nothing below 4 cells; a linear least-squares fit of the same stencil has an equal or smaller one-step error (one half in sheets below 4 cells at T/2). A constant shift of psi that restores the volume removes only 14 % of the cells with the wrong sign at T of the turning frame at N = 128 · STATUS 11.49 items 183, 185
- 2026-12-30 · a flat sheet with a varying thickness in rigid translation (prototype): the quadratic step has the order 0.6 to 0.9 while the sheet has 4 cells or less across, and the order 2.0 to 2.1 from 8 cells on; the error is 0.73 (D/L)/m^2 (m the half thickness in cells, D the travelled distance, L the wave length of the thickness), proportional to the travelled distance. A linear least-squares step on the same stencil is worse at every thickness and unstable · STATUS 11.49 items 186, 187
- 2026-12-30 · interFlow on the deformation flow in the turning frame, own runs (16 ranks, limit 0.3): plicRDF 0.743, 0.367, 0.131 V0 and isoAlpha 0.701, 0.294, 0.121 V0 at N = 32, 64, 128 (the level set: 2.448, 1.936, 1.380); the published values of plicRDF are reproduced in every digit with the limit 0.2. At N = 128 the level set takes 3.6 and 7.3 times their wall clock · STATUS 11.49 item 192
- 2026-12-30 · `quadricRoots` on the kinematic ladder (psi equal in both arms): the shape errors of the deformation flows are 3 to 40 % larger than with `detrixheAslam`, the difference falls with the resolution; shear at N = 128 and the rotation agree within 3 %. The plane of `detrixheAslam` hides a part of the transport error in thin liquid · STATUS 11.49 item 193
- 2026-12-30 · the kinematic tests run without a velocity extension. With `movingClosestPointTrace` in the kinematic solver the shape error at T/2 of the deformation flow falls to 0.29 and 0.37 (reversed flow) and to 0.64 and 0.51 (turning frame) at N = 32, 64; at T of the turning frame it is 1.31 and 1.05 times the run without it, with fragmented liquid. Cause open · STATUS 11.49 items 189, 191, 194
- 2026-12-30 · the turning frame in a box that is wider by 0.25 on each side: without the velocity extension the shape error at T is 1.59 and 1.20 times the one of the unit box (N = 32, 64), because the unit box replaces the far field by exact values through its walls; with the extension the error at T is 1.24 and 1.33 times the run without it also in the wide box, so the wall data are not the cause of its failure · STATUS 11.49 items 199, 201
