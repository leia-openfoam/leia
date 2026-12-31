---
title: "The rising bubble"
description: "3D bubble of Hysing/Turek type against Basilisk and interFlow; the level set breaks at the bubble with two of three locators of the velocity extension."
aliases: [rising bubble, risingBubble3D, Hysing benchmark]
kind: case
status: open
part: surface-tension
tags: [case, part/surface-tension]
date: 2026-12-27
decided_by: [config/risingBubble/caseA3D.yaml, config/risingBubble/caseB3D.yaml]
code: [cases/risingBubble3D, cases/interFlowRisingBubble3D, cases/basilisk/risingBubble/risingBubble.c, workflow/scripts/rising_bubble]
sources: [STATUS 11.49 items 90 95 96 97]
---
# The rising bubble

> Verdict (2026-12-27). Case A PASSES, case B FAILS; three meshes N = 32, 48, 64. The semi-Lagrangian level set needs the locator `gradientLine` of the velocity extension: the bubble breaks up with `interfaceCellQuadric` and `interfaceCellQuadricFocal`. With `gradientLine` and the common time step case A passes at N = 48 and 64 (rise speed -0.6 %, volume error 3.4 % at N = 64, volume order 1.2 to 1.3). Case B fails at all three meshes in the volume (8.7, 11.2 and 9.2 %, limit 5 %): a gain of gas from t = 1.0 to 1.5 on does not get smaller with the mesh and the step. Its rise speed passes at N = 48 and 64. Basilisk and interFlow conserve the volume and are 8 to 134 times faster at N = 64. Numbers: [STATUS 11.49 item 90](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md).

## What it is

A sphere of diameter 0.5 rises in a box of 1 x 2 x 1. Case A: density ratio 10, Eo = 10, no-slip walls, T = 3, reference Turek et al. 2017. Case B: density ratio 1000, Eo = 125, slip side walls, T = 3.5, reference the published interFlow and interIsoFoam runs at N = 320. The three solvers use the same mesh and the same time step.

## Findings

1. The failure is kinematic: it is the same without surface tension.
2. First cause: the end of the band of the velocity extension in the liquid. Second defect: the rim on the gas side, which [[concepts/level-set-gradient-jump]] relates to the velocity along the normal.
3. Refinement does not remove the failure of the first locator (N = 32 and 64 break at nearly the same time).
4. The common time step is the smaller of the capillary limit and 0.5 h/u_max of Basilisk. In case B the Courant limit decides.
5. A run is judged at its end time: rise speed about 2 %, volume error at most 5 %, one piece of gas.

## Log

- 2026-12-27: case, gates G0 to G5, coarse runs, diagnostic arms, focal locator negative, common step; `gradientLine` over the full horizon pre-registered.
- 2026-12-27: `gradientLine` over the full horizon, N = 32: no run passes. In case A the volume error is of about first order in the time step, and the small step gives facets along the mesh. Basilisk and interFlow at N = 64 with the common step are done; the semi-Lagrangian solver at N = 64 is open.
- 2026-12-27: gate G3 of case A passes (jump 195.9996 of 196, largest velocity 3.6e-10), so all gates pass. The cells without a point of `gradientLine` are far from the interface: in case A with the common step there are none within 6 cells, so they do not cause its volume error of -8.2 %; in case B 1.7 to 3.5 % of the cells within 3 cells at the end. The mesh ladder N = 32, 48, 64 is pre-registered.
- 2026-12-27: mesh ladder, build 605497b4: run 0 is byte-identical to the earlier run. Two outer iterations equal three to about 1 % in the rise speed (A 0.75 %, B 0.46 % at the end), with the same volume error. 93 to 98 % of the steps of the line search belong to lines that end at a critical point and give no point.
- 2026-12-27: case A passes at N = 48 with `gradientLine` and the common step: rise speed -2.2 %, volume error 4.8 %, one piece. The volume error falls with order 1.3 from N = 32. Case B with two outer iterations at N = 32 ends in 9 pieces.
- 2026-12-27: `gradientLine` with the box stop is byte-identical at N = 32 and about twice as fast. `gradientLineExact` misses the limit of 0.5 % in the rise speed of case A (0.517 %) and stopped in case B with a floating point exception (defect, fixed in 350527be, repeat queued).
- 2026-12-27: case B fails at N = 48: the volume error is 11.2 %, larger than at N = 32 (8.7 %). The rise speed passes (+2.0 %). The volume converges until about t = 2 and not after t = 2.5, when |grad psi| at the interface becomes uneven. Missing points of the locator are not the cause.
- 2026-12-27: case A passes at N = 64. `gradientLineExact` with its fix misses the limit of 0.5 % at N = 32 in A (0.552 %) and in B (0.504 %, volume 0.52 points).
- 2026-12-27: case B gains gas in two different places: at N = 32 93 % of the gain after t = 2 is where the bubble is thinner than 3 h, at N = 48 only 35 %. The prediction that the thin rim is the reason at both meshes is falsified.
- 2026-12-27: case B at N = 64 fails in the volume (9.2 %). The rate of the gain after t = 2 is the same at N = 48 and 64. An exploratory evaluation places the gain at N = 64 at the concave bottom of the bubble. The cause is open.
- 2026-12-28: case A with the common fit and two outer iterations misses the volume limit of 5 % at N = 48 (-5.5 %), rise speed -0.9 % at t = 3 (without the fit -5.0 %); the center of mass is closer to the reference. N = 64 runs ([STATUS 11.49 item 118](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-28: the volume loss of case A is the first-order time error of the velocity extension: half the step halves it, four outer iterations change nothing. `movingClosestPointTrace` with the common fit: -0.68 % instead of -9.65 % at N = 32. In case B it does not help (gain of 9.9 % at N = 32, 9.2 % at N = 48, t = 3): another cause ([STATUS 11.49 item 119](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-28: case B, where the volume comes from (exploratory): the flux of the extended velocity through the interface explains 1 to 3.5 % per unit of time of a gain of 5 to 8 %; the control (case A) has an offset of up to 1.6 %. The larger part is made by the transport of psi. The gain at t = 3 is 9.9, 9.2 and 9.3 % at N = 32, 48, 64: it does not fall with the mesh ([STATUS 11.49 item 122](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-28: case A with the one method, N = 32, 48, 64: rise velocity error at t = 3 -2.8, -1.8, -1.3 %, largest volume error 0.7, 0.5, 0.1 % (before the velocity at the new time level 9.7, 5.6, 3.4 %). DIAGNOSTIC: linearUpwind for the momentum gives rise errors below 0.4 % at N = 32 and 48; the supervisor keeps Gauss upwind ([STATUS 11.49 item 123](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-28: CORRECTS the line above on the flux: the exact flux of the interface velocity makes no gain in case B (between +1 and -3 % per unit of time). The gradient of the 26-point fit makes +5 to +7.5 %, in cells where a quadratic does not describe psi (thin rim, concave bottom, kink). An offline replay with this gradient gives the rate of the solver ([STATUS 11.49 item 125](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
- 2026-12-29: `gradientLineStiffExact` gives the errors of `gradientLine` in case A at N = 32, 48 and 64 within 0.01 percentage points and is 2.7 times (N = 48) and 5.6 times (N = 64) faster · [STATUS 11.49 item 139](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)
- 2026-12-31: the rising bubble, case A, with the one configuration (studies `p2BubbleAN{32,48,64}`; 8, 8 and 16 ranks): every entry of the bubble table of the pre-print is reproduced in the printed digits (N = 64: rise velocity -1.12 and -1.33 %, centre of mass -1.20 and -1.15 %, sphericity +0.41 and +0.48 %, largest volume error -0.10 %); N = 64 equals `omBubbleAN64` in every bit ([STATUS 11.55](https://github.com/leia-openfoam/leia/blob/feature/slls-amr/STATUS.md)).
