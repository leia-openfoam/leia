---
title: "The jump of |grad psi| across the interface in the coupled semi-Lagrangian level set"
description: "The two phases strain the band differently, so the transported level set becomes non-smooth at its own zero set: on the oscillating droplet |grad psi| differs by 40 % across the interface after 3 ms (MEASURED 2026-12-17); every curvature delivery that fits one quadric across the zero set reads this jump, and the per-cell delivery turns a smoothed jump into more grid-scale noise than the parallel surface."
aliases: [gradient jump, kink of psi, normal strain jump, band strain]
kind: concept
status: open
part: surface-tension
tags: [concept, part/surface-tension, part/advection]
date: 2026-12-17
date_settled:
decided_by:
code: [workflow/scripts/gradient_jump_test.py, workflow/scripts/curvature_linear_response.py]
sources: [STATUS 11.49 item 34, STATUS 11.49 item 35, STATUS 11.49 item 36, STATUS 11.49 item 37]
---
# The jump of |grad psi| across the interface

> Verdict (open, 2026-12-17). The semi-Lagrangian transport gives `D ln|grad psi|/Dt = -n.grad(u).n`. For the mode-l potential flows the normal strain at the interface is `-(l-1)/R` inside and `+(l+2)/R` outside, times the normal velocity, so `ln|grad psi|` jumps across the zero set by `(2l+1)(eta(t) - eta(0))/R` (DERIVED). On the oscillating droplet at N = 80 the P2 part of the jump is -0.055, -0.197, -0.335 at 1, 2, 3 ms, 0.6 times that value; the water side follows its prediction within 7 to 16 % and the air side reaches about half, because the air Stokes layer (0.2 mm) smooths it (MEASURED, STATUS 11.49 item 36). A curvature delivery that fits one quadric over the 27 cells around a cut cell reads a field that is not smooth at the place where it evaluates.

## What it explains and what it does not

- The linear response about a frozen quadratic sphere (`curvature_linear_response.py`, STATUS 11.49 item 34) finds every delivery exact on the base state and second order on a smooth displacement. On a sharp jump every delivery (per cell, parallel surface, HT, HC) has a large error that grows with R/h; the jump alone does not separate the per-cell delivery from the parallel surface.
- With the jump smoothed over 0.1 R to 0.2 R (post hoc) the per-cell delivery has 1.6 to 3.6 times the grid-scale rest of the parallel surface, and its rest converges at order about 0.6 against about 1.4. This matches the cell-to-cell alternation of the per-cell curvature in the field runs (STATUS 11.49 item 18). HYPOTHESIS: the noise drives the band vorticity that strains the air side further, and the work deficit of the per-cell force (the over-damping) follows.
- The jump is a property of the transport, not of the delivery. It cannot be removed by a fit with a sharp kink term (negative log 2026-12-17, the jump-aware fit). The intervention that removes it at the source is a trace velocity that is constant along the normal in the band: [[models/velocity-extension]]. The closest-point form is decomposition-dependent ([[concepts/closest-point-extension]]); the steadyUpwind form is one fvMatrix solve.

## Links

- [[concepts/face-curvature-deliveries]]: the deliveries that read the jump.
- [[concepts/trace-velocity-projected-flux]]: the trace velocity that carries the strain.
- [[concepts/pde-level-set-verification]]: the velocity extension of D. Bothe and K. Soga, whose purpose is a band without normal strain.

## Log

- 2026-12-17: derived, measured on the field runs (item 36), linear response about the sphere (item 34); intervention with the closest-point and the steadyUpwind extensions pre-registered (items 36, 37).
- 2026-12-17: amplitude discriminator (STATUS 11.49 item 35): the per-cell excess damping is 27.1 1/s at a0 = 5 % against 21.9 at 10 % (rho 1.24); the over-damping is linear in the amplitude, as the jump is.
- 2026-12-18: the h_nn channel (STATUS 11.49 item 36): per cell minus parallel surface correlates with kappa0 d delta(h_nn)/|g| at 0.98 to 1.00; the term that makes the per-cell delivery exact for a quadratic psi is the one that reads the jump.
- 2026-12-18: per-period damping rates at N_f = 80 (STATUS 11.49 item 40): the per-cell rate rises by 7 to 9 1/s from period 1 to period 2 at a0 = 10, 5 and 2.5 %, and it is not a function of the instantaneous amplitude alone. The band error of |grad psi| on the signed distance has a part that does not return with the motion: its minimum per period grows linearly in time (0.018, 0.031, 0.048 after one, two, three periods at a0 = 10 %; 0.011, 0.020, 0.030 at 5 %); at 5 % the decay of the amplitude explains only about a quarter of it. HYPOTHESIS: this ratchet is the memory through which the deliveries change with time. See [[concepts/face-curvature-deliveries]].
- 2026-12-18: Q2 (STATUS 11.49 item 39) FALSIFIED: the quadratic-distance profile psi0 = phi + phi^2/(2R) (parallel level sets, h_nn = 1/R) with the parallel surface damps at 2.38 1/s, like the quadratic ellipsoid (2.70), while the signed distance gives 5.6 (Lamb 5.0). The normal growth of |grad psi| in the profile, not the parallelism of its level sets, separates them. P1 (item 40): the part of the change of ln|grad psi| that does not return with the motion sits on the water side (P0 -0.025 at 25 ms, air side -0.002), on the quadratic-distance arm. See [[negative-log]].
- 2026-12-18: the kinematic potential-flow test pre-registered (STATUS 11.49 item 41): case oscillatingStrain3D, the water-side linear strain of the l = 2 oscillation prescribed with the existing linearFlow model; it decides whether the semi-Lagrangian step or the coupled velocity makes the water-side drift of ln|grad psi|.
- 2026-12-18: the piecewise potential flow pre-registered (STATUS 11.49 item 42): new velocityModel `dropOscillationPotential` (inner strain, outer l = 2 potential, tangential jump at the mean sphere). It asks whether the inviscid structure of the drop flow (the outer flow and the jump inside the stencils of the water band) makes the water-side drift of ln|grad psi|, before the viscous layers and the coupling are considered.
- 2026-12-18: the kinematic tests (STATUS 11.49 items 41, 42). On the exact water-side flow (linear strain) the quadratic sphere returns to 3e-9 h and drifts by 5e-10 in P0 (coupled -0.025): the semi-Lagrangian step does not make the drift (H-SL falsified). With the piecewise potential flow (tangential jump at the mean sphere) the water-side drift is +1e-4, 230 times below the coupled one and of the opposite sign (H-jump falsified). The drift comes from the coupled step: the velocity it gives the foot, its time level, or the outer correctors. HYPOTHESIS; next test: replay the coupled velocity in the kinematic solver. See [[negative-log]].
- 2026-12-18: the recorded-velocity replay pre-registered (STATUS 11.49 item 43): the coupled per-cell run records every advect call; a new application replays the transport alone, exactly (gate), with one call per step, and with the converged velocity pair. It separates the velocity field from the way the coupled step calls the advection.
- 2026-12-18: the recorded-velocity replay (STATUS 11.49 item 43, MEASURED): the exact replay reproduces the coupled psi identically (G1); the coupled drift is -0.0164 (G2); one call per step with the last pass's pair (R1) or with the converged pair (R2) gives the same dP0 in four digits. H-lag falsified ([[negative-log]]); the recorded velocity field carries the drift. Together with items 41 and 42: a property of the discrete coupled velocity near the interface, or of the viscous flow (HYPOTHESIS). Proposed next: the strain budget from the recording and a static gate psi = d exp(b P2) for the per-cell curvature against 6 d b / R^2.
- 2026-12-19: the static gate (STATUS 11.49 item 44, MEASURED): on the quadratic sphere, a jump of ln|grad psi| across the zero set makes the face curvature of both the per-cell and the parallel-surface deliveries non-convergent: a uniform jump J gives a uniform bias proportional to J/h, a jump that varies as P2 gives a P2 error that grows with refinement (the jump of the coupled run at 2.5 ms: 9.8 % of the restoring curvature at R/h = 12, 25.8 % at R/h = 19.2). The same variation on both sides (no jump) is harmless and converges at order 1 ([[negative-log]]). Cause: the 27-point fit of a support cell straddles the zero set and fits a quadratic to a kinked psi. DERIVED: the viscous continuum has no such jump (n.grad(u).n is continuous across the interface); the discrete velocity carries it because the Stokes layer of the water is about h at N_f = 80.
