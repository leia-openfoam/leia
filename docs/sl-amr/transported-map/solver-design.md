# The transported map in the solver: design and gates

Date 2027-01-01. Basis: STATUS.md 11.59 items 13 to 18 (prototype). Branch `research/thin-sheet-transport`; `feature/slls-amr` is not changed.

## Where it attaches

- New scheme `referenceMap` of the existing run-time-selectable family `slScheme` (`levelSet.semiLagrangian.scheme`, default `pointValue`). No solver
  equation and no existing class changes. Both semi-Lagrangian solvers call `slAdvection::advect`, so both can select it.
- New library `leiaReferenceMap` with its own `Make/`. It reads the reconstruction of `leiaSemiLagrangian` and the parallel point search of
  `leiaVelocityExtension`. The second already links the first, so the class cannot live in `leiaSemiLagrangian` without a cycle. It needs a row in
  `etc/leia-check-deps.py`, entries in `Allwmake` and `Allwclean`, and `-l` in the two solvers.

## What one step does

1. psi: the step of `pointValue` with the present reconstruction, and its step error.
2. Current map: the same step for the three components, as displacement xi - x, so that a resting liquid gives exactly zero.
3. Error estimates of both fields: value at the departure point plus displacement in cells times the step error (residual of the fit and the difference
   between the quadratics of neighbouring cells at their face).
4. Where the estimate of the map is smaller: psi = psi0(G(xi)), G the folded history.
5. Every 5 steps: if |grad xi - I| > s = 1 in the cells within 3 layers of the liquid (maximum over all ranks), fold G and reset xi.

## Decisions

- **One short map and one fold** in the first version. Basis: the error of the phase indicator on the mesh grows by at most 7 % against 4 maps (N = 64,
  item 17). One lookup on another rank for each cell and step, in place of up to five. The prototype rule kept 4 maps on the sub-cell error; G1 decides.
- **psi0** comes from the initial implicit surface of the case (`profile`), evaluated exactly. A case without one needs a stored fit of psi: later.
- The fold needs G at 27 points in each cell. On a general cell the 27 points are the scaled positions of a box in the cell; polyhedra are gate G5.
- Memory: 3 (map) + 2 (estimates) + 30 (fold) numbers for each cell, later only in the band.

## Gates, in this order (predictions before the runs)

| gate | run | pass |
|---|---|---|
| G0 | scheme `pointValue` with the new library linked | every metric CSV byte-identical to the state before |
| G1 | 3Ddeformation, N = 64, serial, against the prototype with keep = 1 | phase-indicator error at T/2 within 10 % of 0.0178 |
| G2 | G1 with 4 ranks, one of them without interface cells | the same metrics as serial to 1e-8 relative |
| G3 | droplet at rest and translating droplet, 3D, coarse rung | velocity error at most 1.05 x `pointValue`: the rule must choose psi |
| G4 | oscillating and rising drop, coarse rung | frequency, damping, rise velocity within 2 % of `pointValue` |
| G5 | polyhedral shear; then the adapted mesh with transfer of the fold | G1-type comparison; no new false liquid |
| G6 | cost | wall clock of one step at most 2 x `pointValue` in the kinematic solver |

FALSIFIED as a method for the solver if G3 fails: then the choice disturbs cases that psi already resolves.
