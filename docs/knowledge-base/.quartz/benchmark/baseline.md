# Baseline: the ten questions with the tools of 2026-12-31

An agent answered the questions from a read-only snapshot. It used `kb.py`, `grep` and line ranges.
Each command went through the wrapper that counts the printed characters. "NL" is
`docs/knowledge-base/negative-log.md` (line number), "DL" the decision log, "RL" the retraction log.
One token is 4 characters. The orientation (index, help of `kb.py`, headings of `STATUS.md` and
`METHOD.md`) is question 0. Some output answers more than one question. It is counted where it was read.

## 1. Failed remedies for the thin-sheet error

No confidence number is recorded; all are MEASURED. Overturning condition in brackets.
Errors are ratios to the plain transport.

- Departure point: no change (none). NL 92.
- Resolution: orders 0.80, 0.73 to N = 512; prototype, weakest verdict (changed transport). NL 214.
- Cubic fit with gradients: 0.99, 0.89 (stable symbol). NL 191.
- Bounded far field: loses 10 to 30 % liquid (profile quadratic across any sheet). NL 193.
- Velocity extension: 1.91 at T, N = 128 (C1 across middle surfaces). NL 194, 200, 205.
- Rebuilt, linear bands: diverge (no extrapolation). NL 209, 216.
- Harmonic band: 1.36 at T/2, N = 128 (transport reads no outside cell). NL 215.
- Time step: at most 18 % at T/2. STATUS 11.49 item 168.

Cost: 3 commands; files: negative log, note `concepts/sl-marginal-structure-damping`; 30 123 characters, 7 531 tokens.

## 2. The one configuration of the pre-print

- Transport: `SL_RECONSTRUCTION cubicLatticeWallTensorInteriorStart`; `SL_MESH_TRANSFER quadraticFitInteriorExtended`; band `interfaceStencilAndWallsTravel`, 5 guard layers.
- Departure foot: `SL_FOOT_INTEGRATOR taylorCellGradient`.
- Velocity extension: `VELOCITY_EXTENSION movingClosestPointTrace`, `VE_TRACE_LOCATOR gradientLineStiffExact`, `VE_TRACE_SAMPLER forceConjugate`, `VE_TRACE_PROJECTION fullVector`, `VE_TRACE_GROUP machine`.
- Curvature: `CURVATURE_EXTENSION cellFootPointEvaluatedFace`, `GEOMETRY_FIT cubicLatticeHessianConvex`, `CURVATURE_TRACE tangentialFit`.
- Pressure coefficient: `PRESSURE_FACE_COEFFICIENT meanDensity`, with `ADDED_MASS_MOMENTUM true`.

The kinematic tests use `VELOCITY_EXTENSION none` (decision of the supervisor, 2026-12-31). The 2D gate file `OM1.yaml` keeps another reconstruction, because the wall tensor class is for cubic cells in 3D.

Source: METHOD section 0; `config/candidates/OM1.yaml`; STATUS 11.56; DL 145.

Cost: 2 commands; files: `METHOD.md`, `OM1.yaml`; 7 629 characters, 1 907 tokens.

## 3. Cost of one cell and one step

- Transport without an extension: 2.5 core-microseconds (reversed deformation, N = 64, 8 ranks; 2.7 at N = 32).
- Transport alone: 1.70. The function objects of the test add 0.72 (total 2.42; same flow, N = 64, laptop).
- plicRDF (interFlow): 1.35 (turning frame, N = 128, 16 ranks). isoAlpha: 0.67.
- So the transport costs 1.9 times plicRDF for each cell and step, with 0.68 of its steps at the same Courant number.
- With the present extension: 12.8 (N = 32) and 14.6 (N = 64), that is 4.7 and 6.0 times the run time.
- The two values 1.70 and 1.35 come from different machines.

Source: STATUS 11.49 item 212; STATUS 11.53 item 13.

Cost: 4 commands; files: decision log, negative log, `METHOD.md`, `STATUS.md`; 12 260 characters, 3 065 tokens.

## 4. Open in the AMR line, and the condition of the supervisor

Condition (2026-12-31, DL 145 point 5): use it for a thin sheet only after it is made more efficient.

Measured (STATUS 11.49 item 208, turning frame, N_f = 128): 17169 s, 8636 s with a mesh change in every third step, 3816 s uniform; equal adapted errors.

Open:

- a travel band that stays fixed while the mesh settles (item 205);
- a wall zone on coarser cells (item 204);
- the shares of mesh change, transfer and load balancing (item 208);
- interval 3 as a default: needs the coupled gates (item 208);
- the coarsening error of reversed flows: 1.114 at T, N_f = 128 (11.56 item 7).

Cost: 6 commands; files: decision log, `STATUS.md`, note `concepts/sl-dynamic-amr`, `sessions/current.md`; 33 580 characters, 8 395 tokens.

## 5. Plain transport in the reversed 3D flows

Shape error over V0 at N = 32, 64, 128, 256 (orders in brackets):

- Shear, T/2: 7.60e-1, 1.58e-1, 3.80e-2, 9.53e-3 (2.27, 2.05, 2.00).
- Shear, T: 3.72e-2, 5.47e-3, 7.88e-4, 1.21e-4 (2.77, 2.80, 2.70).
- Shear, volume at T: 1.10e-2 to 1.91e-5 (3.24, 2.89, 3.05).
- Deformation, T/2: 3.50, 1.32, 3.52e-1, 9.35e-2 (1.40, 1.91, 1.91).
- Deformation, T: 3.79e-1, 1.53e-1, 5.81e-2, 1.75e-2 (1.31, 1.40, 1.73).
- Deformation, volume at T: 8.42e-2 to 9.64e-3 (1.29, 0.85, 0.98).

The runs with the one configuration keep every digit to N = 128. The runs at N = 256 were not complete.

Source: `data/tables/kinematic_ladders`; STATUS 11.56 items 4, 9.

Cost: 2 commands; files: `STATUS.md`, `kinematic_ladders.csv` and `.tex`; 24 426 characters, 6 107 tokens.

## 6. Narrow band with a harmonic far field

As built it is NEGATIVE (NL 215). The supervisor has not yet decided the closure (STATUS 11.57 item 10).

- Translation, N = 32, 8 layers: error 2e-4 to 0.68 cells after 14 to 148 steps.
- Rotation at T: 0.27 to 0.88 V0 for 4.6e-5.
- Shear, N = 128, T: 178 to 263 times the plain error.
- Deformation, N = 128, T/2: wrong-sign liquid -13 to -19 %, lost liquid 2.7 to 2.9 times, shape error 1.36 times.
- Cause: the 27-point fit at the band edge reads the outside, which has a kink.

Not tested (and the re-open condition): a band transport that reads no cells outside (one-sided fits, a rule for entering cells).

Cost: 2 commands; files: the logs, `STATUS.md`; 22 061 characters, 5 515 tokens.

## 7. Pressure tolerance

`P_RGH_TOLERANCE 1e-09` (`U_TOLERANCE 1e-08`). The supervisor decided it on 2026-12-31: 1e-13 is not realistic in applications and costs time.

Droplet at rest, N_f = 60, mean L2 velocity over 100 to 200 ms:

| tolerance | L2 (m/s) | largest, mean (m/s) |
|---|---|---|
| 1e-9 | 6.30e-12 | 8.8e-11 |
| 1e-10 | 6.31e-13 | 8.8e-12 |
| 1e-11 | 6.32e-14 | 8.8e-13 |
| 1e-12 | 8.22e-15 | 1.0e-13 |
| 1e-13 | 4.30e-15 | 9.0e-14 |

Proportional to the tolerance down to 1e-11, then a floor of about 1e-13 m/s (largest). "At round-off" is corrected (RL 97).

Source: DL 147; METHOD section 0; STATUS 11.51.

Cost: 2 commands; files: decision log, retraction log, `STATUS.md`; 5 527 characters, 1 382 tokens.

## 8. Psi at a wall

Values at boundary faces, edges and corners are advected unknowns. A wall cell uses the 27-point tensor interpolant, exact for a quadratic. The first value comes from the quadratic through three interior cells. An inflow needs a value of psi. An adapted mesh needs a one-level wall zone.

Failed:

- `inflowOnly` data: linear fallback, 9.3e-3 h in the wall cells.
- Second interior layer: growth 2.125 against 1.083 (NL 70).
- Least-squares fit with face unknowns: growth 4.0e-2 per step (NL 89).
- zeroGradient datum at an inflow: 2.1e-1 against 7.8e-4, N = 128 (NL 91).
- Unit-cube fit with zero-gradient data: destroyed at N = 256 (NL 96).
- Local wall zones (NL 104, 105, 176).

Source: note `concepts/sl-wall-boundary-treatment`.

Cost: 2 commands; files: negative log, decision log, the note; 20 786 characters, 5 197 tokens.

## 9. Clip and value bound

No. `SL_CLIP false`, and `SL_VALUE_BOUND fromClipSwitch` resolves to `none` (METHOD 8.1).

Reasons: the global clip costs +30.4 % volume error (2D translating droplet, N = 64). With the extremum exemption the polyhedral run fails at step 506 against 527 without a clip.

Retracted, 2026-09-10 (RL 34): "the distance-cone bound improves every interface metric by 25 to 68 %". That was N = 64 only. At N = 128: eikonal order 0.01, centroid error +119 %. Pure advection: 189.7 times worse (vortex, N = 256).

Also retracted, 2026-09-09 (RL 33): "the clip's damage is the narrow band". Without the band it stays +30.4 %.

Source: note `decisions/sl-clip-and-value-bound-off`.

Cost: 3 commands; files: retraction log, `METHOD.md`, `cases/default.parameter`, the note; 12 323 characters, 3 081 tokens.

## 10. Time order of `movingClosestPointTrace`

First order where the interface turns. Rigid rotation, N = 32, 1502 and 3002 steps: 4.991e-3 and 2.551e-3, ratio 1.96. Without an extension: 4.648e-5 and 1.162e-5, ratio 4.00. Cause: the new velocity is sampled at the old interface point moved along the normal only.

Remedy: the predictor and corrector `movingClosestPointTraceTwoPass`. It removes the first-order term: 6.14e-3 falls to 6.68e-4 (9.2 times). The error does not vanish: it is 14 times that without an extension, and the ratio is 1.61. The rest is probably a mesh error (HYPOTHESIS).

Coupled solver: NOT measured. The code has the same term in every outer iteration. The two-pass model was not run there. The supervisor decides.

Source: STATUS 11.53 items 8, 10, 11; NL 211.

Cost: 4 commands; files: the logs, `STATUS.md`; 23 686 characters, 5 922 tokens.

## Table

| question | commands | lines | characters | tokens |
|---|---|---|---|---|
| 0 (orientation) | 4 | 146 | 8 882 | 2 221 |
| 1 | 3 | 64 | 30 123 | 7 531 |
| 2 | 2 | 84 | 7 629 | 1 907 |
| 3 | 4 | 51 | 12 260 | 3 065 |
| 4 | 6 | 104 | 33 580 | 8 395 |
| 5 | 2 | 102 | 24 426 | 6 107 |
| 6 | 2 | 81 | 22 061 | 5 515 |
| 7 | 2 | 36 | 5 527 | 1 382 |
| 8 | 2 | 60 | 20 786 | 5 197 |
| 9 | 3 | 81 | 12 323 | 3 081 |
| 10 | 4 | 62 | 23 686 | 5 922 |
| **total** | 34 | 871 | 201 283 | 50 321 |
