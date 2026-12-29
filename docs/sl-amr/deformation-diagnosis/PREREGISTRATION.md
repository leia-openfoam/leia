# Deformation flow, diagnosis: read-outs written before the runs

Prototype `deform_proto.cpp` (exact velocity, uniform cubes, quadratic initial level set, 523 / 1046 / 2053 steps for N = 32 / 64 / 128, no solver). Metrics: L1 of the volume fraction, volume, mean and rms interface displacement. No L_inf.

## What the stored runs of 2026-12-01 already show (MEASURED, `data/tables/history_volume_shape.csv`, read before this page)

- The shape error at T/2 on record is divided by the volume of the exact field as the phase indicator reads it. Volume of the solution relative to the start (static reference) and relative to that field at the same instant give the volume of this reference: 0.52, 0.75, 0.90 of the true volume at N = 32, 64, 128. So the reference itself misses 48, 25 and 10 % of the liquid.
- Reversed flow at T: gained and lost volume have different orders (gained 1.31, 1.60, 2.31; lost 1.30, 1.28, 1.51), the volume error is their difference.

## Read-outs

- C1 CONTROL. Arm `lsq` at N = 64: shape error 1.322 at T/2 and 0.1532 at T, volume error +1.004 and -0.0343, each within 3 %. Otherwise the prototype is not the solver and nothing below is used.
- R1 REPRESENTATION. The exact field at the cell centres, read by the same phase indicator, against the TRUE volume fractions (512^3 cut). PREDICTION: at least 0.48, 0.25, 0.10 of V0 at N = 32, 64, 128 (the lost volume is a lower bound). FALSIFIED if lower at two meshes: then the reading of the volumes above is wrong.
- R2 The plane of the indicator passes through the mean of seven values, not through the cell value. DERIVED: for psi = (x^2 - a^2)/(2a) across a sheet of thickness 2a this moves each side inward by h^2/(7a): 14 % of the volume at 2 h, 6 % at 3 h. PREDICTION: with the plane through the cell value the volume of the exact field at N = 128 is within 3 % of V0.
- T1 PHASE ERROR. DERIVED for small Courant numbers: the present fit replaces x^3 by h^2 x and x^2 y by 0.538 h^2 y, so the interface is carried with the error h^2 [ sum_i u_i psi_iii / 6 + 0.269 sum_{i != j} u_i psi_ijj ]. It reverses on the way back, therefore the back-and-forth step and the undamped line cannot change it. Arms with another phase error, on the same 27 cells: `tensor` (no mixed term), `iso` (weights 1, 1/4, 1/16 for face, edge and corner; the error becomes h^2/6 u.grad(Laplacian psi)), `w4` (weights 1/d^4, coefficient 0.386). Arm `cubic`: the fit is repeated after the cubic part is removed, with third derivatives from the Hessians of the 26 neighbours (one more exchange, works per cell on any mesh, no parameter).
  Arm `lag5` (tensor, 5 points in each direction) is an INSTRUMENT for "a much better interpolation of the same values"; it is structured and is not a candidate.
- LIMITS for a candidate, shape error at T/2 against the exact field, ratio to `lsq`: PASS at most 0.7 at N = 64 AND 128 (the limit of the corrected step, 2026-12-01). FAIL above 0.9 on either. Between: weak, no recommendation without a gain in the droplet cases.
  PREDICTION: `cubic` and `lag5` PASS; `tensor`, `iso`, `w4` lie between 0.7 and 1.
  FALSIFIER of "only resolution helps": one candidate passes. CONFIRMATION of it: `lag5` stays above 0.7 on both meshes, because then the values at the cell centres do not hold the sheet.
- S1 STABILITY. Symbol of each candidate, all directions, Courant number up to 0.5 for each component: largest |G| at most 1 + 1e-9. A candidate that amplifies is not proposed, also if it passes at T/2.
- V1 VOLUME. HYPOTHESIS: the volume error at T is first order because the volume of liquid in parts of the sheet thinner than c cells falls only linearly with h. READ-OUT: volume of the exact phase at T/2 in parts thinner than d (opening of the 512^3 phase by balls). SUPPORTED if this volume grows like d^p with p between 0.7 and 1.5 for d = 2 to 4 cells of the meshes N = 64 to 256. FALSIFIED outside of it.

## Correction of the control (written after the first control run, before any other arm)

C1 with equal steps of t: T/2 holds (1.330 against 1.322), T FAILS (0.108 against 0.153). The solver keeps the Courant number, so its steps are equal in the pseudo-time; equal steps of t give small Courant numbers near T/2, where the sheet is thinnest, and less damping. This was a wrong setup of the prototype. With the law of the solver (523, 1046, 2053 steps) C1 holds on three meshes:

| N | T/2 shape, prototype / solver | T shape | T volume |
|---|---|---|---|
| 32 | 3.504 / 3.498 | 0.369 / 0.379 | -0.0820 / -0.0842 |
| 64 | 1.321 / 1.322 | 0.149 / 0.153 | -0.0338 / -0.0343 |
| 128 | 0.3521 / 0.3524 | 0.0572 / 0.0581 | -0.0188 / -0.0190 |

## Results of the first arms (MEASURED, laptop, `data/arms_laptop.log`) and what they change

Ratio of the shape error to `lsq` at N = 32, 64, 128:

| arm | T/2 | T | verdict |
|---|---|---|---|
| `lag5` (instrument) | 0.17, 0.18, 0.19 | 1.09, 1.18, 1.09 | "only resolution helps" is FALSIFIED at T/2; T does not follow |
| `tensor` | 0.50, 0.49, 0.61 | 1.12, 1.36, 1.42 | PASS at T/2 as registered, worse at T and in the volume at T |
| `iso` | 0.87, 0.79, 0.78 | 0.84, 0.95, 1.03 | between the limits |
| `w4` | 0.91, 0.84, 0.81 | 0.82, 0.82, 0.84 | between the limits, better at both instants |
| `cubic` | 0.47, 0.43, (N = 128 not finished) | 1.08, 1.26 | S1 FAILS: largest |G| 1.0155 |

C1, R1 and R2 PASS. My prediction for `iso`, `w4` (between) holds, for `tensor` (between) it was too low.

## Second set, written before its runs: the back-and-forth step on a better fit

DERIVED: the corrected step has |G_c| = |G| (3 - |G|^2)/2 <= 1 for every |G| < 2, with the phase of G. It could not help on `lsq`, because it keeps the phase error. On a fit with a smaller phase error it removes the rest, the damping, and it also makes `cubic` stable. The scheme exists in the solver (`pointValueBackAndForth`), three fits per step.

- Arms `tensor+bf`, `w4+bf`, `cubic+bf`, `lsq+bf` (control: 1.336 at N = 64 and 3.475e-1 at N = 128 at T/2, 1.34e-3 and 2.8e-4 at T, of the solver; limit 3 % at T/2).
- PREDICTION: T/2 as the arm without `+bf` within 10 %; T at least 5 times below `lsq` for all.
- LIMIT for a candidate: T/2 at most 0.7 AND T at most 1.0 AND |volume error| at T at most that of `lsq`, on N = 64 and 128, and S1.
- V2, the error at T. HYPOTHESIS: with a damping step the error at T is the liquid of the parts that are thinner than the mesh can carry, so it does not fall with a better phase. TEST `exactHalf`: start at T/2 from the EXACT field at the cell centres and go back with `lag5`. SUPPORTED if its error at T is at least half of the error of `lag5` over the full run at N = 64 and 128. FALSIFIED if below a quarter.

## N = 128 and 256 of the prototype (written before these runs)

The arms with `+bf` hold the prediction at N = 32 and 64 (T/2 as without it, T at most 0.05 of `lsq`). N = 256 is used because it says whether the gain of a better phase survives on a mesh that resolves more of the sheet (`tensor` had 0.49, then 0.61).
- PREDICTION at N = 128: `tensor+bf` T/2 0.60 to 0.65, `cubic+bf` at most 0.45, T at most 0.1. At N = 256: `tensor` T/2 0.55 to 0.75 of `lsq`; `w4` 0.75 to 0.85; `lag5` at most 0.25.

`tensor+bf` at N = 128 (laptop): T/2 0.2127 (0.60 of `lsq`), T 7.0e-4 (0.012), volume error at T -1.6e-4. The limit of the second set is met on N = 64 and 128, so a solver class follows: `cubicLatticeTensorInterpolant`. The read-outs of the solver runs are in the headers of `config/slAmr/dfm*.yaml`, written by `make_configs.py`.

V1 RESULT (`sheet_thickness.py`): the share of the liquid in parts thinner than 2 cells is 0.32 at N = 64 and 0.20 at N = 128; the local exponent is 0.70 (8/512 to 16/512) and 1.46 (16/512 to 32/512), together 1.08. SUPPORTED from 2 cells of N = 128 upward; below that the 512^3 phase does not resolve the thickness.

V2 RESULT: `exactHalf` with `lag5` has 0.64 and 0.32 at T, more than the full run (0.40, 0.18). The limit "at least half" is met, but the test does not separate the lost liquid from the phase error of the way back, which nothing cancels in this run. It is NOT evidence for the hypothesis.

## Which terms give the gain (written before the run)

Arm `mix`: the present least-squares fit (own value, weights 1/d^2) with the seven mixed cubic terms x^2 y, ..., x y z added to the basis (16 coefficients, 26 data). It is not a tensor product and needs no lattice in principle. DERIVED: it has the first dispersive error of `tensor`. PREDICTION: T/2 within 10 % of `tensor` at N = 32, 64, 128. FALSIFIED (the derivation T1 is then not the explanation) if it stays above 0.8 of `lsq` at N = 64 and 128. S1 applies.

RESULT `mix` (MEASURED): 0.53, 0.52, 0.62 of `lsq` at T/2 (`tensor` 0.50, 0.49, 0.61), within 3 to 7 %: the prediction holds, the mixed terms are the gain. S1 FAILS for `mix` alone (|G| up to 1.13); its corrected step stays below 1.

## Non-retracing test (written before the run)

The error at T of a reversed flow rewards a step that undoes itself. Bothe and Maric (arXiv:2611.30464) superpose a returning motion of the frame, so that the path is not retraced and the end state is still exact. The velocity of LeVeque has the period 1, so a translation of one box length along (1,1,1), in equal parts per step, through a periodic domain does this (option FRAME=1; the translation adds a Courant number of about 0.06 per direction).
- ARMS `lsq`, `tensor`, `lsq+bf`, `tensor+bf`, `lag5`, N = 32, 64, 128; error at T against the initial sphere.
- PREDICTION: `lsq+bf` loses its advantage (0.01 to 0.04 of `lsq` without the frame) and has at least 0.5 of `lsq`; `tensor` and `tensor+bf` are below 0.8 of `lsq` at N = 64 and 128.
- DECISION: this test, and not the retraced T, says whether three steps per time step are worth their cost: `tensor+bf` must have at most 0.8 of `tensor`, otherwise the plain step is proposed.

VOID (first form of this test, N = 32 and 64, shape errors 1.0 to 4.5): the quadratic initial field has different values on opposite faces of the box, so it is not periodic, and the frame carries a jump through the mesh. New setup, same arms, predictions and decision: PSI0=sin, psi = (sum_i sin^2(pi (x_i - 0.35))/pi^2 - R^2)/(2R), smooth and periodic, a body within 2 % of the sphere; the reference is this field itself, and every arm runs with and without the frame.

RESULT at N = 32 and 64 (shape error at T over V0, non-retraced path): `lsq` 1.69, 1.89; `tensor` 1.58, 1.51; `lsq+bf` 2.05, 2.02; `tensor+bf` 1.82, 1.63; `lag5` 1.17 at N = 32. The corrected step is WORSE than the plain step in all four pairs, so its gain at T of the reversed flow (factor 25 to 90) is the reversal and not accuracy. The first part of the prediction holds; `tensor` at 0.80 of `lsq` (N = 64) is at the limit. N = 128 follows on the FE host. All errors are of order V0 on these meshes, so the order needs that rung.

RESULT of the non-retraced path, N = 32, 64, 128 (shape error at T over V0; `frame_*.log`):

| arm | N = 32 | 64 | 128 | ratio to `lsq` |
|---|---|---|---|---|
| `lsq` | 1.69 | 1.89 | 1.49 | 1 |
| `w4` | 1.73 | 1.80 | 1.48 | 1.03 0.96 0.99 |
| `tensor` | 1.58 | 1.51 | 1.20 | 0.93 0.80 0.80 |
| `lsq+bf` | 2.05 | 2.02 | 1.62 | 1.22 1.07 1.08 |
| `tensor+bf` | 1.82 | 1.63 | 1.27 | 1.08 0.86 0.85 |

- DECISION as registered: `tensor+bf`/`tensor` = 1.15, 1.08, 1.06, the limit was 0.8. The corrected step is REJECTED. Its registered pass at T (factor 25 to 90) is the reversal of the path.
- `tensor` 0.80 at N = 64 and 128: at the predicted limit ("below 0.8"), not clearly below. `w4` gives nothing here.
- WARNING: every error is of order V0, so this test is not in the range of convergence on these meshes. N = 256 for `lsq`, `tensor`, `lag5` follows.
- DEVIATION FROM THE PLAN: the droplet and bubble runs of TB (`dfm*TB.yaml`) are NOT made, because the step is rejected. The runs of T are made as registered.
- N = 256, retraced: `tensor` 0.60 and `w4` 0.84 of `lsq` at T/2 (predicted 0.55-0.75 and 0.75-0.85, PASS); `lag5` 0.251 (predicted at most 0.25, MISSED by a hair); `cubic+bf` at N = 128 0.49 (predicted at most 0.45, MISSED).
- Same deviation for `dfmShear`: only the plain step runs. `lag5` on the non-retraced path: 1.17, 0.92, 0.51 at N = 32, 64, 128 (orders 0.35, 0.84): it goes to zero with the mesh, which supports the setup of the test.

## Frame A of Bothe and Maric (written before the run)

FRAME=rot: one full rotation about the axis (0.5, 0.5, z), theta = 2 pi t/T, on top of the flow, unit cube, as in arXiv:2611.30464, section 7 (Table 6 has plicRDF and isoAlpha). Equal steps of t (LAW=time), 1046, 2092, 4184, 8212 steps. Initial field: the quadratic sphere field.
- CONTROL: FLOW=0 (rotation only), `lsq`: order at least 1.8 between N = 64 and 128. Otherwise the test is void.
- PREDICTION: `lsq` is worse than plicRDF (1.053e-2, 5.326e-3, 1.917e-3, 2.239e-4 absolute) by more than 2 at N = 64 and 128, `tensor` 0.6 to 0.85 of `lsq` there, `tensor+bf` not below `tensor`. FALSIFIED if `lsq` is within 1.5 of plicRDF on both: the level set then has no additional weakness on a path that is not retraced.

RESULT of frame A (shape error at T over V0, N = 32, 64, 128): rotation only 0.134, 0.0286, 0.0047 (orders 2.2, 2.6: the control HOLDS); `lsq` 2.21, 1.90, 1.36; `tensor` 1.79, 1.43, 1.03 (0.81, 0.75, 0.76 of `lsq`); `w4` 2.10, 1.75, 1.27 (0.95, 0.92, 0.93); `lsq+bf` 4.02, 3.32; `tensor+bf` 3.12, 1.88 (worse than `tensor`). Absolute, `lsq`: 3.1e-2, 2.7e-2, 1.92e-2 against 1.053e-2, 5.33e-3, 1.92e-3 of plicRDF: 3.0, 5.0 and 10.0 times larger. All predictions hold. So the level set DOES have a weakness on a path that is not retraced, and the error at T of the reversed flow hides it. N = 256 follows.
- The solver run N = 128 with the present fit and the corrected step is stopped at its start: the step is rejected and the run costs 20 minutes.

## Results of the solver runs with `cubicLatticeTensorInterpolant` (T), 2026-12-29

- Rank check N = 32, one and four ranks: difference 0 in every column. PASS. `dfmOsc10AmrN60LSQ` equals `fiOsc10AmrN60` in every column at tolerance 0 (without the clock columns): the `fi*` runs are valid references.
- Deformation: T/2 0.50, 0.49, 0.61 of LSQ (prototype 0.50, 0.49, 0.61). At T shape 1.11, 1.36, 1.42 and |volume| 3.05, 2.84, 1.40. FAIL, as the prototype predicted for T.
- Shear: T/2 0.56, 0.54, 0.55 (predicted at most 0.8: holds). At T shape 0.87, 1.02, 1.07 and |volume| 1.36, 1.63, 1.61. FAIL (limit 1.05 at N = 64 and 128).
- At rest, N = 60: L2 velocity 4.8e-12 m/s at 0.1 s, no growth, equal to the reference. PASS.
- Oscillating, N = 60: decay rate 8.21 against 8.19 1/s (|rate - Lamb| +0.7 %), largest volume error 2.70e-4 against 2.78e-4. PASS.
- Bubble A, N = 32: rise velocity, center of mass and sphericity equal within 0.1 points; volume error -1.08 % against -0.68 %. FAIL (limit 0.1 points). My prediction said that only TB had a risk here: FALSIFIED.
- VERDICT: the interpolant is NOT proposed as the default. DEVIATION: the translating droplet with T is not run, because the verdict cannot change. The bubble at N = 48 and 64 runs, to give the volume error an order.
- Bubble A, N = 48 and 64: volume error -0.61 against -0.50 % and -0.21 against -0.10 %. FAIL (0.11 points on both, limit 0.1). Other errors within 0.1 points.
- Oscillating, N = 80: decay rate 7.35 against 7.40 1/s (PASS); largest volume error 2.58e-4 against 2.56e-4 ("not above" missed by 1 %).

RESULT of frame A at N = 256 (prototype, 8212 steps): `lsq` 0.983, `tensor` 0.610 V0 (0.62 of `lsq`); orders 128 to 256: 0.47 and 0.75. plicRDF: 0.0158. `lag5` at N = 256 and the translation test at N = 256 were stopped: they do not change the decision.
The size looked wrong, so the test was checked: (1) the departure map followed over the whole loop without interpolation returns every point to its start (1.1e-6, 1.4e-7, 1.7e-8 for 1046, 2092, 4184 steps, equal with and without the rotation; `check_frame_map.py`); (2) twice the steps at N = 64: 1.90 to 1.98 V0, so it is not the time step; (3) no false liquid in the corners that leave the box; (4) at T/2, where the rotation maps cell centers on cell centers, the error is already 1.44 (N = 64) and 0.94 V0 (N = 128) against 0.99 and 0.32 without rotation. The rotation makes the path of the interface normal to itself 1.8 times longer (0.59 against 0.33 box lengths until T/2), which explains a part of it.
