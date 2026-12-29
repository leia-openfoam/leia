# Deformation flow, diagnosis: read-outs written before the runs

Prototype `deform_proto.cpp` (exact velocity, uniform cubes, quadratic initial level set, 523 / 1046 / 2053 steps for N = 32 / 64 / 128, no solver). Metrics: L1 of the volume fraction, volume, mean and rms interface displacement. No L_inf.

## What the stored runs of 2026-12-01 already show (MEASURED, `data/history/`, read before this page)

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
