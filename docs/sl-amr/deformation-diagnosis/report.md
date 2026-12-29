# The reversed 3D deformation flow: what is inaccurate, and what a simple change can do

2026-12-29. LeVeque's flow, sphere R = 0.15 at (0.35, 0.35, 0.35), T = 3, unit cube, uniform mesh, Co 0.3, quadratic psi.
V0 is the volume of the sphere. Registered predictions and limits: [PREREGISTRATION.md](PREREGISTRATION.md).

## Summary

**Cause.** At T/2 a large part of the liquid is a sheet of a few cells (20 % of it is below 2 cells at N = 128). The present quadratic least-squares fit moves the short waves of psi with a wrong speed, because it cannot
represent the mixed cubic terms. The sheet becomes too thick and false sheets stand beside it. The cell values could hold a better sheet: transport makes 3 to 4 times the
error of the representation. "Only resolution helps" is therefore not true at T/2.

**The error at T of the reversed flow hides this.** On the way back the same wrong speeds undo most of the error. If a rotation of the frame prevents that (test of Bothe
and Maric [2]), the present step has 1.90, 1.36, 0.98 V0 at N = 64, 128, 256 (orders 0.48, 0.47; prototype). plicRDF has 0.38, 0.14, 0.016 V0.

**Volume.** The first order at T (-8.4, -3.4, -1.9, -0.96 %) is the difference of gained and lost volume, each of order 1.3 to 2.3. It is not a separate mechanism.

**Simple changes.** None passes all limits.

- The 27-point interpolant has 0.5 to 0.6 of the error at T/2 on this flow and on the shear flow, at the same cost. It needs the 27-point cube lattice; other cells keep the present fit. It loses more volume (1.4 to 3 times at T; bubble A
  -1.08, -0.61, -0.21 % against -0.68, -0.50, -0.10 %) and has 1.1 to 1.4 times the shape error at T. FAIL.
- The corrected (back-and-forth) step is excellent at T of the reversed flow and useless otherwise. Rejected.
- Fit weights 1/d^4 give 5 to 19 %, only in the prototype.

**Recommendation.** Do not change the method for this flow. Judge transport at T/2 and on frame A, not at T of the reversed flow. Cost: one rotation term in the prescribed velocity
of the kinematic solver. This gives no accuracy; it stops us from choosing a scheme for the wrong reason. Where thin sheets matter, resolution is needed: at T/2 the order is 1.9 above N = 64.
The droplets have no such sheets, and there the interpolant changes the rates by less than 1 %.

## 1. The control

The prototype `deform_proto.cpp` has the step of the solver and nothing else: anchored fit on 26 neighbours, Taylor departure
point, constant Courant number, same phase indicator. MEASURED:

| shape error, N = 32, 64, 128, 256 | prototype | solver (record) |
|---|---|---|
| T/2 | 3.505, 1.321, 0.352, 0.0934 | 3.50, 1.32, 0.352, 0.0935 |
| T | 0.369, 0.149, 0.0572, 0.0174 | 0.379, 0.153, 0.0581, 0.0175 |

The first form of the prototype missed the error at T (0.108 against 0.153 at N = 64). It used equal steps of t. The solver keeps the
Courant number constant. This was my error, and it is corrected.

CHECK by the main session (2026-12-29): a second code without shared parts (`check_frame_independent.cpp`: velocity in the laboratory frame, RK4 departure
point, other walls) gives 2.02 and 1.77 V0 on frame A at N = 32 and 64, against 2.21 and 1.90 here. Exact values at the walls do not lower it (2.19 at N = 32). No liquid leaves the box.
With equal steps of t, as in frame A, the retraced flow has 0.295 and 0.107 V0 at T. The values 0.355 and 0.148 of section 5 belong to the constant Courant number.
Table 6 of [2] was read again; the values of plicRDF are quoted correctly.

## 2. Representation or transport at T/2

The exact field at the cell centres, read by the indicator of the solver, against the true fractions (cut on 512^3 points). MEASURED:

| N | 32 | 64 | 128 | orders |
|---|---|---|---|---|
| volume that the exact cell values hold, over V0 | 0.516 | 0.752 | 0.903 | |
| error of the exact cell values (representation), over V0 | 0.514 | 0.264 | 0.114 | 0.96, 1.21 |
| the same with the indicator plane through the cell value | 0.277 | 0.124 | 0.042 | 1.16, 1.56 |
| error of the present transport against the true fractions, over V0 | 1.897 | 1.024 | 0.343 | 0.89, 1.58 |

- Transport is the larger part, by a factor of 3 to 4.
- The recorded error at T/2 is divided by the volume that the indicator reads from the exact field, not by V0. Over V0 the present
  scheme has 1.74, 0.98, 0.317, 0.0907. The recorded 3.50 at N = 32 is therefore too large by a factor of 2.
- The indicator fits its plane to the cell and its six face neighbours and passes it through the mean of the seven values. On a thin
  sheet both sides move inward. The sheet at T/2 is thin: 20 % of the liquid is in parts below 2 cells at N = 128, 32 % at N = 64.

## 3. The cause of the error at T/2

DERIVED. A quadratic fit cannot represent the cubic terms of psi. The least-squares fit replaces x^3 by h^2 x and x^2 y by
0.54 h^2 y. Each step then moves every wave of psi with a wrong speed, and the short waves are the most delayed. In a thin sheet psi
consists of short waves.

MEASURED at T/2:

- The computed volume (psi < 0, read by the indicator) is 1.94, 1.51, 1.10 V0 at N = 32, 64, 128: the sheet is too thick.
- False sheets stand beside the true one (figure 1). Liquid more than 2 cells away from the exact liquid: 0.49, 0.18, 0.064 V0.
- The false liquid falls to 0.26, 0.041, 0.011 V0 with the interpolant that has the mixed cubic terms, and to 0.035, 0.009, 0.002 V0 with
  a 5-point interpolant.
- The time step is not the cause: at N = 64 the error at T/2 is 1.311, 1.321, 1.328, 1.333 for 523, 1046, 2092, 4184 steps.

![Section of the sheet at T/2](figures/sheet_halftime_N128.png)

Figure 1. N = 128, T/2. The fields come from the prototype.

CHECK of the derivation: the arm `mix` adds only the seven mixed cubic terms to the present fit. Prediction: the same gain as the
27-point interpolant. MEASURED: 0.53, 0.52, 0.62 of the present error, against 0.50, 0.49, 0.61. The prediction holds.

So the explanation "only resolution helps" is wrong for T/2. The cell values can hold a much better sheet than the present step puts there.

## 4. Why the volume error at T is about first order

MEASURED, from the stored histories of the solver runs (`data/tables/history_volume_shape.csv`):

- Until t = 0.3 the volume error is second order (0.0926, 0.0249, 0.0061, 0.0016).
- Around T/2 it is positive (+0.94, +0.51, +0.097, -0.010 V0, N = 32 to 256). It becomes negative in the last quarter of the run.
- At T it is the difference of two larger errors: gained volume 0.147, 0.0594, 0.0196, 0.0039 (orders 1.31, 1.60, 2.31), lost
  volume 0.232, 0.0938, 0.0386, 0.0136 (orders 1.30, 1.28, 1.51). The gain falls faster than the loss, so they cancel less on finer
  meshes. The difference then has the orders 1.29, 0.85, 0.98.

There is no separate first-order mechanism to repair. HYPOTHESIS, not proven: the loss comes from parts that were thinner than about two
cells. The share of such parts falls with an exponent of about 1 (MEASURED 1.08 between 8 and 32 of 512 points), which fits the order.
The test that starts at T/2 from the exact field did not separate this from the phase error of the way back.

## 5. What was tested

Shape error at T/2 and T, ratio to the present step. Signs of the volume error at T are negative without exception for one-stage steps.

| arm | T/2, N = 32, 64, 128, 256 | T, retraced | T, not retraced, frame A (N = 32, 64, 128) | verdict |
|---|---|---|---|---|
| fit weights 1/d^4 (`w4`) | 0.91 0.84 0.81 0.84 | 0.82 0.82 0.84 0.84 | 0.95 0.92 0.93 | gain of 5 to 19 %; not tested in a solver |
| 27-point interpolant (`tensor`) | 0.50 0.49 0.61 0.60 | 1.12 1.36 1.42 1.44 | 0.81 0.75 0.76, at 256: 0.62 | better at T/2, worse at T, more volume loss |
| `tensor` with the corrected (back-and-forth) step | 0.53 0.50 0.60 0.64 | 0.04 0.03 0.01 0.01 | 1.41 0.99 0.91 | rejected |
| present fit with the corrected step | 1.04 1.01 0.99 | 0.04 0.01 0.003 | 1.82 1.75 - | rejected |
| cubic deferred correction | 0.47 0.43 0.44 | 1.08 1.26 1.34 | - | amplifies (symbol 1.016) |
| present fit with mixed cubic terms (`mix`) | 0.53 0.52 0.62 | 1.01 1.08 1.09 | - | amplifies (symbol 1.13) |
| 5-point interpolant (instrument, wide stencil) | 0.17 0.18 0.19 0.25 | 1.09 1.18 1.09 0.86 | 0.50 0.41 0.34 | no candidate |

![Ladders](figures/ladder.png)

Figure 2. Shape error over V0; plicRDF from Table 6 of [2]. The dashed line shows why the error at T of a reversed flow must not decide.

**The trap at T.** The corrected step lowers the error at T by a factor of 25 to 120 and passes my registered limit of the retraced flow. It
does nothing at T/2. Therefore I added two tests in which the path is not retraced and the end state is still exact:

- frame A of Bothe and Maric [2]: one full rotation of the frame about the vertical axis through the center, theta = 2 pi t/T;
- a translation of one box length along (1,1,1) in a periodic box, with a smooth periodic initial field.

In both, the corrected step is worse than the plain step on every mesh (translation: 1.15, 1.08, 1.06 times the error of `tensor`; the registered
limit was 0.8). Its gain at T is the reversal of the path, and not accuracy. The controls hold: with the rotation alone the present fit
has 0.134, 0.0286, 0.0047 V0 (orders 2.2, 2.6). The first form of the translation test was void: the quadratic initial field is not periodic.

**The present step on frame A** has 2.21, 1.90, 1.36 V0 at N = 32, 64, 128 (orders 0.22, 0.48), with a volume error of +74, +61, +36 %. At N = 256: 0.98 V0 (order 0.47), +19 %.
The interpolant has 0.61 V0 there. This size looked wrong, so the test was checked: the departure map, followed over the whole loop without interpolation, returns every point to its
start (`check_frame_map.py`); twice the time steps do not lower the error; the error is already there at T/2 (0.94 V0 against 0.32 V0 without the rotation, N = 128).
The rotation moves the thin sheets normal to themselves (path 0.59 against 0.33 box lengths until T/2). This explains a part of the increase, not all of it.
On the retraced path the same step has 0.355, 0.148, 0.057 V0. So the error at T of the reversed flow hides most of the transport error.

## 6. The interpolant in the solver

New class `cubicLatticeTensorInterpolant` (runtime-selectable; no default changed). Cells whose 26 neighbours form a cube lattice use the
27-point product interpolant, in any orientation of the cube. All others (level transitions, polyhedra) keep the present fit. The curvature fit
of the two-phase solver is a separate setting and is unchanged. Rank check: one and four ranks give equal values in every column (N = 32).

MEASURED on the FE host, 16 ranks, interpolant over present fit, N = 32, 64, 128:

| | deformation | shear flow |
|---|---|---|
| shape T/2 | 0.50 0.49 0.61 (0.213 at N = 128, orders 1.44, 1.59) | 0.56 0.54 0.55 (0.0208, orders 2.30, 2.04) |
| shape T | 1.11 1.36 1.42 (0.0823, orders 1.01, 1.34) | 0.87 1.02 1.07 (8.4e-4, orders 2.54, 2.73) |
| volume error T, magnitude | 3.05 2.84 1.40 (-2.67 %, orders 1.40, 1.87) | 1.36 1.63 1.61 (-0.025 %, orders 2.98, 2.90) |
| wall clock at N = 128 | 660 s against 724 s | 596 s against 561 s |

With the plain step the solver agrees with the prototype within 3 % on every shape error. The cost is the same within the scatter of the clock.

| two-phase case (adapted mesh) | present fit | interpolant | limit |
|---|---|---|---|
| at rest, N = 60, L2 velocity at 0.1 s | 4.8e-12 m/s | 4.8e-12 m/s | pass |
| oscillating, N = 60: decay rate (Lamb with the air layer: 5.24 1/s) | 8.19 1/s | 8.21 1/s | pass |
| oscillating, N = 80: decay rate | 7.40 1/s | 7.35 1/s | rate pass; largest volume error 2.58e-4 against 2.56e-4, so "not above" is missed by 1 % |
| bubble A, volume error at the end, N = 32, 48, 64 | -0.68, -0.50, -0.10 % | -1.08, -0.61, -0.21 % | FAIL |

Bubble A: rise velocity, center of mass and sphericity agree within 0.1 points on all three meshes. The volume error is larger by 0.40, 0.11 and 0.11 points
(registered limit: 0.1). The loss of volume is larger in every flow that deforms the interface strongly.


![Largest velocity](figures/umax.png)

Figure 3. Largest velocity over time. The curves of the two arms lie on each other.

The translating droplet was not run with the interpolant, because the verdict could not change any more.

## 7. Published results

No published error at T/2 was found. At T, in the measure sum V |alpha - alpha_exact| (not divided by V0):

| N | 32 | 64 | 128 | 256 |
|---|---|---|---|---|
| present method (relative error times V0 = 0.01414) | 5.4e-3 | 2.2e-3 | 8.2e-4 | 2.5e-4 |
| geometric VOF, range of the review [1], Table 5, without the sub-grid method | 5.86e-3 to 8.36e-3 | 1.56e-3 to 3.25e-3 | 3.08e-4 to 9.05e-4 | 9.54e-5, 1.20e-4 |
| plicRDF [2], Table 6, retraced | 7.95e-3 | 3.09e-3 | 7.00e-4 | 1.08e-4 |
| present method (prototype), not retraced, frame A | 3.1e-2 | 2.7e-2 | 1.92e-2 | 1.39e-2 |
| plicRDF [2], Table 6, not retraced, frame A | 1.05e-2 | 5.33e-3 | 1.92e-3 | 2.24e-4 |

- Up to N = 128 the present method is inside the VOF range. At N = 256 it is about 2 times worse. The Courant numbers differ (the review: 0.5).
- Relative error at T in [3], Table 3 (Courant number 0.125): VOF 0.570, 0.191, 0.0480, 0.0111; EBIT 0.566, 0.223, 0.0382, 0.0158. Ours 0.379, 0.153, 0.0581, 0.0175.
- Volume: VOF conserves it to round-off. Level sets lose it at about first order: [4], Table 1 (T = 2.5, not 3; n = 50, 100, 150, 200): the gradient-augmented
  method 6.4, 2.9, 2.0, 1.3 %; WENO with reinitialisation 66.3, 9.0, 2.9, 1.3 %. Ours at T = 3: 8.4, 3.4, 1.9, 0.96 % (N = 32, 64, 128, 256).
- On frame A the present method (prototype) has 3.1e-2, 2.7e-2, 1.92e-2, against 1.05e-2, 5.33e-3, 1.92e-3 of plicRDF: 3.0, 5.0 and 10 times
  larger at N = 32, 64, 128, and 60 times at N = 256 (1.39e-2 against 2.24e-4). Same flow, same motion of the frame, same measure; the time steps are similar, not equal.

[1] Maric, Kothe, Bothe, J. Comput. Phys. 420 (2020) 109695, doi:10.1016/j.jcp.2020.109695 (read as arXiv:2007.02860).
[2] Bothe, Maric, arXiv:2611.30464, doi:10.48550/arXiv.2611.30464.
[3] Pan, Long, Scardovelli, Popinet, Zaleski, arXiv:2509.26361, doi:10.48550/arXiv.2509.26361.
[4] Nave, Rosales, Seibold, J. Comput. Phys. 229 (2010) 3802, doi:10.1016/j.jcp.2010.01.029 (read as arXiv:0905.3409).

## 8. Falsified, missed and not proven

- MISSED: `lag5` at N = 256 has 0.251 of the present error at T/2 (predicted at most 0.25); cubic with the corrected step 0.49 at N = 128 (at most 0.45).
- FALSIFIED: my statement that only the corrected step is a risk for the droplets and the bubble. The plain interpolant raises the volume error of the bubble.
- MISLEADING LIMIT: my registered limit for a candidate used the error at T of the reversed flow. A rejected step passed it.
- NOT PROVEN: that the liquid lost at T comes from the parts thinner than two cells (section 4). Why the interpolant loses more volume.
- NOT DONE: frame A in the solver (prototype only); the interpolant on the translating droplet, on polyhedra and on an adapted mesh of this flow; `w4` in the solver.
- NOT COMPARED: the 5-point arm shows that a wider stencil gives more. It is no candidate, because it needs a structured lattice of two layers.

## Files

`deform_proto.cpp` (prototype; usage in its header), `symbol_arms.py` (amplification and phase error), `false_sheets.py`, `sheet_thickness.py`, `table.py` (ladders from
`data/*.log`), `solver_table.py`, `plot_sheet.py`, `plot_ladder.py`, `check_frame_map.py`, `make_configs.py` (writes `config/slAmr/dfm*.yaml`).
