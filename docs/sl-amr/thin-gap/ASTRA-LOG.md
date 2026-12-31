# Liquid generated in a thin sheet

## 1. Reproduction at 53c5d00a

Prediction before both checks. In reversed deformation on 64³ cubes at T/2,
`OMP_NUM_THREADS=1 python3 ridge_fit_deformation.py 64 H 0` gives 3734
generated and 738 lost cells in one process. Reading the completed
eight-rank tlDeformation study with `value_bound_liquid_table.py` gives
3733 and 742. Any differing count falsifies the corresponding reproduction.
Generated cells have negative computed ψ and nonnegative exact ψ at the
center. Lost cells have the opposite classification.

MEASURED. The prototype reproduced 3734 generated and 738 lost cells out
of 3569 exact liquid centers at T/2. The minimum divided by −R/2 was
7.49. At T the counts were 298 and 385 out of 3743.

MEASURED. Both eight-rank runs completed. The solver reproduced the
counts. The nearest writes to T/2 were 1.497 and 1.498. Volume and
shape errors use the initial drop volume as denominator.

| N | steps | time | generated | lost | signed volume error | shape error |
|---|---|---|---|---|---|---|
| 32 | 542 | 1.497 | 1069 | 190 | +1.4221 | 1.806 |
| 32 | 542 | 3 | 97 | 112 | −0.0842 | 0.3789 |
| 64 | 1046 | 1.498 | 3733 | 742 | +0.7549 | 0.9939 |
| 64 | 1046 | 3 | 298 | 380 | −0.0343 | 0.1532 |

## 2. Weighting the upwind estimate by the quadratic fit residual

DERIVED. For offsets x_i from a cell center, define Δ_i = ψ_i − ψ_c.
The fitted increment at displacement d is Σ a_i(d) Δ_i, where a is the
quadratic basis at d times the weighted pseudoinverse. Even in 1D,
at d/h = 0.2 the coefficient of the opposite neighbor is −0.08.
With center value 0.01 and neighbor values 0.3 opposite and −0.02
upwind the result is −0.0168. This generates a negative value inside
the old range. The exact sign requires a separate reference. A count of
new extrema alone cannot distinguish the mechanism.

HYPOTHESIS. Repeated signed interpolation across an unresolved profile
amplifies errors near the sheet. Test whether the part of the data
unexplained by the quadratic identifies cells in which to use upwind
transport. For each cell compute

    b = Σ w_i [ψ_i − P(x_i)]² / Σ w_i Δ_i²,    w_i = 1/|x_i|²,
    u_i = w_i max(d · x_i, 0),    s = Σ u_i,
    U = ψ_c + min(1, |d|/h) Σ u_i Δ_i / s,
    ψ_new = P(d) + b [U − P(d)].

Set b = 0 for constant data and U = ψ_c for s = 0. On polyhedra h is
the shortest center spacing on the point stencil. MPI uses the same
remote values and centers as the fit in either dimension. U is convex,
but need not reproduce a linear field. The blend reproduces quadratics
because b vanishes. For smooth data with nonzero gradient b scales
as h⁴. This is a change to departure interpolation, with zero increment
at zero displacement. No bound on ψ or on the liquid volume follows.

Prediction before the prototype. Check the quadratic increment on an
arbitrary quadratic and the baseline on 32³. Reject the implementation
for error above 10⁻¹² or counts other than 1069/190 (within five cells
for the different feet). I expect fewer generated cells and more losses
at 32³. Run 64³ for a decrease, reject for 1867 or more generated
cells at T/2. If passed, check the shear flow before solver work.
The old layer blend (slls-wall-0022) changes a global quadratic in
the far field. This residual should leave that field intact.

Correction before launch. The archived prototype control in
`data_ridge_fit.txt` gives 1063/190 at 32³. Use these exact counts
for the prototype check. The original five-cell tolerance against the
solver would already exclude this control. Use one process with up to
eight threads for the compiled loop and the same RK4 and step count
as the original Python code.

MEASURED on 53c5d00a plus astra.cpp, 8 threads, 32³, 251 steps per
half. The mixed quadratic test gave zero absolute error. Plain gave
1063/190 at T/2 and 99/112 at T. Residual gave 806/226 and 2/435.
The latter loses 435 of 459 liquid centers on return.

Before 64³. Expect plain 3734/738 at T/2 and residual above the
1866-cell limit, with more than 738 lost. Reject the control if either
plain count differs. Reject the candidate at 1867 or above.

MEASURED, same code and threads, 64³, 505 steps per half. Plain
gave 3734/738 and 298/385. Residual gave 2953/1078 and 83/2495.
Reject the blend at this normalization. At T the minimum is still
0.788 of the initial depth, but two thirds of the liquid centers
are gone. The step mixes gas into local troughs on both legs.
This last explanation is a hypothesis. The other branch now reports
3340/1048 with stencil bounds and no values below −R/2 (f87b5856,
STATUS 11.58.7), consistent with the distinction in Section 2.
