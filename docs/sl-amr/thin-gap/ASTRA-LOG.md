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

## 3. Scale of the residual

HYPOTHESIS before the next prototype on c6c1dbca plus the spacing arm.
Dividing by Σ w_i Δ_i² weakens the response precisely where a steep gas
profile approaches a sheet. Replace only b by min(1, e²/h²), where
e² = Σ w_i [ψ_i − P(x_i)]² / Σ w_i. The quadratic profile has length
units and unit interface gradient initially. Thus e = h corresponds to
a fit error of one initial cell width. Rescaling ψ changes the response.
Check on 32³ and 64³ that the same quadratic unit test passes and
generation falls below the first blend. At 64³ expect fewer than 1867
generated cells. Reject otherwise. If passed, run plain and spacing
on 64³ shear with exact inflow ghost data. Require the sum of absolute
errors in |ψ_exact| < h to stay within twice plain at both times as a
screen before measuring phase fractions. Same 8 threads throughout.

MEASURED. The 32³ run returned 174/363 and 0/459, but the
64³ unit check stopped before advection. The difference of squared
norms loses precision when e vanishes, and division by h² magnifies
the round-off error. Discard these results for method assessment.

Before repeating both meshes, accumulate the sum of squared residuals
directly. Expect a quadratic error below 10⁻¹² and the same counts
at 32³. Keep the limits above.

MEASURED. Direct residuals gave zero unit error on both meshes. At 32³
the counts were unchanged. At 64³ the counts were 798/2237 and 2/2979.
This passes the count screen at considerable cost. Keep the registered
shear check, with plain and spacing run consecutively.

MEASURED, shear at 64³, 332 steps per half. The plain errors summed
over the band were 17.1825 and 0.590674, with 431/155 and 2/10.
Spacing gave 17.2392 and 0.740101, with 430/157 and 0/24. It passes
the shear screen. These sums do not measure shape error.

## 4. Separate the slope error of U from the response to the residual

Before the runs, c6c1dbca plus the new arms, 8 threads. The upwind
estimate in Section 2 can change a linear profile when used alone.
On the cube Σ w_i x_i x_iᵀ = (26/3) I. The positive half contributes
half the moment, so replace min(1, |d|/h)/s by min(1/s, 3/13) in
the spacing arm (moment). For general stencils use the inverse moment
tensor on d and normalize weights if their sum exceeds one. Without
paired neighbors the low order estimate is only approximate. Expect
more diffusion and more than 2237 lost cells at 64³. Separately test
b = e²/(h²+e²) with the original U (ratio). This compares squared
error to the sum of the two squared scales and avoids saturation.
Expect fewer losses and more generated cells. Test both arms at 32³
and 64³, then shear at 64³ for any arm with fewer losses than spacing
and fewer than 1867 generated. Keep the same unit and shear screens.

MEASURED. Both unit errors were zero. The first-moment change
had little effect. The ratio reduced losses slightly. Run both shear
checks as registered. A sum above 34.365 at T/2 or 1.181348 at T fails.

| arm | N | generated/lost T/2 | generated/lost T |
|---|---|---|---|
| ratio | 32 | 191/347 | 0/459 |
| ratio | 64 | 922/2193 | 10/2939 |
| moment | 32 | 168/359 | 0/459 |
| moment | 64 | 784/2233 | 2/2999 |

MEASURED. Ratio gave 17.2388 and 0.739204, moment 17.2307 and
0.760989. Both pass the prototype screen. The moment change alone
does not account for the losses.

## 5. Steep profiles away from the trough

Before the runs, c6c1dbca plus slope and mixed, 8 threads. A large
residual in a region of large |∇P| need not imply a large displacement.
The slope arm uses the local squared scale h²(1 + |∇P|²) in place of
h² in ratio. The mixed arm uses the geometric mean of the initial and
local squared scales, h²√(1 + |∇P|²). This tests whether the response
should decline linearly or quadratically with slope at high strain.
Expect slope to return above 1866 generated cells, mixed to stay below
1867 with fewer than 2193 losses. Check the same quadratic unit test,
32³ and 64³ deformation, then 64³ shear with the previous limits if
the arm passes both count limits. Reject for either count at or above
its limit.

MEASURED. The quadratic unit errors were zero. Slope failed at 64³
with 1984 generated cells. Mixed passed the count screen. Proceed
with its registered shear test.

| arm | N | generated/lost T/2 | generated/lost T |
|---|---|---|---|
| slope | 32 | 575/250 | 4/417 |
| slope | 64 | 1984/1370 | 62/2423 |
| mixed | 32 | 400/309 | 0/451 |
| mixed | 64 | 1536/1754 | 32/2591 |

MEASURED. Mixed gave 17.2034 and 0.627183, with 430/156 and
2/12. Advance mixed to the solver. Among these passing arms it
lost the fewest centers in deformation at 64³. At 32³ it still
lost 451 of 459 on return. No general accuracy claim follows.

## 6. OpenFOAM verification

Before the solver runs. Use OpenFOAM v2606 with the existing
SL_RECONSTRUCTION token. Plain selects cubicLatticeWallTensorKeptInflow.
Mixed selects residualUpwind with the same tensor wall treatment and
the compact cell stencil, including remote cells. Defer to the base
evaluation where the fit order is below two. No changes to the selector,
the old models, the wall states, the input profile or the default.
Use only Snakemake reconstruction targets so no article files change.

First run plain 32³ translation on 8 ranks with the original binary.
Expect the translation error to remain at round-off (about 1.5 × 10⁻¹¹).
After rebuilding, repeat this case. Reject any unequal CSV metric at
fixed rank count except elapsed times. Compare the rebuilt plain 32³
deformation with the original tlDeformation under the same test.
For the candidate run translation at 32³ on 4 ranks, serial and 8 ranks.
Require matching step counts and agreement to round-off. Check 64³
translation against plain (about 3.2 × 10⁻¹¹). Predictions refer to
the initial-volume-normalized shape error unless indicated. Check
the actual translation metric against the original before interpreting it.

MEASURED. Plain translation on 8 ranks before the build completed
215 steps. The T value 1.5089411 × 10⁻¹¹ is E_GEOM_ALPHA_REL.
The drop center reaches x = 2.1 outside the domain. The denominator
at T is the remaining reference volume, not the initial volume.
Use the final CSV relative shape error for translation, as in the
handover, and the original normalization for the two reversed flows.
Original library stamp ends in 38241def-dirty.

MEASURED. After the build at 139bad5f the plain 32³ translation
on 8 ranks matched every non-timing CSV column with zero tolerance.
Proceed to the registered plain deformation identity test.

MEASURED. Plain deformation at 32³ on 8 ranks matched the prior
CSV at zero tolerance, excluding elapsed times. Proceed with
the registered candidate translation on four ranks.

MEASURED. At 139bad5f on 4 ranks, 32³ translation completed 215 steps,
relative T shape error 1.508616 × 10⁻¹¹. Processors 0 and 1 had
uniform zero initial α. Both checks of the rebuilt plain choice above
passed with the same step counts as before.

Before astraMixedTranslation1, N = 32, 1 rank(s), 139bad5f. Expect 215 steps and a relative T shape error within 1e-13 of 1.509e-11. Reject a larger difference.

MEASURED. COMPLETED steps=215. Relative T shape error 1.50910875445e-11.

Before astraMixedTranslation8, N = 32, 8 rank(s), 139bad5f. Expect 215 steps and a relative T shape error within 1e-13 of 1.509e-11. Reject a larger difference.

MEASURED. COMPLETED steps=215. Relative T shape error 1.50894108714e-11.

Before astraMixedDeformation4, N = 32, 4 rank(s), 139bad5f. Expect 542 steps, 400 generated and 309 lost within 30 centers each. Reject a rank-dependent count.

MEASURED. COMPLETED steps=542. Shape and signed volume errors at the two writes
- t = 1.49674085388, 0.873547, +0.1635824
- t = 3, 0.9976506, -0.9976506

Before astraMixedDeformation8, N = 32, 8 rank(s), 139bad5f. Expect 542 steps, 400 generated and 309 lost within 30 centers each. Reject a rank-dependent count.

MEASURED. COMPLETED steps=542. Shape and signed volume errors at the two writes
- t = 1.49674085388, 0.873547, +0.1635824
- t = 3, 0.9976506, -0.9976506

Before astraMixedTranslation8, N = 64, 8 rank(s), 139bad5f. Expect T relative shape error within 1e-13 of 3.204e-11. Reject a larger difference.

MEASURED. COMPLETED steps=382. Relative T shape error 3.20464184523e-11.

Before astraMixedDeformation8, N = 64, 8 rank(s), 139bad5f. Expect 1046 steps, fewer than 1867 generated and absolute volume error below 0.7549 at halfway. Reject otherwise.

MEASURED. The 32³ candidate on four and eight ranks gave identical
non-timing CSV entries at zero tolerance, with 403/309 at T/2 and
0/451 at T. The initial reference has 459 liquid centers. The
return volume was only 0.235% of the initial volume. The existing
read-out calls both reconstructions A0 because it labels the value
bound alone. The fvSolution reconstruction was residualUpwind.

Before the extended read-out of the runs in Section 6, require the
same counts as value_bound_liquid_table.py at the same written
times. Compare the fit gradients of computed and traced reference
fields on the same stencil. Expect a smaller mean error at T/2
where the residual is large, but a larger one at T in deformation.
The opposite ordering falsifies this diagnostic prediction.

MEASURED. The 32³ counts matched. Over the exact material shell
|ψ_exact| < h on complete stencils, the L1 difference of the two
fitted gradients fell from 4.288 to 2.984 at T/2 and rose from
0.497 to 1.988 at T. The read-out stopped at translation because
only the last two writes remain. Read translation at T alone.
Expect zero wrong signs and the same final relative shape errors
as in the solver CSV. Reject the read-out if these differ.

MEASURED. COMPLETED steps=1046. Shape and signed volume errors at the two writes
- t = 1.49759219944, 0.6392632, +0.01748254
- t = 3, 0.7045402, -0.6913632

MEASURED. Translation gave zero generated and zero lost in all four
runs. Relative shape errors agreed within 10⁻²¹ absolute error.
Check the deformation counts at 64³ as registered above, then
proceed to the shear screen only for a pass.

MEASURED. At 64³ the candidate gave 1534/1756 at T/2 and 32/2591 at T.

Before astraPlainShear8, N = 32, 8 rank(s), 139bad5f. Expect the handover shear errors within 2% at both times. Reject a larger difference.

MEASURED. COMPLETED steps=374. Shape and signed volume errors at the two writes
- t = 1.49598590322, 0.555834, +0.405746
- t = 3, 0.03722472, -0.01102524

Before astraMixedShear8, N = 32, 8 rank(s), 139bad5f. Expect at most twice the plain shape error at each time. The 64³ limit decides acceptance.

MEASURED. COMPLETED steps=374. Shape and signed volume errors at the two writes
- t = 1.49598590322, 0.535654, +0.3800292
- t = 3, 0.06647718, -0.06346551

Before astraPlainShear8, N = 64, 8 rank(s), 139bad5f. Expect the handover shear errors within 2% at both times. Reject a larger difference.

The baseline shear write at 64³ falls at 1.51607, more than 1/N from
1.5. Near reversal the velocity vanishes and the adaptive time step
increases. Use the nearest write, as in the original script. Check that
it lies within 1/√N of T/2 and that both arms have identical times.
At 64³ deformation the gradient L1 error fell from 3.041 to 3.007
at T/2 but L2 rose from 3.856 to 3.930. The L1 error at T rose from
0.335 to 1.629. The sign counts improved more than the profile.

## 7. Additional runs with the same solver source

Before the remaining checks at 139bad5f. For each of the three
flows repeat the candidate on four ranks at N = 64. Also repeat
shear at N = 32 on four ranks. Require identical steps and sign
counts on four and eight ranks, and shape and signed volume errors
equal to round-off (absolute difference below 10⁻¹⁰). At translation
compare the T error alone, with an absolute tolerance of 10⁻¹³.
Check the rank comparison at the acceptance resolution before
interpreting the 128³ results.

At 128³ test plain and mixed for all three flows, using a larger
allocation to stay within memory and the short partition. I expect
the shape errors of the reversed flows to decrease at both times.
An increase or a mismatch in steps between the two arms invalidates
the corresponding order claim. For translation expect T shape
error below 10⁻¹⁰ and no sign errors. The comparison of orders uses
p = log₂(E_N / E_2N), with the magnitude of signed volume error
and with generated and lost counts divided by N³.

For the additional advection regressions compare plain and mixed in
2D translation at 32, 64, 128 and 3D polyhedral shear at requested
maximum cell sizes 0.06, 0.04, 0.025. Repeat the middle polyhedral
plain study as a null arm. The mesh spacing for order is the cube
root of volume per cell. I expect a decrease of the shape error
or a round-off floor and bounded α. An increase above the null
spread, a divergence, or α outside [0,1] by more than 10⁻¹²
falsifies this expectation. Use corrected Laplacians and snGrad
with one non-orthogonal corrector and the Helmholtz projection on
polyhedra. The uniform cube studies use zero non-orthogonal
correctors. No momentum equation is solved in these tests.

MEASURED. COMPLETED steps=703. Shape and signed volume errors at the two writes
- t = 1.51606938166, 0.1464431, +0.07110331
- t = 3, 0.005474152, -0.001169056

Before astraMixedShear8, N = 64, 8 rank(s), 139bad5f. Expect at most twice the plain shape error at each time. The 64³ limit decides acceptance.

MEASURED, additional read-out after inspecting the 64³ errors.
Summing the written volume fractions on equal-volume cells gives the
liquid volume divided by its own initial value. At 64³ deformation
this changed from 1.50695 to 0.76949 at T/2 and from 0.96565 to
0.30864 at T. At 32³ it changed from 1.93815 to 0.67962 at T/2
and from 0.91577 to 0.00235 at T. A small signed error relative
to the traced field does not imply conservation of the initial volume.

Launch failure, before any time steps. The first remote 32³ shear
job started before the build completed. The executable check stopped
the script. Repeat with an explicit build dependency under the same
prediction and falsifier in Section 7.

MEASURED. COMPLETED steps=703. Shape and signed volume errors at the two writes
- t = 1.51606938166, 0.1466806, +0.0700733
- t = 3, 0.005683857, -0.003140125

Before astraPlainTranslation8, N = 64, 8 rank(s), 139bad5f. Expect T relative shape error within 1e-13 of 3.204e-11. Reject a larger difference.

MEASURED. COMPLETED steps=382. Relative T shape error 3.20464184523e-11.

Before astraPlainDeformation8, N = 64, 8 rank(s), 139bad5f. Expect exactly the prior tlDeformation non-timing metrics at 1046 steps. Reject any difference.

MEASURED. COMPLETED steps=1046. Shape and signed volume errors at the two writes
- t = 1.49759219944, 0.993938, +0.7549391
- t = 3, 0.1531769, -0.03434798

MEASURED. Plain deformation on 64³ was again identical excluding time
costs. On 8 ranks plain and mixed translation gave the same final
relative shape errors on 32³ and 64³. At 64³ shear the candidate
to plain ratios were 1.002 at T/2 and 1.038 at T. Both pass.

Before astraPlainCircle8 at size label 32. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=98. At T the relative shape, signed volume and bound errors were 0.0129298649852, 0.0109041179603, 0.

Before astraMixedCircle8 at size label 32. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=98. At T the relative shape, signed volume and bound errors were 0.0129298649852, 0.0109041179603, 0.

Before astraPlainCircle8 at size label 64. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=148. At T the relative shape, signed volume and bound errors were 0.000771610516419, 0.000398410819178, 0.

Before astraMixedCircle8 at size label 64. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=148. At T the relative shape, signed volume and bound errors were 0.000771610516419, 0.000398410819178, 0.

Before astraPlainCircle8 at size label 128. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=250. At T the relative shape, signed volume and bound errors were 9.08560011817e-06, 5.81477949668e-06, 0.

Before astraMixedCircle8 at size label 128. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=250. At T the relative shape, signed volume and bound errors were 9.08560011817e-06, 5.81477949668e-06, 0.

## 8. VOID polyhedral studies, unintended second mesh axis

Before astraPlainPoly8 at size label 32. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. Plain polyhedral shear at pin 0.06 diverged at step
180 on 8 ranks, before the first write. The rendered schemes are
corrected with one corrector and the projection is Helmholtz.
The six box patches are present. Check the mixed arm as registered.
If it survives, compare against plain and the null arm on the next
mesh. There can be no T order for an arm with missing T values.

Before astraMixedPoly8 at size label 32. Expect completion and bounded α. Apply the order and failure tests in Section 7.

MEASURED. COMPLETED steps=665. At T the relative shape, signed volume and bound errors were 37.2296959951, 35.4952657958, 0.

The 0.06 meshes had 18083 cells. Despite the 665 completed steps,
the candidate T liquid volume exceeded 36 initial volumes. Bounded α
is insufficient. The plain solver had already diverged at this pin.
Continue the regression to measure the scope of the failure. The
middle plain repeat tests mesh noise.

Before Plain polyhedral shear, label 64 , 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

Before the 0.025 polyhedral runs on 32 ranks with the same code.
Expect plain to diverge and mixed to have T shape error above one.
Reaching T and a mixed error below one falsify the respective
predictions. Count failures as outcomes.

MEASURED. DIVERGED steps=180 on 18083 cells. No final error.

Before Plain polyhedral shear, label 64 Null, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. DIVERGED steps=180 on 18083 cells. No final error.

Before Mixed polyhedral shear, label 64 , 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. COMPLETED steps=665 on 18083 cells. Relative T shape, signed volume, bound errors 47.3362978649 45.7894581712 0

RETRACTED. All polyhedral outcomes above are void. The global
N_CELLS axis in config/config.yaml combined with MAX_CELL_SIZE.
Inspection of the rendered dictionaries showed that nominal labels
32 and 64 both selected 0.06. The two remote runs selected 0.04
instead of 0.025. Retire the entire study under _VOID_axis_20261231
after the jobs exit. All hex meshes had the correct N.

## 9. Polyhedral regression with one mesh axis

Before repeating the plain, mixed and null runs, fix the unused
N_CELLS axis to a single value and check maxCellSize before meshing.
Use a factor of two between requests to distinguish the levels of
the octree. At 0.08, 0.04, 0.02 expect the same failure modes as
in Section 7. Check the volume errors even where α remains bounded.
A completed run with relative T shape error below one overturns
the instability prediction for that mesh. Compare plain twice at
0.04 to quantify the scatter.

Before Plain polyhedral shear, label 32 V2, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. DIVERGED steps=191 on 8947 cells. No final error.

Before Mixed polyhedral shear, label 32 V2, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. COMPLETED steps=512 on 8947 cells. Relative T shape, signed volume, bound errors 43.397397763 41.467077123 0

Before Plain polyhedral shear, label 64 V2, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. Cancelled only the two void cluster allocations after
matching them against the ledger. Both ended CANCELLED. Preserved
the runs under _VOID_axis_20261231. For the corrected 0.02 pair
use 64 ranks to fit the short partition. Keep Section 9's predictions.
On 32³ shear the remote four-rank candidate completed 374 steps
and matched the eight-rank shape and volume errors at both writes.

Before the remote read-out. Require matching initial fields to
within 10⁻⁸, the same mesh and field patches, the requested
reconstruction and a completed run. Reject incomplete data.
Use the same gradient and count definitions as on the laptop.

MEASURED. DIVERGED steps=177 on 49911 cells. No final error.

Before Plain polyhedral shear, label 64 V2Null, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. DIVERGED steps=177 on 49911 cells. No final error.

Before Mixed polyhedral shear, label 64 V2, 8 ranks. Expect plain to diverge and mixed to lose accuracy. Reject divergence prediction if plain finishes, and the loss prediction if mixed T shape error is below one.

MEASURED. COMPLETED steps=967 on 49911 cells. Relative T shape, signed volume, bound errors 33.5421658959 31.5453598228 0

MEASURED. Four and eight ranks gave identical counts and steps for
both reversed flows at 32³ and 64³. All reported shape and signed
volume differences were zero at CSV precision there. Translation
also had equal counts, with relative shape errors differing by
3.3 × 10⁻¹⁵ at N = 32 and 8.4 × 10⁻¹⁶ at N = 64. At 64³ the
four-rank candidate gave 1534/1756 in deformation and 429/151 in
shear at T/2. At T the pairs were 32/2591 and 1/11.

## 10. Separate the initial gas and liquid contributions

Before the diagnostic, on dbc04f84 plus the split prototype.
The plain prototype is linear, including the wall extrapolation.
Let A denote the full sequence of steps to T/2. In addition to
Aψ₀, transport G = A max(ψ₀, 0) and L = A min(ψ₀, 0) independently.
The split is an accounting identity. It makes no change to the plain
update. In an exact gas cell, G should be nonnegative and L zero.
Where Aψ₀ is negative, a negative G proves a negative contribution
from initially positive samples. If L is nonnegative there too, the
gas contribution alone explains the sign.

Prediction for 32³ and 64³ deformation on eight threads. In more
than half of generated cells G is negative. Falsify separately on
each mesh at or below half. Count how often L is nonnegative and
how often −G exceeds |L|. Reject the implementation unless the mean
absolute discrepancy |Aψ₀ − G − L| is below 10⁻¹² and the original
counts are reproduced. If valid on both meshes, run 128³ with the
same criterion and compare the unsplit counts with the solver.
This identity does not hold for the nonlinear candidate.

MEASURED. Plain counts were 1063/190 and 3734/738. On 32³ G was
negative in 1021 of 1063 generated cells, L was nonnegative in 192
and −G exceeded |L| in 981. On 64³ the respective counts were 3497,
656 and 3221 of 3734. The mean discrepancies were 6.66 × 10⁻¹⁶ and
5.34 × 10⁻¹⁶. Proceed with the registered 128³ test. Expect the
dominant contribution in more than half, with less than 5% relative
difference in generated counts against the 128³ solver.

## 11. Cluster pace and matched repeats

The corrected 0.02 mesh has 347073 cells. The plain arm diverged
at step 165. At N = 128 mixed shear completed 1362 steps.
The plain 128³ deformation run advanced from 1051 to 1089 steps
between 4.5 and 8.6 minutes of a 30 minute allocation. At that rate
it cannot finish. The two other plain arms slowed down as well.
Repeat the three plain cases in fresh directories with the same
96 ranks and the same inputs, binding each rank to a core in the
standalone allocation. The numerical predictions in Section 7
still apply. No Snakemake Slurm jobstep wraps these allocations.
Expect over one step per second during the solve. Reject for a
timeout or an incomplete horizon. Use only a completed case for
each comparison. Keep the 500 CPU hour limit including repeats.

MEASURED, split at 128³. 8248 generated and 2810 lost centers out
of 29584 exact liquid centers after 1010 steps. G was negative in
7032 generated centers, L nonnegative in 1153 and −G larger than
|L| in 6162. Mean absolute discrepancy 3.78 × 10⁻¹⁶.
The contribution from initial gas dominated 92.3%, 86.3% and
74.7% of the generated centers on the three meshes. The calculation
isolates the sign of a cumulative contribution. It does not locate
the particular time step or prove that every gas sample was far away.

MEASURED. The 96-rank repeats are pending. With the slow jobs still
active, the start estimate is over 20 minutes away. Stop the
incomplete plain runs whose pace projects beyond the 30 minute
allocation and release the resources. Keep their output separate.
Recheck scheduling with core binding. Count the spent time against
the allocation.

## 12. Location of the polyhedral failure

Before inspecting the final fields at pins 0.08 and 0.04, test
whether the large values concentrate near small point stencils.
A 3D quadratic with a prescribed center has nine unknowns. Nine
independent neighbors leave no residual even with bad data.
On an exactly determined stencil the blend can therefore give full
weight to an unstable fit. Count cell neighbors only, excluding
boundary faces, as an indicator of the available data. Also count
cells touching boundary faces. I expect at least twice the fraction
of cells with at most nine neighbors in the largest 1% by |ψ| as
in the whole mesh. Reject this enrichment if the ratio is below two
or the class is empty. The percentile defines a measurement window.
Incoming boundary data and propagation can confound this check.

MEASURED at 139bad5f with the corrected mesh axis, eight ranks.
At 0.08, 380 of 8947 cells had at most nine point neighbors. None
of the 90 largest |ψ| had so few. At 0.04 the counts were 812 of
49911 and zero of 500. Only 10 and 51 cells in these two subsets
touched a boundary. The reconstructed fields had liquid signs in
4055 and 21210 cells at T. All six patches had field entries.
Reject the proposed enrichment on both meshes. The location after
transport cannot exclude initiation at a small stencil. A record of
the first growth on those stencils could still support that mechanism.

## 13. Excess and missing liquid by volume

DERIVED from reportErrors in advectionErrors.H. With δ = α − α_ref,
shape S = Σ V |δ| / V₀ and signed error D = Σ V δ / V₀, the volume
in excess of the reference is (S+D)/2 and the missing volume is
(S−D)/2. These are integrals of the positive and negative parts of
δ, each normalized by V₀. They include errors in fractional cells
whose centers have the right sign. Neither alone measures creation
along a material trajectory.

Before tabulation I expect the mixed arm at 64³ to reduce the
excess at half time by more than half, while more than doubling
the missing volume. Reject either comparison if the corresponding
factor of two fails. Check the same ratios at 32³ and 128³. Compare
V/V₀ − D between arms at matched writes to within 10⁻⁶ in the
reversed flows. A larger discrepancy invalidates the normalization.

MEASURED. The 2D translation regressions at 32, 64 and 128 matched
all non-timing CSV entries between arms at tolerance zero on eight
ranks. This includes the intermediate writes.

MEASURED. At 64³ the excess decreased from 0.87444 to 0.32837.
The deficit increased from 0.11950 to 0.31089. Both factors exceed
two. At 32³ the corresponding changes were 1.61400 to 0.51856 and
0.19189 to 0.35498. The missing volume did not double on that mesh.
At both resolutions V/V₀ − D agrees to within 10⁻⁶ between arms.

The three slow 96-rank plain jobs and their pending dependent
read-outs ended CANCELLED. Repeat under the same predictions in
Sections 7 and 11. Read out each of the six completed 128³ cases
independently. The 96-rank mixed shear T/2 and T shape errors are
0.0373470 and 0.000792042. The signed errors are +0.0168686 and
−0.000233436.

## 14. One interpolation from traced data

Before a separate prototype diagnostic at 1c3a0e7d plus the one-step
option. The split in Section 10 includes the full transport history.
To distinguish a local interpolation error from repeated errors, sample
the traced solution one step before T/2. Advance only that step with
plain and mixed on identical input. Use the same RK4 reference, cube,
ghosts, effective time increment Δs and eight threads as in Section 10.
Run 32³ and 64³ first. At each N check that tracing the departure
point to time zero gives the same signs as the direct T/2 reference.
Reject a mismatch. Only after both checks run 128³.

Expect at least one generated cell with plain but fewer than one
quarter as many as with the full history on each mesh. Reject outside
that interval. Count generated centers with all 27 old samples
nonnegative, and count those that stay above the old minimum. The
first requires a new negative value without any sampled liquid in
the stencil. The second can occur without a new minimum. Expect
mixed to lose more than plain on the identical old field. Reject
for equal or fewer losses. This tests a single step in effective
time, with no interpolation history. It is not a replay of the
last adaptive solver step.

MEASURED. No trajectory sign mismatch on 32³ or 64³. At 32³ plain
generated 18 and lost 0, mixed generated 8 and lost 70. At 64³
plain generated 18 and lost 6, mixed generated 0 and lost 378.
All generated values were at or above the stencil minimum. None
had only gas samples. Apply Section 14's test at 128³.

MEASURED. The 128³ sign mismatch count was zero. Plain generated
50 and lost 16. Mixed generated 8 and lost 428. No generated value
was below the minimum or came from a stencil with only gas samples.
The direction of the loss change held on all three meshes.

Before calling these values internal to the old range, check the
upper end as well. Repeat the one-step diagnostic on the same
meshes and threads, counting values above the stencil maximum.
Expect zero such generated cells. Reject a single exception or
any change of the preceding counts.

MEASURED. Zero values above the stencil maximum among the generated
cells. All counts repeated exactly. These sign errors need neither
a new minimum nor a new maximum. The instantaneous comparison
separates the two evaluations on common input. It does not assign
a fraction of the full error to the last step. Effective Δs and
the sheet thickness in cells both vary with N. No spatial order
can be inferred from this one-step comparison.

## 15. Fine mesh and regression results

MEASURED at 139bad5f with the corrected mesh axis from dbc04f84.
The two 64-rank polyhedral runs used 347073 cells. The plain solver
diverged after 165 steps. Mixed completed 1989 steps with T shape
error 30.9668002172, signed volume error +30.2034403016 and zero
bound error. All six patches are present, including in the velocity
field after reconstruction. Use only the corrected sweep of Section 9.

The corrected polyhedral shear runs give the following relative errors
at T. The plain arm diverges before T on all three meshes.

| Requested maximum size | Cells | Ranks | Plain divergence step | Mixed steps | Mixed shape | Mixed signed volume |
|---|---:|---:|---:|---:|---:|---:|
| 0.08 | 8947 | 8 | 191 | 512 | 43.397 | +41.467 |
| 0.04 | 49911 | 8 | 177 | 967 | 33.542 | +31.545 |
| 0.02 | 347073 | 64 | 165 | 1989 | 30.967 | +30.203 |

Using h = (1 / cell count)^(1/3) in the unit box, the successive
orders are 0.45 and 0.12 for shape, 0.48 and 0.07 for signed volume.
The final α values are bounded. The finest mesh still contains about
31 times the reference liquid volume.

The corresponding 2D translation orders are 4.07 and 6.41 for shape
and 4.77 and 6.10 for signed volume. The two arms have identical
non-timing metrics in that regression.

MEASURED. The plain repeats on 96 ranks with core binding finished
2053, 1362 and 720 steps in deformation, shear and translation.
The mixed runs on 96 ranks matched those step counts. The final
relative translation error in both solver CSVs was 1.6106413 × 10⁻¹¹.
At 128³ the plain shear shape errors were 0.0373345 and 0.000787568.
The final shape error in deformation rose from 0.0581263 to 0.447860,
with signed errors −0.0189935 and −0.435885. The two plain and
mixed deformation read-outs are still tracing the T/2 references.

MEASURED. At 128³ the mixed arm at t = 1.501541 gave 3847 generated
and 9671 lost centers out of 29584 exact liquid centers. The excess
was 0.11256 V₀ and the deficit 0.25795 V₀. The signed error changed
sign between N = 64 and N = 128. The shape errors decreased with
orders 0.45 and 0.79 at T/2, 0.50 and 0.65 at T. The generated count
times h³ decreased with orders 1.07 and 1.67, the lost count times
h³ with orders 0.49 and 0.54. At T, 216 centers were generated and
12934 lost. The recovered volume was 0.56412 V₀. Both 128 translation
runs had zero sign errors. The 128³ mixed shear arm gave 860/313
at T/2 and 2/28 at T with shape orders 1.87 and 1.97 at T/2,
3.55 and 2.84 at T. For the full set of orders see ASTRA-TABLES.md.

MEASURED. The last paired read-out completed. At 128³ the plain
case gave 8238 generated and 2808 lost centers at T/2. The prototype
difference of ten generated centers is 0.12%, within the registered
5%. At T the solver gave 632 and 1162. At T/2 plain had 0.25659 V₀
in excess and 0.06160 V₀ missing. Mixed more than halved the excess
but more than quadrupled the deficit. The shape error increased from
0.31819 to 0.37050. All V/V₀ − D checks passed. The normalization
uses the largest reference volume inferred from the CSV as in the
original read-out. At 128³ it differs from using the exact T row
alone by less than two parts per million in deformation.

All eight- and 96-rank paired uniform cases differed in their rendered
tokens only by SL_RECONSTRUCTION. The library version is 139bad5f
in both arms. The same token comparison held for the corrected
polyhedra and the circle. The cluster ledger closed with 201.992
allocated CPU hours including the build, failed and cancelled jobs
and read-outs. There are no pending jobs in this study.

Decision. The five uniform checks in Section 5 of the handover pass
with the four- and eight-rank comparisons at N = 32 and 64. The
counterexamples at 64³ and 128³ exclude a guarantee against new
liquid. The return losses and the polyhedral results rule out adopting
this reconstruction as the method. Keep the default. The paired
measurements and their limits are in ASTRA-TABLES.md and ASTRA-REPORT.md.
