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

## 16. Can the gas contribution be reduced without eroding the sheet?

New instruction after b7b7173e. Keep the original N = 64 T/2 test
and require no increase in lost centers. On the prototype require
G ≤ 1866 and L ≤ 738, on the solver G ≤ 1866 and L ≤ 742. Also
compare the two counts at T and on the other meshes. Record the
missing volume separately. The cluster budget is now 5000 CPU hours.
Count the previous 201.992 hours against it.

At 98c57dab on the other branch, STATUS 11.49 items 219 to 223
give 2065/540 at 64³ in the tensor prototype and 2063/548 in the
solver. At T the solver lost 619 centers. The tensor step eliminates
the leading mixed cubic errors but retains the pure cubic errors.
Do not rerun their tensor arm, value bounds or capped profile.

HYPOTHESIS. Part of the negative gas contribution in Section 10 is
a displacement of steep positive profiles by the odd error of the
interpolant. Cancel the leading odd error using the next cell on
either side. This replaces the mixing of gas into the trough in
Section 5. It has no free weight. On a lattice the two compact
quadratic interpolations on consecutive overlapping triples can be
combined by Neville interpolation to degree three, then four.
The primary test is the symmetric five-point rule. Compare with
the four-point rule centered on the interval containing the foot.
Use tensor products only in the cube prototype. On a general mesh
the corresponding extension would require reconstruction from
overlapping local quadratic stencils, using a second halo for the
neighboring fits. Test whether the extra data are worth that cost
before implementing. A structured solver path alone is insufficient.

This addresses slls-adv-0078 by admitting a second layer and testing
the Fourier symbol before transport. For both rules first test all
monomials through the requested degree and the one-dimensional
symbol at displacements in [−0.5, 0.5]. By separability the product
cannot grow on an infinite uniform lattice if each factor has
modulus at most one. Reject a sampled gain or polynomial defect
above round-off (10⁻¹²). Near the boundary use the original tensor
quadratic where the second ring is incomplete. No periodic wrap.

Before each screened arm, b7b7173e plus the prototype, eight threads.
Expect both rules to reduce 1063/190 at 32³. I expect the cubic to
lose more than the quartic because its leading error damps the
trough. For arms with fewer generated cells and no more losses,
check 64³ against the stricter criterion above. For each passing
arm split the initial field as in Section 10 and require fewer than
3221 gas-dominated generated centers. I expect the number to fall
by at least half. Reject the attribution if it does not. Reject a
mean discrepancy above 10⁻¹². Test 64³ shear against the Section 4
limits for every arm passing the count test. No production change
before these checks.

MEASURED. The sampled polynomial defects for degrees three and four
were 5.55 × 10⁻¹⁷ and 1.11 × 10⁻¹⁶. The sampled gains above one
were zero and 2.22 × 10⁻¹⁶. Run both at 32³ as registered, using
the quadratic in the two outer layers on each side.

MEASURED. At 32³ quartic gave 409/106 and 74/137. Cubic gave
173/220 and 106/369. Reject cubic on loss. Quartic improved both
counts at half time but lost 25 more centers on return than plain.
Proceed with 64³ quartic. In addition to Section 16, check whether
the return losses stay above 385.

MEASURED. Quartic gave 1038/482 and 276/495 at 64³. It passes
the new T/2 test. It still loses 110 more on return. Run quarticSplit
and shear at 64³ per Section 16. In shear the limits on the sum
of absolute profile error in |ψ_ref| < h are 34.365 at T/2 and
1.181348 at T.

MEASURED. At 64³ the quartic split reproduced 1038/482. Negative
gas contribution in 930, nonnegative liquid contribution in 177,
dominant negative gas in 866. Mean discrepancy 1.59 × 10⁻¹⁵.
The dominant count fell 73%. This is a count, not evidence that
the weight of each negative sample fell. Shear passed with sums
0.652629 and 0.121663, counts 3/16 and 0/5.

## 17. Reduce the extra stencil

Before the next runs. The tensor quartic requires 125 values.
Test a correction to the tensor quadratic using only one additional
value beyond each face. In each direction s = d/h, replace the
axial quadratic by its quartic, keeping the cross terms unchanged.
This uses 27 + 6 values in 3D and 9 + 4 in 2D. In terms of the
neighboring second differences D₊, D₀, D₋ it adds

    s(s²−1)(D₊−D₋)/12 + s²(s²−1)(D₊−2D₀+D₋)/24.

The neighboring cell Hessians can supply the D values on a physical
point stencil. Their projections on a common direction sum to the
same correction on a regular orthogonal mesh if the directional
second derivative is taken along face neighbors. This requires
only a face exchange. On general meshes one could obtain the odd
term by a least-squares fit to the Hessian differences. The even
term and stability on those meshes have to be checked.

Unlike the product, the additive form may amplify diagonal waves.
Before transport sample the 3D symbol on waves of both signs,
including axis modes, displacements with l1 norm 0.3 or less and
sign permutations. Reject a gain above 1 + 10⁻¹². If it passes
expect fewer than 1063/190 at 32³ and 1867/739 at 64³ and the shear
limits in Section 16. A gain rules out the rule as built.

MEASURED. The sampled additive symbol reaches 1.01445876 at
d/h = (0.1,0.1,0.1), k/π = (−0.5,−0.5,−0.5). Reject before
transport. The earlier deformation-diagnosis/report.md Section 8
also identifies the wide five-point product as a diagnostic only.
It establishes a target for reducing gas errors.

## 18. Act on gas before it reaches the sheet

Before the new one-ring prototype. Section 14 shows that upwinding
a stencil containing liquid destroys the trough in a single step.
Apply the Section 5 residual response only if every sample in the
point stencil is gas. No bound on a value, no change to the initial
profile and no intervention on a stencil containing liquid.
Test the ordinary fit first (gasFit) and the existing tensor
departure value (gasTensor) with the same residual and upwind term.
The positive samples that produce a negative contribution can travel
through a region of only gas before reaching the sheet. If those
large profiles are carried with less oscillation, the candidate can
retain more sampled liquid. Risk of an abrupt change at the last
gas cell. The criterion uses only physical cells on polyhedra and
the indicator is symmetric across MPI partitions. The tensor arm
uses the existing fit where tensor data are unavailable.

Expect both arms to give fewer than 1063 generated and no more
than 190 lost centers at 32³. Check 64³ for passing arms against
Section 16, followed by shear at the same limits if both counts
pass. Compare T losses to 112 and 385. Reject the correction for
failure of quadratic reproduction above 10⁻¹² on a translated
all-positive quadratic. Use eight threads and the same effective
time step as Section 16.

MEASURED. At 32³ gasFit gave 917/188 and 177/171, gasTensor
633/126 and 70/164. Quadratic defects 3.6 and 7.1 times 10⁻¹⁵.
Both pass the first screen but both increase return losses. Run
64³ gasFit and gasTensor, expecting only the latter to halve G.

MEASURED. At 64³ gasFit gave 3309/790 and 409/440, gasTensor
1900/620 and 321/558. Both fail the 1866 limit. The second arm
keeps 118 of the lost centers in net count relative to plain.

## 19. Scale in gas and location of the gas test

Before the runs, compare two alternatives to Section 18. The mixed
scale reduces the response for large slopes to protect liquid.
When the entire stencil is gas that rationale no longer applies.
Use the quadratic length scale from Section 4 in gas (gasScale).
The second arm (gasReach) tests whether the all-gas condition is too
late. If both the center and the tensor departure value are
nonnegative, act on the gas at either end of the displacement using
the same scale as gasScale. Use the tensor estimate otherwise.
The residual still vanishes on a quadratic. A changed positive
sample can change the next zero crossing. This is a gate on the
response, not a bound on the result.

Expect gasScale to reduce 1900 below 1867 without exceeding 738
lost centers at 64³ and gasReach to lose more than gasScale.
Use 32³ first and the same pass tests and shear checks as in
Section 18. Also check T, where the previous loss remains open.

MEASURED. At 32³ gasScale 622/132 and 90/173, gasReach 346/309
and 82/371. Both quadratic defects 7.1 × 10⁻¹⁵. Reject gasReach.
Run 64³ gasScale under the prediction above.

MEASURED. At 64³ gasScale gave 1836/664 and 331/557. The margin
to the threshold is only 30 cells and the return loses 172 extra
centers. Run gasScale shear at 64³. Expect sums below 34.365 and
1.181348. Reject either excess.

MEASURED. GasScale shear passed with sums 9.81845 and 0.646486
and counts 281/54 and 2/15. It is the first one-ring candidate
to pass the new midpoint tests. Before moving to the solver,
test the price on return and the two error volumes.

## 20. Separate local gas treatment from time symmetry

The back-and-forth step alone hides errors at T, as recorded in
slls-adv-0165 and slls-adv-0053. The new reason for this test is
the loss of the gas-only treatment on the return path after its
independent reduction of both errors at T/2. Test whether the
existing three-pass scheme undoes that reduction or recovers
the lost centers. This is a diagnostic of dissipation. A good
return alone cannot qualify it. Require a further reduction on
a non-retraced path before considering any corrected step.

Apply the same forward, backward and final forward reconstructions
as pointValueBackAndForth, keeping uncorrected boundary cell values
in the intermediate data. Restrict this diagnostic to deformation.
Expect fewer than 112 losses at T on 32³ and 385 at T on 64³ but
increased generation at T/2 compared with gasScale. Only check
64³ if the 32³ case reduces both T/2 counts relative to plain
and passes the return loss test. Reject above 1866/738 at T/2
on 64³ or for a quadratic defect over 10⁻¹².

MEASURED. At 32³ gasRound gave 825/106 and 182/123. The minimum
was 9.04 times too deep on return. Reject the correction here.
Use the plain single step with gasScale in the solver.

## 21. Gas-only residual on the physical point stencil

Before implementation. Use a new reconstruction gasResidual,
derived from cubicLatticeTensorInterpolant. Use the existing
tensor evaluation where it applies and the base quadratic
elsewhere. Keep the same wall tensor. Test the residual only
when the old center and every neighbor are nonnegative. Use
physical cell centers for the residual, spacing and upwind sum.
No structural assumption about a mesh is needed for this part.
In both dimensions retain the high-order result for a fit below
order two. Test that the generated cases use the requested class
and that the old choice is identical before and after the build.
Compare the existing astraPlainDeformation8 N = 32 CSV to the
new binary's plain result at zero tolerance excluding timing.

At 32³ expect a discrepancy of at most 30 centers in each count
from the prototype at T/2. Test translation first, on four ranks,
serial and eight, within 10⁻¹³ of 1.509 × 10⁻¹¹. Compare the
32³ deformation at four and eight ranks. Stop before cluster
runs for different counts or step counts or a shape or signed
error difference above 10⁻¹⁰. Before escalation check 64³ on
the laptop with eight ranks. Require at most 1866 generated and
742 lost, and smaller absolute signed volume error. Check
the missing volume against 0.11950 V₀ and the T losses against
380. Increased missing volume or increased return losses would
leave the stricter interpretation of the new goal open.

MEASURED. At 579938c4 the plain 32³ eight-rank deformation case
gave identical non-timing CSV entries to 139bad5f at zero tolerance.
The run took 542 steps.

Before Gas Translation 32, 4 rank(s),  579938c4.
Expect 215 steps, T relative shape within 10⁻¹³ of 1.509 × 10⁻¹¹ and zero sign errors. Reject any failure.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.079938e-13, signed error -2.820441e-13, V/V₀ 0.07083454.

The four-rank translation falsifies my prediction of equality with
plain. Its error is 37 times smaller. This agrees with the parent
interpolant's 4 × 10⁻¹³ in STATUS 11.49 item 221 on 98c57dab.
The acceptance test is preservation of round-off. Check 1 and 8
ranks against 4 at absolute tolerance 10⁻¹³ and verify two ranks
have no liquid at the initial time.

Before Gas Translation 32, 1 rank(s),  579938c4.
Expect 215 steps, T shape within 10⁻¹³ of 4.08 × 10⁻¹³ and no sign errors. Reject a mismatch.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.041045e-13, signed error -2.784354e-13, V/V₀ 0.07083454.

Before Gas Translation 32, 8 rank(s),  579938c4.
Expect 215 steps, T shape within 10⁻¹³ of 4.08 × 10⁻¹³ and no sign errors. Reject a mismatch.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.046475e-13, signed error -2.783226e-13, V/V₀ 0.07083454.

Before Gas Deformation 32, 4 rank(s),  579938c4.
Expect 542 steps and T/2 counts within 30 of 622/132. Reject rank dependence.

MEASURED. Completed 542 steps.
At t = 1.49674, G/L 622/136, shape 0.8787151, signed error +0.6797283, V/V₀ 1.195764.
At t = 3.0, G/L 92/175, shape 0.4630293, signed error -0.2224165, V/V₀ 0.7775835.

Before Gas Deformation 32, 8 rank(s),  579938c4.
Expect 542 steps and T/2 counts within 30 of 622/132. Reject rank dependence.

MEASURED. Completed 542 steps.
At t = 1.49674, G/L 622/136, shape 0.8787151, signed error +0.6797283, V/V₀ 1.195764.
At t = 3.0, G/L 92/175, shape 0.4630293, signed error -0.2224165, V/V₀ 0.7775835.

MEASURED. Translation steps and signs matched in serial, four and
eight ranks. Processors 0 and 1 held uniform zero α initially in
the four-rank run. Deformation at 32³ gave the same counts, shape
and signed errors on four and eight ranks. Missing volume fell
from 0.19189 to 0.09949 at half time. The return still costs
63 extra centers.

Before Gas Deformation 64, 8 rank(s),  579938c4.
Expect 1046 steps, G ≤ 1866, L ≤ 742 and missing volume below 0.11950 V₀ at T/2. Reject a failure. Check return losses separately.

MEASURED. Completed 1046 steps.
At t = 1.497592, G/L 1842/672, shape 0.4491029, signed error +0.3334925, V/V₀ 1.0855.
At t = 3.0, G/L 332/556, shape 0.2195988, signed error -0.05422592, V/V₀ 0.9457741.

MEASURED. At 64³ the candidate reduced the excess from 0.87444
to 0.39130 and the deficit from 0.11950 to 0.057805. It generated
24 fewer centers than the 1866 limit and lost 70 fewer than plain.
The T loss count increased by 176. Continue the registered checks
and investigate this failure in the prototype.

## 22. Matched comparisons at 579938c4

Before the cluster runs. Use the same binary source and the same
time step law as the laptop, core binding on one node. For the
following gasResidual runs, perform the Section 9 read-out only
on completion. Reject any failure of the initial field, patch,
horizon or step count checks. Compare with the plain runs in
ASTRA-TABLES.md. Recheck plain controls on the new binary.

| Flow | N | Ranks | Prediction and falsifier |
|---|---|---|---|
| Deformation | 64 | 4 | Same counts as 8 ranks, absolute differences in shape and signed errors below 10⁻¹⁰ |
| Translation | 64 | 4, 8 | No sign errors, shape below 10⁻¹⁰, difference below 10⁻¹³ |
| Shear | 32, 64 | 4, 8 | Same counts, errors within 10⁻¹⁰. Reject more than twice plain shape at either write |
| Deformation | 128 | 96 | G < 8238 and L ≤ 2808 at T/2. Reject a larger missing volume than 0.061604 V₀. Check T against L = 1162 |
| Translation | 128 | 96 | No sign errors, shape below 10⁻¹⁰ |
| Shear | 128 | 96 | Shape below twice plain at both writes |

For the reversed flows expect a decrease in shape error with
resolution. Compute orders as in Section 7. A failed 128³ test
rules out a general claim even if 64³ passes.

## 23. Can the liquid return without undoing the gas transport?

Section 20 undoes some of the upwind transport in gas before the
final step. Instead estimate the attenuation only of the underlying
tensor interpolation, using forward and backward high-order passes.
Use gasScale for the final forward step. The controls are gasRound
and gasScale. Compare an estimate on the whole field (tensorTrip)
with one that leaves a gas-only stencil uncorrected (wetTrip).
The latter restricts error compensation to the stencils where
the high-order interpolation acts alone. As in Section 20, a good
return without a gain in the turning frame is insufficient.
On polyhedra these operations apply to the existing quadratic
reconstruction with the same physical cell stencil.

Before 32³ and 64³ prototype runs, eight threads, 579938c4 plus
these options. Predict improved recovery over the 175 solver losses
at 32³ and fewer than 825 generated. Reject for L > 112 at T,
G ≥ 1063 or L > 190 at T/2. Test 64³ only after that pass. Reject
G > 1866 or L > 738 at T/2 or L > 385 at T. As with all arms
reject an all-positive quadratic defect above 10⁻¹².

MEASURED. At 32³ tensorTrip gave 651/120 and 119/97, wetTrip
649/122 and 118/104. Both positive quadratic defects 7.1 × 10⁻¹⁵.
The T generated counts exceed the plain value of 99. Run 64³
as registered.

## 24. Controls and other mesh types, 579938c4

Before the matching 96-rank Plain GB controls, N = 128. Run
deformation, shear and translation. Expect identical step and sign
counts to the previous controls, compare all non-timing CSV entries
at tolerance zero. If any differ, locate the discrepancy before
using them. The 64³ plain deformation repeat uses eight ranks
on the laptop and the same check. For circle (2D translation),
compare the Gas and Plain controls at 32, 64 and 128 with eight
ranks. Expect all final shape errors below 0.02 and decreasing,
no bound error in α. Reject divergence or a change of rank count.

For the corrected polyhedral cases, use the same validated axis
as Section 9. Repeat Plain at pin 0.02 with 64 ranks and at 0.08
and 0.04 with eight ranks. Repeat the 0.04 case for the null.
For Gas at the same three pins and ranks expect instability.
Once a negative sample appears in a contaminated region the
residual no longer protects it. A completed case with T shape
error below one overturns the instability prediction on that mesh.
Corrected Laplacian and snGrad with one non-orthogonal corrector
are required. The plain divergence prediction fails if it reaches T.

MEASURED for Section 23. At 64³ tensorTrip gave 1878/634 and
324/317, wetTrip 1892/642 and 336/332. Both lower L at both times
relative to plain but miss the generation target. Neither improves
G on return. Do not select either.

## 25. Transport gas with the right first moment

Before the next screen. The previous low-order update U is convex,
but its first moment is generally different from d. It moves a
linear field at the wrong speed wherever the residual gives it
weight. Replace the upwind moment by the face displacement rule
on a cube, the barycentric average over the center and the face
neighbors in the direction of the foot. A simplex of neighboring
centers containing the foot gives the same construction on a
general mesh. Compare with the full point moment of Section 4,
which also reproduces a linear function on this mesh for the
registered time step. There is no change on stencils with liquid.

For each choice test gasScale first, then the high-order trip
of Section 23 for any arm with 32³ G < 622, L ≤ 190 or 64³
G < 1836, L ≤ 738. Predict fewer generated cells for the face
rule because it reads less gas across the sheet. Test at 32³
first. Require G < 1063, L ≤ 190 and a quadratic defect below
10⁻¹² to proceed to 64³. Apply the Section 23 limits at 64³.
For a corrected arm also require G ≤ 298 at T to improve on
that prototype control. All comparisons use eight threads.

MEASURED. At 32³ gasFace 606/132 and 61/177, gasMoment 612/130
and 91/175. Both polynomial defects 7.1 × 10⁻¹⁵. Run faceTrip
and momentTrip on 32³ and both single-pass choices on 64³ as
registered.

MEASURED. At 32³ faceTrip 631/124 and 109/92, momentTrip
647/120 and 116/98. At 64³ gasFace 1844/648 and 305/565,
gasMoment 1817/670 and 330/564. The face rule did not lower
G at 64³. Run both corrected arms at 64³ as registered.

MEASURED. At 64³ faceTrip 1887/622 and 296/346, momentTrip
1872/640 and 315/335. Both fail the 1866 limit. FaceTrip
reduced all four counts against plain but not by enough.

Section 24, partial read-out. On eight ranks the 2D translation
repeats and gasResidual are identical in all non-timing CSV
columns at tolerance zero. Steps 98, 148 and 250. Errors and orders
are those of Section 15. The corrected 0.02 polyhedral runs on
64 ranks diverged at steps 166 (Gas) and 165 (Plain), the 0.08
runs on eight ranks at 195 and 191. The 32³ eight-rank Gas shear
run completed 374 steps with shape errors 0.311464 and 0.040436.

## 26. Use the variance of a linear profile inside a cell

Before the runs, change the normalizing quantity in the gas
residual. A unit gradient gives variance h²/12 over a cube, the
second central moment of position projected on any unit vector.
The corresponding scale on a polyhedron is the second central
moment in the gradient direction, averaged over active directions
when the gradient vanishes. This tests a stronger response in
gas with a scale set by the profile within the cell. The previously
tested h² used a full center spacing. Use the Section 25 face rule
(varianceFace) and the original upwind rule (variancePoint). For
each also test the trip using the pure tensor attenuation estimate
(varianceFaceTrip, variancePointTrip). No coefficient sweep.

Expect a reduction of G relative to the corresponding h² rule
and an increase of L at T/2. Test 32³, then 64³ if G < 1063
and L ≤ 190 at 32³. Use the Section 23 limits at 64³ plus
G ≤ 298 at T. Reject a positive quadratic defect above 10⁻¹².
Check the rise in band error at T against the earlier single-stage
gasScale result. A corrected arm must also pass the non-retraced
test before solver work.

MEASURED. At 2bf3110b on eight threads on Lichtenberg, 32³ gave
the following counts. All defects 7.1 × 10⁻¹⁵. Run all four at
64³ as registered, one eight-thread job per arm. The point trip
already fails on 32³ return loss.

| Arm | T/2 | T |
|---|---|---|
| varianceFace | 563/146 | 57/190 |
| variancePoint | 580/152 | 109/179 |
| varianceFaceTrip | 577/134 | 120/106 |
| variancePointTrip | 592/142 | 172/122 |

MEASURED for Section 24. At pin 0.04, Gas diverged after 178 steps,
Plain and its null repeat after 177. All polyhedral cases have the
six patches in ψ, U and α, corrected schemes, one non-orthogonal
corrector and the intended sizes (8947, 49911 and 347073 cells).
No polyhedral arm has a T error or a measurable T noise floor.
At 64³ shear the eight-rank candidate completed 703 steps with
shape 0.079674 and 0.005828, signed errors +0.06160 and −0.002249.

MEASURED. At 2bf3110b on eight threads each, 64³ gave the
following counts. All four fail the return loss test. The T
band errors were 28.15, 34.58, 27.68 and 34.35 in row order,
all higher than 25.65 for gasScale. Do not select these arms.

| Arm | T/2 | T |
|---|---|---|
| varianceFace | 1700/766 | 261/652 |
| variancePoint | 1740/818 | 348/692 |
| varianceFaceTrip | 1767/726 | 263/441 |
| variancePointTrip | 1792/778 | 345/470 |

## 27. Which change reduces the negative gas contribution?

Before the diagnostic, 2bf3110b plus the frozen coefficient split.
The plain and tensor updates are linear. The new one is nonlinear,
but after storing the gas decision and residual weight from the
total field at each step, the resulting operator at this step is
linear in the samples. Apply it separately to the positive and
negative parts of the initial quadratic. Do not recompute the
decision for either part. The sum must recover the full update.
This accounts for contributions along the realized numerical
trajectory. It does not predict the response to a changed input.

Compare parentSplit (the tensor interpolation) with gasSplit
(gasScale). Check 32³ and 64³ first on eight threads. Require
the previous unsplit counts and mean discrepancy below 10⁻¹².
At 32³ require 708/110 and 622/132 at T/2, at 64³ 2065/540 and
1836/664. I expect the dominant gas count to fall relative to
the tensor parent, while tensor accounts for the greater part
of the reduction from the original fit. Reject either comparison
separately. If the accounting holds on both meshes use the same
test on 128³ with 32 threads each. Expect the prototype G and L
to agree with the corresponding solver counts to within 5%.

MEASURED. At 5055caa7 the counts repeated. At 32³ the tensor
and gasScale dominant gas counts were 648 and 580, compared with
981 for plain. At 64³ they were 1848 and 1615, compared with 3221.
Negative gas in 1926 and 1708 generated cells at 64³. Nonnegative
liquid contribution in 497 and 462. Mean discrepancies below
1.3 × 10⁻¹⁵. Both predictions held. Run parentSplit and gasSplit
at 128³ with 32 threads each as registered.

MEASURED. At 128³, 5055caa7 on 32 threads each, parentSplit
gave 5066/2091 with 4156 negative gas, 1156 nonnegative liquid,
3734 dominant gas. GasSplit gave 4993/2959 with 4121 negative
gas, 1027 nonnegative liquid, 3597 dominant gas. Both discrepancies
below 8.3 × 10⁻¹⁶. The dominant gas count decreased by only 137
on top of the parent's reduction of 2428. GasScale loses more
than the plain prototype (2810). Do not generalize the 64³ count
gain. Investigate how the gas intervention affects the trough.

MEASURED for Section 22. The 64³ run on four ranks gave identical
counts, shape and signed error to eight ranks. All 128³ controls
matched the old CSVs except timing at tolerance zero, with 2053,
1362 and 720 steps. The same holds for the 64³ eight-rank plain
deformation repeat. At 128³ shear, gasResidual gave 549/102 at
T/2, 0/27 at T, shape errors 0.020439 and 0.000853423.

## 28. Which gas stencils need an upwind contribution?

The single-pass rule can either raise or lower the departure value
inside an all-gas stencil. Raising ψ near a local trough removes
incipient liquid. Lowering a gas peak changes the source for
subsequent interpolation with negative coefficients. Test these
effects separately. Retain the same residual fraction only where
U < P (peak), or only where U > P (trough). The threshold is the
sign of the difference of the two departure estimates. This is
a selection between transport formulas on one point stencil,
with the same extensions to polyhedra as Section 21. Neither
calculation imposes a range bound. Also test the sign of the
departure increment P − ψ_c to distinguish a gas profile rising
toward the foot (rise) from one falling toward it (fall).

Before the runs, 5055caa7 plus the four selections. Expect peak
to retain more liquid than trough, and fall to reduce G more
than rise. Use 32³ first, rejecting an all-positive quadratic
defect over 10⁻¹² or G ≥ 1063 or L > 190. Check passing arms on
64³ for G ≤ 1866, L ≤ 738 at T/2. For every pass check 128³
for G < 8238 and L ≤ 2808. Check T separately against the
previous controls. Prefer an arm that also improves both counts
relative to the tensor parent.

MEASURED at 32³ on eight threads. Peak 678/128 and 69/154,
trough 638/120 and 90/182, rise 677/126 and 70/167, fall 643/120
and 64/173. The first prediction failed at T/2. All positive
quadratic defects 7.1 × 10⁻¹⁵. Run all four at 64³ as registered.

MEASURED. At 64³ peak 1975/652 and 254/514, trough 1841/524
and 366/650, rise 1975/620 and 293/536, fall 1864/630 and
345/610. The hypothesis about raising gas in a trough failed.
That arm loses 16 fewer centers than the tensor prototype at
T/2. Fall passes by only two cells. Run both at 128³ as registered
and test shear at 64³ against the Section 16 limits. Expect the
trough arm to retain more liquid at T/2. Neither improves return
losses at 64³.

MEASURED for Section 22. At 128³ gasResidual on 96 ranks produced
4977/2953 at t = 1.501541 and 689/1632 at T. Both prototype
counts agree within 5%. The excess was 0.15273 V₀ and the deficit
0.03847 V₀. Both lower than plain, but 145 more lost centers.
This falsifies the no-increase claim on the fine mesh by count.
The 128³ translation had zero sign errors after 720 steps and
shape 7.02407 × 10⁻¹³.

MEASURED. The 64³ shear sums were 9.81657 and 0.637943 for
trough, 9.81319 and 0.621012 for fall. Both pass. Use the
128³ counts to decide between them.

## 29. Does the one-sided gas response also allow recovery?

Before the run. Repeat just the Section 23 tensor attenuation test
with the Section 28 trough selection. Its T losses were worse than
gasScale despite the gain at T/2. Test whether protecting the gas
on only one side allows the correction to undo that extra loss.
Expect T/2 L ≤ 540 at N = 64. Use 32³ first, requiring G < 1063
and L ≤ 190 at T/2 and L ≤ 112 on return. Proceed to 64³ only
on a pass and reject over 1866/738 at T/2 or 298/385 at T.
Check the positive quadratic on both meshes. Eight threads.

MEASURED. At 32³ troughTrip gave 658/108 and 126/105. Quadratic
defect 7.1 × 10⁻¹⁵. Proceed to 64³ as registered.

MEASURED. At 64³ troughTrip gave 1846/486 and 361/431. The
positive quadratic defect was 7.1 × 10⁻¹⁵. Both T counts fail
Section 29. Do not select the trip. At t = T/2 on 128³ the
single-pass trough test of Section 28 gave 4734/2221, reducing
both counts relative to plain and reducing the losses relative
to gasScale by 738. Advance this single-pass arm.

## 30. One-sided gas interpolation in the solver

Before the solver runs. Add gasTrough, a new class using the
gasResidual result only if that departure estimate is above the
original high-order estimate. This is equivalent to Section 28
because the residual coefficient is nonnegative. It does not impose
a range bound and cannot change a sign directly on a stencil that
contains liquid. In an all-gas stencil a negative P can still give
a negative result. No user-adjustable settings.

Test the unchanged plain selection against the earlier non-timing
CSV on 32³ deformation at eight ranks with tolerance zero. Require
the same numbers. For Trough use the Section 21 four-rank, serial
and eight-rank translation test at N = 32 with the revised 4 × 10⁻¹³
expectation and tolerance 10⁻¹³. At N = 32 on four and eight ranks
require the same counts, errors within 10⁻¹⁰ and T/2 counts within
30 of 638/120. At 64³ require G ≤ 1866, L ≤ 742, excess and
missing volume below plain at T/2 and rank agreement. Compare also
with the other branch's tensor results 2063/548. Expect a larger
T loss than plain. Reject a claim of improved recovery for L > 380
or a larger missing volume at T.

MEASURED. Plain N = 32 gave identical non-timing deformation
metrics at 194a0507 after rebuilding the root.

Before Trough Translation 32, 4 rank(s),  194a0507.
Expect 215 steps, T shape within 10⁻¹³ of 4.08 × 10⁻¹³ and zero sign errors. Reject a mismatch.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.079938e-13, signed error -2.820441e-13, V/V₀ 0.07083454.

Before Trough Translation 32, 1 rank(s),  194a0507.
Expect 215 steps, T shape within 10⁻¹³ of 4.08 × 10⁻¹³ and no sign errors. Reject a mismatch.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.041045e-13, signed error -2.784354e-13, V/V₀ 0.07083454.

Before Trough Translation 32, 8 rank(s),  194a0507.
Expect 215 steps, T shape within 10⁻¹³ of 4.08 × 10⁻¹³ and no sign errors. Reject a mismatch.

MEASURED for Section 28 at 4c6e1189 on 32 threads each. Trough
gave 4734/2221 and 717/2286. Fall gave 4977/2721 and 885/1799.
Both meet the T/2 test. Trough has the larger margin at 64³
and the lower midpoint counts at 128³. It costs more on return.

## 31. Three-mesh test for gasTrough

Before solver runs at 194a0507. Use the Section 22 matrix with
Trough, including both four and eight ranks at N = 64 for all
three flows. The N = 32 translation and deformation comparisons
are on the laptop, shear on the cluster. The N = 128 runs use 96
ranks. Check all four- and eight-rank counts and steps for equality.
Reject a difference in shape or signed error above 10⁻¹⁰ in the
reversed flows and 10⁻¹³ for translation. Require translation at
round-off (below 10⁻¹⁰, zero sign errors) and shear within twice
the baseline at both writes. Expect 2053, 1362 and 720 steps on
the fine meshes. Repeat the 128-level plain controls on 96 ranks
with the same binary and compare at zero tolerance excluding timing.
Repeat the 64³ plain deformation control on eight ranks.

For deformation at 64³ the thresholds in Section 30 apply. At
128³ require fewer than 8238 generated and at most 2808 lost.
Require smaller excess and missing volumes at T/2 on all three
meshes relative to plain. Check T separately, including the
prediction that the return will lose more. Measure the gradient
and the observed orders as in Section 7.

Repeat the Section 24 circle and polyhedral regressions with the
new binary. Use eight ranks for the circle at 32, 64 and 128.
Expect equality with the plain CSV excluding timing. For the
polyhedral runs on 8, 8 and 64 ranks at pins 0.08, 0.04 and
0.02 expect both arms to diverge again. Repeat plain at 0.04
to measure the null spread. Reject instability for a completed
run with T shape below one. Check the patches, mesh sizes and
corrected schemes before interpreting any failure.

MEASURED. Completed 215 steps.
At t = 1.6, G/L 0/0, shape 4.046475e-13, signed error -2.783226e-13, V/V₀ 0.07083454.

Before Trough Deformation 32, 4 rank(s),  194a0507.
Expect 542 steps and T/2 counts within 30 of 638/120. Reject rank dependence.

MEASURED. Completed 542 steps.
At t = 1.49674, G/L 634/124, shape 0.8963008, signed error +0.7190342, V/V₀ 1.23507.
At t = 3.0, G/L 89/179, shape 0.5026116, signed error -0.2557222, V/V₀ 0.7442778.

Before Trough Deformation 32, 8 rank(s),  194a0507.
Expect 542 steps and T/2 counts within 30 of 638/120. Reject rank dependence.

MEASURED. Completed 542 steps.
At t = 1.49674, G/L 634/124, shape 0.8963008, signed error +0.7190342, V/V₀ 1.23507.
At t = 3.0, G/L 89/179, shape 0.5026116, signed error -0.2557222, V/V₀ 0.7442778.

MEASURED. Four and eight ranks agree at 32³. No change in
translation between Gas and Trough. At T/2 the 32³ deformation
counts are 634/124 on both decompositions, with 89/179 at T.

## 32. Follow the signs that changed

Before the diagnostics. Apply Section 27's split to the one-sided
response on 32³ and 64³ with eight threads. Verify that the new
operator replays 638/120 and 1841/524 and that the mean discrepancy
is below 10⁻¹². Then test 128³ with 32 threads against 4734/2221.
Expect fewer gas-dominated generated cells than the tensor parent
on each mesh. Reject otherwise.

Independently compare the solver centers where the two signs differ
between plain and Trough. Backtrace just those centers from each
write. Expect both new and recovered losses, with more recovered at
T/2. Reject a claim of protecting every true liquid center if any
new loss occurs. Require the net changes to match the difference of
the separately measured counts at each write. Use 32³ on eight ranks
first, then 64³ on eight ranks and 128³ on 96 ranks.

The 32³ net check rejected the first exchange read-out. Void this
diagnostic output. The sphere routine expects coordinates with three
spatial indices. Passing a list of positions produced a broadcast
over extra axes. Reshape each position list to (3,1,1,count) and
assert one returned sign per disagreement. The full-field counts
used the expected shape throughout. Repeat the exchange diagnostic
on the same fields, requiring 435 fewer generated and 66 fewer lost
at T/2 and eight fewer generated and 67 more lost at T.

MEASURED. Corrected 32³ exchange, in the order removed false,
added false, recovered, newly lost. At t = 1.49674 the counts
were 534, 99, 104, 38. At T they were 60, 52, 20, 87. Both net
checks pass. The reduction in lost centers is an aggregate result.

The frozen split at 32³ and 64³ matched both sign counts. The
gas contribution dominated 577 and 1633 generated centers, with
mean discrepancies of 1.13 × 10⁻¹⁵ and 9.11 × 10⁻¹⁶.
Proceed with the 128³ test above.

The 64³ plain run on eight ranks at 194a0507 matched every
non-timing CSV column against 139bad5f at tolerance zero.
At 64³ the exchange at t = 1.497592 was 2142, 260, 408, 184
and at T it was 155, 223, 78, 354. Check the net differences
of −1882/−224 at T/2 and +68/+276 at T against Section 31.

## 33. Small controls for the final comparison

Before the runs, 194a0507. Repeat plain 32 and 64 shear and
translation with the cluster executable used for Section 31,
eight ranks each. Expect the same steps, counts and non-timing
CSV metrics as the earlier laptop controls at zero tolerance.
If they differ, measure the difference and use the fresh controls
for the comparison. Require the Section 31 conclusions to hold.

MEASURED for Section 32. The 128³ frozen split (2b1e1672,
32 threads) gave 4734/2221, with 3922 negative gas, 1035
nonnegative liquid and 3509 dominant gas contributions. The
mean discrepancy was 8.28 × 10⁻¹⁶. All three comparisons pass.

Before the final read-out. Trace the references on the two
plain 194a0507 laptop deformation cases (32³, 64³, eight ranks).
The CSV comparisons above tested the reported metrics. Require
the same generated and lost counts as 139bad5f and exact
agreement of the recalculated gradient norms. Use these and
the fresh cluster controls in the Trough tables.

MEASURED for Section 31. The 32³ and 64³ fresh controls on the
laptop match 139bad5f in every read-out column except study name.
On both four and eight ranks Trough gave 1851/518 at t = 1.497592
and 366/656 at T on 64³. All four net differences from Section 32
match. After 1046 steps the return failed the 380 loss test.
Missing volume at T/2 fell from 0.11950 V₀ to 0.05240 V₀ and
at T rose from 0.09376 V₀ to 0.17016 V₀. Shear at 64³ on both
decompositions gave 0.0796650 and 0.00575678 in 703 steps.
Translation gave 0/0 after 382 steps, shape 3.92418 × 10⁻¹³ on
four and 3.92735 × 10⁻¹³ on eight ranks.

MEASURED for Section 31, 194a0507. In 2D translation all three
plain and Trough pairs match exactly excluding timing, 98, 148 and
250 steps on eight ranks. For the corrected polyhedral shear test
the plain runs diverged at steps 191, 177 and 165 and the middle
repeat at 177. Trough diverged at 191, 177 and 166. The three
meshes had 8947, 49911 and 347073 cells, with 8, 8 and 64 ranks,
six patches, corrected Laplacians and snGrad and one non-orthogonal
corrector. No final shape error, order or null spread is available.
The divergence is a failure of both arms.

MEASURED for Sections 21 to 24. GAS-TABLES.md gives the full
gasResidual data, including the orders and gradient norms.
The four- and eight-rank checks on the two smaller resolutions
passed in all three flows. The original ASTRA-TABLES.md was
reproduced byte for byte with the extended reader.

MEASURED for Section 33. At 194a0507 the four new eight-rank
solver CSVs match 139bad5f in every non-timing column with zero
tolerance. Step counts 374 and 703 for shear, 215 and 382 for
translation. The first 64-level read-out files were unavailable
on the login node despite successful job states. Repeat the
read-out from those fields locally against the Section 33 criteria.
Expect shear 432/150 then 4/13, translation 0/0. Check these against
the cluster read-out as well if its files become available.

The 64-level local read-out stopped at a missing copy of the
midpoint α field. Transfer α at both writes and repeat the same
test. The cluster read-out files are now visible.

MEASURED. The 64-level local and remote read-outs are identical.
All four Section 33 read-outs match 139bad5f after removing the
study name, including both gradient norms. At 128³ all three
plain solver CSVs match 139bad5f excluding timing at tolerance
zero, with 2053, 1362 and 720 steps. All six 96-rank cases
record the 194a0507 library.

MEASURED for Section 31. At 128³ gasTrough gave 549/102 in shear
at t = 1.512031 with shape 0.0204386 and signed error +0.014418.
At T it gave 0/27, shape 0.000852787 and signed error −0.00026712.
In translation the T shape error was 7.02407 × 10⁻¹³ with 0/0.
At 32³ shear the four and eight rank checks agreed on the counts
153/18 and 0/17, shape 0.311332 and 0.0369792 at the two writes.

MEASURED for Section 32 with 66d1b7f7. The 128³ exchange at
t = 1.501541 was 5213, 1705, 1702, 1111 in the order of the
other two meshes. At T it was 351, 432, 164, 1282. The net
differences are −3508/−591 and +81/+1118. The full-field
reference check is still running.

## 34. Decision at the end of the gas study

MEASURED. The last 96-rank read-outs at 194a0507 give 8238/2808
and 4730/2217 near T/2, then 632/1162 and 713/2280 at T for plain
and gasTrough. At t = 1.501541 excess falls from 0.256588 to
0.155163 V₀ and missing volume from 0.061604 to 0.035804 V₀.
The fresh controls and the 66d1b7f7 sign comparison agree on all
twelve count differences over three meshes and two writes.

MEASURED. The reader passes on the matched matrix. TROUGH-TABLES.md
gives the complete errors and orders. On the 32 to 64 and 64 to 128
intervals the orders of generated and lost counts times h³ near T/2
are 1.45 and 1.65 for generation, 0.94 and 0.90 for losses. Shape
orders are 0.95 and 1.29 near T/2, 0.95 and 1.45 at T. The gradient
L2 error grows in deformation. Shear shape orders are 1.97 and 1.96
near T/2, 2.68 and 2.76 at T. The 64³ shear ratios to plain are
0.544 and 1.052. At N = 32 and 64 all three flows agree on steps
and sign counts on four and eight ranks, within the registered
error tolerances. The fine mesh uses 96 ranks only.

The five Section 5 tests pass. On 64³ near T/2 the generated count
falls by 50.4%, losses by 30.2%, excess by 52.8% and missing volume
by 56.2%. At T losses rise by 72.6% and missing volume by 81.5%.
The aggregate gain at maximum deformation is real but limited to
that comparison. The method still generates liquid. Keep gasTrough
experimental and leave the default unchanged. See ASTRA-GAS-REPORT.md.

The job list closes with 387.51 allocated CPU hours including the
201.992 from Section 15. All 136 entries are terminal, including
the original build, failed runs and cancellations. No job remains
on the queue.

## 35. Transport and evaluation need not commute

New instruction after b55fae1b. Work until 08:00 CET on 2 January.
Start with different diagnostics. Keep the compact quadratic method,
the original field, velocity, feet, time stepping and indicator.
Continue the 5000 CPU hour budget from 387.51.

HYPOTHESIS. Even where all interpolation samples are gas, a signed
interpolant I does not preserve the sign of a square. For an initial
quadratic Q with Hessian H and material positions Aᵢ,

    I Q(A) − Q(I A) = H : Σᵢ wᵢ (Aᵢ − I A) ⊗ (Aᵢ − I A) / 2.

This identity uses Σ wᵢ = 1. Its right hand side can be negative.
For affine A and an exact quadratic fit the term vanishes.
Li et al. (2023), GARM-LS, Section on LeVeque's sphere and Fig. 15,
https://starryuniv.cn/files/siga23levelset.pdf, compare applying
the level set through a reference map with direct transport. Their
grid, time law and error measures differ. Here keep our foot and
our interpolation. Advect three material coordinates through the
old fit, then apply Q only for a diagnostic. Compare also with the
tensor parent. Analytic evaluation of the initial sphere is excluded
as a method. The identity suggests a local correction with a fitted
material Hessian on the same point stencil on polyhedra in 2D and
3D, without resampling the initial data or ever querying the sphere.

Before the runs, b55fae1b plus labelFit and labelTensor in astra.cpp.
Use eight threads on 32³. Require quadratic defect below 10⁻¹².
Check the deformation sign counts at both writes. Expect fewer
generated centers than plain at T/2 and fewer losses than gasTrough
at T. Reject any arm above 190 losses at T/2 or at least 1063
generated. Advance passing diagnostics to 64³ for G ≤ 1866 and
L ≤ 738, checking T against plain 298/385 and shear separately.

MEASURED. On 32³ labelFit gives 178/261 and 35/41. Reject for
midpoint loss. LabelTensor gives 202/163 and 51/33. Both quadratic
defects print zero. Proceed to 64³ labelTensor. If the sign test
passes, check shear against the Section 16 sums of 34.365 and
1.181348. Predict recovery at T better than 298/385.

MEASURED. At 64³ labelTensor gives 444/900 and 110/141.
Quadratic defect zero. This removes most of the false negatives
of ψ in exact gas but fails the midpoint loss test by 162.
Do not advance labelTensor alone.

## 36. Separate dissipation of the material coordinates

Before the runs, b55fae1b plus labelTrip. The gas error in Section
35 no longer dominates. Test whether irreversibility of the map
is responsible for losing the true sheet. Apply Section 20's
back-and-forth correction only to the material coordinates of
Section 35, retaining the same compact fit at the boundary.
This changes which variable receives the correction. It avoids
reusing the known failed scalar version. The material coordinates
are ordinary scalars on a general mesh. This remains a diagnostic.

Predict a smaller number of lost centers at T/2 and T relative
to labelTensor and an increase of G at T/2. Reject at 32³ for
G ≥ 1063, L ≥ 163 at T/2 or L > 112 at T, then at 64³ for
G > 1866, L > 738 or T counts above 298/385. Require defect
below 10⁻¹². Use eight threads. No production proposal from
a single path with reversal.

MEASURED. At 32³ labelTrip gave 224/213 and 3/0 with zero
polynomial defect. The return is almost perfect while both
midpoint counts deteriorate. Reject. The comparison with
labelTensor contradicts dissipation as the main explanation
of midpoint loss on this mesh.

## 37. Does a varying denominator help on one stencil?

Before the tests, a30f9c00 plus rationalStep. The rational
interpolation in https://www.sciencedirect.com/science/article/abs/pii/0010465595001247
uses additional derivative information. Test a different construction
from the cell samples alone. Keep the same center, quadratic fits,
foot, stencil and time law. A rational denominator could represent
a steep gas profile without a change to the stored ψ.

Let fᵢ = ψᵢ − ψ_c and zᵢ the projection of rᵢ on the fitted gradient
divided by the largest absolute projection over the stencil and foot.
Use zero correction for a zero direction. With the original anchored
weighted quadratic fit P, take e = f − P f, t = z f − P(z f).
Minimize ‖e + b t‖² + b² ‖e‖² in the same weighted norm. Then

    b = −〈e,t〉 / (‖e‖² + ‖t‖²)
    ψ_new = ψ_c + I[(1 + b z) f] / (1 + b z_foot).

Set b = 0 for zero denominator. Cauchy gives |b| ≤ 1/2, so the
denominator stays positive. For quadratic data e vanishes. No
bound on ψ. On polyhedra use the physical vectors and the same
quadratic least squares in the active dimensions. On the cube
test I = P (rationalFit) and I = tensor (rationalTensor). Also
try the displacement direction in place of the gradient for the
tensor (rationalFoot) and the gradient version only on all-gas
stencils (rationalGas). The latter three would use P where the
tensor is unavailable.

On 32³ expect the tensor gradient arm to improve generation most
and the gas arm to lose the fewest centers. Reject polynomial
defect above 10⁻¹², G ≥ 1063, L > 190 at T/2 or L > 112 at T.
Check passing arms on 64³ for G ≤ 1866 and L ≤ 738 at T/2,
G ≤ 298 and L ≤ 385 at T. Require Section 16 shear sums for
any pass. Eight threads for each prototype.

MEASURED. At 32³ rationalFit gave 1078/202 and 76/137.
RationalTensor gave 683/116 and 41/170. RationalFoot gave
714/104 and 101/129. RationalGas gave 718/108 and 61/153.
Defects at most 7.1 × 10⁻¹⁵. The gradient direction on the tensor
gave the lowest generation. The foot direction had the lowest
midpoint loss. All four fail the return loss test.

## 38. Compare two equivalent continuum fields

Before the runs, 601f4982 plus pairFit and pairTensor. In Section
35 the material and direct values gave opposite biases. As a
diagnostic take the minimizer of the sum of squared departures
from these two values at each write, the arithmetic mean. Do not
fit a weight. Advect both through the same linear I. For a solver
route without analytic Q, let G denote the initial gradient carried
passively and A the material coordinates. The product identity

    Q(I A) = I Q(A) − [I(A · G) − I A · I G] / 2

holds on a quadratic with affine G. Thus a quadratic on physical
cell centers admits this test with a compact fit, auxiliary fields
and no geometry query. A production proposal would still have to
handle general data, inflow, mesh change and restart.

On 32³ predict that both will generate less than plain and that
pairTensor will lose fewer than 163 at T/2. For progression require
G < 1063, L ≤ 190 at T/2 and G ≤ 97, L ≤ 112 at T. Require defect
below 10⁻¹². At 64³ require the Section 37 counts and shear limits.
Use eight threads. Only consider an implementation if it survives
a repeat from the product identity without analytic profile access.

MEASURED. PairFit gave 507/231 and 41/66 at 32³. Reject.
PairTensor gave 355/115 and 38/90. Both polynomial defects zero.
Run pairTensor at 64³ as registered. Expect G < 1400 and L ≤ 738
at T/2. Test recovery independently.

MEASURED. At 64³ pairTensor gives 1018/563 and 135/315.
The defect printed zero. Continue with 64³ shear. Expect sums
below 34.365 and 1.181348. Reject either excess.

MEASURED. At 64³ shear pairTensor gives 165/30 then 0/6,
band sums 5.99353 and 0.318386. This passes.

Before the 128³ test, same diagnostic with eight threads. Require
both counts below 8238/2808 and 632/1162 at the two writes. Expect
fewer than 4730 generated at T/2. Reject a fine-mesh gain at the
expense of increased losses even if the band sum is lower.

MEASURED. The 128³ pairTensor diagnostic gives 2301/2270 and
489/1045, with zero polynomial defect. This passes the four
count criteria. The initial analytic profile is still being
queried at both writes in this diagnostic. Test the local product
identity independently next.

## 39. Carry the product correction locally

Before the runs, c7a391a4 plus materialStep. Carry two vectors,
material position A and initial fitted gradient G. Fit the original
scalar samples by weighted quadratic least squares, taking the
gradient in the cell and extending from a full fit by its Hessian
when a boundary stencil lacks a direction. No derivative of the
analytical initial condition. Each time step write

    A' = I A,   G' = I G
    ψ' = I ψ − [I((A − A_c) · (G − G_c)) − (A' − A_c) · (G' − G_c)] / 4.

This is the symmetric estimate of Section 38 applied one step at
a time. The central moment vanishes for two affine fields under
quadratic interpolation. It has dimensions of length. The usual
tensor parent acts where available and the intended generalization
uses the actual physical point stencil for the three interpolations.
No new physical boundary conditions for ψ. Do not apply a correction
at a physical wall. Two tests of the unknown incoming label history
use only local data. In material continue each wall cell from its
own old labels by d and H₀ d, where H₀ is its initial fitted Hessian.
In materialWall extrapolate the missing label data from the nearest
available center by the same affine rule, then interpolate.

For a general mesh the local extension to an unavailable boundary
sample uses the vector from the owner to the sample. With reduced
fit order keep the scalar step unchanged. The method would require
mapping the auxiliary cell fields and retaining them on restart.
This differs from the Eulerian gradient in the Hermite scheme of
Nave et al., https://arxiv.org/abs/0905.3409. The passive G is
never interpreted as the current spatial gradient.

Predict agreement within 15 centers of the diagnostic pairTensor
at 32³ and 30 centers at 64³ in deformation. Expect materialWall
to be better in shear. Reject the same polynomial and sign failures
as Section 38. Run 32³ first, then 64³ deformation and shear for
passing arms, eight threads each. Test uniform translation of a
general quadratic separately before any solver trial.

MEASURED. Both wall variants reproduce 355/115 and 38/90 on
32³ without using the initial sphere in the step. Polynomial
defect 1.7 × 10⁻¹⁶. Proceed with both on 64³ as registered.

MEASURED. On 64³ both local updates reproduce 1018/563 and
135/315, with polynomial defects printed as zero. In shear the
material and materialWall sums are 5.9947 and 0.869079, 5.99353
and 0.31969. Both pass. Counts 167/32 and 14/14 versus 165/30
and 0/6. Prefer the simpler material rule first for arbitrary
physical faces. Use the other wall rule if shear needs it.

Before an oblique translation unit test at 32³ and 64³ for both
rules. Use the full quadratic including mixed terms from the unit
gate. Move by (0.13, −0.09, 0.08) in cell lengths per step for N
steps with analytic ψ on the outer ghost layer only. Require mean
and RMS errors below 10⁻¹². Use the same eight threads.

MEASURED. Translation passes. Mean/RMS for material on 32³ and
64³ are 1.1091/1.3062 and 2.1250/2.5311 in units of 10⁻¹⁴.
MaterialWall agrees to those digits except for rounding the last
digit. Test material at 128³ with eight threads before the full
solver ladder. Expect both sign counts at both writes within 60
of the analytic diagnostic, reject above the Section 38 limits
and require the same polynomial test at 128³.

MEASURED. At 128³ material gives 2301/2270 and 489/1045.
The defect is 2.8 × 10⁻¹⁷. The local formulation reproduces
all four counts from the diagnostic on every mesh.

## 40. Solver test of materialPair

Before implementation and verification. Use an optional slCorrector
with the existing cubicLatticeTensorInterpolant reconstruction and
the usual direct step as default. The point-value scheme supplies
the original feet. Interpolate the three components each of A and
G plus their dot product, then evaluate the scalar using the same
quadratic reconstruction. In exact arithmetic subtracting the
product of the two interpolated vectors gives the same central
moment as in Section 39. The seven auxiliary passes are expensive.
Use them for verification. The material wall rule uses H₀ d.
Retain wall tensor state for ψ and use no auxiliary data from the
physical patches. Preserve the existing runaway safety interval.
This is a kinematic test with one advection per time step. No claim
for outer iterations or adaptive transfer.

Use new study names under config/slAmr. After the root build require
the plain deformation control on 32³ and eight ranks to reproduce
139bad5f at tolerance zero except timing. Then test materialPair in
translation on four ranks at N = 32, serial and eight ranks, 215
steps, zero sign errors, shape below 10⁻¹⁰ and differences under
10⁻¹³. At 32³ in deformation require 542 steps on four and eight
ranks, counts within 30 of 355/115 and 38/90, and no loss increase
relative to plain at either write. Require equal steps and signs
and errors within 10⁻¹⁰ on four and eight ranks. Stop escalation if
any check fails. Verify the selected correction token, patch names
and a rank without interface cells. Only then proceed to larger
jobs. A solver difference larger than the prototype margins would
invalidate extrapolation from the paired representations.

The first preview stopped before rendering because the non-login
shell lacked Snakemake. Use the existing Snakemake environment in
this shell. Repeat the Section 40 preview and control unchanged
on the source tree of c7a391a4 plus materialPair.

The second preview stopped at a missing PIL import in the named
environment. The base Miniconda interpreter imports all required
modules. Use its Snakemake with the existing system MPI and repeat
the same control. Neither failed preview launched any solver.

MEASURED. The 32³ eight-rank plain control on c7a391a4 plus
the new corrector completed 542 steps. Every non-timing column
matches the original CSV at tolerance zero. Translation preview
passed. Rebuild the committed source and repeat the plain control
and the Section 40 tests before escalation.

MEASURED. Plain at 00491e21 completed 542 steps on eight ranks
and reproduced the reference CSV at zero tolerance excluding time
costs. Translation at 32³ on four ranks completed 215 steps,
two ranks initially had uniform zero α. Correct model selected.
G/L = 0/0. Shape 8.458 × 10⁻¹⁰ fails the 10⁻¹⁰ test. Stop this
version before serial, eight ranks or cluster runs.

## 41. Enforce invariance to a translating material frame

Before the runs, 00491e21 plus polar. The written initial ψ uses
12 significant digits. The initial gradient and Hessian fits
can amplify rounding of these samples even in a translation.
The stored fields in the first wall cell suggest errors around
10⁻⁹ in the passive gradient. This is a hypothesis, not a proof.
The scalar correction in Section 39 can be nonzero when A is affine
but G is not exactly affine. It is unnecessary in a translation.

For C(u,v) = I(u · v) − Iu · Iv, take D = A − x. Replace
C(A,G) by C(D,G+G₀), with G₀ the initial fitted gradient at x.
On a quadratic G = H A + b and G₀ = H x + b. Symmetry of H
cancels the two cross terms and C(x,Hx) = 0 by quadratic
reproduction. This polarization gives the same answer for a
quadratic. For any fitted G the correction vanishes if D is
constant. Use the same physical cell stencil on polyhedra.

Require the translation defects at 32³ and 64³ below 10⁻¹².
At 32³ then 64³ in deformation and 64³ in shear require identical
counts to material and differences in band sum below 10⁻⁶.
Eight threads. Reject otherwise. If successful, implement with
D carried directly, D_new = I D + d.

MEASURED. Translation 32³ and 64³ mean/RMS 1.1091/1.3062
and 2.1250/2.5311 × 10⁻¹⁴. At 32³ deformation both counts and
printed band sums match Section 39. Print more digits in the
band sum for the Section 41 comparison at 64³. Repeat material
as the control on the same binary.

MEASURED. Polar and material at 64³ in deformation gave 1018/563
and 135/315, sums 68.7215734 and 12.4153616. In shear both gave
167/32 and 14/14, sums 5.99469515 and 0.86907867. Differences
below 3 × 10⁻¹⁴. All four printed polynomial defects zero.

Before the solver runs. Amend the experimental materialPair class
of 00491e21 to carry displacement and retain the initial gradient.
Use suffix Polar. Repeat the Section 40 plain identity run and
translation gate, then the deformation checks under the same
conditions. Predict shape below 10⁻¹¹ at 32³ translation and zero
sign errors. Reject above 10⁻¹⁰ or any sign error. A translation
pass does not establish uniform accuracy on general meshes.

MEASURED. At 4ebf3b62 the plain control passed the zero-tolerance
test, 542 steps on eight ranks. Translation at 32³ on four ranks
with the polarized correction completed 215 steps, two ranks
initially without interface cells. G/L 0/0. Shape 4.19835 × 10⁻¹³,
signed error −2.94336 × 10⁻¹³. Proceed to the other Section 40
rank comparisons, stopping on any discrepancy.

Before Translation at 32³ on 1 rank(s), 4ebf3b62. Apply the
Section 40 predictions and rejection limits with the displacement
form of Section 41.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 4.186983e-13, signed error -3.033581e-13.

Before Translation at 32³ on 8 rank(s), 4ebf3b62. Apply the
Section 40 predictions and rejection limits with the displacement
form of Section 41.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 4.249068e-13, signed error -3.017793e-13.

Before Deformation at 32³ on 4 rank(s), 4ebf3b62. Apply the
Section 40 predictions and rejection limits with the displacement
form of Section 41.

MEASURED. 542 steps.
At t = 1.49674, G/L 353/117, shape 0.4145989, signed error +0.1602791.
At t = 3.0, G/L 38/90, shape 0.2233557, signed error -0.1286949.

Before Deformation at 32³ on 8 rank(s), 4ebf3b62. Apply the
Section 40 predictions and rejection limits with the displacement
form of Section 41.

MEASURED. 542 steps.
At t = 1.49674, G/L 353/117, shape 0.4145989, signed error +0.1602791.
At t = 3.0, G/L 38/90, shape 0.2233557, signed error -0.1286949.

MEASURED. All 32-level rank comparisons passed. In deformation
the counts and shape errors improved at both writes. The signed
error at T was more negative than plain despite lower missing
volume. Check this distinction again on both finer meshes.

## 42. Matched solver matrix for the displacement form

Before the cluster tests at 4ebf3b62. Use one allocation per case,
with ASTRA_CPU_BIND=cores. Test Pair and Plain at 32, 64 and 128,
with 8, 8 and 96 ranks. Use the laptop results when already available
and include Pair on four ranks at 32 and 64 for all three cube
flows. Match steps and writes and require the Section 40 rank tests.
Require the same non-timing metrics from the plain controls as in
Section 31 with compare_metrics_csv.py at zero tolerance.

At 64³ require fewer than half of 3733 generated and at most
742 lost, and smaller absolute signed error at T/2. Predict counts
within 50 of 1018/563 at T/2 and 135/315 at T. At 128³ require
both counts below 8238/2808 and 632/1162 respectively and predict
agreement within 5% of 2301/2270 and 489/1045. Expect smaller
missing and excess volumes at T/2 on all three meshes. At T check
both error volumes separately and reject improved recovery by
volume if the missing volume increases. Expect smaller shape
error at both writes. Check the gradient and compute the orders.

For translation require zero sign errors and shape below 10⁻¹⁰.
For shear require shape within twice the baseline at 64³ both
times. Expect translation, shear and deformation steps 382, 703,
1046 at 64 and 720, 1362, 2053 at 128. For the circle use 8 ranks,
32, 64, 128 and require decreasing shape error or round-off.
For the polyhedral regression repeat the corrected Section 31
design with both arms including a plain middle repeat. The two
passive fields will also see the growth on these stencils. Expect
failure on each of the three meshes. A completed run through T
with shape below one overturns the prediction on that mesh.

Stage the two smaller cube resolutions before committing the fine
grid resources. Estimate cost from the 64³ pace and check remaining
time. These are passive advections with no capillary observables.

The cluster build 60145270 was pending with PartitionDown on
the short queue at 23:40 CET. The longer partition gave estimates
of 07:18 CET. Move the 64³ eight-rank deformation trial to WSL
using the same 4ebf3b62 binary. Before this run apply Section 42
unchanged. No concurrent local solver.

MEASURED on 4ebf3b62 at 64³ on eight ranks. 1046 steps, 377 s
of solver wall time. At 1.497592, 1020 generated and 575 lost of
3569 exact, shape 0.20542524 and signed +0.05770768. Excess and
missing are 0.13156646 and 0.07385878. At T, 135 generated and
315 lost of 3743 exact, shape 0.10427761 and signed −0.03940204.
Excess and missing are 0.03243779 and 0.07183983. Both errors
fall compared with Section 31 at both times. The absolute signed
error at T grows from 0.03435. Gradient L1/L2 fall to 1.498/2.130
and 0.210/0.420. The fraction bound error is zero. Measured liquid
is 0.809715 of the initial discrete volume at maximum extension.
The predictions for both pairs of counts hold.

Move the remaining Section 42 coarse and middle cube runs to WSL.
Use one solver at a time and the existing binary. Each run below
uses the Section 42 predictions and rejection limits.

Before Plain Deformation at N = 64 on 8 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

MEASURED. 1046 steps.
At t = 1.497592, G/L 3733/742, shape 0.993938, signed error +0.7549391.
At t = 3.0, G/L 298/380, shape 0.1531769, signed error -0.03434798.

Before Pair Deformation at N = 64 on 4 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

Before reading the 4ebf3b62 eight-rank controls. Check the 32³
plain counts against 1069/190 and 97/112. Compare changed signs
at 32³ and 64³ for both writes with astra_exchange.py. Expect some
new false positives and new losses even as both totals decrease.
Require removals minus additions and recoveries minus new losses
to agree with the matched count differences exactly. Reject a
claim of only repairing existing mistakes if there is any new one.
This is a read of completed runs during the four-rank trial.

MEASURED. Plain agrees at 32³. Plain at 64³ matched every old
non-timing column at zero tolerance. At 1.497592, 3733 − 2832 +
119 = 1020 generated. The loss is 742 − 418 + 251 = 575. The
correction changes both signs. The decrease is a net effect.

| N | t | Removed false | Added false | Recovered | Newly lost |
|---|---|---|---|---|---|
| 32 | 1.49674 | 777 | 61 | 114 | 41 |
| 32 | 3 | 72 | 13 | 34 | 12 |
| 64 | 1.497592 | 2832 | 119 | 418 | 251 |
| 64 | 3 | 223 | 60 | 124 | 59 |

### Independent integration of the phase volume

Before the diagnostic, d3a5993e plus astra_volume.cpp and
astra_volume.py. Address the open question slls-ver-0106 on
the matched 4ebf3b62 eight-rank fields. Count the volume of
the initial sphere arriving in each cell. The velocity is
divergence free. Trace equally weighted midpoints initially
inside the sphere forward by RK4 in pseudo-time s to each
actual write, using the identity at T. Divide each histogram
by the number of samples. Compare to α h³ / (4πR³/3) using
the positive and negative parts of their difference. Do not
apply the seven-point indicator to the reference. These are
integrals of cell averages and still miss subcell cancellation.

Start with m = 96, 192 samples per diameter of the initial
bounding cube and 100 steps. Reject initial volume error over
0.2%, samples outside the domain or a changing total count.
Check 32 and 64 together. Expect both excess and shape errors
to decrease relative to plain at both writes. The missing
volume relative to the unthinned reference may instead rise
at maximum stretch. Check it separately. Require a consistent
sign of each change under quadrature refinement. If either
change is smaller than the difference between refinements,
withhold a conclusion until a finer calculation. Check the
time discretization separately. Three threads on WSL while
the four-rank run advances.

MEASURED at m = 96. 463400 samples, initial ratio 1.000331.
At 32³ missing rises 0.51394 to 0.56480 halfway, falls
0.23902 to 0.19140 at T. At 64³ it rises 0.27274 to
0.29588 and falls 0.09614 to 0.07609. Excess and shape
fall in all four comparisons. Run m = 192 as registered.
Test whether both midpoint increases survive refinement.

MEASURED at m = 192 and 100 steps. Initial ratio 1.0000503
with 3706160 samples. The midpoint increases are 0.05074 and
0.02493, larger than either arm's refinement change. At T the
decreases are 0.04765 and 0.02032. Repeat m = 192 with 200
steps. Expect changes below 0.001 in each integral and the
same direction. Reject otherwise.

MEASURED with 200 steps. All changes below 0.000004.
The decreases in lost center counts do not imply a decrease
in the integral of missing liquid. The physical comparison
overturns that interpretation. These are quadrature estimates.
The denominator here is the analytic initial volume.

| N | t | Method | V/V₀ | Excess | Missing | Shape |
|---|---|---|---|---|---|---|
| 32 | 1.49674 | plain | 1.86142 | 1.37552 | 0.51409 | 1.88961 |
| 32 | 1.49674 | pair | 0.64954 | 0.21438 | 0.56484 | 0.77922 |
| 32 | 3 | plain | 0.87952 | 0.11845 | 0.23893 | 0.35738 |
| 32 | 3 | pair | 0.83681 | 0.02810 | 0.19128 | 0.21938 |
| 64 | 1.497592 | plain | 1.49212 | 0.75942 | 0.26730 | 1.02672 |
| 64 | 1.497592 | pair | 0.80175 | 0.09397 | 0.29222 | 0.38620 |
| 64 | 3 | plain | 0.95615 | 0.05223 | 0.09608 | 0.14831 |
| 64 | 3 | pair | 0.95115 | 0.02691 | 0.07576 | 0.10267 |

Reproduce with astra_volume.cpp and arguments
`192 200 studies/astra-q192-200 32 1.49674 64 1.497592 128 1.501541`,
then astra_volume.py with the resulting binary file for each
available mesh and both case directories. There is no 128³ solver
comparison yet. Require a separate refinement check for its finer
bins. Both cluster partitions remain down at 23:48 CET.

## 43. Does a common length metric help?

Before the tests, 8acb8951 plus optional diagnostic output in
astra.cpp and astra_graph.py. Store direct ψ, the three components
of A and the reference at both writes. First compare estimates
from exactly the same history. The old pair uses equal weight
on the two scalar estimates. Instead assign equal weight to an
error of one length in ψ and a displacement of that length in A.
The linearized constraint is

    ψ + δψ = Q(A) + G · δA.

Minimizing δψ² + |δA|² gives δψ = (Q(A) − ψ)/(1 + |G|²).
It favors direct ψ where the transported initial gradient G
is large. This could preserve liquid that an inaccurate map
places in the steep gas region. Reopen the original least
squares as well as tensor for this reason. In this diagnostic
only, evaluate Q and G analytically. A local variant would
carry the product difference of Section 41 and the material
gradient through the same quadratic fit in any dimension.

Before 32³ pairFit and pairTensor on three threads. Require
the same control counts as Section 38 and polynomial defect
below 10⁻¹². Expect graph to reduce loss relative to pair,
with some more generation. Reject G ≥ 1063, L > 190 at T/2,
G > 97, L > 112 at T. As a second test require no increase
of missing volume versus plain at either write. Use the
m = 192, 200 step forward quadrature. Its midpoint timing
differs slightly from exact T/2 here. Compare to the direct
least-squares prototype on precisely the same histogram and
check pairTensor against Section 42 within 0.02 V₀. Test
any pass at 64³ for G ≤ 1866, L ≤ 738 and G ≤ 298, L ≤ 385,
with the same independent volume test.

MEASURED. Both controls agree with Section 38 and the unit
defects are zero. Graph with the original fit gives 831/180
and 54/60. With tensor it gives 519/108 and 41/60. Relative
to the pair, fewer lost and more generated in each test.
At T/2 direct least squares misses 0.50959 of the physical
sphere. Graph misses 0.59293 and 0.54982. Reject both.
At T the three numbers are 0.24183, 0.13730 and 0.12447.

The tensor control alone gives 708/110 and 67/163, missing
0.45176 and 0.34820. The symmetric pair gives 355/115 and
38/90, missing 0.55857 and 0.19369, within 0.007 of the
solver. Compare the next read-outs to both controls. The goal
is to keep the smaller loss of tensor during extension without
losing the improvement from the map on return.

## 44. Spatial and material displacement differ under strain

Before the diagnostics. In Section 43 replace δA by J δx, where
J is the spatial derivative of the advected labels. The equal
length metric applies to the present position and ψ. For normal
the resulting denominator is 1 + |JᵀG|². For isotropic average
the squared projection over unit normals. The denominator becomes
1 + tr(JᵀJ)/d in d dimensions. Both retain more of the direct
estimate where a displacement strongly changes the material
labels. At a rigid return the isotropic version becomes pair.
In the prototype use centered differences on the same cells
and one-sided derivatives at walls. The local generalization
uses the gradient of the existing compact quadratic fit.

Use both stored 32³ data sets, 8acb8951 plus Section 43 output.
Expect more generation and less missing volume at T/2 than
graph. Reject the same G/L or missing-volume failures as in
Section 43. Test any pass at 64³ as in Section 43.

MEASURED. With the original fit normal gives 995/184 and 58/55,
isotropic 1011/192 and 47/67. Both miss more at T/2 than plain
(0.52184 and 0.51852). With tensor, normal gives 605/104 and
38/64, missing 0.49044 and 0.14954. Isotropic gives 654/110 and
33/112, missing 0.46421 and 0.24728. The return missing volume
fails for isotropic. Continue normal at 64³ with three threads.
Write also the original fit control for its reference integrals.
Expect direct T/2 counts 3734/738, tensor pair 1018/563, and
that normal on tensor passes all Section 43 criteria. Print the
other estimates for diagnosis only.

MEASURED. Plain repeats 3734/738, tensor pair repeats 1018/563.
At 64³ normal on tensor gives 1713/522 and 146/254. Volume
excess/missing 0.28010/0.24397 and 0.02870/0.06181, below
plain 0.75880/0.26587 and 0.05233/0.09647. This passes.
Normal with the original fit gives 3233/726 at T/2 and fails.
The parent tensor alone gives 2065/540 and 262/619.
The 64³ polynomial defects are zero.

Before two implementation checks using the same tensor archives.
Replace the central J by the gradient of the anchored quadratic
point fit (normalFit). Alternatively fit the scalar estimate
M = Q(A) and use |∇M|² in place of |JᵀG|² (scalarFit).
The latter could save exchanges. Both are compact in the
physical mesh and use the mesh dimension. At 32³ and 64³
expect the point fit to lower G at T/2 relative to normal
because averaging transverse derivatives reduces sensitivity.
Test both against Section 43. Reject on either mesh. One
thread, 8acb8951 plus astra_graph.py.

MEASURED. Both pass. The prediction about G holds only for
scalarFit. At 32³ normalFit gives 625/106 and 33/65,
missing 0.50085 and 0.13748. ScalarFit gives 526/120
and 33/72, missing 0.49235 and 0.15050. At 64³ normalFit
gives 1756/520 and 139/238, missing 0.24652 and 0.05812.
ScalarFit gives 1649/558 and 137/253, missing 0.24913 and
0.06168. Its V/V₀ = 0.99357 and 0.96677. Carry scalarFit
forward because one fit suffices for its sensitivity. Check
that the compact step itself repeats the diagnostic.

## 45. Local projection of the two estimates

Before the tests. 994e8a22 plus Projection in astra.cpp. Let
P denote the pair estimate and B the direct value. Store
P − ψ and B − ψ at the end of the step. Restore both before
the next application of the same quadratic interpolant.
Use the displacement product of Section 41 to advance P.
On physical walls use a single boundary value, P, for both.
At interior cells the mapped estimate is M = 2P − B. Apply

    ψ = B + (M − B)/(1 + |∇M|²)

using the gradient of the compact weighted quadratic fit on
M. On a general mesh this needs one more gather of scalar
values after the two updates and the same fit as before.
Both offsets vanish for exact translation. The update uses
no initial analytical data and no exact velocity information
beyond the supplied feet. The correction stays at the same
time level as the field given to the indicator.

Start with three threads and the general oblique quadratic
translation on 32³. Require mean and RMS below 10⁻¹² and
a unit defect below 10⁻¹². For 32³ deformation expect both
counts within 10 of scalarFit and all Section 43 tests.
Then use the same checks on 64³ including translation, and
test 64³ shear against the Section 16 limits. Reject on
either of the two sign or volume tests at either write.

MEASURED. Translation mean 1.1091 × 10⁻¹⁴ and RMS 1.3062 × 10⁻¹⁴.
The 32³ unit defect is 1.7 × 10⁻¹⁶. The local update repeats
526/120 and 33/72, missing 0.49235 and 0.15050. It still yields
290 samples below the initial minimum halfway. Run 64³ as
registered. Expect 1649/558 and 137/253 within 10 counts.

MEASURED. Translation mean 2.1250 × 10⁻¹⁴ and RMS 2.5311 × 10⁻¹⁴.
The 64³ unit defect printed zero. The analytical read-out and
the local correction give the same four counts, 1649/558 and
137/253. Missing 0.24913 and 0.06168, excess 0.24270 and
0.02845. At T/2 1284 samples lie below the initial minimum.
Run shear with three threads and reject either band sum above
34.365 and 1.181348 respectively.

MEASURED at 64³ in shear. The band sums are 8.26848 and
0.875612, both below the limits. However G/L is 1698/37 at
T/2 and 18/13 at T. The first count is much worse than
167/32 for Section 39. The band sum misses an error outside
the exact band. Withhold solver progression until locating
that liquid and checking the full shape on the prototype.

MEASURED. 1046 steps.
At t = 1.497592, G/L 1020/575, shape 0.2054252, signed error +0.05770768.
At t = 3.0, G/L 135/315, shape 0.1042776, signed error -0.03940204.

Before Plain Shear at N = 32 on 8 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

MEASURED. 374 steps.
At t = 1.495986, G/L 222/72, shape 0.555834, signed error +0.405746.
At t = 3.0, G/L 2/14, shape 0.03722472, signed error -0.01102524.

Before Pair Shear at N = 32 on 8 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

MEASURED. 374 steps.
At t = 1.495986, G/L 89/13, shape 0.1694067, signed error +0.1642344.
At t = 3.0, G/L 45/18, shape 0.05586957, signed error +0.02025094.

Before Pair Shear at N = 32 on 4 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

## 46. Shear outside the reference band

Before the diagnostics on three threads, 994e8a22 plus
astra_shear.py and projectWall. Test the hypothesis that
the wall history of the map creates false liquid outside the
reference band. Separate B, P, M and the projected value. At
each write count false liquid within two layers of the walls
and outside the exact ψ band of width h. Sum the latter by
quarter of the domain height. Compare both wall variants
in Section 39. In projectWall advect labels along the wall
using a local affine extension for missing samples. The scalar
boundary update stays the same. In the general mesh case the
extension would use the actual vector to the missing sample.

Predict outside-band generation predominantly from the direct
or mapped estimate affected by inflow and at least a factor of
two reduction with the tangential update at 64³. Check 32³
first. Require G/L of 1698/37 to repeat on the original 64³
projection. For solver progression require remaining G < 300
at 64³ and approximate shape at most 0.29 and 0.0109 at T/2
and T, using the seven-sample diagnostic with constant boundary
extension and the analytic volume. Also require the Section 16
band sums. This separates failure of the projection from the
choice of how to advance the wall labels.

Before project in 32³ shear. Apply Section 46 on three threads.

MEASURED. Raw prototype comparison, before normalization by the discrete initial volume.

    32 half project G/L 356 15 nearWall 157 outsideBand 236 shape 0.382386 signed 0.3778694
    32 half direct G/L 397 21 nearWall 159 outsideBand 258 shape 0.4689666 signed 0.4623042
    32 half pair G/L 85 14 nearWall 0 outsideBand 0 shape 0.1609627 signed 0.1555792
    32 half mapped G/L 80 17 nearWall 0 outsideBand 38 shape 0.0912539 signed 0.0479877
    Outside-band generation by z quartile [  0   0   3 233] negative direct 236 negative mapped 0
    32 end project G/L 5 14 nearWall 0 outsideBand 0 shape 0.0248204 signed -0.0084306
    32 end direct G/L 6 27 nearWall 0 outsideBand 0 shape 0.0444686 signed -0.0172704
    32 end pair G/L 5 14 nearWall 0 outsideBand 0 shape 0.0244286 signed -0.0079834
    32 end mapped G/L 24 8 nearWall 0 outsideBand 18 shape 0.0291951 signed 0.0115003
    Outside-band generation by z quartile [0 0 0 0] negative direct 0 negative mapped 0

Before projectWall in 32³ shear. Apply Section 46 on three threads.

MEASURED. Raw prototype comparison, before normalization by the discrete initial volume.

    32 half project G/L 128 14 nearWall 0 outsideBand 3 shape 0.2574259 signed 0.2530358
    32 half direct G/L 146 21 nearWall 0 outsideBand 3 shape 0.2993487 signed 0.292686
    32 half pair G/L 91 13 nearWall 0 outsideBand 0 shape 0.1712681 signed 0.1660445
    32 half mapped G/L 40 11 nearWall 0 outsideBand 0 shape 0.0882904 signed 0.048379
    Outside-band generation by z quartile [0 0 3 0] negative direct 3 negative mapped 0
    32 end project G/L 0 10 nearWall 0 outsideBand 0 shape 0.0170267 signed -0.004921
    32 end direct G/L 0 16 nearWall 0 outsideBand 0 shape 0.0314434 signed -0.0151756
    32 end pair G/L 0 10 nearWall 0 outsideBand 0 shape 0.0172178 signed -0.0052857
    32 end mapped G/L 0 3 nearWall 0 outsideBand 0 shape 0.0099731 signed 0.004686
    Outside-band generation by z quartile [0 0 0 0] negative direct 0 negative mapped 0

MEASURED. At 32³ all 236 outside-band false centers in
project have negative B. Of these 233 are in the top quarter.
During extension this is outflow. The predicted location at
inflow was wrong. P has no outside-band generation. With
projectWall only three remain outside the band and the
shape error at T is 0.01703. Test 64³ as registered in
Section 46 when the next four-rank run begins. Require the
factor of two and full shape tests independently.

MEASURED. 374 steps.
At t = 1.495986, G/L 89/13, shape 0.1694067, signed error +0.1642344.
At t = 3.0, G/L 45/18, shape 0.05586957, signed error +0.02025094.

Before Plain Shear at N = 64 on 8 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

MEASURED. 703 steps.
At t = 1.51607, G/L 432/150, shape 0.1464431, signed error +0.07110331.
At t = 3.0, G/L 4/13, shape 0.005474152, signed error -0.001169056.

Before Pair Shear at N = 64 on 8 ranks, 4ebf3b62.
Apply the Section 42 hypotheses and falsifiers on WSL.

MEASURED. 703 steps.
At t = 1.51607, G/L 176/30, shape 0.04726093, signed error +0.03690633.
At t = 3.0, G/L 519/13, shape 0.09563148, signed error +0.090739.

MEASURED. The 4ebf3b62 four-rank deformation matched all
eight-rank counts and steps at 64³. At 32³ both ranks in shear
agreed. At 64³ on eight ranks the Section 42 comparison stopped
on return shape 0.0956315 > 2 × 0.00547415, a factor 17.47
over plain. Reject materialPair as built. Do not spend the
remaining ladder on a failed configuration. Stop the waiter
for the canceled four-rank shear trial and run the registered
Section 46 diagnostic on the idle machine with three threads.

Before project in 64³ shear. Apply Section 46 on three threads.

MEASURED. Raw prototype comparison, before normalization by the discrete initial volume.

    64 half project G/L 1698 37 nearWall 788 outsideBand 1455 shape 0.1487787 signed 0.1381478
    64 half direct G/L 1899 57 nearWall 789 outsideBand 1614 shape 0.1781161 signed 0.1597875
    64 half pair G/L 167 32 nearWall 0 outsideBand 0 shape 0.0469202 signed 0.0361782
    64 half mapped G/L 327 33 nearWall 0 outsideBand 238 shape 0.0290786 signed 0.0178547
    Outside-band generation by z quartile [   0    0    0 1455] negative direct 1455 negative mapped 0
    64 end project G/L 18 13 nearWall 0 outsideBand 2 shape 0.0046146 signed -0.0001076
    64 end direct G/L 25 21 nearWall 0 outsideBand 0 shape 0.0079365 signed -0.001263
    64 end pair G/L 14 14 nearWall 0 outsideBand 0 shape 0.0044771 signed -0.0002654
    64 end mapped G/L 248 22 nearWall 0 outsideBand 227 shape 0.0365645 signed 0.0317789
    Outside-band generation by z quartile [0 2 0 0] negative direct 0 negative mapped 2

Before projectWall in 64³ shear. Apply Section 46 on three threads.

Before locating the 4ebf3b62 T errors in shear on 32³ and
64³, eight ranks, both arms. Use exact T sphere samples and
count the error by height and within two layers of the walls.
Expect more than half of the 519 false centers to lie outside
the exact band and in the bottom quarter, the outflow end
during the return. Reject either comparison independently.
Require all G counts to match the read-out.

MEASURED. Raw prototype comparison, before normalization by the discrete initial volume.

    64 half project G/L 244 31 nearWall 0 outsideBand 0 shape 0.0664652 signed 0.056295
    64 half direct G/L 279 54 nearWall 0 outsideBand 0 shape 0.0788791 signed 0.0605679
    64 half pair G/L 165 30 nearWall 0 outsideBand 0 shape 0.0477115 signed 0.0369701
    64 half mapped G/L 66 20 nearWall 0 outsideBand 0 shape 0.0246435 signed 0.0148134
    Outside-band generation by z quartile [0 0 0 0] negative direct 0 negative mapped 0
    64 end project G/L 0 6 nearWall 0 outsideBand 0 shape 0.0027069 signed -0.0006138
    64 end direct G/L 2 12 nearWall 0 outsideBand 0 shape 0.0052145 signed -0.0019288
    64 end pair G/L 0 6 nearWall 0 outsideBand 0 shape 0.0027176 signed -0.0006301
    64 end mapped G/L 0 2 nearWall 0 outsideBand 0 shape 0.0013657 signed 0.0006686
    Outside-band generation by z quartile [0 0 0 0] negative direct 0 negative mapped 0

MEASURED. On the solver all G counts repeat. At 32³ and
64³, 40 of 45 and 505 of 519 false centers in shear at T are
outside the reference band. None lies in the two outer layers.
The counts by height from bottom to top are (4,23,18,0) and
(14,146,359,0). Reject the predicted location at the bottom.
In the control neither of the two or four errors lies outside
the band. The reverse flow may carry errors at the former
outflow back into the domain. This is a hypothesis.

The 64³ prototype gives 1455 outside-band false centers near
the top at T/2. All have negative B. With tangential transport
there are none, and the total falls from 1698 to 244. The
shape test passes at 0.06647 and 0.002707. Band sums 8.04581
and 0.318603. The solver and the prototype disagree on the
size of the wall effect for P at T. The solver evolves separate
boundary samples, so test any wall treatment in the solver.

## 47. Transport of wall data on physical faces

Before the tests. 6ac02022 plus wallFlux. Retain all scalar
updates, including the quadratic wall step. Replace the extension
for the two auxiliary wall vectors by the first-order finite
volume transport of D and G − G₀ on the neighboring cells.
For the departure vector d, use max(d · S_f, 0)/V times the
neighbor difference on each internal or processor face and
zero difference at the physical boundary. Add d and H₀d
respectively as before. This uses the physical geometry in
2D and 3D without assuming an ordering of wall points. No
choice of a boundary layer count. Use this rule only at cells
that read samples on the physical boundary.

Test projectFlux at 32³ in translation, shear and deformation
with eight threads. Require translation mean and RMS below
10⁻¹², counts within 10 of projectWall in shear, no more
than 10 false centers outside the band at T, the Section 43
limits in deformation and agreement with 526/120 and 33/72
to within ten cells. Repeat on 64³ if these hold, expecting
1649/558 and 137/253 in deformation. Require the Section 46
shear shape and sign limits. Reject a wall rule that gives
back the outside-band generation.

MEASURED. Translation 1.1091 and 1.3062 × 10⁻¹⁴. Shear 129/14
and 0/11, three and zero outside-band false centers. Shape
0.25746 and 0.01838. Deformation 526/120 and 33/72, missing
0.49235 and 0.15052. Continue at 64³ as registered.

MEASURED. Translation 2.1250 and 2.5311 × 10⁻¹⁴. At 64³
shear gives 244/31 and 1/6, shape 0.06647 and 0.002775,
band sums 8.04583 and 0.35375, no outside-band generation.
Deformation gives 1649/558 and 137/253. Physical excess and
missing over the sphere volume are 0.24270 and 0.24913 at T/2,
0.02845 and 0.06168 at T. The 64³ tests hold.

Before 128³ translation, shear and deformation on eight
threads. Repeat the translation criterion of Section 47.
In shear require shape below 0.075 and 0.0016 and fewer than
50 false centers outside the band at both writes. In deformation
require G < 8238 and L ≤ 2808 at T/2, G ≤ 632 and L ≤ 1162
at T. Predict lower generation and loss at both writes than
the plain prototype. Treat the m = 192 physical quadrature
as preliminary until checking the plain control and refining
the quadrature. Test 128³ before progressing to the solver.

MEASURED. 888e8ac4 at 128³. Translation mean 4.1457 × 10⁻¹⁴
and RMS 4.9690 × 10⁻¹⁴. Shear 483/62 and 0/16, shape 0.017274
and 0.0003777. No outside-band generation. Deformation 3920/2201
and 522/856, unit defect 2.8 × 10⁻¹⁷, preliminary missing
0.12013 and 0.02822. The prototype passes all four count
comparisons. The depth defect remains. The canceled pending
pair build 60145270 used zero CPU time. The ledger reports
387.51 CPU hours. Both partitions remain down at 00:09 CET.

## 48. Solver projection with wall transport

Before the build and initial runs. New optional materialProjection
corrector. Store B − P and P − ψ. Their transport is equivalent
to Section 45 because I is linear on the interior with all
limiters off. Use the existing safety interval of the original
scalar. Count changed cells, reduced fits and unavailable initial
fits in slProjectionCounts.csv. Expect all zero on cubes.
The projection uses the same quadratic fit for ∇M. Physical
cells use the same scalar wall reconstruction as materialPair,
with the new auxiliary transport of Section 47.

Require a successful root build and the exported correction
symbol. On WSL first test 32³ translation on 4 ranks with
at least one initially empty rank, then serial and 8 ranks.
Require 215 steps, no sign errors, shape below 10⁻¹⁰, agreement
within 10⁻¹³ and no cap activity. Compare the plain eight-rank
control to the previous plain run with zero tolerance except
timing. Reject on any failure. Read both writes on shear
before any larger allocation.

MEASURED. Root build of ba18d986 completed with eight jobs and
the dynamic library exports materialProjectionCorrector::correct.
Run the plain translation control first for the comparisons,
then the 4, 1 and 8 rank tests of Section 48 in that order.

Before Plain Translation at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 1.508941e-11, signed error -3.060196e-12.

Before Projection Translation at N = 32 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 3.988376e-13, signed error -2.546404e-13.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 1.6,0,0,0.

Before Projection Translation at N = 32 on 1 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

### A path without retracing

Before the 32³ tests, ba18d986 plus astra_frame.cpp and
astra_frame.py. Read slls-adv-0047 and the frame A test
in deformation-diagnosis/PREREGISTRATION.md. The flow makes
one turn about the vertical axis during the deformation
cycle. A point returns to its initial position along a
different path. Use the same clamped exterior, second-order
feet and equal steps of physical time as that prototype.
At half a turn the frame maps centers onto centers.
Compare the original fit, tensor parent, map, pair and
scalarFit along this path. This tests the interior diagnostic
with analytic composition and identical boundary extension,
not Section 47 wall transport.

On 32³ use 1046 steps, first rigid rotation, then deformation.
Expect final plain shape within 0.01 of 0.134 in rotation,
and final plain and tensor within 0.03 of 2.21 and 1.79
in deformation. Otherwise invalidate this comparison.
Expect scalarFit to reduce G, L and shape against plain at
T/2. Test T separately. Reject a benefit on return if either
sign count or shape increases. Three threads on WSL while
the serial translation test advances. The pure rotation test
measures the cost of the exterior extension. This particular
setup does not prescribe exact inflow.

MEASURED. Rigid return 0.13360. Turning deformation plain and
tensor return 2.21126 and 1.78833. ScalarFit reduces 928/250
to 621/180 and shape 1.85036 to 1.01819 at T/2. At T the
counts fall from 1007/345 to 543/313 and shape from 2.21126
to 1.46998. The small signed error +0.03581 at T coexists
with a large shape error.

Before 64³ tests on six threads with 2092 steps, expect
rigid plain 0.0286 within 0.002, plain and tensor deformation
1.90 and 1.43 at T within 0.03. Apply the same two sign and
shape tests. Exclude the old main function from the frame
build to silence a missing-return warning in the renamed
function. No change of the operators.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 3.802545e-13, signed error -2.368223e-13.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 1.6,0,0,0.

Before Projection Translation at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 215 steps.
At t = 1.6, G/L 0/0, shape 4.062308e-13, signed error -2.668198e-13.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 1.6,0,0,0.

MEASURED. Rigid plain 0.02856. Plain and tensor deformation
1.89497 and 1.42720 at T. At 64³ in the turning frame
scalarFit reduces G/L from 4966/1863 to 3110/1169 and shape
from 1.43597 to 0.76236 halfway. At T G/L change from
5655/2433 to 2908/1873, shape from 1.89497 to 1.12559.
Even with this improvement the shape error exceeds one drop
volume. This is a more difficult test than the retraced path.
The symmetric pair has smaller shape errors 0.31468 and
0.70171. Test 128³ with an independent rigid control later.

### Matched sweeps of the projection

MEASURED. On ba18d986 the 32³ translation controls reproduce
all previous non-timing columns at zero tolerance. Two of four
ranks have no initial liquid. Serial, four and eight ranks
agree within the limits of Section 48.

Before the solver runs on ba18d986, WSL. Use Section 42
with Projection in place of Pair. Plain on eight ranks and
Projection on four and eight, both writes at matched times,
no filter, no clip, no value bound. Require zero missing fits,
reduced central fits and caps. The 32³ and 64³ shear shape
limits are twice their respective plain controls. Check the
64³ T result first because materialPair failed there. Expect
G < 300 at maximum extension and G < 20 at return on 64³
in shear. Test the latter separately from the shape gate.

At N = 32 predict deformation within 20 of 526/120 and
33/72, at N = 64 within 50 of 1649/558 and 137/253. Reject
G above 1866 near reversal at 64 or an increase of either
sign error at either write relative to plain at either N.
Require smaller absolute signed error at maximum stretch.
Use the same rank agreement tests as Section 42. For the
independent volume comparison at both times expect less
excess and less missing liquid against forward quadrature
at both N. Reject this extra target on either increase.
As in Section 42 at 64³ require translation within round-off,
no sign errors and the same step count on both decompositions.

Before Plain Shear at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 374 steps.
At t = 1.495986, G/L 222/72, shape 0.555834, signed error +0.405746.
At t = 3.0, G/L 2/14, shape 0.03722472, signed error -0.01102524.

Before Projection Shear at N = 32 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 374 steps.
At t = 1.495986, G/L 129/12, shape 0.2662731, signed error +0.2625986.
At t = 3.0, G/L 0/11, shape 0.01953217, signed error -0.006158868.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 3,0,0,0.

Before Projection Shear at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 374 steps.
At t = 1.495986, G/L 129/12, shape 0.2662731, signed error +0.2625986.
At t = 3.0, G/L 0/11, shape 0.01953217, signed error -0.006158868.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 3,0,0,0.

Before Plain Deformation at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 542 steps.
At t = 1.49674, G/L 1069/190, shape 1.805884, signed error +1.422109.
At t = 3.0, G/L 97/112, shape 0.3789331, signed error -0.08423072.

Before Projection Deformation at N = 32 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

### Physical volume on the prototype ladder

Before rerunning the plain control with optional field output
at e5cd8bc2 plus astra_physical.py. Use three threads with
the four-rank deformation trial. Predict exact reproduction of
1063/190 and 99/112 at 32³ and 3734/738 and 298/385 at 64³.
Require unit error below 10⁻¹². Repeat the m = 192 and 200-step
forward quadrature exactly at t = 1.5 on all three grids.
Require sample count 3706160, equal totals at T/2 and T and
a difference in excess and missing below 0.001 from the
projectFlux figures with the solver times on 32³ and 64³.
Compare to the higher-density rule later.

MEASURED.

    32 deformation plain half steps/half=251 unit=0 SPUR=1063 LOST=190 exact=393 depth=9.44 below=771 bandSum=77.350628317894
    32 deformation plain end steps/half=251 unit=0 SPUR=99 LOST=112 exact=459 depth=1.06 below=1 bandSum=12.315997774949

MEASURED.

    64 deformation plain half steps/half=505 unit=0 SPUR=3734 LOST=738 exact=3569 depth=7.49 below=3106 bandSum=240.23150040329
    64 deformation plain end steps/half=505 unit=0 SPUR=298 LOST=385 exact=3743 depth=0.93 below=0 bandSum=19.931979085229

MEASURED. 542 steps.
At t = 1.49674, G/L 527/124, shape 0.608586, signed error +0.3995339.
At t = 3.0, G/L 33/72, shape 0.1829555, signed error -0.08014136.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 3,0,0,0.

Before Projection Deformation at N = 32 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. Exact reproduction in both plain controls. Quadrature
m = 192 and 200 steps has 3706160 samples. The largest change
in either of the two physical integrals from using t = 1.5
instead of the nearby solver writes was below 0.00002.

MEASURED. 542 steps.
At t = 1.49674, G/L 527/124, shape 0.608586, signed error +0.3995339.
At t = 3.0, G/L 33/72, shape 0.1829555, signed error -0.08014136.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 3,0,0,0.

Before Plain Shear at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 703 steps.
At t = 1.51607, G/L 432/150, shape 0.1464431, signed error +0.07110331.
At t = 3.0, G/L 4/13, shape 0.005474152, signed error -0.001169056.

Before Projection Shear at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 703 steps.
At t = 1.51607, G/L 245/31, shape 0.06686958, signed error +0.05710775.
At t = 3.0, G/L 1/6, shape 0.003021226, signed error -0.0006014861.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 2.998937,0,0,0.

Before Plain Deformation at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. The 32³ shear and deformation rank comparisons agree
on counts, steps, times, shape and signed error. The 64³ shear
test passes on eight ranks. There is one generated center at T
compared with 519 for materialPair. The counters above are
cumulative through the last scheduled write. In 64³ shear it
is at t = 2.998937. The solver writes the end metrics and
fields at t = 3 separately. There is no counter observation
for the last short step. The 32³ counters extend to T.

MEASURED. 1046 steps.
At t = 1.497592, G/L 3733/742, shape 0.993938, signed error +0.7549391.
At t = 3.0, G/L 298/380, shape 0.1531769, signed error -0.03434798.

Before Projection Deformation at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. 1046 steps.
At t = 1.497592, G/L 1651/558, shape 0.3672763, signed error +0.2515655.
At t = 3.0, G/L 137/251, shape 0.09139816, signed error -0.02333201.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 2.9996865,0,0,0.

Before Projection Shear at N = 64 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

Before the 128³ plain prototype field dump, three threads.
Expect 8248/2810 at T/2 and unit defect below 10⁻¹². Require
the same number of exact centers as the projectFlux run.
Expect both G and L to fall at T as well as T/2.

MEASURED. The 64³ deformation trial on eight ranks passes the
Section 48 sign, signed error and shape tests. Counts agree
with the prototype within two cells and the counters are
zero through t = 2.9996865. Solver time 408 s versus 86 s
in the matched plain control on ba18d986.

Before reading the eight-rank ba18d986 fields. Check physical
excess and missing as in Sections 42 and 48 at m = 96 and 192.
Expect both to fall at both writes and the decreases to exceed
the change in each estimate after refining the quadrature.
Use the actual solver write times. Compare changed signs as
in Section 42. Predict both newly generated centers and new
losses, and require the changes to recover both net counts.
Use the remaining WSL core.

MEASURED with the 4ebf3b62 quadrature settings on ba18d986.
Below, V₀ is the analytic sphere volume. Both errors decrease in
each comparison. The largest change under refinement of the
forward rule is 0.00545, smaller than the smallest decrease
of 0.01597. The candidate's near-zero signed error at 64³
and t = 1.497592 hides 0.49415 V₀ of shape error.

| N | t | Plain excess | Projection excess | Plain missing | Projection missing | Projection V/V₀ |
|---|---|---|---|---|---|---|
| 32 | 1.49674 | 1.37552 | 0.37745 | 0.51409 | 0.49812 | 0.87933 |
| 32 | 3 | 0.11845 | 0.03258 | 0.23893 | 0.14913 | 0.88344 |
| 64 | 1.497592 | 0.75942 | 0.24393 | 0.26730 | 0.25022 | 0.99370 |
| 64 | 3 | 0.05223 | 0.02846 | 0.09608 | 0.06140 | 0.96706 |

MEASURED. The changed signs recover every count. At 64³,
3733 − 2370 + 288 = 1651 and 742 − 410 + 226 = 558 at
maximum extension. The projection still creates new false signs.

| N | t | Removed false | Added false | Recovered | Newly lost |
|---|---|---|---|---|---|
| 32 | 1.49674 | 640 | 98 | 106 | 40 |
| 32 | 3 | 75 | 11 | 51 | 11 |
| 64 | 1.497592 | 2370 | 288 | 410 | 226 |
| 64 | 3 | 224 | 63 | 185 | 56 |

MEASURED.

    128 deformation plain half steps/half=1010 unit=0 SPUR=8248 LOST=2810 exact=29584 depth=5.3 below=10830 bandSum=327.32244726341
    128 deformation plain end steps/half=1010 unit=0 SPUR=632 LOST=1162 exact=29638 depth=1.06 below=178 bandSum=28.887247929553

Before refining to m = 384 with 200 steps and three threads.
Require sample volumes within 0.2% of the analytic volume,
unchanged total on every histogram and identical reference
signs between plain and projection. Test both arms at t = 1.5
and t = 3. Expect the missing volume to decrease at 32³ and
64³ and the excess volume to decrease on all three grids.
Require changes with quadrature smaller than the difference
between arms. Withhold an inference on the 128³ missing
volume if that condition fails.

MEASURED. m=384 steps=200 samples=29648928 initial volume ratio=1.000038454

MEASURED. Three grids with the same two times and 29648928
initial samples in the fine quadrature. Excess and missing
both decrease at both times on all three grids. At 128³ the
midpoint decrease in missing volume is 0.01298 V₀ and the
larger change under refinement is 0.00766. The difference
between arms changes by less than 0.00018 in that comparison.
The quadratic overshoot remains. See PROJECTION-PHYSICAL.md
for orders. This is a prototype result, separate from the
solver tests.

Before the rigid 128³ frame control on three threads, 60133ab1.
Use 4184 physical steps as in the frame comparison. Expect
plain shape at T within 0.0005 of 0.0047 and order above 1.8
from 64³. Otherwise reject use of this frame control.
Predict smaller G, L and shape with scalarFit than plain.

MEASURED. 703 steps.
At t = 1.51607, G/L 245/31, shape 0.06686958, signed error +0.05710775.
At t = 3.0, G/L 1/6, shape 0.003021226, signed error -0.0006014861.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 2.998937,0,0,0.

Before Projection Deformation at N = 64 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. Rigid frame 128³ plain at T, 132/137 and shape
0.0047105. The 64 to 128 order is 2.60. ScalarFit gives
27/5 and 0.0008051. Four and eight ranks on 64³ shear in
the solver agree at both writes and match 703 steps.

Before 128³ turning deformation with 4184 physical steps
and three threads. Expect plain and tensor shape errors at T
within 0.03 of 1.36 and 1.03 respectively. Check scalarFit
for lower G, L and shape than plain on the non-retraced
path at both writes. Expect the symmetric pair to give lower
shape than scalarFit again. Reject each test independently.

## 49. Frozen operator on the polyhedral shear meshes

Before the first local test, b3b72136 plus astra_poly.py. The
cumulative product errors of Section 48 involve several passive
fields. A growing mode in the underlying fit can spoil all of
them. Read slls-adv-0023, slls-adv-0212 and slls-adv-0238.
Besse and Mehrenberger study stability on uniform grids. They
discuss why the argument does not transfer directly to triangular
meshes (https://lagrange.oca.eu/images/LAGRANGE/pages_perso/nbesse/pub/NBesse_mathcomp07.pdf#page=23).
Test the actual point-neighbor geometry independently.

Use the 8947-cell plain polyhedral mesh. Reconstruct the centers
and volumes from the saved geometry. Require total volume within
10⁻⁸ of one and RMS discrepancy below 10⁻⁶ against the stored
initial scalar only as a reader check. Solve the anchored weighted
fit by SVD, linear if rank deficient. Prescribe zero perturbations
at the physical walls, analytic frozen shear, ±u Δt for the
displacement and a Courant number of 0.3 from the largest local
unsigned face flux sum divided by twice the volume. This isolates
the interior and differs from the solver's feet and patches.
Use the same random starting vector and 400 powers, recording
the geometric mean of the last 200 ratios of volume-weighted
L2 norms, and the total growth.

Test an alternative quadratic interpolant. For each interior
face add to the interpolation

    max(d · S_f, 0)/V [ψ_j − ψ_i − (g_i+g_j) · (x_j−x_i)/2].

This uses the upwind face contribution with the integrated
gradient of the segment removed. It vanishes on a quadratic
when both gradient fits have full order. It reads a point
stencil and one face exchange, valid on 2D and 3D meshes.
It is an exploratory test of the source of growth. No solver
change. Predict growth above 1.01 in at least one direction for
plain. Expect lower growth with the two gradients. Require
both directions below 1.005 before escalation. Reject RMS
quadratic error above 10⁻¹⁰ in full rows. One thread on WSL.

Reader check failed. The signed pyramids from the origin give
total volume one but RMS error 0.0315990 in ψ. No powers
were taken. On warped faces a single area vector at a face
centroid need not reproduce the first moment about a distant
origin. Repeat using the mean face center of each cell as
the common apex for its pyramids. Apply the same geometry
and growth tests. Reject before interpreting any amplification
if the RMS error remains above 10⁻⁶.

MEASURED. Corrected reader gives RMS 2.33 × 10⁻¹² and
volume one. On 6565 full interior cells the two directions
give plain 53.82 and 55.84, Hermite 54.67 and 55.27.
Quadratic defects below 3 × 10⁻¹⁶. Reject the correction.
These very large factors require checking the rank of the
most amplified fits against the solver's decision.

Before the next diagnostic apply the 10⁻¹⁰ pivot test of
cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C
in a scaled QR factorization. Expect growth to stay above
1.01 in at least one direction and the largest interior row
sum to occur on a minimal 9-neighbor stencil in each direction.
Check the row sums only as a screen against the power test.
One thread and the same 8947 cells.

MEASURED. The scaled pivot check changes neither growth factor
nor any interior order. The worst interior rows have ten
neighbors, not nine. The pivots are 1.60 × 10⁻⁵ and
3.32 × 10⁻⁵. None of the 351 or 359 rows above two has
nine neighbors.

Before the next screen. Extend the point stencil by those of
the face neighbors, first in cells with up to ten neighbors
(the cases observed above), then everywhere. The selected
ten-neighbor test is diagnostic only. Both variants keep
the anchor, weights and quadratic. Expect plain growth below
1.1 in both cases and below 1.005 in both directions for
the full extension. Require full interior quadratic RMS
below 10⁻¹⁰. On the extended stencil test the face contribution
again because the supplying gradients have changed. This does
not yet justify a wider stencil in the solver.

MEASURED. Selective extension alone gives 1.00862 and
1.00765, full extension 1.02284 and 1.02414. Both fail.
With the face contribution the two growth estimates for
selective extension are 0.99609 and 0.99632 and for full
extension 0.99618 and 0.99665. All defects below 2 × 10⁻¹⁶.
That the combined change gave decay in both directions
reopens the route to a compact stable reconstruction.

Before the independent 49911-cell mesh. Require the reader
checks, growth above 1.01 in at least one direction for
the original interior and growth below 1.005 in both
directions for the two extensions with the face term.
Test the full extension first and the ten-neighbor diagnosis
second. Reject a positive log gain after 400 powers even
if the growth estimate passes. Use one thread.

MEASURED. The 49911-cell reader gives unit volume and RMS
2.27 × 10⁻¹². Original growth 7118 and 7124. Cell 4327
has ten neighbors and pivot 3.35 × 10⁻¹⁰ in the scaled
normal equations. Full extension alone gives 1.0182 and
1.0158. With the face term 0.99753 and 0.99745 and total
log10 gains −1.13 and −1.14. Selective plus face gives
0.99765 and 0.99753. Both combinations pass this screen.

Before including physical boundary cells in the powers on
8947 cells. Full extension, same time step, interior face
term as above. First use the interior formula without exterior
information. Second use the difference between the prescribed
inflow sample and the owner's quadratic evaluated at the face,
weighted by the same positive d · S_f/V. The perturbation of a
prescribed inflow sample is zero. Keep the two cases distinct
from pinning all wall cells. Expect growth above 1.005 with
no inflow data, below 1.005 and negative log gain with the
inflow contribution. Require the previous full-row quadratic
criterion on interior rows.

MEASURED. Including walls without inflow gives 1.10705 and
1.10750 with the face term. Including the given inflow yields
0.99823 and 0.99810, log10 gains −0.807 and −0.814.
Test full extension with the inflow contribution on 49911
cells. Require both growth estimates below 1.005, negative
log gain and the same interior quadratic precision. This
remains a frozen velocity diagnostic.

MEASURED. The 49911-cell full extension with inflow gives
0.99813 in both directions. Log10 gain −0.821 and −0.822.
The prior screen passes. The uncorrected extension still
grows by a factor 1.106 per step with the walls included.

MEASURED for Section 48. At 128³ in the turning frame
plain and tensor end shapes are 1.35834 and 1.02753.
ScalarFit reduces 23110/10516 to 14133/6639 and shape from
0.94472 to 0.51971 at T/2. At T the counts fall from
28810/15269 to 16981/10882 and shape from 1.35834 to
0.86545. The pair still has lower shape at both times.
For 32 to 64 and 64 to 128 the scalarFit shape orders are
0.42 and 0.55 at T/2 and 0.38 and 0.38 at T. The improvement
does not remove the slow convergence on this test.

## 50. Transport on the saved polyhedral geometry

Before the trial, b3b72136 plus astra_poly_trial.py and
astra_poly.py. Extend the frozen test to the full excursion
and return in shear. Apply the full point and face-neighbor
extension, both face contributions and the quadratic fit.
Use RK4 feet, equal pseudo-time steps, analytical inflow
at the old time and no bounds. Compare the direct scalar,
the symmetric pair and the projection sharing its boundary
history. Use G − G₀ = D/R for the prototype sphere instead
of advecting the redundant vector. At walls apply Section 47.
This is a diagnostic simplification. In the solver all
components would use the same interpolator in Sections 47–48.

On the 8947-cell mesh require finite values, weighted RMS
level-set error below 0.3 and each volume of wrong signs
below one sphere at both writes. Expect the projection to
stay stable at return even with the two exterior histories.
Test the 49911-cell mesh only if this holds and require
smaller total wrong-sign volume at both writes on refinement.
One thread on WSL. This is a prerequisite for considering
any solver extension. No modification of a previous model.

MEASURED. After 236 steps per half, the 8947-cell direct
arm lost 56 centers at T/2 and all 60 at T, equivalent to
1.06577 spheres in the center count at T. Reject the
ladder with that arm. Projection gave 8/47 and 10/38 or
0.14407/0.83236 and 0.17893/0.67456. The RMS error remained
below 0.096 in all runs. The gain in stability is not enough.

Before changing the row norm. The local truncation error of a
quadratic scales as r³, so minimize squared residuals divided
by r⁶ over the extended stencil (taylor). This downweights
distant samples. Leave the point values, anchor, face term
and step unchanged. Test the frozen operator first on the
same geometry with inflow, requiring both Section 49 growth
criteria. If passed, require 8947-cell shear to retain some
liquid at T and meet the previous volume and RMS limits
with both direct and projected transport. Expect less loss
in the projected arm at T/2 than the first trial. Reject
either increased loss or failed stability.

MEASURED. Growth 0.99840 and 0.99843 with face term,
log10 gains −0.712 and −0.693. Proceed at 8947 cells
with the preceding shear tests.

MEASURED. Taylor weights gave half-time 0/55 direct and
0/42 projection. At T the direct estimate has 1/60. Its
only liquid center is false. Projection gives 9/33 at T,
missing volume 0.5850. Reject Taylor for failure of direct.

Before a support test. Replace the union of the point
neighbors of each face neighbor with the union of its face
neighbors. Keep the point stencil itself, all quadratic rows,
original weights and the face contribution. This is the
smallest extension that includes all face pairs, with no
chosen count. It shortens the reach of the fit and may
reduce the damping. Require the previous full-order, power
and log gain tests on the 8947-cell geometry with inflow.
If passed require the full shear and liquid retention tests
in Section 50 on the same mesh.

MEASURED. No reduced rows, growth 0.99835 and 0.99826,
log10 gains −0.779 and −0.783. Test face2 in shear
as registered.

MEASURED. 1046 steps.
At t = 1.497592, G/L 1651/558, shape 0.3672763, signed error +0.2515655.
At t = 3.0, G/L 137/251, shape 0.09139816, signed error -0.02333201.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 2.9996865,0,0,0.

Before Plain Translation at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

MEASURED. Face2 near reversal 1/56 direct, 7/44 projection.
At return the direct estimate again loses all 60. Projection
gives 10/37 or 0.17893/0.65695. Reject the reduced stencil
with the same face contribution.

MEASURED for Section 48. Four and eight ranks agree at both
deformation writes, 1651/558 and 137/251. No safety caps,
missing initial fits or reduced interior steps through
t = 2.9996865, the last scheduled counter output. The
64³ translation check is still running. As of 00:55 CET
both cluster partitions remain down.

MEASURED. 382 steps.
At t = 1.6, G/L 0/0, shape 3.204642e-11, signed error +2.469653e-12.

Before Projection Translation at N = 64 on 8 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

## 51. How much dissipation does a quadratic face residual need?

Before the tests. Read slls-adv-0023, slls-adv-0041,
slls-adv-0171 and slls-wall-0030. Use the same frozen and
full shear tests as Sections 49–50. Version 19e3a06c plus
changes in astra_poly.py and astra_poly_trial.py. First
repeat face2 hermite with the refactored code. Require
0.99835 and 0.99826 within 0.00001 and the same four
pairs of counts. This control should fail the loss test.

Try two independent changes from the face2 control.

1. Cubic uses the Hermite value basis 3s² − 2s³, s the
   local displacement flux divided by volume, to weight
   the same internal residual. This preserves the fitted
   gradient at the anchor but may leave a growing mode.
2. Jump replaces the trapezoid residual by the difference
   of both quadratic fits at the shared face center. Swept
   moves the evaluation point by half the departure
   displacement, approximating the center of the swept
   region. Both differences vanish on every quadratic.
   Expect less loss than hermite and less growth than
   cubic, with the largest benefit from swept. Keep the
   same wall inflow contribution throughout.

Independently test distance weighting on face2 with
the r⁻⁶ norm of Section 50 (near). First use hermite.
Run frozen operators with actual inflow on 8947 cells.
Require full quadratic rows, RMS defect below 10⁻¹⁰ in
the interior, both growth rates at most 1.005 and both
400-step log gains negative. Run the shear trajectory
only on a pass. Require RMS below 0.3, both wrong volumes
below one sphere and at least one true liquid center at
both writes with and without projection. Require fewer
than 44 lost after projection at T/2. Test the 49911-cell
level only for a pass, requiring falling total wrong-sign
volume in each arm at each write. Time, ranks and units
as in Sections 49–50.

MEASURED. 382 steps.
At t = 1.6, G/L 0/0, shape 4.412547e-13, signed error +2.039531e-13.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 1.6,0,0,0.

Before Projection Translation at N = 64 on 4 ranks, ba18d986.
Apply the Section 48 hypotheses and falsifiers on WSL.

Before power face2 hermite, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 0.998351, log10 gain -0.779.
Direction 1 defect 1e-16, growth 0.998256, log10 gain -0.783.
Pass.

Before trial face2 hermite, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.08788, G/L 1/56, volumes 0.01767/0.98708.
half projection RMS 0.08819, G/L 7/44, volumes 0.12614/0.77918.
end face RMS 0.09059, G/L 0/60, volumes 0.00000/1.06577.
end projection RMS 0.08811, G/L 10/37, volumes 0.17893/0.65695.
Reject.

Before power face2 cubic, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 1.007870, log10 gain 0.595.
Direction 1 defect 1.1e-16, growth 1.010401, log10 gain 0.844.
Reject.

Before power face2 jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 0.998240, log10 gain -0.785.
Direction 1 defect 1e-16, growth 0.998123, log10 gain -0.788.
Pass.

Before trial face2 jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.08767, G/L 19/39, volumes 0.30837/0.68334.
half projection RMS 0.08768, G/L 18/33, volumes 0.32061/0.58323.
end face RMS 0.08054, G/L 0/60, volumes 0.00000/1.06577.
end projection RMS 0.07821, G/L 11/33, volumes 0.19664/0.58498.
Reject.

Before power face2 swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 0.998239, log10 gain -0.784.
Direction 1 defect 1.1e-16, growth 0.998124, log10 gain -0.787.
Pass.

Before trial face2 swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.08724, G/L 21/39, volumes 0.34438/0.68334.
half projection RMS 0.08725, G/L 18/34, volumes 0.32061/0.60114.
end face RMS 0.08012, G/L 0/60, volumes 0.00000/1.06577.
end projection RMS 0.07780, G/L 10/33, volumes 0.17862/0.58498.
Reject.

Before power near hermite, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 1.014089, log10 gain 1.076.
Direction 1 defect 1.1e-16, growth 1.014193, log10 gain 1.434.
Reject.

The control reproduces Section 50. The cubic weight allows
growth. Moving the face point brings little change. Both
jump variants still lose all 60 direct centers. Near and
hermite fail the perturbation test.

Before the next 8947-cell powers. In the jump comparison
the quadratic terms matter. Weight the quadratic fits by
the Taylor norm. The extra nearby weight may recover
extrema. Test near with jump then swept, and the same
two with taylor (larger support). Require Section 51 in
full. Test taylor on its own because near reduced the
support and failed to control the hermite residual.

Before power near jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 0.998328, log10 gain -0.696.
Direction 1 defect 1.1e-16, growth 0.998484, log10 gain -0.673.
Pass.

Before trial near jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.06344, G/L 15/29, volumes 0.26653/0.50384.
half projection RMS 0.06337, G/L 12/23, volumes 0.21592/0.39977.
end face RMS 0.05643, G/L 2/51, volumes 0.03599/0.90479.
end projection RMS 0.05463, G/L 8/25, volumes 0.14288/0.44151.
Pass.

Before power near swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.1e-16, growth 0.998328, log10 gain -0.696.
Direction 1 defect 1.1e-16, growth 0.998425, log10 gain -0.679.
Pass.

Before trial near swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.06328, G/L 15/28, volumes 0.26653/0.48591.
half projection RMS 0.06321, G/L 14/23, volumes 0.25187/0.39977.
end face RMS 0.05619, G/L 2/51, volumes 0.03599/0.90479.
end projection RMS 0.05445, G/L 8/24, volumes 0.14288/0.42392.
Pass.

Before power taylor jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.2e-16, growth 0.998328, log10 gain -0.705.
Direction 1 defect 1.2e-16, growth 0.998242, log10 gain -0.706.
Pass.

Before trial taylor jump, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.06458, G/L 15/30, volumes 0.26653/0.52187.
half projection RMS 0.06453, G/L 13/23, volumes 0.23386/0.39977.
end face RMS 0.05745, G/L 2/51, volumes 0.03599/0.90479.
end projection RMS 0.05563, G/L 8/26, volumes 0.14288/0.45954.
Pass.

Before power taylor swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
Direction -1 defect 1.2e-16, growth 0.998326, log10 gain -0.706.
Direction 1 defect 1.2e-16, growth 0.998239, log10 gain -0.706.
Pass.

Before trial taylor swept, mesh index 0, WSL one thread.
Apply the Section 51 limits.

MEASURED. 8947 cells.
half face RMS 0.06439, G/L 15/29, volumes 0.26653/0.50384.
half projection RMS 0.06432, G/L 14/23, volumes 0.24849/0.39977.
end face RMS 0.05718, G/L 2/51, volumes 0.03599/0.90479.
end projection RMS 0.05542, G/L 8/26, volumes 0.14288/0.45954.
Pass.

Before refinement choose near jump first. It uses fewer
neighbors than taylor and needs just a single predicted
value per side per face, independent of the foot. At the
coarse level it gives the smallest G with the same L at
maximum shear. Expect falling errors and no amplification
on the second mesh under Section 51. Require a second
consistent comparison with the swept point if time allows.

Before power near jump, mesh index 1, WSL one thread.
Apply the Section 51 limits.

MEASURED. 49911 cells.
Direction -1 defect 1.1e-16, growth 0.998426, log10 gain -0.689.
Direction 1 defect 1.1e-16, growth 0.998384, log10 gain -0.692.
Pass.

Before trial near jump, mesh index 1, WSL one thread.
Apply the Section 51 limits.

MEASURED. 49911 cells.
half face RMS 0.02231, G/L 39/70, volumes 0.08827/0.15783.
half projection RMS 0.02206, G/L 35/46, volumes 0.07921/0.10376.
end face RMS 0.02117, G/L 21/115, volumes 0.04752/0.25986.
end projection RMS 0.02025, G/L 30/62, volumes 0.06789/0.14008.
Pass.

Before near swept at the same second level. Jump gave
0.18297 and 0.20797 spheres of center error with projection
versus 0.24610 and 0.30738 direct. I expect the swept point
to change both projected results by less than 0.03 spheres.
Keep jump unless swept improves both by more than this.
Apply Section 51 in addition.

Before power near swept, mesh index 1, WSL one thread.
Apply the Section 51 limits.

MEASURED. 49911 cells.
Direction -1 defect 1.1e-16, growth 0.998400, log10 gain -0.691.
Direction 1 defect 1.1e-16, growth 0.998356, log10 gain -0.695.
Pass.

Before trial near swept, mesh index 1, WSL one thread.
Apply the Section 51 limits.

MEASURED. 49911 cells.
half face RMS 0.02219, G/L 41/68, volumes 0.09279/0.15330.
half projection RMS 0.02194, G/L 36/45, volumes 0.08148/0.10150.
end face RMS 0.02105, G/L 21/114, volumes 0.04752/0.25760.
end projection RMS 0.02014, G/L 29/61, volumes 0.06563/0.13781.
Pass.

MEASURED. Swept changes the projected sums by less than
0.005 on the second mesh. Keep jump. This removes the
additional foot-dependent evaluation and the need for a
second exchange of derivatives. The projection lost 23/25
and 46/62 in the two runs with jump. The coarser radius
is only about three cell widths. This test establishes
neither asymptotic accuracy nor the solver response.

MEASURED. 382 steps.
At t = 1.6, G/L 0/0, shape 4.365083e-13, signed error +1.902011e-13.
Counts at the last scheduled write (time, missing initial fits, reduced fits, safety caps) 1.6,0,0,0.

Before the joint table, use all Section 48 plain and
projection CSV files from 32³ and 64³ including serial
translation. Require exact agreement of the G/L counts
on four and eight ranks, flow times and total steps
across arms, and the Section 48 shape and volume checks.
Require no excess or missing discrete volume regression
at maximum stretch against the corresponding traced
reference. Do not extrapolate a third solver mesh.

MEASURED. All 19 input files pass the comparison.
See [PROJECTION-TABLES.md](PROJECTION-TABLES.md).
The 64³ sphere translated at 4.37 and 4.41 × 10⁻¹³ on
four and eight ranks, zero G/L and no reduced or capped
updates. This is a two-mesh solver result. The cluster
reported deflt and deflt_short down at 01:07 CET.

## 52. Regressions of the original materialProjection implementation

Before the WSL controls on eight ranks. Use ba18d986, the
same binary as Section 48. Expect a translated circle at
round-off or falling shape error and unchanged plain CSV
except timing. For polyhedral shear expect divergence as
in Section 31 on each pin 0.08, 0.04 and 0.02. Completion
with shape below one at T overturns it. Repeat the middle
plain mesh as a null. Compare all common CSV rows at zero
tolerance except elapsed time. Check cell counts, patch
names and liquid at startup before interpreting failure.
The initial sphere has center (0.35,0.75,0.25), radius
0.15. Its closest wall is 0.10 away. Corrected Laplacians
and snGrad and one non-orthogonal corrector throughout the
polyhedral runs. No other solver runs concurrently.

Before Plain Circle at level 32 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainCircle8Flux 2Dtranslation_00000 COMPLETED 98 steps on 8 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.8543044378 signed/reference 0.0032048636227 bound 0.
At t = 0.5 shape/reference 0.0129298649852 signed/reference 0.0109041179603 bound 0.

Before Projection Circle at level 32 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionCircle8Flux 2Dtranslation_00000 COMPLETED 98 steps on 8 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.8543044378 signed/reference 0.0032048636227 bound 0.
At t = 0.5 shape/reference 0.0129298649852 signed/reference 0.0109041179603 bound 0.

Before Plain Circle at level 64 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainCircle8Flux 2Dtranslation_00001 COMPLETED 148 steps on 8 ranks, 4096 cells, 284 initial liquid centers.
At t = 0.251326286314 shape/reference 1.83880539452 signed/reference 0.000103827817161 bound 0.
At t = 0.499763786314 shape/reference 0.00267957134035 signed/reference 0.00039722299104 bound 0.
At t = 0.5 shape/reference 0.000771610516419 signed/reference 0.000398410819178 bound 0.

Before Projection Circle at level 64 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionCircle8Flux 2Dtranslation_00001 COMPLETED 148 steps on 8 ranks, 4096 cells, 284 initial liquid centers.
At t = 0.251326286314 shape/reference 1.83880539452 signed/reference 0.000103827817161 bound 0.
At t = 0.499763786314 shape/reference 0.00267957134036 signed/reference 0.000397222991039 bound 0.
At t = 0.5 shape/reference 0.000771610516419 signed/reference 0.000398410819177 bound 0.

Before Plain Circle at level 128 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainCircle8Flux 2Dtranslation_00002 COMPLETED 250 steps on 8 ranks, 16384 cells, 1160 initial liquid centers.
At t = 0.249411576347 shape/reference 1.8445061628 signed/reference -9.98378172497e-07 bound 0.
At t = 0.5 shape/reference 9.08560011817e-06 signed/reference 5.81477949668e-06 bound 0.

Before Projection Circle at level 128 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionCircle8Flux 2Dtranslation_00002 COMPLETED 250 steps on 8 ranks, 16384 cells, 1160 initial liquid centers.
At t = 0.249411576347 shape/reference 1.8445061628 signed/reference -9.98378172497e-07 bound 0.
At t = 0.5 shape/reference 9.08560011851e-06 signed/reference 5.81477949521e-06 bound 0.

Before Plain Poly at level 32 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainPoly8Flux 3Dshear_00000 DIVERGED 191 steps on 8 ranks, 8947 cells, 60 initial liquid centers.
Pin 0.08, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Projection Poly at level 32 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionPoly8Flux 3Dshear_00000 DIVERGED 89 steps on 8 ranks, 8947 cells, 60 initial liquid centers.
Pin 0.08, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Plain Poly at level 64 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainPoly8Flux 3Dshear_00001 DIVERGED 177 steps on 8 ranks, 49911 cells, 434 initial liquid centers.
Pin 0.04, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Plain Poly at level 64 on eight ranks, ba18d986, WSL FluxNull.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainPoly8FluxNull 3Dshear_00001 DIVERGED 177 steps on 8 ranks, 49911 cells, 434 initial liquid centers.
Pin 0.04, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Projection Poly at level 64 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionPoly8Flux 3Dshear_00001 DIVERGED 52 steps on 8 ranks, 49911 cells, 434 initial liquid centers.
Pin 0.04, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Plain Poly at level 128 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraPlainPoly8Flux 3Dshear_00002 DIVERGED 161 steps on 8 ranks, 347073 cells, 3527 initial liquid centers.
Pin 0.02, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

Before Projection Poly at level 128 on eight ranks, ba18d986, WSL Flux.
Apply the Section 48 regression prediction and rejection limits.

MEASURED. astraProjectionPoly8Flux 3Dshear_00002 DIVERGED 39 steps on 8 ranks, 347073 cells, 3527 initial liquid centers.
Pin 0.02, corrected schemes and one non-orthogonal corrector.
Last CSV time 0.

MEASURED. Plain and projection at T in 2D translation
are 0.012930, 0.00077161 and 0.0000090856. Shape orders
4.07 and 6.41 over 32–64 and 64–128. These are final
translation errors alone. Do not interpret the intermediate
2D shape against the end reference. The three plain CSVs
match the previous controls except for timing.

The 49911-cell null has identical CSV metrics with zero
tolerance and timing excluded but contains only t = 0.
The two meshes differ in some coordinates at the last
recorded digit and in face and vertex numbering. Both
fail at step 177. No completed mesh-noise estimate here.
Every polyhedral arm failed, each projection earlier than
plain. All six physical patches occur in the initial
fields. A different residual is necessary on these cells.

## 53. Test the face jumps in the solver

Before a two-dimensional unit test with d2fc2225 plus
astra_circle.py. Use square cells and a uniform x velocity
with no imposed inflow trace. At a constant step 0.3h
the departure is exterior to the first cell ring. The
quadratic least squares on the union of point and two
face hops must extrapolate there. Expect a first step
exact to 10⁻¹² RMS and no wrong signs after half a box,
RMS below 10⁻⁷ at 32². Also report growth for random
perturbations over 400 steps. Failure to propagate a
quadratic indicates an unstable extrapolation. Stop the
square-cell change on failure.

MEASURED. After 53 steps at 32², RMS 6.16 × 10⁻¹⁴ and
zero wrong signs, but the power growth is 1.07762 per
step with log10 gain 12.21. This may leave too little
precision at 128². Before 64² and 128², expect rising
RMS. Reject the square-cell change for any sign error,
RMS above 10⁻⁷ or growth above 1.005 on the finest grid.
One thread, constant speed, no prescribed face value.

MEASURED. RMS 4.18 × 10⁻¹³ and 1.24 × 10⁻¹⁰, zero
wrong signs. Growth still 1.07696 at 128². Reject
extrapolation through an unconstrained inflow.

Before using the actual zeroGradient data. For an incoming
displacement use the owner value at the face instead of
ignoring the inflow. This is the same residual as Section
51 for a prescribed value, evaluated with the value given
by the other patch condition. It should suppress inlet
growth but bias the profile near that face. Check 32²
first. Require growth below 1.005, negative total log gain,
no new remote liquid and no more than 1% wrong signs
relative to the true circle. Require quadratic exactness
only in rows with complete inflow data. If passed repeat
64² and 128² with the same requirements.

MEASURED. Reject patch. At 32² growth is 1.03211,
log gain 4.704 and RMS 0.60028. Zero sign errors.

Before changing where to sample the extension. A
zero-gradient patch supplies the nearest interior
value along the normal. For the square translation,
evaluating at zero normal displacement freezes the
inlet column. Exact data on an inflow still supplies
the Section 51 residual. Test a frozen inlet and
prescribed data separately. Expect no exponential
growth for either. Require growth below 1.005 and
total amplification below ten for the frozen case
where the repeated same value can fill all columns.
Keep the earlier sign test. Measure the error of
extension by signs since the exact quadratic exterior
is inconsistent with the zero-gradient datum.

MEASURED. At 32² frozen gives growth 1.00000 with
log gain −0.111, zero sign errors, RMS 0.60581 as
expected with constant exterior values. Prescribed
perturbations give growth 0.91481 with log gain −14.26.
The exact quadratic control omits the prescribed trace
residual in the trajectory since it vanishes on the
exact field. It checks consistency only.

Before both refinements repeat the two power tests,
checking the frozen extension signs over half a domain.
Expect no growing mode and no sign errors. Apply the
same rejection limits as at 32².

MEASURED. No wrong signs. Growth with frozen extension
1.00012 and 1.00100, total log10 gains −0.176 and −0.206.
RMS 0.60993 and 0.60089 against the inconsistent global
quadratic. With prescribed trace perturbations, growth
0.88591 and 0.99429. This is a fixed-speed unit check.

Before the first build. Add quadraticFaceJump as an optional
reconstruction only. On a complete tensor cell keep the
existing value, including wall tensors. On all other cells
use the compact two-hop fit and incoming face difference
of Section 51. Where no inflow trace exists remove the
outward normal component of the displacement. The same
geometry rule applies to 2D and 3D. A failed scaled QR
pivot returns the parent fit and counts it. Expect none.
Require the root build to export the class and unchanged
plain metrics to the last digit on the small control.
Use Face for this reconstruction alone and Jump with
materialProjection. Leave the solver, existing classes
and case defaults unchanged.

MEASURED. First build succeeded and exported the face
reconstruction. The committed build must show the same
and stamp the new revision. Then use an eight-rank plain
32² circle control and compare against Section 52 with
zero tolerance except timing. For the new reconstruction
first run 32² on four ranks, then serial and eight ranks.
Test Jump and Face. Require 98 steps, no incomplete fits,
T shape at most 0.012930, bounded fractions and agreement
within 10⁻¹⁰ in final shape across decompositions. Check
the initial number of liquid centers on each rank. On
failure keep the result and isolate the cause.

Before Plain Circle at level 32 on 8 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraPlainCircle8J1 2Dtranslation_00000 COMPLETED 98 steps on 8 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.8543044378 signed/reference 0.0032048636227 bound 0.
At t = 0.5 shape/reference 0.0129298649852 signed/reference 0.0109041179603 bound 0.
Zero-tolerance comparison passed except timing.

Before Jump Circle at level 32 on 4 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraJumpCircle4J1 2Dtranslation_00000 COMPLETED 98 steps on 4 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.
Projection counters through last scheduled write 0.5,0,0,0.
Initial liquid counts [38, 0, 0, 38]

MEASURED. The rebuilt library identifies eaa2f942.
The control matches and the four-rank run finishes
with the two empty domains, 1024 jump fits and no
missing, reduced or capped steps. Continue with the
registered 32² checks.

Before Jump Circle at level 32 on 1 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraJumpCircle1J1 2Dtranslation_00000 COMPLETED 98 steps on 1 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.
Projection counters through last scheduled write 0.5,0,0,0.

Before Jump Circle at level 32 on 8 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraJumpCircle8J1 2Dtranslation_00000 COMPLETED 98 steps on 8 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.
Projection counters through last scheduled write 0.5,0,0,0.

Before Face Circle at level 32 on 4 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraFaceCircle4J1 2Dtranslation_00000 COMPLETED 98 steps on 4 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.
Initial liquid counts [38, 0, 0, 38]

Before Face Circle at level 32 on 1 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraFaceCircle1J1 2Dtranslation_00000 COMPLETED 98 steps on 1 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.

Before Face Circle at level 32 on 8 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraFaceCircle8J1 2Dtranslation_00000 COMPLETED 98 steps on 8 ranks, 1024 cells, 76 initial liquid centers.
At t = 0.2514716289 shape/reference 1.84722767515 signed/reference -0.00386483258139 bound 0.
At t = 0.5 shape/reference 0.00690733503733 signed/reference -0.00667865687014 bound 0.
Face counts (total, tensor, jump, incomplete) 1024,0,1024,0.

MEASURED. The 32² final 0.00690733503733 repeats
on all three decompositions in both arms. Proceed.

Before the first matched 8947-cell shear. Use the same
geometry files as Plain Flux, reconstruct initial fields
from the templates and compare points, faces, owner and
neighbour after each run. Face then Jump on four ranks.
Require both to reach T without divergence, identical
steps and times, no missing or reduced jump fits and
bounded volume fractions. Expect projection to decrease
shape at return relative to Face and stay below one,
in contrast to Section 52. Check the initial distribution
by rank. Require no safety cap. On a pass test serial
and eight ranks with Jump. Reject a difference in final
shape or signed error above 10⁻⁹. As in Section 52
use corrected schemes and one non-orthogonal corrector.

Before Face Poly at level 32 on 4 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraFacePoly4J1 3Dshear_00000 COMPLETED 512 steps on 4 ranks, 8947 cells, 60 initial liquid centers.
Pin 0.08, corrected schemes and one non-orthogonal corrector.
At t = 1.49299606995 shape/reference 0.998698033538 signed/reference -0.351393788927 bound 0.
At t = 3 shape/reference 0.947101518154 signed/reference -0.94593398684 bound 0.
Face counts (total, tensor, jump, incomplete) 8947,0,8947,0.
Initial liquid counts [60, 0, 0, 0]

Before Jump Poly at level 32 on 4 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

MEASURED. astraJumpPoly4J1 3Dshear_00000 COMPLETED 512 steps on 4 ranks, 8947 cells, 60 initial liquid centers.
Pin 0.08, corrected schemes and one non-orthogonal corrector.
At t = 1.49299606995 shape/reference 0.899044242217 signed/reference -0.21442694618 bound 0.
At t = 3 shape/reference 0.573615655783 signed/reference -0.379703799238 bound 0.
Face counts (total, tensor, jump, incomplete) 8947,0,8947,0.
Projection counters through last scheduled write 3,366,0,0.
Initial liquid counts [60, 0, 0, 0]

MEASURED. After 512 steps shape at T falls from
0.947102 to 0.573616. All 8947 cells use the full
quadratic jump. No cap or reduced cell step. The first
projection counter is 366. In materialProjectionCorrector
this counts cells without a complete *interior neighbour*
when extending the initial gradient. Those cells retain
their own initial quadratic fit, which in this run uses
cell centers only and is itself full rank. Check the
same count on the other decompositions and the errors
on the saved matched fields. Continue with the serial
and eight-rank tests. Require the previous rank limits
and both last counters zero.

Before Jump Poly at level 32 on 1 ranks, eaa2f942, WSL J1.
Apply the Section 53 tests and the latest prediction for this arm.

STOPPED by scope change at 01:21 CET. The serial case
was interrupted and the two scheduled checks after it
never launched. No result from any of those three.
The supervisor requested cubic cells and the repository's
blastAMR only. This supersedes the earlier requests for
other mesh families. Retire the optional face jump from
the active library and leave its work at eaa2f942 for
reproducibility. Do not select or develop it further.
Return to the material projection tested on cubes.

## 54. Transfer of the material fields on cubic cells

Before rebuilding the cube implementation. Expect sources
and case defaults identical to ba18d986, the projection
constructor available and no active face jump registration.
Abort on a source mismatch. Use blastAMRgraded with
interfaceStencil, quadraticFit and the adaptation interval
of the repository's amrDeformationGuard5B16B32. Retain
the velocity, wall and indicator settings of the matched
uniform thin-liquid studies. Start with a transfer test
in the prototype. Read slls-amr-0026, 0027, 0035 and 0036.
A coarse band alone cannot explain the uniform error.
It can add a separate error by transferring ψ and its
auxiliary fields with different orders.

MEASURED. Root build of 78929523, same solver sources
as ba18d986, one projection symbol and no jump symbol.
Reading the current method and travelAmrDeformationB16B32
shows a closer control than the older Guard5 study.
Use its interfaceStencilAndWallsTravel, adaptation every
step, five guard layers, two levels and balancing. This
retains the current defaults and the actual reconstruction
of the uniform control. No dynamic case has run yet.

Before astra_transfer.py on one WSL thread. Uniformly
split cubic parents of side 1/N into eight at N = 16,
32 and 64. Use a constant displacement, then a unit
simple shear. Both leave ψ quadratic. Give ψ the exact
quadraticFit transfer and compare the other fields
copied from the parent against their first-order Taylor
increments, exact here. At a fixed oblique foot, the
tensor operator must give direct RMS below 10⁻¹².
The copied G₀ should err as h but produce no covariance
error in translation. In shear expect a nonzero spurious
pair correction of order two for copy and RMS below
10⁻¹² for Taylor. Reject this mechanism if copy gives
round-off in shear or measured order outside 1.8–2.2.
This describes one transfer event inside a fine patch.
The adaptive run decides whether this error matters.

MEASURED. One WSL thread on the 78929523 tree plus
astra_transfer.py. Translation is exact through the
three grids. Copying G₀ gives component RMS 0.10417,
0.05208, 0.02604. With simple shear the pair error is
6.5704 × 10⁻⁴, 1.6426 × 10⁻⁴, 4.1065 × 10⁻⁵, order
2.00 in each interval. This flips 6, 12 and 17 center
signs. Transferring the affine increments leaves none
and the RMS below 6 × 10⁻¹⁶. Test the actual registered
fields in blastAMR before extending any transfer model.

Before building the dependency. The default v2606 blastAMR
library is absent on WSL. Use a private export of the
installed source at e0c8e00 under ignored studies in
this clone. Confine all library and utility output to that
export. Require amrDynamicFvMesh, amrDynamicMesh, amrIndicators
and amrLoadPolicies for the active version with no missing
dynamic dependency. Six build threads.

MEASURED. All four requested libraries built with v2606
from e0c8e00. No missing dynamic dependencies.

Before the first blastAMR translation on WSL with four
ranks at base 8, finest 32, binary 78929523 and the new
astraAmr configs. The travel band and two refinement levels
should preserve the quadratic to round-off. Check the
Plain arm before the projection. Require completion,
32 or finer-equivalent spacing 1/32 in the liquid band,
bounded α, G/L both zero and final shape below 10⁻¹⁰.
If this fails, inspect the control before attributing any
error to the new scalar. Corrected Laplacians and snGrad,
one non-orthogonal corrector throughout. Read the actual
mesh centers and volumes at each scheduled output. For
all dynamic comparisons require the same step count and
physical times or report the mismatch separately.

VOID M1. foam_log_state reported a fatal setup error at
step zero, unknown adaptiveFvMesh. My launcher passed
an undefined library path. The case is archived as
_VOID_missingLibraryPath_20270102. The optional diagnostic
in foam_log_state prints the first failure block on request
with the same classification and exit status.

Before Plain translation M2, base 8, four ranks. Correct
the launch environment and require the blastAMR library
to exist before Snakemake. ldd -r found no missing symbols.
Use the same criteria as M1.

MEASURED. Plain M2 fails with a floating point exception
before the first step. The initial error call precedes
the first mesh adaptation. The translating sphere at
the end has center (2.1,0.5,0.5), radius 0.15. The last
base-cell layer at N = 8 has x = 1.9375, at least
0.1625 from the center. Before interpreting the failure,
expect no liquid center and a zero indicator integral in
the end reference at base 8. Check the stored end reference
and the corresponding finished base-32 and base-64 controls.
A nonzero end volume at 8 refutes this explanation.
Also check the physical patch names and the initial sphere.

VOID M2. Six patches matched. Eight initial centers,
none at the end on the base mesh. alphaEnd is uniform
zero, versus nonzero on the 32 and 64 static controls.
A relative error is undefined at start. Keep the same
two-level mesh and speed. Use the existing characteristic
reference at the report times instead, as in deformation.
The rigid velocity is constant so the exact foot is x − Ut.
The time-zero comparison is now the sphere at t = 0.
This alters the report, not any transport parameter.

Before Plain M3 at the same size, require 0/0 and fine
band cells as before. Compare the final reference directly
against x − UT. Use shape against the remaining volume
and also measure against the initial sphere. The prediction
is still relative shape below 10⁻¹⁰. On all ranks use the
same diagnostics at writes only.

MEASURED. Plain M3 on four ranks, 215 steps, two
initially empty domains. Final 56016 cells, 54784 finest,
36 exact centers and G/L 0/0. All centers in the band
are finest. Relative shape 7.9280 × 10⁻¹³ and signed
−5.3914 × 10⁻¹⁴ V₀, α bound error zero. Pass.

Before Projection at the same translation settings on
four ranks. Require the previous checks and 215 steps.
Expect the copied fixed gradient to differ from the
exact affine gradient, but the covariance to vanish for
the uniform displacement. Measure G₀ RMS across all cells.
Reject if relative shape exceeds 10⁻¹⁰, cap activity
occurs or wrong signs appear.

MEASURED. Four ranks, 215 steps, same cell counts and
two empty ranks initially. Projection G/L 0/0, shape
relative to remaining liquid 7.6592 × 10⁻¹³. Final
G₀ RMS 0.027621, last counters all zero. Translation
cannot detect the loss of affine gradient information.

Before the first adaptive deformation matrix at base 8,
finest 32. Use the same binary as M3 with four ranks.
Compare Plain, Tensor alone and Projection. Require
all arms to reach T and report both writes. At T/2
expect Projection below 0.6 times the plain generated
volume with no increase of the lost volume, smaller
signed and shape errors. At T require both sign volumes
no larger than Plain. Count sign errors by number and
volume in finest cells, since adaptive counts alone
can mislead. Reject any cap. Record the time and step
matches separately. Also test translation M3, serial and
eight ranks, same size and criteria as on four, requiring
equal steps, G/L and shape within 10⁻¹³ for the three
decompositions. These five cases run one at a time.

Before Plain Deformation at finest 32 on 4 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 542 steps.
At t = 1.49674085388, 32768 cells, fine 32768. G/L 1069/190, finest volumes 1069.000/190.000.
Shape 1.734396, signed +1.365813 in V₀, shape/reference 3.499532, G₀ RMS 0.
At t = 3.0, 32768 cells, fine 32768. G/L 97/112, finest volumes 97.000/112.000.
Shape 0.3639326, signed -0.08089635 in V₀, shape/reference 0.3789331, G₀ RMS 0.

Before Tensor Deformation at finest 32 on 4 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 542 steps.
At t = 1.49674085388, 32768 cells, fine 32768. G/L 706/114, finest volumes 706.000/114.000.
Shape 0.865951, signed +0.7022572 in V₀, shape/reference 1.74725, G₀ RMS 0.
At t = 3.0, 32768 cells, fine 32768. G/L 67/163, finest volumes 67.000/163.000.
Shape 0.4030303, signed -0.2464797 in V₀, shape/reference 0.4196424, G₀ RMS 0.

Before Projection Deformation at finest 32 on 4 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 542 steps.
At t = 1.49674085388, 32768 cells, fine 32768. G/L 527/124, finest volumes 527.000/124.000.
Shape 0.5844944, signed +0.3837178 in V₀, shape/reference 1.179348, G₀ RMS 3.962e-12.
At t = 3.0, 32768 cells, fine 32768. G/L 33/72, finest volumes 33.000/72.000.
Shape 0.175713, signed -0.07696887 in V₀, shape/reference 0.1829555, G₀ RMS 3.962e-12.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before Projection Translation at finest 32 on 8 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 215 steps.
At t = 1.6, 56016 cells, fine 54784. G/L 0/0, finest volumes 0.000/0.000.
Shape 5.250277e-14, signed -5.251075e-14 in V₀, shape/reference 7.720363e-13, G₀ RMS 0.027621.
Last scheduled projection counters 1.6,0,0,0.

Before Projection Translation at finest 32 on 1 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 215 steps.
At t = 1.6, 56016 cells, fine 54784. G/L 0/0, finest volumes 0.000/0.000.
Shape 5.357314e-14, signed -5.356142e-14 in V₀, shape/reference 7.877757e-13, G₀ RMS 0.027621.
Last scheduled projection counters 1.6,0,0,0.

MEASURED. The 32³ adaptive deformation has every cell
at the finest level at both writes. It reproduces
the uniform G/L, 1069/190 to 527/124 and 97/112 to
33/72. Tensor without the projection misses the return
loss threshold. Serial, four and eight ranks in translation
agree with 215 steps, no false signs and shape/reference
between 7.66 and 7.88 × 10⁻¹³. At 01:30 CET both cluster
partitions still reported down.

Before base 16 deformation, finest 64, eight ranks,
a0687309 drivers and binary 78929523. Use M3 with
Plain then Projection. This is the first opportunity
for a coarse region at maximum deformation. Expect
the sign-change stencil at the sheet to remain fine.
Require projected G in finest-cell volumes below half
of Plain at T/2, L no larger, smaller signed and shape
errors and both sign volumes at T no larger. In addition
report the G/L counts, step and time matches, gradient
errors, coarse band cells, G₀ RMS and actual cell counts.
Check the trend from the base-8 mesh using physical
volumes. If the adaptive time sequences differ, report
the exact sign measures separately and reserve a matched
check on common physical times. Use Tensor alone as
the third control and require the projection to improve
its shape at both writes. No safety caps. Use the same
two levels and travel band as in translation, corrected
schemes and one non-orthogonal corrector.

Before Plain Deformation at finest 64 on 8 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. Plain M3 reached 1046 steps. At 1.49759219944
the mesh has 250433 cells, 248760 finest. G/L 3708/804,
all on finest cells. V/V₀ 1.472424, signed +0.727813 V₀,
shape 0.976504 V₀, band entirely fine. At T the CSV
reports shape/reference 0.155390 and signed/reference
−0.037638. The forced write at t = 3 contains only ψ
and α. No C or V. The first read stopped there.

Before verifying the geometry. The scheduled write
2.9996865 is one short step before T. Check the size
of every local ψ and the RMS change over the last step.
Require the integrated α with those volumes to agree
with the final CSV volume inferred from reference and
signed error to 10⁻⁹ V₀, and RMS change below 0.005.
Reject use of those coordinates upon any failure.
Keep the actual T fields distinct from the penultimate
scheduled output. Inspect the mesh update law.

MEASURED. Plain local sizes agree on all eight ranks.
Local ψ changes have RMS 0.000145 to 0.000299. The
integrated α differs from the CSV by 3.64 × 10⁻¹² V₀.
For the forced end write only, infer unchanged indexing
on this evidence. Mark the coordinates by their actual
time. Report G₀ only at its scheduled time. Repeat these
checks automatically when final geometry is absent.

## 55. Transport a spatial derivative through a quadratic spline

Before the symbol test. Read slls-adv-0001, slls-adv-0048,
Nave, Rosales and Seibold, Section 5.4 and Theorem 6
(https://arxiv.org/pdf/0905.3409#page=14). Their proof
covers a constant velocity in one dimension. The present
question is whether a piecewise quadratic can use the
same endpoint information on the cubic stencil. Store
h∇ψ. Match the two values and slopes by a C¹ spline with
a knot halfway along an edge. On the first half, for
positive displacement s in cell units, the value is

    ψ₀ + sg₀ + s²[2(ψ₁−ψ₀) − (3g₀+g₁)/2].

As controls take a single quadratic with second derivative
g₁−g₀ (mean) and the standard cubic Hermite. In higher
dimensions sum directional defects to a tensor linear or
quadratic baseline. Differentiate the resulting interpolant.
This is a candidate for reducing the number of fields and
the phase error of the direct estimate. No altered foot,
stencil radius or initial level set. Cube prototype only.

Use 40000 seeded waves per dimension up to a total
Courant number 0.3. Reject for any sampled spectral radius
above 1 + 10⁻¹⁰ or Frobenius norm of the 256-step product
above 10. Expect mean to fail on large wave numbers,
spline and cubic to pass in 1D and spline with quadratic
transverse interpolation to pass in 3D. A pass only
supports a kinematic test. One thread on WSL with the
a0687309 tree plus astra_jet_symbol.py.

MEASURED. Spline passes in dimensions 1 to 3 with
sampled 256-step norms at most 2.28. Cubic also passes
(up to 2.67). Mean reaches norms of 97 in 1D and
209 in 3D. Eight sampled 3D waves grow for mean with
transverse quadratics. Reject mean in all dimensions.

Before finishing the read for Section 54 at 64 finest.
Apply the checked final geometry inference, require
G/L near 298/380 to within 25% at T. The initial result
at 1.49759219944 must be unchanged. For the other arms
require all the same tests as before the plain run.

MEASURED. Plain repeats the first row. Final 286/408,
shape 0.153862, signed −0.037268 in V₀. Continue with
the two pre-registered other arms of Section 54.

Before Projection Deformation at finest 64 on 8 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 1046 steps.
At t = 1.49759219944, 246065 cells, fine 243768. G/L 1688/630, finest volumes 1688.000/630.000.
Shape 0.3729005, signed +0.2443787 in V₀, shape/reference 0.5007992, G₀ RMS 0.048749.
At t = 3.0, 205409 cells, fine 197304. G/L 164/289, finest volumes 164.000/289.000.
Shape 0.09545314, signed -0.03216718 in V₀, shape/reference 0.0964013, G₀ RMS 0.030615.
Last scheduled projection counters 2.9996865,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before Tensor Deformation at finest 64 on 8 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

MEASURED. 1046 steps.
At t = 1.49759219944, 246114 cells, fine 243824. G/L 2033/578, finest volumes 2033.000/578.000.
Shape 0.4859012, signed +0.3776895 in V₀, shape/reference 0.6525572, G₀ RMS 0.
At t = 3.0, 206851 cells, fine 198952. G/L 299/666, finest volumes 299.000/666.000.
Shape 0.2126335, signed -0.102029 in V₀, shape/reference 0.2147456, G₀ RMS 0.

MEASURED. Four bands of evidence need separation.
The two M3 eight-rank deformation arms have equal step
counts and write times. Projection passes the tests
against Plain. At the midpoint it loses 52 more centers
than Tensor but generates 345 fewer. At T it lowers
both Tensor errors. Shape improves at both writes.
G₀ is no longer exact, RMS 0.04875 at maximum stretch.
Last projection counts apply through t = 2.9996865.
The reported 78929523 timings are 787 s Plain and
1436 s Projection on eight ranks. Both cluster queues
were still down at 02:10 CET.

Before repeating Projection on four ranks at base 16,
finest 64. Use a0687309 drivers with the end-geometry
checks above, WSL. Require the same 1046 steps, times,
G/L and shape and signed error within 10⁻¹⁰ of eight
ranks at both writes. Reject otherwise and separate
changes of refinement from changes of interpolation.
Require no missing, reduced or capped counts through
the last scheduled output.

Before Projection Deformation at finest 64 on 4 ranks, M3.
Use Section 54 and the last stated limits with the 78929523 binary.

Before the independent forward quadrature of the six
adaptive deformation fields. Use astra_amr_volume.py
with 96 and 192 per diameter, the actual writes of
Section 48. Require full single coverage of the fine
grid by adaptive cubes, identical histogram sums and
agreement of the inferred final α volumes as above.
The 32³ adaptive results should reproduce the uniform
excess and missing fractions to 10⁻⁵. At 64³ require
smaller excess and missing relative to Plain at both
writes and drops exceeding the change with quadrature.
Compare with Tensor separately. One WSL core.

Before the first trajectory of Section 55. On cubes use
the same traced feet, initial quadratic, steps and exterior
values as astra.cpp. On a wall cell differentiate the
parent tensor interpolant. In interior cells differentiate
the two-piece parabolas including cross terms. Apply the
chain rule with the centered difference of the actual
foot displacements. Test exactness for a mixed quadratic
in several directions before each arm, requiring RMS
below 10⁻¹². The initial gradient is exact in this
diagnostic. Compare with the direct tensor and cubic
Hermite controls. Require 708/110 and 67/163 at 32³
for the tensor code and the physical histogram of the
exact T/2. Reject a mismatch. Two WSL threads.

At 32³ expect the spline to reduce generation and
improve on the tensor return. Reject any increase above
the Plain losses 190/112, excess or missing, or more
than 1063/97 generated. Compare separately with the
projection of Section 48. Advance only passing quadratic
variants to 64³ for the same checks and fewer than
1867 generated at midpoint. The cubic is diagnostic.

MEASURED. Tensor reproduces the four counts,
RMS polynomial defect 2.84 × 10⁻¹⁶. Proceed with
spline and cubic, then both with transverse linear
interpolation as a control for the cross terms.
Expect smaller return loss with the transverse
quadratic. Use the Section 55 rejection limits.

MEASURED. Reject all four 32³ scalar jets on return
loss. Polynomial RMS below 3.2 × 10⁻¹⁶. The quadratic
spline reduces generation at maximum stretch, but it
loses over twice as many centers at return as Plain.
Quadratic transverse factors reduce return loss as
predicted. Fractions below use forward material points.

| Edge and transverse factors | Half G/L | Half E/M | Return G/L | Return E/M |
|---|---|---|---|---|
| Spline quadratic | 163/130 | .11264/.58137 | 84/271 | .12060/.61993 |
| Cubic quadratic | 114/126 | .05857/.58318 | 107/233 | .15052/.56056 |
| Spline linear | 168/182 | .11967/.67577 | 72/329 | .11243/.74767 |
| Cubic linear | 103/158 | .07570/.66427 | 82/307 | .13566/.69344 |

The cubic here is an edge correction. The mixed terms
and exterior updates differ from the method of Nave et al.


MEASURED for Section 54. Forward quadrature at 32 finest
reproduces the uniform fractions within 10⁻⁵. At 64 finest
the new 192 rule with 3706160 samples gives the following
fractions of the sphere. The largest quadrature change is
0.00533, below the smallest decrease of 0.01713 relative
to Plain. All fine bins belong to exactly one cube.

| Estimate | T/2 excess | T/2 missing | T excess | T missing |
|---|---|---|---|---|
| Plain | .74856 | .27613 | .05181 | .09892 |
| Tensor | .36170 | .23940 | .05021 | .16208 |
| Projection | .24799 | .25900 | .02700 | .06900 |

## 56. Change the length scale of the projection

Before reading the saved tensor estimates and the new
spline and tensor fields on 32³. Section 44 uses a unit
cost on ψ. Rescaling ψ changes it. In the least-squares
projection replace the scalar displacement by the normal
length δψ/|G| at the initial material point. This changes
the map weight to |G|²/(|G|² + |∇M|²), exactly invariant
to rescaling. Compare also the present normal lengths
for the direct field and the symmetric estimate. Where
both gradients vanish use the symmetric estimate. This
acts only on the two estimates at the current cell.
Read slls-adv-0048 and eulerian-ls-src-0012.

Expect identical results for an eightfold scaling, mean
defect below 10⁻¹², except for the original control.
Expect the reference gradient to decrease physical
loss in the sheet relative to Section 44. Reject on
the Section 55 counts or physical losses against Plain
and if the total absolute volume error fails to decrease
at either time against scalarFit. Use the same graph
readouts to test whether spline and direct estimates
can help each other. No initial G in that test, so
reference there is simply the pair. One thread.

MEASURED. Rescaling defect zero for the three new rules.
Reference on material labels gives 452/120 and 33/110,
but missing volume increases from 0.49237 to 0.50009
and from 0.15051 to 0.23345. Present and pullback
miss 0.58093 and 0.56558 halfway through. Reject.
The scalar spline with tensor returns with at least
189 lost among the four comparisons. Reject.

## 57. Apply the spatial jet to the labels

Before 32³. The composition Q(A) has a second source of
smoothing through the curvature of Q. A spatial jet
carried by each smooth label A can reduce the phase
error of that estimate. Test it separately from the
direct Q. The departure, derivative update and quadratic
spline are exactly Section 55. Retain the tensor direct
field, evaluate the analytic composition as in Section 43
only in this diagnostic. Use the same graph rules from
Section 44. Expect the tensor check on the three labels
to reproduce the scalarFit control. Predict a smaller
midpoint loss and smaller total error at both writes
using spline for the labels. Reject any failure against
Plain by the previous tests. To justify the additional
data require smaller total error at both times and no
increase in missing volume relative to scalarFit. WSL
three threads, same RMS polynomial limit 10⁻¹².

MEASURED. Tensor label check gives scalarFit 526/120
and 33/72, same E/M to six decimals. Proceed with
the registered spline variant. The scalar output of
each individual label counts negative coordinates,
which do not classify phase. Use only its RMS.

MEASURED. The spline map alone cuts 202/163 to 108/69
at T/2. It also worsens return from 51/33 to 78/107.
Projection gives 529/106, 49/121, E/M 0.42124/0.50063
and 0.06879/0.29081. Reject. RMS in the second and
third coordinates drops by more than half in the stretch
and doubles at return. This is a different balance of
errors than the tensor labels.

## 58. Is the gradient error reversible?

Before the symbol. Section 36 eliminated the return loss
on the labels and increased midpoint errors. The spline
now has much lower phase error, so examine the same
backward and forward correction on the value and gradient.
Read slls-adv-0056. In the symbol the reversed shift is
the conjugate with each derivative component reflected.
Check the full product F(1.5 I − 0.5 B F) by Section 55,
one thread. Expect the spline to pass in one dimension
and growth from cross terms to limit it in 3D. Reject
any failed arm before transport.

MEASURED. With transverse quadratic factors spline passes
in all three dimensions, 256-step norms 2.84, 5.17,
5.67. Cubic also passes. Reject linear transverse factors,
with growth norm 11.9 in two dimensions.

Before testing the spline correction on 32³. TensorTrip
on the labels must reproduce Section 36, 224/213 and
3/0 after analytic composition. Then run splineTrip on
the scalar, followed by the same step on the labels.
For the scalar require lower or equal counts and both
volume errors relative to Plain at both writes. Expect
reduced loss at T relative to uncorrected spline on the
labels and fewer than 100 missed at T/2. Test scalarFit
against Section 57 including the missing volume checks.
Require no change to wall data in the backward correction.
Three WSL threads.

MEASURED. TensorTrip reproduces both label controls to
the center. Apply the registered spline comparisons.

MEASURED. Correcting the spline gives 206/71 and
46/231 on ψ directly, still unacceptable return loss.
The map alone gives 109/65 then 76/67, so both label
predictions hold. With scalarFit it gives 542/110
and 51/90 with missing 0.50285 and 0.20087. Reject
relative to the cheaper tensor projection. Do not
advance the spline.

## 59. Which part of the fitted paraboloid matters?

Before read-out at 32³. Keep B and M exactly as in
projectFlux. Read slls-curv-0014, 0072 and 0086. The
graph used so far ignores curvature even though the
point fit supplies a Hessian. Two alternatives are
available without an extra field or change in stencil.

* Cell uses the mean square gradient over the actual
  cube. It adds h² tr(HᵀH)/12 to the squared gradient.
* Quad minimizes |d|² + (B − Q(x+d))² over displacement
  d with Q the fitted paraboloid. If λ = B − Q(x+d)
  then (I − λH)d = λg. Find the scalar root on the
  interval from zero on which I − λH is positive
  semidefinite. At a singular endpoint the remaining
  length can be in the null direction. Read out B − λ.

Check mixed quadratic derivatives, the plane, stationary
point and agreement of point with the saved projection
to 10⁻¹² mean error. Expect cell to decrease lost at
the expense of generated, and quad to reduce total
physical error. Require a smaller total at both times,
no more missing than point, and the earlier limits
against Plain. Reject either rule on any failure. WSL
one thread and the m = 384 quadrature at exact T/2.

MEASURED. All four unit tests pass. Cell at maximum
stretch gives 571/114, E/M 0.46190/0.47256, compared
with point 526/120 and 0.37291/0.49230. Quad gives
500/118 but 0.35917/0.53894. At return point gives
33/72, cell 33/75 and quad 33/114. Reject both.

## 60. Excess even when all center signs are correct

Before comparing the indicator with the transported
material bins. Use the same frozen arrays already
available, Plain and projectFlux on 32³ to 128³. Compare
the traced ψ at each exact center with the same indicator
and the 384-per-diameter forward quadrature. This gives
the error of this read-out for that field, not a lower
bound over arbitrary fields with the right sign. Partition
excess and missing volumes between cells with correct and
wrong signs. Count separately excess in bins with no
forward samples. Empty bins can include thin slivers.
Check their sensitivity at 192 per diameter.

Expect traced ψ to miss more than 0.20 of the sphere at
64³ and T/2. Reject a strictly positive excess if its
magnitude does not exceed the difference between the
quadratures. Expect wrong-sign cells to contribute the
majority of Plain excess at 64³ but less than half of
Projection missing. Reject on the respective opposite
inequalities. Use one WSL core.

MEASURED for Section 60. At 64³ the exact center field
gives V/V₀ 0.74461, excess 0.00329, missing 0.25868.
The excess changes by 0.00116 under refinement. At
32³ and 128³ the corresponding excesses are 0.00391
and 0.00878. The last is smaller than the difference
between rules, so its sign is unresolved by this test.
At 64³ the wrong centers account for 0.60381 of
0.75716 excess with Plain and 0.09152 of 0.24773
missing with projection. Both predictions hold.
Projection puts 0.07763 in empty bins, down from
0.40112. These two estimates were 0.08384 and 0.41384
on the coarser quadrature. Correcting all sign errors
alone would still leave phase-indicator error.

## 61. Tensor of material moments

Before reading 32³. Section 44 uses only the trace
of the signed covariance S between A and G, divided
by two. Read slls-adv-0055 and eulerian-ls-ext-0015.
Using J = ∂A/∂x, fit a material displacement to a
spatial displacement in the two length metrics.
The matrix F = JJᵀ (I+JJᵀ)⁻¹ keeps the directions
with large stretch in the direct estimate and the
others in the map. Test M + S:F. For a rigid rotation
F is I/2 and the rule is the symmetric pair. Compare
the normal part of S, tangential part and the scalar
weight n·F n in the initial normal n. Fit J with the
same anchored point gradient. For this diagnostic use
the initial sphere relation G = (A−c)/R and transport
the six independent products of the labels. On cubes
the same physical quantity follows from the covariance
of A and the advected G. No preferred coordinate axes.

Require mean trace defect below 10⁻¹² and the same
scalarFit control. Predict a smaller physical loss
in the strongly stretched part and improved return.
Reject on any Section 57 limit, especially greater
missing or total error than scalarFit. Three threads
on WSL, 8e5ddb2b plus astra_moment.py and the label
products in astra_jet.cpp.

MEASURED. Trace defect below 2.4 × 10⁻¹⁴. Tensor
509/150 at half and 35/90 at T, missing 0.57992 and
0.19048. Normal and unitNormal miss still more.
Tangent gives 367/95, 52/117, missing 0.49873 and
0.21885. Reject all. Tangent alone improves both
midpoint counts over scalarFit.

Before reusing these same fields, distinguish separation
of normal moments from the displacement metric. Apply
the graph to the tangent block only, using the map for
the normal variance. Conversely constrain only normal
variance, retaining the direct tangential term. Use
F or the scalarFit weight, no new gain. Expect smaller
generation for the first choice, lower missing for the
second. Require all Section 61 limits. One thread.

MEASURED. Tangent with the scalar weight gives 315/105,
35/48. Total physical errors 0.66817 and 0.14373
improve but midpoint missing is 0.53229. Normal with F
gives 511/102, 45/144 with return missing 0.29593.
Reject both as well as tangent with F and normal with
the scalar, which worsen the same respective measures.

Before a test of direction-averaged sensitivity. The
two tangent directions are equivalent in the initial
sphere. Use the mean squared stretch in each subspace
for its metric (radial) or project F onto the two
subspaces (separate). For the normal use n·F n with
scalarFit tangent (linearNormal), and for the tangent
use mean squared tangential stretch with scalarFit
normal (linearTangent). Compare retaining only that
weighted tangential correction (curvature). This tests
whether averaged tangential stretch recovers liquid
while keeping the smaller tangent count. Expect stronger
midpoint preservation for radial than separate. Require
all Section 61 limits. One thread on the saved fields.

MEASURED. Radial improves on separate for midpoint
missing, 0.47762 versus 0.54781. Both worsen the return.
LinearNormal gives 481/110 then 33/88 and worsens
missing by 0.00120 and 0.02238. LinearTangent gives
546/112 then 35/79 with increased total error at both
writes. Curvature 339/95 then 40/62, but missing 0.51564
at midpoint exceeds Plain. Reject these variants.

## 62. Intermediate cubic resolution during the cluster outage

Before a separate 48³ prototype. The 128³ solver ladder
is blocked by the cluster outage. The local memory limit
does not allow the full 128³ solver field set. Add an
independent intermediate point between 32 and 64 to
measure sensitivity to resolution. This cannot replace
the requested 128³ solver result. The spacings give
ratios 1.5 and 1.3333. Use h = 1/48 on static cubes
and as the finest level on base 12 in blastAMR.
The former tests the projection. The latter tests how
the fraction of coarse mesh changes under refinement.

Prototype first with three WSL threads. Use the same
source as Section 48, 8e5ddb2b. Expect projection to
reduce generation and loss relative to plain at both
times and to give decreasing volume of each error on
the 32–48–64 deformation ladder. Require unit defect
below 10⁻¹², translation RMS below 10⁻¹⁰ and shear
shape within twice Plain for each write. Use the same
quadrature at both endpoints as the earlier scripts.

Before prototype translate projectFlux at 48, use Section 62 limits.

MEASURED. 48 projectFlux steps=48 mean=1.6302244e-14 rms=1.9352137e-14

Before prototype deformation plain at 48, use Section 62 limits.

MEASURED. 48 deformation plain half steps/half=379 unit=0 SPUR=2406 LOST=466 exact=1437 bandSum=143.2136524726
MEASURED. 48 deformation plain end steps/half=379 unit=0 SPUR=184 LOST=228 exact=1556 bandSum=16.447881928804

Before prototype deformation projectFlux at 48, use Section 62 limits.

MEASURED. 48 deformation projectFlux half steps/half=379 unit=1.1e-16 SPUR=1207 LOST=282 exact=1437 bandSum=65.032995876254
MEASURED. 48 deformation projectFlux end steps/half=379 unit=1.1e-16 SPUR=76 LOST=136 exact=1556 bandSum=10.079933689418

Before prototype shear plain at 48, use Section 62 limits.

MEASURED. 48 shear plain half steps/half=249 unit=0 SPUR=330 LOST=114 exact=1551 bandSum=16.774036057713
MEASURED. 48 shear plain end steps/half=249 unit=0 SPUR=12 LOST=18 exact=1572 bandSum=0.77962082543166

Before prototype shear projectFlux at 48, use Section 62 limits.

MEASURED. 48 shear projectFlux half steps/half=249 unit=1.1e-16 SPUR=170 LOST=24 exact=1551 bandSum=7.8621686523706
MEASURED. 48 shear projectFlux end steps/half=249 unit=1.1e-16 SPUR=6 LOST=9 exact=1572 bandSum=0.4567381309578

Before the indicator check. At 48 the midpoint fraction
1207/2406 is 50.17%, slightly above one half. The strict
half limit applies to 64. Require the projected shear
shape below twice Plain in both writes, and both errors
in the traced volume fraction to fall in deformation.
Use the seven-sample plane with the same exterior
convention in both arms. One thread.

MEASURED for Section 62. At 48 the seven-sample
deformation shape is 1.32628 to 0.47533, 0.21475
to 0.12161. Both signed parts decrease. Shear
0.25910 to 0.11660 and 0.01169 to 0.00626. All
unit limits pass. Projected sign volumes fall in
each interval.

## 63. What could any local interpolation between B and M achieve?

Before the 32³ to 128³ diagnostic. Both members of
the pair can already have a wrong sign. Partition the
errors of the reported projection by whether the two
signs agreed. Where the signs agree, no convex weight
can repair the sign. Where they disagree, identify
which estimate is correct by the exact traced field
only for the diagnostic. Expect most residual generated
centers at 64³ to be disagreements with B negative
and most losses to be common to B and M. Reject the
first finding if fewer than half of projected generated
centers meet both conditions, the second if fewer than
half the lost centers have common errors. Use the
existing 8e5ddb2b projectFlux fields on one WSL core.

MEASURED. Both predictions hold. At 64³ the projection
inherits 1255 false signs from B where M is correct and
8 from M where B is correct. Of 558 losses, 326 occur
in both fields. The counts common to both put a limit
on any correction between them. Endpoint and midpoint
differ substantially.

| N | Write | Generated in both | Generated in projection | Lost in both | Lost in projection |
|---|---|---|---|---|---|
| 32 | half | 160 | 526 | 58 | 120 |
| 64 | half | 386 | 1649 | 326 | 558 |
| 128 | half | 444 | 3920 | 1359 | 2201 |
| 32 | end | 15 | 33 | 18 | 72 |
| 64 | end | 41 | 137 | 65 | 253 |
| 128 | end | 210 | 522 | 317 | 856 |

## 64. Is the uncertainty shared by the two fields?

Before tests on 32³. If both estimates have the same
foot error, a position perturbation acts on both. The
least-squares scalar correction is then (M−B) divided
by 1+|∇(M−B)|². With independent errors the gradient
contribution is |∇M|²+|∇B|². Each keeps the stencil,
and the first has the same cost as Section 48. A third
comparison uses displacement rather than position in
the sensitivity, subtracting G from JᵀG. For diagnosis
also read the determinant error of the incompressible
map and the mean squared gradient of D. The last three
use the saved labelTensor diagnostic and so ignore the
change in wall treatment in Section 47.

I expect a greater weight on M near return to reduce
both errors there in the shared case. At extension I
expect fewer false centers than point. Require smaller
total physical error at both times and no increased
physical loss against Plain. Also require no increase
of either sign count against Plain. Compare with
Section 48 separately, including any extra losses.
Use one WSL core with the 384-per-diameter quadrature.

MEASURED. Shared 466/114 and 23/123 lowers generation
but misses 0.52567 and 0.27478. Reject. Independent
returns 45/120 and missing 0.24441. Displacement
and determinant miss 0.51974 and 0.64251 halfway.
Only rmsD passes against Plain with 639/114 then
41/59, missing 0.47303 and 0.13131. It generates
113 more centers at maximum stretch than point.

Before rmsD at 64³ require fewer than 1867 generated,
no increase in missing volume or counts relative to
Plain and lower absolute total at both writes. Expect
lower missing than point with increased generation.
The other rows are diagnostic only.

MEASURED. Reject rmsD at 64³ for 1920/544 at
midpoint and 97/295 at return. Displacement at this
size gives 1696/516 and 98/184, but failed at 32³.
The scalar fit of M differs from JᵀG in the nonlinear
region. Test the same metric using ∇M−G directly, and
its rigid-rotation invariant magnitude difference.
Either uses the already fitted gradient and the carried
G in the solver. Expect fewer false signs than the
previous displacement arm at 32³. Require all Section
64 controls before refinement. Same archives.

MEASURED. ScalarDisplacement passes at 32³ with
550/112 and 39/49, physical missing 0.48478 and
0.10786. Magnitude fails at maximum stretch, missing
0.56065. Before 64³ require the rmsD tests on
scalarDisplacement. Expect smaller midpoint G than
1696, falling loss and better return than point.

MEASURED. At 64³ the midpoint prediction fails,
1783/542, E/M 0.26727/0.24412. Counts meet the
thresholds. At return 101/195, E/M 0.01953/0.05627.
This exchanges increased generation at maximum stretch
for smaller losses and improved return. It is not a
replacement for the point projection so far.

Before changing the actual step in the prototype only.
Use the transported passive G, already available, in
the single change ∇M−G. Check the polynomial defect
and translation at 32³ as before. Require reproduction
of both deformation count pairs from Section 64 and
shear shape no larger than twice Plain. Reject if
shear fails. If passed proceed to 64³ with the same
requirements. Use three WSL threads.

MEASURED. Translation RMS 1.31 × 10⁻¹⁴. Both
deformation counts repeat. Shear 127/12 then 2/6,
shape 0.26198 and 0.01331, below twice the plain
solver measures. Proceed to 64 as registered. Require
shear shape below 0.29288 and 0.010948.

MEASURED. At 64³ displacement gradient gives
translation RMS 2.53 × 10⁻¹⁴. Deformation 1783/542
then 101/195 as predicted. Shear 251/36 then 2/2,
shape 0.067735 and 0.001755. It improves return and
slightly reduces loss versus the point projection but
generates 134 more false liquid centers at maximum
stretch. Keep the point projection as primary.

## 65. Paired cubic solver ladder

Before reading the paired CSV files. Put indicators in
units of the initial analytical sphere volume to avoid
changing denominators between meshes. Keep the error
relative to the remaining volume for translation.
Match time within 10⁻⁹ and match step count for each
pair. Expect lower volume of each sign error for
deformation and lower shear shape on 32 and 64.
Reject if changing units alters those conclusions.
Check projection on four ranks minus eight where
available. Require identical sign counts and shape
and signed differences below 10⁻¹⁰ in magnitude.
Use 9f71a521 plus astra_ladder.py, WSL one thread.

MEASURED. The preview gives the same conclusions. At 64³
uniform, signed midpoint 0.74751 to 0.24909 in physical
sphere units. Shear shape 0.14500 to 0.06621. All uniform
rank differences in G and L vanish. Differences of shape
and signed below 2 × 10⁻¹⁵. Adaptive translation differences
at 32 below 5 × 10⁻¹⁶.

## 66. Relative uncertainty from the two point fits

Before 32³. The projected estimate still takes 1255
wrong signs from B at 64³. Strong stretch can be smooth
in M but give oscillations in B. Treat a poor quadratic
fit to B as evidence against that estimate. Unlike
slls-amr-0032, use the residual only to compare the
two estimates at one cell, without changing resolution.
Test weights in B + (M−B)/(1+w). For w use the ratio
of local energy in M to that in B, or this ratio
times |∇M|². The energies are variation about the center,
remainder after the linear part, residual after the full
quadratic and squared slope. Also normalize each remainder
by the variation before using the graph. Use the existing
weighted point fit, fallback to ratio one for a zero
denominator. All rules are invariant under rotation of
the physical coordinates on the same stencil. No field
averaging. Check the gradient against Section 44.
Require lower G, no more L, and no greater missing and
total error at both writes than point projection. Predict
that the relative quadratic residual gives the lowest
midpoint G among graph variants. One WSL core, 9f71a521
plus astra_smooth.py.

MEASURED. The relative residual gives the most false
signs in the graph family, 622/116. Unnormalized
residual gives 380/109 and 40/39, missing 0.56419
and 0.09297. The graph with that residual gives
510/122 then 29/39, missing 0.50324 and 0.09109.
Curvature graph has the smallest midpoint G at
390/130 but misses 0.55169. Every graph with G
below 526 exceeds 0.49230 missing. Reject all.

Before a separate check at 64³. Reopen residualGraph
as a control because it does meet the original limits
at 32³ against Plain. At 64³ the physical margin in
missing volume is 0.01650. Expect the gain to use it
up, and to reduce the return losses. Require reduction
in G against point at half and no increase in L or
physical missing against Plain on either write.
Use the same diagnostic program and report the full
set as controls. WSL one thread.

MEASURED. Contrary to expectation residualGraph
passes the comparison to Plain with 1483/574 and
86/163, physical excess/missing 0.19483/0.25601
and 0.01755/0.04436. Its midpoint loss exceeds the
current point estimate by 16 centers and 0.00828
volume. At half all other rules with fewer G than
point exceed the Plain missing volume.

Before 128³ deformation and 32³ and 64³ shear.
Require the same comparison against Plain. At shear
use the traced indicator and allow twice Plain
shape. Test for inconsistency if deformations on
all three grids do not pass. Use one WSL core.
Shear here uses the same interior diagnostic for
both phases. Boundary-sensitive changes need a
subsequent full step test.

MEASURED. At 128³ residualGraph gives 3286/2339
and 305/657. Excess/missing 0.08698/0.11616 and
0.00846/0.02288, passing the comparison with Plain.
Shear shape 0.23942/0.01634 at 32³ and
0.06642/0.002565 at 64³. This is a credible alternative
against Plain. It still increases physical loss over
the point projection at maximum stretch on all three
grids. Keep it as a control.

## 67. Correlation between scalar residuals

Before 32³. ResidualGraph treats the errors of the
two estimates as independent. They use the same feet
and have correlated fit errors. Let r_B and r_M be
residual vectors from the quadratic fit divided by
the square root of the sum of stencil weights, in the
same weighted norm. Let q = |∇M|², d = B−M. For
ψ = M + b d minimize

    ||b r_B + (1−b) r_M||² + d² [b² + q (1−b)²].

The first term favors a combination with small
unresolved variation and the second is the point
projection cost multiplied by q. Compare the same
expression with √q r_M instead of r_M and with the
cross term omitted as controls. If the denominator
vanishes choose the point solution. No sign constraints,
no limiting, no extrapolated scalar from outside the
same stencil. Both residuals vanish on common quadratic
data. Check a factor of eight on both residuals and d
leaves b unchanged. Predict that correlation lowers
the physical loss of residualGraph and maintains its
improved return. Reject if either time has strictly
greater G or L, physical missing or total error than
point. Use one WSL core, Section 66 fields.

MEASURED. Rescaling check passes. Full unit cost
544/124 then 33/69, midpoint missing 0.49522.
Full graph cost reduces missing to 0.48616 but
gives 554/124 then 32/67. Independent costs give
523/120 and 526/122 with missing 0.49670 and
0.49416. All fail at least one midpoint test.

MEASURED for Section 54. On four ranks at base 16
the solver completed 1046 steps, three ranks initially
without liquid. Both writes match eight ranks in time,
cell count, G/L (1688/630, 164/289), shape and signed
to every written digit. Last counts 2.9996865,0,0,0.
1973 s on four ranks. I changed the case driver while
the launched workflow ran. After reconstruction the
shell reported a parse error as it resumed reading the
driver. The solver reached End. The reconstruction
marker, CSV, counters and 78929523 binary were present.
I ran astra_amr.py on the completed processor fields.
Both current drivers pass bash -n. Leave them fixed
throughout the remaining launches.

## 68. Uniform and adaptive solver checks

Before the 48³ uniform and 32,64 adaptive shear
pairs, then the 48 adaptive ladder. Use b8ead83d
drivers and the 78929523 binary, WSL eight ranks,
one solver at a time. Monitor aggregate process RSS
and stop conservatively above 10400000 KiB.
The intermediate case changes only the base cell
count. In blastAMR keep corrected Laplacians and
snGrad and one nonorthogonal corrector. Require
matched steps, writes and projected translation
relative shape below 10⁻¹⁰ with zero sign errors.
Require both deformation sign volumes, shape and
absolute midpoint signed error below Plain, and
shear shape below twice Plain at both writes.
Reject any cap or phase bound violation above
10⁻¹². The half-generation threshold applies to 64.
Use Sections 62 and 65 for time and order checks.
Static results immediately below use the original
discrete volume normalization. Use astra_ladder.py
for a common analytical volume.

Before Plain Translation at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. Plain translation 48 on eight ranks reached
End and reconstruction during an app update that
interrupted the sequence. Read the resulting fields with
astra_measure.py. At t = 1.6 after 298 steps, G/L 0/0,
relative shape 6.81020 × 10⁻¹¹ and signed +1.08499 × 10⁻¹¹,
bound error zero. Restart only the outstanding arms of
Section 68. No active solver. Cluster partitions still
down at 03:03 CET.

Before Projection Translation at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 221184 cells, fine all. G/L 0/0, shape 6.827357e-11, signed +1.146524e-11.
Last scheduled projection counters 1.6,0,0,0.
Matched steps and write time True

Before Plain Deformation at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 795 steps.
At t = 1.516747, 110592 cells, fine all. G/L 2396/470, shape 1.351966, signed +1.036253.
At t = 3.0, 110592 cells, fine all. G/L 182/229, shape 0.2172839, signed -0.05205324.

Before Projection Deformation at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 795 steps.
At t = 1.516747, 110592 cells, fine all. G/L 1198/286, shape 0.4877073, signed +0.3524193.
At t = 3.0, 110592 cells, fine all. G/L 76/136, shape 0.1231938, signed -0.04121402.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before Plain Shear at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.492855, 110592 cells, fine all. G/L 328/113, shape 0.2618064, signed +0.1364171.
At t = 3.0, 110592 cells, fine all. G/L 12/18, shape 0.01279217, signed -0.003002502.

Before Projection Shear at finest 48 on 8 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.492855, 110592 cells, fine all. G/L 165/23, shape 0.1180204, signed +0.1060389.
At t = 3.0, 110592 cells, fine all. G/L 6/9, shape 0.006805339, signed -0.001666092.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before AmrPlain Shear at finest 32 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 374 steps.
At t = 1.49598590322, 32768 cells, fine 32768. G/L 222/72, shape 0.5329225, signed +0.3888238.
Shape/reference 0.7593046, coarse band 0, finest sign volumes 222.000/72.000.
At t = 3.0, 32712 cells, fine 32704. G/L 2/14, shape 0.03573892, signed -0.01058479.
Shape/reference 0.03722438, coarse band 0, finest sign volumes 2.000/14.000.

Before AmrProjection Shear at finest 32 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 374 steps.
At t = 1.49598590322, 32768 cells, fine 32768. G/L 133/12, shape 0.2544339, signed +0.2509056.
Shape/reference 0.3625159, coarse band 0, finest sign volumes 133.000/12.000.
At t = 3.0, 32712 cells, fine 32704. G/L 0/11, shape 0.01885491, signed -0.006162739.
Shape/reference 0.0196386, coarse band 0, finest sign volumes 0.000/11.000.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before AmrPlain Shear at finest 64 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 703 steps.
At t = 1.51606938166, 235523 cells, fine 231720. G/L 429/150, shape 0.1436491, signed +0.06881617.
Shape/reference 0.1560873, coarse band 0, finest sign volumes 429.000/150.000.
At t = 3.0, 190331 cells, fine 180072. G/L 4/16, shape 0.005986463, signed -0.001181292.
Shape/reference 0.006046165, coarse band 0, finest sign volumes 4.000/16.000.

Before AmrProjection Shear at finest 64 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED for Section 68. All uniform 48 checks pass,
including exact halving 2396 to 1198. Translation
relative shape 6.8274 × 10⁻¹¹ is close to Plain
6.8102 × 10⁻¹¹ on this intermediate grid. The 32
adaptive shear pair passes.

At 64 adaptive shear the Projection case on eight
ranks completed 703 steps with seven ranks initially
without liquid. At 1.51606938166 there were 235012
cells and 237/53 sign errors. Shape 0.0681672, signed
+0.0543329. At T the solver wrote E_GEOM_ALPHA
9.03498391505 × 10⁻⁵ and E_VOL_ALPHA_SIGNED
−1.45300299889 × 10⁻⁶. Relative shape 0.00645468,
greater than Plain 0.00604617 but within twice it.
Counters at t=2.998937 all zero. The reader refused
the inferred T geometry because local field sizes
changed since that scheduled write. There are no
valid T sign counts from this run. Both cluster
partitions down at 03:46 CET.

## 69. Write the final cell geometry on adaptive cubes

Before the repeat. Add two output-only function objects
to write C and V from the last step. Keep the existing
ones at scheduled writes. Use the same binary and M4
suffix, no change to the physics or timing. Measure
the fixed-gradient diagnostic only when that field is
written at the same time as the geometry.
Start on four ranks, 64 adaptive Projection shear,
then eight. Require 703 steps, identical writes,
237/53 near T/2 and T relative shape within 10⁻¹⁰
of 0.00645467940054. Require true final geometry,
rank-identical counts and Section 68 tests. If the
output attempt fails, keep integrated errors from
the CSV and distinguish sign counts at the previous
scheduled time explicitly. Do not mix the meshes.

Before the four-rank M4 shear arm. Use Section 69 and
the 78929523 binary, WSL.

Before AmrProjection Shear at finest 64 on 4 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

## 70. Attribution of the projection to the two initial phases

Before the 32³ prototype. Section 10 split the initial ψ
into its positive and negative parts. For the projection
the displacement and wall weights depend on the feet,
and B and M evolve linearly in the initial ψ for that
displacement. The weight 1/(1+|∇M|²) is nonlinear.
Restore B and P before each advance. Thus only the
weight at readout needs to be held fixed. Apply the
weight of the unsplit M to the independently advanced
B and M of each initial part. Require mean absolute
defect below 10⁻¹² for B, M and the sum, and reproduce
the full counts (526/120 then 33/72). The split fields
individually have no phase meaning.

Expect fewer false centers dominated by the negative
gas contribution than Tensor in Section 27. In centers
rescued relative to the direct field, expect a positive
mean change from the gas that exceeds the magnitude
of the mean change from liquid at maximum stretch.
Reject these two hypotheses separately. Use the same
test at 64³ then 128³ after the sum checks, with
1649/558 then 137/253 and 3920/2201 then 522/856.
Use b8ead83d plus split output options and
astra_provenance.py on three WSL threads alongside
the four-rank run.

Before projectPositive at 32³. Apply Section 70.

MEASURED. Positive at 32³ completed. Component signs have no independent phase meaning.

Before projectNegative at 32³. Apply Section 70.

MEASURED. Negative at 32³ completed. Component signs have no independent phase meaning.

Before the frozen projection attribution at 32³. Require Section 70.

MEASURED. At 32³ all defects below 4.5 × 10⁻¹⁵.
Projection reproduces the counts. Dominant gas at
maximum stretch 648 to 464, with 174 of the 192
removed centers gas dominated. Ten new G and ten
new L relative to B. Mean change from gas +0.09907
and liquid +0.00176 in removed G. At T only two
remaining G are gas dominated. Proceed to 64³.

Before projectPositive at 64³. Apply Section 70.

MEASURED. Positive at 64³ completed. Component signs have no independent phase meaning.

Before projectNegative at 64³. Apply Section 70.

MEASURED. Negative at 64³ completed. Component signs have no independent phase meaning.

Before the frozen projection attribution at 64³. Require Section 70.

MEASURED. At 64³ defects below 4.0 × 10⁻¹⁵.
At half, B has 1848 dominant gas out of 2065 G
and M has 227 out of 444. Projection gives
1649/558 including 1463 gas dominated and 352
with nonnegative liquid contribution. Of 424 G
removed, 343 are gas dominated. Mean changes
+0.0390062 and +0.00078955. Eight new G, four L
recovered, 22 new L. At T the 137/253 include
13 dominant gas, 138 G removed, 13 new G,
378 L recovered and 12 new L. Proceed to 128³.

Before projectPositive at 128³. Apply Section 70.

## 71. Independent quadrature at the intermediate resolution

Before 48³, compare the written α with forward tracers
at the paired uniform write 1.516747 and T. Apply
Sections 42 and 54 with the same 96 and 192 per
diameter. Use astra_volume at 8acb8951 and the current
reader with the additional time. Expect both excess
and missing to fall against Plain at each time and
the signs of those improvements to be unchanged by
quadrature refinement. Reject otherwise. Repeat for
the adaptive pair only after checking the actual write.
One WSL thread, concurrently with three prototype
threads and four solver ranks.

Before 96 points per diameter, use Section 71 with 100 RK steps.
m=96 steps=100 samples=463400 initial volume ratio=1.000330955

Before the matched uniform readout for 96. Apply Section 71.
MEASURED. astraPlainDeformation8FluxN48 1.516747 E/M 1.046842/0.371879.
MEASURED. astraPlainDeformation8FluxN48 3 E/M 0.102385/0.171025.
MEASURED. astraProjectionDeformation8FluxN48 1.516747 E/M 0.333821/0.330727.
MEASURED. astraProjectionDeformation8FluxN48 3 E/M 0.067706/0.125696.

Before 192 points per diameter, use Section 71 with 200 RK steps.
m=192 steps=200 samples=3706160 initial volume ratio=1.000050327

Before the matched uniform readout for 192. Apply Section 71.
MEASURED. astraPlainDeformation8FluxN48 1.516747 E/M 1.043776/0.368813.
MEASURED. astraPlainDeformation8FluxN48 3 E/M 0.086023/0.154662.
MEASURED. astraProjectionDeformation8FluxN48 1.516747 E/M 0.331728/0.328633.
MEASURED. astraProjectionDeformation8FluxN48 3 E/M 0.048789/0.106780.

MEASURED. Both errors decrease for both sampling
densities. At T the change between sampling densities
for each part reaches 0.01892 at 48³, larger than
at 32³ and 64³. The initial sampling width is
0.3/m so the sampled box has 6⅔ or 13⅓ samples
per cell. This leaves an alternating occupancy even
for cells completely inside the initial sphere.

Before the alignment test, same uniform fields and
one WSL core. Set m to 144 then 288 for exactly ten
and twenty samples per cell with 150 then 300 RK
steps. Expect a smaller change at return, below
0.002 in each volume and both improvements to
persist. Reject if either comparison fails.

Before 144 points per diameter, use Section 71 with 150 RK steps.
m=144 steps=150 samples=1563792 initial volume ratio=1.000213906

Before the matched uniform readout for 144. Apply Section 71.
MEASURED. astraPlainDeformation8FluxN48 1.516747 E/M 1.044688/0.369725.
MEASURED. astraPlainDeformation8FluxN48 3 E/M 0.070911/0.139551.
MEASURED. astraProjectionDeformation8FluxN48 1.516747 E/M 0.332712/0.329618.
MEASURED. astraProjectionDeformation8FluxN48 3 E/M 0.031627/0.089617.

Before 288 points per diameter, use Section 71 with 300 RK steps.
m=288 steps=300 samples=12508816 initial volume ratio=1.000092381

Before the matched uniform readout for 288. Apply Section 71.
MEASURED. astraPlainDeformation8FluxN48 1.516747 E/M 1.043766/0.368803.
MEASURED. astraPlainDeformation8FluxN48 3 E/M 0.070897/0.139537.
MEASURED. astraProjectionDeformation8FluxN48 1.516747 E/M 0.331452/0.328357.
MEASURED. astraProjectionDeformation8FluxN48 3 E/M 0.031558/0.089548.

MEASURED for Section 71. With aligned samples the
return discrepancy falls below 0.000070 in both arms
for each part. At half it is at most 0.001261. Both
improvements persist. Use 144 and 288 per diameter
for 48³ in the table and on its adaptive counterpart.
For 32 and 64 keep 96 and 192 per diameter, both of
which give an integral number of samples per cell.

Before the b8ead83d ladder reader with forward tables.
Require all six matched uniform pairs of reversed
flows plus translation at three resolutions, same
steps and times per pair. Require positive successive
orders for projected G and L volumes in deformation.
Compare the physical table against Section 71.
One thread alongside the split and four-rank run.

MEASURED. Uniform pairs agree in steps and times.
Observed orders on 32–48 and 48–64 in deformation
are 0.97 and 1.89 in projected generated volume,
0.94 and 0.68 in lost volume. At T the orders are
0.94 and 0.95 generated, 1.43 and 0.87 lost.
The gradient RMS does not converge in this range.
The T/2 order from 48 to 64 is −0.53 and at T the
orders are −0.44 and −0.35. The physical table
matches both aligned quadratures at 48³.

## 72. Which interpolation must change?

Before reading the two controls in Section 44. The
original normal estimate used JᵀG. Keep precisely the
selected point fit of M in the denominator instead.
Using the same archived feet and fields, cross the
direct scalar from the original fit and Tensor with
each material map. Use the analytical composition only
as a diagnostic. The common wall history in production
makes this an attribution test. It addresses
slls-adv-0055 and whether one could retain the
original value fit altogether.

Expect changing the direct scalar to account for the
larger reduction in G on both 32³ and 64³. Falsify
if changing the map alone reduces G more. Require
the same 526/120 and 1649/558 from Tensor in both
passes. Require the Section 43 gates including
missing volume and G ≤ 1866 on 64³ before considering
a simpler alternative. One thread on the stored
fields, b8ead83d plus astra_parents.py.

MEASURED. Positive at 128³ completed. Component signs have no independent phase meaning.

Before projectNegative at 128³. Apply Section 70.

MEASURED. The direct interpolant accounts for the
larger change. Keeping the original value interpolation
in both passes gives 3010/740 and more physical missing
than Plain at 64³. Using Tensor only for the material
labels still fails on both counts of performance,
generation and physical missing. Using it only for B
satisfies the criteria against Plain. Both Tensor passes
give the best midpoint of these four controls. Keep the
common operator, which also gives the covariance identity.

| N | B | A | G/L half | E/M half | G/L end | E/M end |
|---|---|---|---|---|---|---|
| 32 | Fit | Fit | 873/192 | 1.09020/0.53957 | 46/58 | 0.05089/0.13079 |
| 32 | Fit | Tensor | 830/186 | 0.97958/0.55368 | 70/55 | 0.07649/0.12815 |
| 32 | Tensor | Fit | 539/126 | 0.42339/0.49562 | 27/83 | 0.03326/0.17985 |
| 32 | Tensor | Tensor | 526/120 | 0.37291/0.49230 | 33/72 | 0.03262/0.15050 |
| 64 | Fit | Fit | 3010/740 | 0.57541/0.27252 | 96/209 | 0.02267/0.05661 |
| 64 | Fit | Tensor | 2854/726 | 0.53940/0.27553 | 147/208 | 0.02742/0.05448 |
| 64 | Tensor | Fit | 1712/578 | 0.26092/0.24901 | 124/243 | 0.02513/0.06327 |
| 64 | Tensor | Tensor | 1649/558 | 0.24130/0.24773 | 137/253 | 0.02843/0.06166 |

MEASURED. Negative at 128³ completed. Component signs have no independent phase meaning.

Before the frozen projection attribution at 128³. Require Section 70.

MEASURED for Section 70. At 128³ all mean defects
below 3.6 × 10⁻¹⁵, counts 3920/2201 and 522/856.
At half the dominant gas counts for direct and
projection are 3734 and 2842. Projection removes
1148 G including 752 gas dominated, adds two G,
recovers 12 L and adds 122 L. Mean change in removed
G is +0.0289052 from gas, +0.0002715 from liquid.
At T only two remaining G are gas dominated. Both
predictions hold on all three grids. Dominant gas
still accounts for most midpoint G after the correction.

MEASURED. 703 steps.
At t = 1.51606938166, 235012 cells, fine 231136. G/L 237/53, shape 0.06816717, signed +0.05433285.
Shape/reference 0.07406957, coarse band 0, finest sign volumes 237.000/53.000.
At t = 3.0, 190401 cells, fine 180152. G/L 16/21, shape 0.006390944, signed -0.0001027789.
Shape/reference 0.006454679, coarse band 0, finest sign volumes 16.000/21.000.
Last scheduled projection counters 2.998937,0,0,0.

MEASURED for Section 69. The 4-rank readout immediately
above has true geometry at T. Its relative shape differs
from the M3 eight-rank CSV by 10⁻¹³. At T the candidate
generates 16 and loses 21 centers against 4 and 16 for
Plain at the same finest resolution. The integrated
shape meets the factor-two shear requirement yet the
return sign counts worsen. Keep that exception.

Before eight-rank M4 at 64 adaptive shear. Require
16/21 with true end geometry together with the other
Section 69 checks. Then run the adaptive 48 pairs
using the M4 writers for both methods. Check Section
68. Complete the missing eight-rank Plain 32 controls
and Projection deformation on 32 with M3. Require the
same counts as on four ranks and integrated indicators
within 10⁻¹⁰. Use drivers 03878ba4, WSL, binary
78929523, one solver at a time.

Before AmrProjection Shear at finest 64 on 8 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 703 steps.
At t = 1.51606938166, 235012 cells, fine 231136. G/L 237/53, shape 0.06816717, signed +0.05433285.
Shape/reference 0.07406957, coarse band 0, finest sign volumes 237.000/53.000.
At t = 3.0, 190401 cells, fine 180152. G/L 16/21, shape 0.006390944, signed -0.0001027789.
Shape/reference 0.006454679, coarse band 0, finest sign volumes 16.000/21.000.
Last scheduled projection counters 2.998937,0,0,0.

Before AmrPlain Deformation at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 795 steps.
At t = 1.51674685793, 109346 cells, fine 109168. G/L 2426/472, shape 1.343505, signed +1.026153.
Shape/reference 2.045402, coarse band 0, finest sign volumes 2426.000/472.000.
At t = 3.0, 99763 cells, fine 98216. G/L 179/239, shape 0.2123286, signed -0.05557431.
Shape/reference 0.21611, coarse band 0, finest sign volumes 179.000/239.000.

Before AmrProjection Deformation at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 795 steps.
At t = 1.51674685793, 109857 cells, fine 109752. G/L 1213/308, shape 0.4880192, signed +0.3492397.
Shape/reference 0.7429784, coarse band 0, finest sign volumes 1213.000/308.000.
At t = 3.0, 99854 cells, fine 98320. G/L 72/146, shape 0.1190697, signed -0.04506356.
Shape/reference 0.1211902, coarse band 0, finest sign volumes 72.000/146.000.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before AmrPlain Shear at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.49285542166, 108590 cells, fine 108304. G/L 341/112, shape 0.2604794, signed +0.1372371.
Shape/reference 0.3018579, coarse band 0, finest sign volumes 341.000/112.000.
At t = 3.0, 93218 cells, fine 90736. G/L 11/21, shape 0.0130717, signed -0.002208966.
Shape/reference 0.013303, coarse band 0, finest sign volumes 11.000/21.000.

Before AmrProjection Shear at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.49285542166, 108520 cells, fine 108224. G/L 168/27, shape 0.1189296, signed +0.1068573.
Shape/reference 0.1378222, coarse band 0, finest sign volumes 168.000/27.000.
At t = 3.0, 93225 cells, fine 90744. G/L 17/12, shape 0.01043824, signed -0.0003163768.
Shape/reference 0.01062295, coarse band 0, finest sign volumes 17.000/12.000.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before AmrPlain Translation at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 151380 cells, fine 144864. G/L 0/0, shape 1.631863e-12, signed -1.523724e-12.
Shape/reference 2.290491e-11, coarse band 0, finest sign volumes 0.000/0.000.

Before AmrProjection Translation at finest 48 on 8 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 151380 cells, fine 144864. G/L 0/0, shape 1.320045e-12, signed -1.320062e-12.
Shape/reference 1.852821e-11, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.
Matched steps and write time True

Before AmrPlain Translation at finest 32 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 215 steps.
At t = 1.6, 56016 cells, fine 54784. G/L 0/0, shape 5.385772e-14, signed -5.386052e-14.
Shape/reference 7.919603e-13, coarse band 0, finest sign volumes 0.000/0.000.

Before AmrPlain Deformation at finest 32 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 542 steps.
At t = 1.49674085388, 32768 cells, fine 32768. G/L 1069/190, shape 1.734396, signed +1.365813.
Shape/reference 3.499532, coarse band 0, finest sign volumes 1069.000/190.000.
At t = 3.0, 32768 cells, fine 32768. G/L 97/112, shape 0.3639326, signed -0.08089635.
Shape/reference 0.3789331, coarse band 0, finest sign volumes 97.000/112.000.

Before AmrProjection Deformation at finest 32 on 8 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 542 steps.
At t = 1.49674085388, 32768 cells, fine 32768. G/L 527/124, shape 0.5844944, signed +0.3837178.
Shape/reference 1.179348, coarse band 0, finest sign volumes 527.000/124.000.
At t = 3.0, 32768 cells, fine 32768. G/L 33/72, shape 0.175713, signed -0.07696887.
Shape/reference 0.1829555, coarse band 0, finest sign volumes 33.000/72.000.
Last scheduled projection counters 3,0,0,0.
Matched steps and write time True
Matched steps and write time True

MEASURED for Sections 68 and 69. The 64 M4 shear
outputs on eight and four ranks have the same counts
and both errors within 1.4 × 10⁻¹². The N48 adaptive
deformation pair matches timing and also halves G
exactly, 2426 to 1213, with L 472 to 308. M4 adaptive
translation gives 0/0 and relative shape 1.85282 × 10⁻¹¹.
At 32 the additional eight-rank runs match four ranks.

## 73. Complete the rank comparison

Before adaptive shear at 32 and all six uniform and
adaptive Projection tests at 48 on four ranks, same
M3 or M4 output schedule as the eight-rank counterparts.
Use 03878ba4 drivers and 78929523 binary. WSL. Expect
identical steps, counts and time and integrated errors
within 10⁻¹⁰ everywhere including translation relative
shape. Check translation specifically against 0/0
and 6.8274 × 10⁻¹¹ on the uniform grid. Reject on
any discrepancy above those limits or a nonzero cap.

Before AmrProjection Shear at finest 32 on 4 ranks, M3.
Use the Section 62 criteria and 78929523 binary.

Before the independent physical volume check of the
eight-rank M4 48 adaptive deformation solutions.
Their write 1.51674685793 agrees with the uniform
folder time within 1.5 × 10⁻⁷. Read the same 144 and
288 sample histograms with astra_amr_volume.py.
Expect no increase in missing volume and a reduction
in excess for both quadratures at both times against
Plain. Require full single coverage of all the bins.
Use one thread alongside the four-rank run.

Before adaptive readout with 144 samples per diameter. Apply Section 71.
MEASURED. astraAmrPlainDeformation8M4N48 1.51674685793 E/M 1.055280/0.372286.
MEASURED. astraAmrPlainDeformation8M4N48 3.0 E/M 0.068599/0.141670.
MEASURED. astraAmrProjectionDeformation8M4N48 1.51674685793 E/M 0.337908/0.331827.
MEASURED. astraAmrProjectionDeformation8M4N48 3.0 E/M 0.028819/0.091380.

Before adaptive readout with 288 samples per diameter. Apply Section 71.
MEASURED. astraAmrPlainDeformation8M4N48 1.51674685793 E/M 1.054377/0.371382.
MEASURED. astraAmrPlainDeformation8M4N48 3.0 E/M 0.068585/0.141657.
MEASURED. astraAmrProjectionDeformation8M4N48 1.51674685793 E/M 0.336686/0.330605.
MEASURED. astraAmrProjectionDeformation8M4N48 3.0 E/M 0.028756/0.091317.

MEASURED. Both paired signs of the improvement hold
after quadrature refinement. The midpoint improvement
in missing volume is 0.04078, larger than the change
between quadratures in either arm. All bins covered.

## 74. Where are the new sign errors in adaptive shear?

Before the diagnostic on all three resolutions at T.
Use the paired eight-rank M3 and M4 outputs and check
the four-rank M4 64 projection separately. Read
slls-adv-0198 and Section 47. A wrong sign from the
wall can survive even with a small integrated error.
Alternatively small errors at the true sphere can
make a few centers cross zero. Predict that all
additional false liquid is in fine cells and less
than one cell width from the sphere at T. Reject if
any G is farther away, on a coarser level or in
the first two cells at a wall. Count coincidence with
the static wrong centers. Require the counts already
measured. Use 03878ba4 plus astra_amr_signs.py on
one thread.

MEASURED. 374 steps.
At t = 1.49598590322, 32768 cells, fine 32768. G/L 133/12, shape 0.2544339, signed +0.2509056.
Shape/reference 0.3625159, coarse band 0, finest sign volumes 133.000/12.000.
At t = 3.0, 32712 cells, fine 32704. G/L 0/11, shape 0.01885491, signed -0.006162739.
Shape/reference 0.0196386, coarse band 0, finest sign volumes 0.000/11.000.
Last scheduled projection counters 3,0,0,0.

Before Projection Translation at finest 48 on 4 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. All shear errors at T lie within one finest
cell width of the exact surface, none on wall or
coarse cells. At 48 the 17 adaptive projected G
include 4 of the 6 uniform G and have mean absolute
distance 0.06629 h. At 64 the 16 G per decomposition
include none of the single uniform G. Their mean
absolute distance is 0.03895 h and RMS 0.04648 h.
The 21 L have RMS distance 0.03614 h and include
4 of the 6 uniform L. The 32 counts and locations
agree with their respective uniform arms. The shear
regression is local to the interface at return.

## 75. Which adaptive field changes the sign at return?

Before the 32³ diagnostic. Test the identities G₀ = ∇Q(x),
G = ∇Q(x+D), M = Q(x+D) from the fitted and transported
quadratic on the same complete fine stencils for the
uniform and adaptive runs. Measure the RMS mismatch
in |ψ_exact| < h. Compare recomposing the map with the
original quadratic and swapping B or M for the uniform
field at the same coordinate, strictly as diagnostics.
The 64-grid second write here precedes T. Use its own
exact solution and geometry. No projection data are
inferred at the forced write.

Expect the point formula to reproduce the reported ψ
with RMS below 10⁻⁸ and the fully refined deformation
at 32 to agree with uniform to 10⁻⁸. If both hold, on
48 and 64 predict G₀ or G mismatch above 10⁻⁵ on the
adaptive shear shell near T, a larger change in M
than B there and fewer G when replacing M by its
uniform counterpart. Test these separately. Replacing
M by Q(x+D) tests whether the stored positions alone
suffice. If that still leaves excess G, do not infer
that repairing gradient transfer alone would solve
the problem. 03878ba4 plus astra_closure.py, one WSL
thread alongside four-rank runs.

MEASURED. At 32³ all projection identities close below
10⁻¹³ for the actual B and M. The deformation differences
in ψ are below 3 × 10⁻¹¹ h. G₀ shell RMS at shear
midpoint is 0.07855 and M changes by 0.30373 h, B by
0.00394 h. Using the uniform M removes four additional
G at the midpoint. At return the two counts already
agree. Proceed to 48 and 64 as registered.

MEASURED. 298 steps.
At t = 1.6, 221184 cells, fine all. G/L 0/0, shape 6.835915e-11, signed +1.147105e-11.
Last scheduled projection counters 1.6,0,0,0.

Before Projection Deformation at finest 48 on 4 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. All B and M readouts agree to within
4 × 10⁻¹³ RMS on the shell. Adaptive shear G₀ RMS
at the second scheduled write is 0.06621 at 48 and
0.06757 at 64. Change relative to uniform in M vs B
is 0.1102 h vs 0.0250 h and 0.1038 h vs 0.0140 h.
Use all complete fine stencils to count signs below.
The last two columns replace only the field named.
Q(A) uses the adaptive displacement stored in D.

| N | Flow | t | Adaptive G/L | Q(A) | B from uniform | M from uniform |
|---|---|---|---|---|---|---|
| 48 | deformation | 1.516747 | 1213/308 | 1202/296 | 1211/302 | 1208/294 |
| 48 | deformation | 3 | 72/146 | 72/141 | 84/142 | 70/140 |
| 64 | deformation | 1.497592 | 1688/630 | 1661/588 | 1701/604 | 1646/584 |
| 64 | deformation | 2.9996865 | 166/282 | 152/285 | 176/260 | 156/276 |
| 48 | shear | 1.492855 | 168/27 | 158/25 | 181/27 | 162/23 |
| 48 | shear | 3 | 17/12 | 7/16 | 18/14 | 11/12 |
| 64 | shear | 1.516070 | 237/53 | 241/33 | 240/56 | 245/31 |
| 64 | shear | 2.998937 | 28/17 | 18/14 | 29/17 | 7/10 |

The change in M explains most additional G near
return in shear. Restoring Q(A) leaves 18 instead of
the 7 with the uniform M on 64. A repair of the
fixed gradient could address part of the change.
The transported labels also differ across the meshes.
The diagnostic requires the original sphere and is
excluded as an update.

## 76. Spatial distribution of the physical volume errors

Before plotting the midpoint of the three adaptive
64 arms. Separate positive and negative volume errors
cell by cell against the 192-per-diameter forward
reference. Integrate along z, distributing a coarse
cell uniformly across its projected footprint. Require
each map integral to agree with the corresponding
Section 54 number within 10⁻¹⁰ in units of V₀ and
identical color limits. This avoids hiding local
excess by compensating losses farther along a column.
Use one thread alongside four ranks.

MEASURED. All six integrals match within 2 × 10⁻¹⁶.
Small values are difficult to resolve on a single
linear scale. Before the final plot use an identical
square-root normalization with labels in physical
units of finest cell width. Require unchanged sums
and a visible distinction between both signs.

MEASURED. All six integrals are unchanged. The plot
in data/figures/astra-amr-volume.png shows reduced
excess at the folded rim in particular. The three
missing-volume maps share a band of error near the
thinned part of the sheet.

MEASURED. 795 steps.
At t = 1.516747, 110592 cells, fine all. G/L 1198/286, shape 0.4877073, signed +0.3524193.
At t = 3.0, 110592 cells, fine all. G/L 76/136, shape 0.1231938, signed -0.04121402.
Last scheduled projection counters 3,0,0,0.

Before Projection Shear at finest 48 on 4 ranks, FluxN48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.492855, 110592 cells, fine all. G/L 165/23, shape 0.1180204, signed +0.1060389.
At t = 3.0, 110592 cells, fine all. G/L 6/9, shape 0.006805339, signed -0.001666092.
Last scheduled projection counters 3,0,0,0.

Before AmrProjection Deformation at finest 48 on 4 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 795 steps.
At t = 1.51674685793, 109857 cells, fine 109752. G/L 1213/308, shape 0.4880192, signed +0.3492397.
Shape/reference 0.7429784, coarse band 0, finest sign volumes 1213.000/308.000.
At t = 3.0, 99854 cells, fine 98320. G/L 72/146, shape 0.1190697, signed -0.04506356.
Shape/reference 0.1211902, coarse band 0, finest sign volumes 72.000/146.000.
Last scheduled projection counters 3,0,0,0.

Before AmrProjection Shear at finest 48 on 4 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 538 steps.
At t = 1.49285542166, 108520 cells, fine 108224. G/L 168/27, shape 0.1189296, signed +0.1068573.
Shape/reference 0.1378222, coarse band 0, finest sign volumes 168.000/27.000.
At t = 3.0, 93225 cells, fine 90744. G/L 17/12, shape 0.01043824, signed -0.0003163768.
Shape/reference 0.01062295, coarse band 0, finest sign volumes 17.000/12.000.
Last scheduled projection counters 3,0,0,0.

Before AmrProjection Translation at finest 48 on 4 ranks, M4N48.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 151380 cells, fine 144864. G/L 0/0, shape 1.319609e-12, signed -1.319617e-12.
Shape/reference 1.85221e-11, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.

Before the partial integral and order table. Require
the predictions registered in Sections 65 and 73.
Check all available pairs now including the 48
uniform and adaptive runs just completed. Require
positive observed orders for adaptive deformation
G and L volumes in both intervals, expect at least
one negative order in the gradient errors. Use the
03878ba4 ladder reader, one thread.

MEASURED. Four and eight ranks agree in all sign
counts, times and steps checked through 05:36 CET.
The 48 uniform relative translation shape differs by
8.56 × 10⁻¹⁴. Adaptive midpoint G orders are 0.94,
1.85 and L orders 0.76, 0.51. At T, 1.08 and 0.14
for G, 1.26 and 0.63 for L. Adaptive deformation
RMS gradient orders are +0.03 and −0.53 at half,
−0.44 and −0.48 at T. Both cluster queues remain
down at 05:34 CET.

## 77. Adaptive translation on the finest local mesh

Before the 64 translation controls on base 16. Use
M4 on eight ranks Plain and Projection, then repeat
Projection on four only if the eight-rank arm passes.
Keep the same WSL memory stop as Section 68. With
driver 03878ba4, binary 78929523, require 382 steps,
zero G and L, relative shape below 10⁻¹⁰ and matching
ranks within the limits of Section 73. Also require
no cap or reduced fit through the scheduled output.
The translating sphere center at T lies outside
the domain so use only the fluid remaining in the
box to normalize relative shape.

Before AmrPlain Translation at finest 64 on 8 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 6.80998e-07, signed +3.052561e-07.
Shape/reference 9.393368e-06, coarse band 0, finest sign volumes 0.000/0.000.

MEASURED. Plain fails the 64 adaptive relative shape
requirement despite 0/0. At t = 1.09976378631 error
1.51 × 10⁻¹³ grows to 1.60 × 10⁻⁶ at 1.19820128631
and 2.27 × 10⁻⁵ at 1.30132628631. At T the error
is 9.39337 × 10⁻⁶ and the gradient RMS 1.56136 × 10⁻⁵.
Last geometry available. The process stopped after
measurement on the accuracy assertion.

Before running Projection on eight ranks in isolation.
The Plain baseline has a detectable loss of exactness
at 64. Keep the 10⁻¹⁰ roundoff test and Section 77.
Compare both times of onset and the error at T against
the new measured baseline separately. Do not attribute
a loss of exactness to Projection without this control.

Before AmrProjection Translation at finest 64 on 8 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 5.661048e-07, signed +4.453153e-07.
Shape/reference 7.808584e-06, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.

MEASURED. The 64 projection arm also fails the
roundoff gate. Relative shape 1.52 × 10⁻¹³ at
1.09976, 1.02 × 10⁻⁶ at 1.19820, 2.00 × 10⁻⁵ at
1.30133 and 7.81 × 10⁻⁶ at T. No wrong signs.
The time of the first observed change is the same
as Plain. No cap or reduced fit on the last record.

## 78. Is the translation error caused by mesh redistribution?

Before a control at 64 finest, base 16. The jump in
both arms suggests a shared mesh change. Compare the
otherwise identical eight-rank Plain translation with
AMR_BALANCE no, as in the repository balancing study.
If a redistribution causes the loss of exactness,
the relative shape error here should be below 10⁻¹⁰.
Otherwise reject this as a necessary cause and inspect
the spatial errors and cell-level changes. Same M4
outputs and 78929523 binary, WSL. Preserve the 382
step and zero G/L checks. This is an attribution
experiment after a failed gate.

Before AmrFixedPlain Translation at finest 64 on 8 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 6.80998e-07, signed +3.052561e-07.
Shape/reference 9.393368e-06, coarse band 0, finest sign volumes 0.000/0.000.

MEASURED. Plain without balancing also gives 382
steps, 290628 cells, G/L 0/0 and relative shape
9.393368 × 10⁻⁶. The no-balancing dictionary was
verified. Redistribution is unnecessary to produce
the error. Reject that attribution.

Before a diagnostic of decomposition dependence.
The planned confirmation in Section 77 was conditional
on a pass. Neither arm passed, so now test whether
MPI changes the common failure. Repeat 64 adaptive
translation on four ranks with Projection, same
M4 configuration. If the common defect is independent
of rank, expect 382 steps, no sign errors and
relative shape at T within 10⁻¹⁰ of 7.80858392315
× 10⁻⁶. Keep the failed roundoff assertion in the
measurement program. Expect it to terminate after
recording the results.

Before AmrProjection Translation at finest 64 on 4 ranks, M4.
Use the Section 62 criteria and 78929523 binary.

Before reading the saved 8-rank fields. On the two
last scheduled writes compute the L2 error against
the analytic translating sphere and check whether
D deviates from −Ut. On a correct translation D is
constant. A detectable error would implicate the
feet or transfer of the labels. If D and both scalar
offsets are below 10⁻¹⁰ RMS but ψ is not, the error
is present without a material correction. Expect that
case and require the first write above 10⁻¹⁰ at the
same time for balanced and fixed decompositions.
One thread, 028c2cfc plus astra_translation.py.

MEASURED. Plain and no-balancing have the same onset
and the same volume-weighted error in each region
checked. At T the RMS ψ error in the outlet layer
is 1.33 × 10⁻⁵ in Plain, compared with 3.15 × 10⁻¹¹
at the inlet. In Projection displacement discrepancy
vanishes to written precision and both scalar offsets
are below 10⁻¹⁴ RMS. Its ψ error in the exact band
is 2.31 × 10⁻⁷. The projection correction is inactive
to roundoff, while ψ loses exactness.

## 79. Quadratic transfer on an outflow wall

Before the cube unit problem. Read slls-wall-0035
and the existing quadraticFitInteriorExtended source.
In a single wall cell the lack of samples outside the
box makes the normal curvature unavailable. The
ordinary transfer uses zero Hessian after order
reduction. A complete interior face neighbor can
extend its quadratic to the wall cell. A cell at the
intersection of two walls can lack such a neighbor.
Use the anchored weighted point fit of Q in the last
parent cell and its face neighbors at a planar
outflow, an edge and a corner. Predict second order
child RMS with quadraticFit and roundoff (<10⁻¹²)
with extension at one face, unchanged error at
edges and corners. Reject otherwise. One WSL core
alongside the four rank diagnostic. Use 028c2cfc
plus astra_wall_transfer.py.

MEASURED. One full face neighbor at the planar wall,
none at the edge and corner. Child RMS at the wall
0.007188, 0.003195 and 0.001797 for finest 32, 48
and 64 (order two) becomes less than 2 × 10⁻¹⁶.
At 64 the edge and corner retain errors of 0.001706
and 0.001536. This confirms the local mechanism but
does not show that the full translation recovers.

Before the solver comparison. Change only the
SL_MESH_TRANSFER token from quadraticFit to the
repository quadraticFitInteriorExtended, retaining
balance, travel band and all other settings. Use
identical eight-rank Plain and Projection controls
on 64 M4. Require the previous checks and 382 steps.
Predict cell counts unchanged and final relative
shape below 10⁻¹⁰ in both arms. Reject on any
failure and inspect the time of first deviation.
This is a test of the existing transfer model. Keep
the main ladder with the original transfer.

Before launching those two controls, retain the last
seven scheduled outputs instead of two. This changes
only the retention of files. It permits a direct check
of whether the outlet cell size changes between t ≈
1.10 and 1.20. Expect a level increase on the wall
during this interval and no such increase between 1.3
and 1.6. Reject if the stored geometry disagrees.
The paired main cases show only the two last meshes.

Before validating the reproduction recipe. Require
56 distinct cases in the fresh-clone plan from
astra_reproduce.py including the two adaptive Tensor
controls. Check all referenced configs exist, all
flows are cubic and all tasks use at most eight
ranks. This step only prints commands.

MEASURED. The reader prints 56 unique commands,
including Tensor at 32 on four ranks and 64 on
eight. Config names and cubic case selections
verified. No solver launched by the recipe.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 5.661047e-07, signed +4.453153e-07.
Shape/reference 7.808584e-06, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.

MEASURED for Section 78. The same 382 steps and 0/0
with the same final cell counts on four ranks, relative
shape 7.808584 × 10⁻⁶ and the same roundoff failure.

Before launching the eight-rank WallPlain and
WallProjection cases. Apply Section 79, including
the final cell geometry checks and 78929523 binary.

Before AmrWallPlain Translation at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 3.486746e-14, signed -3.487935e-14.
Shape/reference 4.809455e-13, coarse band 0, finest sign volumes 0.000/0.000.

Before AmrWallProjection Translation at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 2.197865e-14, signed -2.199516e-14.
Shape/reference 3.031632e-13, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.
Matched steps and write time True

MEASURED. The repository extension restores the
64 translation relative shape to 4.80945 × 10⁻¹³
in Plain and 3.03163 × 10⁻¹³ in Projection, both
0/0 with 382 steps and 290628 cells. Gradient RMS
5.59 × 10⁻¹³ and 6.66 × 10⁻¹³. This is a separate
control. Both cluster queues remain down at 06:20.

Before the four-rank M4 64 WallProjection and the
32 and 48 M4 WallPlain and WallProjection on eight
ranks. Require zero G/L and relative shape under
10⁻¹⁰ in all five, 215 and 298 steps on 32 and 48,
382 on 64 and errors within 10⁻¹⁰ of eight ranks.
The 48 arithmetic floor may be higher in both arms
than at 32 or 64. Use Section 79's predictor of
a wall-transfer error. No gain or setting depends
on N. Use the same binary as above.

Before AmrWallProjection Translation at finest 64 on 4 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

Before the retained output check for Section 79.
Require that the combined area of the outflow cells
is the patch area, and their widths are multiples
of h in {1,2,4}. Check the predicted level change
with both eight-rank Wall cases. Compare the same
two most recent writes as the main study and the
earlier five. Expect less than 10⁻¹⁰ RMS near the
interface after the wall fix. One thread.

MEASURED for Section 79. Both seven-write wall records
have outlets of width 2h at 1.001326 and h from
1.0997638 through T. The change is earlier than
predicted. The area check passes. The transfer with
the extended fit has band RMS below 2.2 × 10⁻¹²
throughout. The jump in the main indicator is visible
one recorded interval after this wall change in the
control. The cases have different transfer settings,
so the timing is evidence for a mechanism and not
a direct measurement of the first erroneous cell.

Before regenerating the full 32–48–64 tables for the
original quadraticFit transfer. Use astra_reproduce.py
--read on existing data. The recipe skips measurement
files already present. Require all 18 arm pairs, all
30 projection rank comparisons, and the same elevated
64 adaptive translation relative shape with no other
failed bound, rank or step check. Require the paired
forward comparisons of Sections 54 and 71 and a
nonzero adaptive shear regression at T. One core.

MEASURED. The reader produced 60 comparison rows,
30 rank rows, the expected physical comparisons
and the 64 exceptions in adaptive shear and
translation. Before a final consistency check add
assertions on each paired stage and decomposition
to the nonpartial reader. Require all existing
numbers unchanged, all shapes and signed errors
within rank tolerances, no increase in G or L
or either forward volume error for deformation
and the registered shear bound. Keep the 64
adaptive translation failure visible. One thread.

MEASURED. All assertions passed on the completed
measurements. Regeneration removed only a trailing
blank line. The failed adaptive relative translation
test remains in the table.

## 80. Does a common transfer setting pass at finest 64?

Before the 64 deformation and shear pairs. Test the
same repository transfer as in the two translation
controls from Section 79. Both arms use M4 for true
end geometry, two refinement levels, the existing
travel band, quadraticFitInteriorExtended, balance
on, corrected Laplacians and snGrad and one non-
orthogonal corrector. Keep every other transport
setting fixed. Require 1046 and 703 steps respectively
and identical write times between arms, zero caps,
less than half the deformation G near T/2, no more
L, lower absolute signed and shape errors there,
both G and L no higher on return and shear shape
within twice Plain at both writes. Expect little
change in deformation relative to Section 54, but
a change larger than 5% in either midpoint count
would refute this expectation. Check both cases
against the existing baseline and the paired control.
For the deformation comparison verify the original
eight-rank forward integrals to 10⁻¹⁰ if the fields
match, otherwise calculate the new independent
integrals directly and require both excess and
missing to fall. This is a one-resolution check
of the alternative transfer. Do not mix it into
the earlier ladder. Use 78929523 binary, WSL,
at most eight ranks and one solver.

MEASURED. 382 steps.
At t = 1.6, 290628 cells, fine 273248. G/L 0/0, shape 3.873434e-14, signed -3.871393e-14.
Shape/reference 5.342833e-13, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.

Before AmrWallPlain Translation at finest 32 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 215 steps.
At t = 1.6, 56016 cells, fine 54784. G/L 0/0, shape 5.385772e-14, signed -5.386052e-14.
Shape/reference 7.919603e-13, coarse band 0, finest sign volumes 0.000/0.000.

Before AmrWallProjection Translation at finest 32 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 215 steps.
At t = 1.6, 56016 cells, fine 54784. G/L 0/0, shape 5.250277e-14, signed -5.251075e-14.
Shape/reference 7.720363e-13, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.
Matched steps and write time True

Before AmrWallPlain Translation at finest 48 on 8 ranks, M4N48.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 151380 cells, fine 144864. G/L 0/0, shape 1.631863e-12, signed -1.523724e-12.
Shape/reference 2.290491e-11, coarse band 0, finest sign volumes 0.000/0.000.

Before AmrWallProjection Translation at finest 48 on 8 ranks, M4N48.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 298 steps.
At t = 1.6, 151380 cells, fine 144864. G/L 0/0, shape 1.320045e-12, signed -1.320062e-12.
Shape/reference 1.852821e-11, coarse band 0, finest sign volumes 0.000/0.000.
Last scheduled projection counters 1.6,0,0,0.
Matched steps and write time True

MEASURED for Section 79. All five additional checks
completed with G/L 0/0 and relative shape within
10⁻¹⁰. The 48 projected relative shape 1.852821 ×
10⁻¹¹ agrees with the earlier transfer.

Before launching the two pairs in Section 80. Use
a50c4547 drivers and settings with the same binary.
Prioritize deformation during the remaining time.

Before AmrWallPlain Deformation at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

The shared M4 runner references Section 79 for
the extended transfer. The non-translation criteria
for each of these four runs are Section 80. The
translation limit applies only to translation.

MEASURED. 1046 steps.
At t = 1.49759219944, 250433 cells, fine 248760. G/L 3708/804, shape 0.9765044, signed +0.7278135.
Shape/reference 1.311429, coarse band 0, finest sign volumes 3708.000/804.000.
At t = 3.0, 205332 cells, fine 197216. G/L 286/408, shape 0.1538617, signed -0.03726751.
Shape/reference 0.1553901, coarse band 0, finest sign volumes 286.000/408.000.

Before AmrWallProjection Deformation at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

### An analytical check while the two Section 80 pairs run

DERIVED. Consider cubic samples in units h, a constant
foot displacement (d,0,0) with d = 1/4, r = R/h = 9.6,
s = x − d, z₀ = r + 0.26 + z/4. Use exact old data
B = P = Q(A), G = A/r and Q(A) = (|A|² − r²)/(2r).
Compare A = (s − k y², 4y, z₀) and A = (s, 4y, z₀ + k s²).
Both maps have determinant one. Throughout [−1,1]³
their third coordinate exceeds r. The gas is exact
everywhere in the departure cube. No boundary or mesh
transfer is involved. These local profiles test a sign
guarantee under strong strain, without assuming that
the prescribed reversed flow produces them.

Before the unit check using astra_gas_stencil.py with
the unpenalized ridge_fit_deformation.py operator.
At k = 0 both steps must be exact. At k = 20 expect
the original fit to generate liquid in both examples.
The mixed moment coefficient 7/13 predicts a bias
−7kd/(13r) for the first. In the second the pure
fourth power predicts −3k²d²(1−d²)/(2r) for both
interpolants. Tensor should be exact in the first
example. The mapped values should be exact in both
examples because A is quadratic. In the second case
the fitted gradient should give a negative projected
value even with this exact map. Require every predicted
sign, the mapped values on all 27 centers, the direct
bias and the fitted gradient to absolute 10⁻¹⁰.
A discrepancy rejects the corresponding derivation.
Use one thread between solves or after they finish.
Source a50c4547 plus this unit script.

MEASURED for the gas stencil check between the two
deformation and shear pairs. All assertions passed.
The table reports ψ/h. The two examples give a
counterexample to a local sign guarantee for the
original and the selected transport. This test is
independent of how often the state can occur.

| Map | Exact | Fit | Tensor | M | Projection |
|---|---|---|---|---|---|
| Affine | 0.263521 | 0.263521 | 0.263521 | 0.263521 | 0.263521 |
| Transverse | 0.263521 | −0.016928 | 0.263521 | 0.263521 | 0.263521 |
| Aligned | 0.263521 | −3.398589 | −3.398589 | 0.263521 | −0.556670 |

In the last row B is negative enough that M + B |∇M|²
is negative. This is the numerator of the projected
value. Even perfect material positions would leave
the error in this example. The example uses a local
map on an interior stencil, with no assertion of a
global periodic or wall-compatible extension.

MEASURED. 1046 steps.
At t = 1.49759219944, 246065 cells, fine 243768. G/L 1688/630, shape 0.3729005, signed +0.2443787.
Shape/reference 0.5007992, coarse band 0, finest sign volumes 1688.000/630.000.
At t = 3.0, 205409 cells, fine 197304. G/L 164/289, shape 0.09545314, signed -0.03216718.
Shape/reference 0.0964013, coarse band 0, finest sign volumes 164.000/289.000.
Last scheduled projection counters 2.9996865,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before AmrWallPlain Shear at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 703 steps.
At t = 1.51606938166, 235523 cells, fine 231720. G/L 429/150, shape 0.1436491, signed +0.06881617.
Shape/reference 0.1560873, coarse band 0, finest sign volumes 429.000/150.000.
At t = 3.0, 190331 cells, fine 180072. G/L 4/16, shape 0.005986463, signed -0.001181292.
Shape/reference 0.006046165, coarse band 0, finest sign volumes 4.000/16.000.

Before AmrWallProjection Shear at finest 64 on 8 ranks, M4.
Use the Section 79 criteria and 78929523 binary.

MEASURED. 703 steps.
At t = 1.51606938166, 235012 cells, fine 231136. G/L 237/53, shape 0.06816717, signed +0.05433285.
Shape/reference 0.07406957, coarse band 0, finest sign volumes 237.000/53.000.
At t = 3.0, 190401 cells, fine 180152. G/L 16/21, shape 0.006390944, signed -0.0001027789.
Shape/reference 0.006454679, coarse band 0, finest sign volumes 16.000/21.000.
Last scheduled projection counters 2.998937,0,0,0.
Matched steps and write time True
Matched steps and write time True

Before the final Section 80 comparison. Use the same
time-matched 1.497592 and 3.0 bins, 192 samples per
diameter and 200 forward steps on 1/64. Use one core.
Require the independent integrals and steps as above,
the same time labels for both methods and directly
written final geometry. Require the paired settings
in each run to differ only in SL_RECONSTRUCTION and
SL_CORRECTION. Require the original 56 commands from
astra_reproduce.py unchanged and 12 distinct cubic
commands from the new --wall option, including the
single diagnostic with balancing off. Test the reader
on the completed cases. Any mismatch invalidates the
corresponding comparison. No further solves.

MEASURED for Section 80. The original 56 commands were
byte-identical and the 12 additional commands were distinct.
All paired token and geometry checks passed for the three
eight-rank cases with the extended wall fit. The deformation
sign counts did not change from the original transfer at
either write. Among 3,706,160 forward samples the volume,
excess and missing estimates matched the original transfer
exactly in all four comparisons. Both independent errors
fall at both writes. Near T/2, excess fell from 0.7485557
to 0.2479876, missing from 0.2761313 to 0.2589980.
At return the corresponding pairs were 0.0518125 to
0.0269982 and 0.0989156 to 0.0690009. These comparisons
use C and V from the actual last step. The 64 deformation
wall times were 842 and 1442 seconds. Summed process RSS
samples in the four-run sequence peaked at 5,362,068 KiB.

Shear G/L was 429/150 to 237/53 near T/2 and 4/16
to 16/21 at T. Both shape criteria passed, with the
same increase at T as before. The shear wall times were
727 and 1137 seconds. Relative translation shape was
4.8095 × 10⁻¹³ and 3.0316 × 10⁻¹³ with 0/0 wrong
signs in both arms. Extended transfer restores the 64
translation accuracy without affecting the measured
deformation errors. The evidence for that combination
in the two reversed flows is limited to 1/64, eight ranks.

Decision. Retain the optional correction for study on
cubes. The unmodified original value fit with projection
failed Section 72. The two-token candidate improves
both deformation counts against Plain but the all-gas
example and the measured excess rule out a no-generation
claim. Leave the default unchanged. The solver comparison
at 128³ remains open. At 07:51 CET all three Lichtenberg
partitions still reported down. The study ledger had no
active jobs and 387.51 of the authorized 5000 CPU hours
allocated, including failed and cancelled jobs.

Before closing the report. Require byte-identical output
from the cached 32, 48, 64 table reader, the 16 wall
measurements and four independent volume rows from the
cached --wall reader, all local report links to resolve,
the solver, libraries and cases unchanged from ba18d986,
and a clean diff check. Use one thread, no new solver
or prototype study.

MEASURED. The cached main table is byte-identical.
All 16 wall measurements and all four forward rows
read back. All 13 local report links resolve. There
are no source differences from ba18d986 under src,
cases or applications. The whitespace check passed.
All four queued solves in Section 80 finished, with
no process left to monitor.
