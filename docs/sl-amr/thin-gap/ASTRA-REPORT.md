# Why the transport generates liquid at a thin sheet

**Decision.** Keep `residualUpwind` experimental. It passes the five
uniform-mesh checks in [the handover](HANDOVER-ASTRA.md#5-the-limits-of-a-solution).
It still generates liquid, removes most of the drop in the 64³ reversal
and fails in polyhedral shear. Leave the default unchanged.

## What changes at the sheet

MEASURED. On 64³ cells at the nearest write to T/2, the reference has
3569 liquid centers. The following numbers use the same time and
indicator for both arms. V₀ is the initial indicator volume.

| Reconstruction | Generated | Lost | Excess / V₀ | Missing / V₀ | Signed error / V₀ | V / V₀ |
|---|---:|---:|---:|---:|---:|---:|
| Plain | 3733 | 742 | 0.8744 | 0.1195 | +0.7549 | 1.5069 |
| Mixed | 1534 | 1756 | 0.3284 | 0.3109 | +0.0175 | 0.7695 |

Generated centers have ψ < 0 and ψ_ref ≥ 0. Lost centers have ψ ≥ 0
and ψ_ref < 0. The volumes measure local
differences in α, including partially filled cells. Integrating the
positive and negative parts of α − α_ref separately gives the excess
and missing volumes. The traced sheet itself holds only 0.7520 V₀
after evaluating the indicator on this mesh. Cancellation of local
errors accounts for the small signed error of the mixed arm.

After reversal the mixed arm retains 0.00235, 0.30864 and 0.56412 of
V₀ at N = 32, 64 and 128. At 64³ the plain arm retains 0.96565.
The return at N = 32 leaves only eight of 459 exact liquid centers.

## What produces the sign errors

DERIVED. A quadratic evaluated off center can assign a negative
weight to a positive sample. For nodes −h, 0 and h, the weights at
0.2h are −0.08, 0.96 and 0.12. Applying them to 0.30, 0.01 and
−0.02 gives −0.0168. This value lies in the old range. To establish a
sign error one must also know the reference at the departure point.

MEASURED. Two prototype diagnostics separate this mechanism from
its accumulation. Both use the same quadratic sphere and RK4 traces
as the original cube prototype.

1. With the linear plain operator A over the first half of the flow,
   transport max(ψ₀,0) and min(ψ₀,0) separately. Their sum recovers Aψ₀
   with mean absolute discrepancy below 7 × 10⁻¹⁶. At 64³ the initially
   positive samples make a negative contribution in 3497 of the 3734
   generated cells. In 656 the liquid contribution alone is nonnegative.
   The negative gas contribution exceeds the magnitude of the liquid
   contribution in 92.3%, 86.3% and 74.7% of generated cells at N = 32,
   64 and 128. This accounting applies to plain. It does not identify
   the distance of the contributing samples.
2. Start one step before T/2 with the traced solution. Plain generates
   18, 18 and 50 centers on these meshes. Every generated value lies inside
   the old stencil range. Mixed generates 8, 0 and 8 but loses 70, 378 and 428,
   compared with 0, 6 and 16 lost by plain. The step uses the prototype
   increment in effective time. Its input has no interpolation history.

HYPOTHESIS. Repeated interpolation amplifies the effect of signed
weights when steep gas profiles approach a thin sheet. Values below
the global initial minimum are evidence of distortion. The last-step
test rules out such an undershoot as a necessary condition for a
wrong sign. A single step also suffices to expose the extra losses
of the candidate.

## The experimental reconstruction

For the existing quadratic P, let e² be the mean squared residual at
the neighboring cell centers with weights 1/|rᵢ|². The displacement rᵢ
is measured from the arrival center. Let h be the shortest nonzero
center spacing in that stencil, d the departure displacement, and
g the fitted gradient at the center. The level set has length units.

    uᵢ = max(0, d · rᵢ) / |rᵢ|²
    U  = ψ_c + min(1, |d|/h) Σ uᵢ (ψᵢ − ψ_c) / Σ uᵢ
    b  = e² / (e² + h² √(1 + |g|²))
    ψ_new = P(d) + b (U − P(d))

If Σ uᵢ vanishes, use U = ψ_c. The residual vanishes for quadratic
data on a full-rank fit. The upwind estimate is convex but can weight
gas across the sheet. The blend has no conservation or sign guarantee.
The implementation uses the existing point stencil across processor
boundaries in both dimensions. It retains the wall tensor estimate
and the original evaluation for lower-order fits. The tests use no
limiter, bound, clipping, smoothing or reinitialization.

## Verification and limits

MEASURED. In the 3D translation the sphere leaves the box. At T the
shape error uses the remaining reference liquid as denominator.
Both give 1.509 × 10⁻¹¹, 3.205 × 10⁻¹¹ and 1.611 × 10⁻¹¹
at N = 32, 64 and 128. No center has the wrong sign. In reversed shear
at N = 64 the ratios of mixed to plain shape error are 1.002 at T/2
and 1.038 at T. Across all three flows the mixed runs on four and
eight ranks agree in step and sign counts at N = 32 and 64. The
shape and signed errors agree to round-off. N = 128 uses 96 ranks
for both arms. There is no four- versus eight-rank check at 128.

On the 32 to 64 and 64 to 128 intervals, respectively, mixed gives
the following observed orders. The counts enter as G h³ and L h³.

| Quantity | 32 to 64 | 64 to 128 |
|---|---:|---:|
| Deformation, generated at T/2 | 1.07 | 1.67 |
| Deformation, lost at T/2 | 0.49 | 0.54 |
| Deformation, excess volume at T/2 | 0.66 | 1.54 |
| Deformation, missing volume at T/2 | 0.19 | 0.27 |
| Deformation, shape at T/2 | 0.45 | 0.79 |
| Deformation, shape at T | 0.50 | 0.65 |
| Shear, shape at T/2 | 1.87 | 1.97 |
| Shear, shape at T | 3.55 | 2.84 |

At 128³ the mixed arm generates 3847 centers and loses 9671 at T/2.
The signed volume error changes from +0.0175 at 64³ to −0.1454 at
128³. Its magnitude increases on the finer mesh as the excess volume
falls faster than the missing volume. The mixed shape error at T/2
is 0.371, above the plain error of 0.318. Plain
generates 8238 centers and loses 2808. The reduction in excess volume
is smaller than the additional loss on this mesh.

These are finite-resolution comparisons. At radius 0.15 the initial
R/h is 4.8, 9.6 and 19.2. Only the fine mesh exceeds 10. The sheet
thickness can fall below h even there. The runs use static meshes
and prescribed velocity. They do not measure pressure jumps,
spurious currents, adaptive mesh transfer or two-phase coupling.

### Regression on other meshes

Both arms in the 2D translation with zero-gradient boundary data
give identical non-timing CSV entries at every write on eight ranks.
The final relative shape errors are 0.012930, 0.00077161 and
0.0000090856 at N = 32, 64 and 128. The successive orders are 4.07
and 6.41. The signed volume errors are +0.010904, +0.00039841 and
+0.0000058148 with orders 4.77 and 6.10. These are ratios over two
intervals. The boundary data differ from the 3D translation test.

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

The polyhedral regression uses corrected Laplacians and snGrad,
one non-orthogonal corrector and the Helmholtz projection. The hex
runs use zero non-orthogonal correctors. The polyhedral meshes were
generated separately. The repeated middle plain run diverged at the
same step, so no final mesh-noise estimate is available. The final
fields on the two coarse meshes do not support a concentration of
large |ψ| on stencils with at most nine neighbors. This leaves the
origin of the polyhedral failure open.

For a further comparison I would measure excess and missing volume
separately at both writes and check how much of the drop returns.
A repeat on identical polyhedra with a completed null arm and decreasing
small errors would overturn the polyhedral result. The current evidence
supports keeping the default in place.

## Reproduction

The [log](ASTRA-LOG.md) gives the predictions and falsifiers, including
the retraction of the first polyhedral sweep. The [tables](ASTRA-TABLES.md)
give the counts, errors, gradients, times, steps and orders. All solver
runs use OpenFOAM v2606 and `leiaSemiLagrangeLevelSetFoam`. The library
source is 139bad5f. The corrected controls for polyhedra are in dbc04f84.
The solver selection for plain is `cubicLatticeWallTensorKeptInflow`.
Only the reconstruction changes between the two arms.

From the clone root, with Snakemake available, build and run the
prototype checks and one solver case as follows. The launcher
refuses to overwrite a case. Use a fresh study suffix for a repeat.

```bash
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc" && . ./etc/leia-env.sh
export WM_NCOMPPROCS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
./Allwmake -j
d=docs/sl-amr/thin-gap
mkdir -p studies
g++ -O3 -march=native -fopenmp "$d/astra.cpp" -o studies/astra
OMP_NUM_THREADS=8 studies/astra 64 deformation split
OMP_NUM_THREADS=8 studies/astra 64 deformation one
OMP_NUM_THREADS=8 studies/astra 64 deformation mixed
bash "$d/astra_case.sh" Mixed Deformation 64 8 Repeat
```

The arguments are arm, flow, size label, MPI ranks and optional suffix.
For each of Deformation, Shear and Translation use Plain and Mixed at
32 and 64 on eight ranks and at 128 on 96 ranks. Add Mixed on four
ranks at 32 and 64. Use one allocation per large case. The completed
Plain cases at 128 used `ASTRA_CPU_BIND=cores` with suffix `Bind`.
The other cluster cases used `none`. Use Circle on eight ranks at
all three sizes for the 2D regression. For Poly use 8, 8 and 64 ranks
with suffix `V2` and an additional Plain repeat at size label 64.
The launcher checks the rendered maximum cell size.

Read only the three uniform 3D flows with `astra_measure.py`.
Pass disjoint lists of completed reconstructed case directories as
arguments. For example, on the laptop start with the following
eight-rank cases. Collect one CSV per list and run the table script
once with all the four-, eight- and 96-rank cases together.

```bash
cases=(studies/slAmr/astra{Plain,Mixed}Deformation8/3Ddeformation_0000{0,1}
       studies/slAmr/astra{Plain,Mixed}Shear8/3Dshear_0000{0,1}
       studies/slAmr/astra{Plain,Mixed}Translation8/3Dtranslation_0000{0,1})
python3 "$d/astra_measure.py" "${cases[@]}" > studies/astra-part-1.csv
# After collecting all remaining cases in studies/astra-part-*.csv
python3 "$d/astra_results.py" studies/astra-part-*.csv > "$d/ASTRA-TABLES.md"
python3 "$d/astra_stencils.py" studies/slAmr/astraMixedPoly8V2/3Dshear_0000{0,1}
```

Here `cases` is a Bash array of case paths. The table script checks
the paired write times, step counts, reference counts, reported bounds
of α and rank comparisons. For Circle and Poly use the final
`E_GEOM_ALPHA_REL` and `E_VOL_ALPHA_SIGNED_REL` in the solver CSV
only if `foam_log_state.sh` reports completion. Compare Circle with
`compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`.
