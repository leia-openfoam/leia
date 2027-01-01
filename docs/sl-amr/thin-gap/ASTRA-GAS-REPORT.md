# Gas interpolation before the sheet reaches a cell

**Decision.** Keep `gasTrough` as an experimental reconstruction.
It meets the [five uniform-mesh tests](HANDOVER-ASTRA.md#5-the-limits-of-a-solution)
and reduces both generated and lost liquid at maximum deformation
on all three meshes. The margin at 64³ is small. Another 16 generated
centers would fail the half-baseline test. The sheet still gains
liquid, the reversal loses more liquid and polyhedral shear diverges.

## Where the improvement comes from

MEASURED. The [first study](ASTRA-REPORT.md) found that initially
positive samples often contribute a negative value to ψ where the
transport creates liquid. Negative weights in repeated interpolation
allow this sign change. The earlier treatment of the whole stencil
also removed liquid from the sheet. Here the upwind estimate can
act only while every sample in the stencil is still gas or zero.

Two changes separate the candidate from the handover baseline.
The existing tensor interpolant uses the compact quadratic in
each coordinate where the local centers form a complete lattice.
The new step uses the residual of the quadratic least-squares fit
to decide how much to raise a low departure estimate in gas.

The following prototype counts isolate the two changes at T/2.
Split the initial ψ into its positive and negative parts. At each
step use the decision and weight from the full field for both parts.
Count a generated center when the negative contribution of the
initial gas exceeds the magnitude of the contribution of the
initial liquid. The sum of both transported parts reproduced the
full update to a mean absolute discrepancy below 2 × 10⁻¹⁵.
This measures contributions along each computed trajectory. Changing
one input can also change the decisions.

| N | Plain | Tensor | Tensor with gasResidual | Tensor with gasTrough |
|---:|---:|---:|---:|---:|
| 32 | 981 | 648 | 580 | 577 |
| 64 | 3221 | 1848 | 1615 | 1633 |
| 128 | 6162 | 3734 | 3597 | 3509 |

At 64³ the tensor interpolation accounts for 1373 of the reduction
of 1588 in this count. The one-sided gas step contributes another
215. Fewer such centers alone do not ensure fewer losses. The
two-sided gas rule gives the lowest count in this row.

## The departure value

DERIVED. Let P be the existing `cubicLatticeTensorInterpolant`
estimate at displacement d from the center c. The parent uses
the existing wall treatment and falls back to the least-squares
fit off the lattice. Let rᵢ point from c to each neighboring cell
center, h be the shortest nonzero center spacing on this stencil
and e² the mean squared residual of its center-constrained
quadratic fit, with weights 1/|rᵢ|². The level set has length units.

    uᵢ = max(0, d · rᵢ) / |rᵢ|²
    U  = ψ_c + min(1, |d|/h) Σ uᵢ (ψᵢ − ψ_c) / Σ uᵢ
    b  = e² / (e² + h²)
    gasResidual = P + b (U − P)
    gasTrough   = P + b max(0, U − P)

Use U = ψ_c if the directional weights sum to zero. Retain P for
a negative sample anywhere in the old point stencil, a wall tensor,
a reduced fit or zero displacement. Boundary samples enter the sign
test. Only physical cell centers enter e² and U, including centers
across processor boundaries. Both dimensions use the same code.
For exact quadratic data the residual vanishes in exact arithmetic.

The one-sided rule leaves P unchanged when U is lower. It still
allows a negative result on an all-gas stencil. It supplies neither
a sign guarantee nor a discrete volume balance. No limiter, clipping,
reinitialization, filter or adjustable gain enters these runs.

## What changes in the solver

MEASURED. The write nearest T/2 on 64³ is at t = 1.497592, after
starting a sphere of radius 0.15 in the unit box. The traced
reference has 3569 liquid centers and indicator volume 0.7520 V₀,
where V₀ is the initial volume. A generated center has ψ < 0 and
ψ_ref ≥ 0. A lost center has ψ ≥ 0 and ψ_ref < 0.

| Reconstruction | Generated | Lost | Excess / V₀ | Missing / V₀ | Signed error / V₀ | V / V₀ |
|---|---:|---:|---:|---:|---:|---:|
| Plain | 3733 | 742 | 0.8744 | 0.1195 | +0.7549 | 1.5069 |
| gasResidual | 1842 | 672 | 0.3913 | 0.0578 | +0.3335 | 1.0855 |
| gasTrough | 1851 | 518 | 0.4130 | 0.0524 | +0.3606 | 1.1126 |

Excess and missing liquid integrate the positive and negative parts
of α − α_ref separately. They include partly filled cells. Half the
sum of shape and signed error gives excess, half their difference
gives missing liquid. Both fall relative to plain. The two-sided
rule gives slightly less excess but loses 2953 centers at 128³,
145 more than plain. This fine-mesh result ruled it out.

The existing tensor reconstruction alone gave 2063/548 on 64³
and 5054/2093 on 128³ (STATUS.md at 98c57dab, Section 11.49).
The comparison with that earlier solver study is indirect.
On 64³ the new gas step removes another 212 generated centers
and reduces losses by 30. On 128³ it reduces generation further
at the cost of more losses relative to tensor alone.

The prototype predicted 1841/524 and 4734/2221 on the two finer
meshes. The corresponding solver counts differ by at most ten
centers in each column. The following counts use the same reported
times for each pair of solver runs.

| N | Plain at T/2 | gasTrough at T/2 | Plain at T | gasTrough at T |
|---:|---:|---:|---:|---:|
| 32 | 1069/190 | 634/124 | 97/112 | 89/179 |
| 64 | 3733/742 | 1851/518 | 298/380 | 366/656 |
| 128 | 8238/2808 | 4730/2217 | 632/1162 | 713/2280 |

## Which centers change sign

MEASURED. An independent comparison traces just the centers with
different signs in the plain and gasTrough fields. In each row,
subtract the first count from the second to get the change in
generation, and the third from the fourth to get the change in
losses. All twelve differences match the full-field measurements.

| Write | N | False liquid removed | False liquid added | Liquid recovered | Liquid newly lost |
|---|---:|---:|---:|---:|---:|
| T/2 | 32 | 534 | 99 | 104 | 38 |
| T/2 | 64 | 2142 | 260 | 408 | 184 |
| T/2 | 128 | 5213 | 1705 | 1702 | 1111 |
| T | 32 | 60 | 52 | 20 | 87 |
| T | 64 | 155 | 223 | 78 | 354 |
| T | 128 | 351 | 432 | 164 | 1282 |

At T/2 on 64³ the candidate recovers 408 liquid centers and loses
184 that plain got right. The gain is an aggregate result. Reducing
losses at T/2 does not protect the returning drop. At T the same
case loses 656 centers compared with 380 for plain. Its missing
volume increases from 0.09376 to 0.17016 V₀ and the volume remaining
falls from 0.96565 to 0.92039 V₀. The larger loss on return occurs
on all three meshes.

## Verification and limits

MEASURED. In 3D translation the gasTrough shape errors at T are
4.046 × 10⁻¹³, 3.927 × 10⁻¹³ and 7.024 × 10⁻¹³, with no center
sign errors. In 64³ shear the ratios of candidate to plain shape
error are 0.544 near T/2 and 1.052 at T. The four- and eight-rank
runs match in steps and both sign counts in all three flows at
N = 32 and 64. Shape and signed errors agree to round-off. The
128-level runs used 96 ranks. The comparison at four and eight
ranks covers the two smaller resolutions.

The orders below use log₂ of the ratio of successive errors.
Generated and lost counts enter as G h³ and L h³. The fitted
gradient error uses the traced shell |ψ_ref| < h on complete
stencils. Its root mean square increases with refinement in
deformation even though the shape error decreases.

| gasTrough error | 32 to 64 | 64 to 128 |
|---|---:|---:|
| Deformation, generated at T/2 | 1.45 | 1.65 |
| Deformation, lost at T/2 | 0.94 | 0.90 |
| Deformation, excess volume at T/2 | 0.97 | 1.41 |
| Deformation, missing volume at T/2 | 0.76 | 0.55 |
| Deformation, shape at T/2 | 0.95 | 1.29 |
| Deformation, gradient L2 at T/2 | −0.18 | −0.20 |
| Deformation, shape at T | 0.95 | 1.45 |
| Shear, shape at T/2 | 1.97 | 1.96 |
| Shear, shape at T | 2.68 | 2.76 |

The initial R/h is 4.8, 9.6 and 19.2. Only the fine mesh clears
10. The runs use static meshes, prescribed velocity, CFL 0.3,
the quadratic initial sphere and the Detrixhe–Aslam indicator.
They do not measure adaptive transfer, pressure jumps or spurious
currents.

The 2D translation regression uses zero-gradient boundary data.
Each of the three runs on eight ranks matches plain at every write
in every non-timing column. The shape errors are 0.012930, 0.00077161
and 0.0000090856, with successive orders 4.07 and 6.41. The signed
volume orders are 4.77 and 6.10. These are ratios over two intervals.

All three polyhedral shear meshes use corrected Laplacians and
snGrad, the Helmholtz projection and one non-orthogonal corrector.
The hexahedral runs use zero non-orthogonal correctors. The table
gives the step at divergence. The middle plain repeat also failed
at step 177. There is no final error, order or noise floor on
these meshes.

| Maximum size | Cells | Ranks | Plain | gasResidual | gasTrough |
|---|---:|---:|---:|---:|---:|
| 0.08 | 8947 | 8 | 191 | 195 | 191 |
| 0.04 | 49911 | 8 | 177 | 178 | 177 |
| 0.02 | 347073 | 64 | 165 | 166 | 166 |

These failures prevent a recommendation for general meshes. That
assessment would change with completed runs on matching polyhedra,
a measured null spread and small, decreasing errors. A claim of
improved recovery also requires reducing the losses and missing
volume at T.

## Reproduction

The [log](ASTRA-LOG.md) records predictions before execution,
failed alternatives, the diagnostic correction and the matched
controls. The tables for [gasTrough](TROUGH-TABLES.md) and
[gasResidual](GAS-TABLES.md) give the errors, gradients, steps,
times and orders. Both classes use the existing reconstruction
selector and leave the default unchanged. Solver sources are
194a0507 for gasTrough and 579938c4 for gasResidual.

Use the [build instructions](ASTRA-REPORT.md#reproduction) from
the clone root. The following commands run the prototype first.
Use separate allocations for the two solver runs on the cluster.

```bash
d=docs/sl-amr/thin-gap
export OMP_NUM_THREADS=8
studies/astra 64 deformation trough
studies/astra 64 deformation troughSplit
export OMP_NUM_THREADS=1
bash "$d/astra_case.sh" Plain Deformation 64 8 Repeat
bash "$d/astra_case.sh" Trough Deformation 64 8 Repeat
cases=(studies/slAmr/astra{Plain,Trough}Deformation8Repeat/3Ddeformation_00001)
python3 "$d/astra_exchange.py" "${cases[@]}"
python3 "$d/astra_measure.py" "${cases[@]}" > studies/astra-pair-64.csv
```

For the prototype split, use `split`, `parentSplit` and `gasSplit`
for the other three columns. For the solver repeat the matrix of
the first study with Trough or Gas in place of Mixed. Use core
binding on the cluster for Trough and its controls. Use the same
three size labels for Circle and Poly as in the first study. Give
`astra_results.py --trough` or `astra_results.py --gas` disjoint
CSV files from the three uniform 3D flows, including the plain
controls and the four-rank checks. The table script checks the
handover criteria and, for Trough, both sign counts and both error
volumes at T/2 on every mesh.
