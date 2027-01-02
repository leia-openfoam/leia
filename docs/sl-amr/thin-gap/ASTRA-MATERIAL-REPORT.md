# How much liquid does the quadratic step add to a thin sheet?

On 64³ uniform cubes the tensor interpolant with material projection
reduces generated liquid centers from 3,733 to 1,651 and lost centers
from 742 to 558 near maximum stretch. On cubes refined by blastAMR to
the same finest spacing the counts fall from 3,708 to 1,688 and from
804 to 630. Both errors also fall at return in deformation.

**The candidate still creates liquid.** On uniform cubes the computed
volume is within 0.63% of the initial sphere near maximum stretch,
yet the excess and missing volumes each amount to about a quarter
of that sphere. The material projection also produces a negative
value on a manufactured stencil filled entirely with gas. Keep
the default unchanged.

## What produces liquid in the gas?

The reference sphere has ψ < 0 inside. Write the initial field as
ψ₀ = ψ₀⁺ + ψ₀⁻, with ψ₀⁺ = max(ψ₀, 0). The baseline step is linear
for the prescribed feet and deformation boundary conditions. Denote
the sequence of steps to maximum stretch by S. The two transported
terms Sψ₀⁺ and Sψ₀⁻ therefore add to the numerical solution.

**Measured.** At 64³ in the baseline prototype, Sψ₀⁺ is negative in
3,497 of the 3,734 false liquid centers. In 3,221 its magnitude exceeds
that of Sψ₀⁻. In 656 the contribution from initially liquid samples is
nonnegative. The mean absolute defect of the sum is 5.34 × 10⁻¹⁶.
See [Sections 2 and 10 of the experiment log](ASTRA-LOG.md).

**Interpretation.** The quadratic formula uses signed weights. A large
positive sample entering with a negative coefficient lowers the value
at the foot. The flow brings steep gas profiles close to each other.
A new negative value can lie inside the old range, so excessive depth
is a symptom and a possible amplifier. It is an incomplete explanation
of how a center changes phase. This accounts for a specific numerical
history. It does not imply that changing all the positive initial
values would preserve that history.

**Derived.** For a scalar interpolation operator I exact on quadratics,
take the data 1, 0, 0 at −h, 0, h. The unique quadratic through them
has value −1/8 at h/2. Hence exact reproduction on arbitrary samples
cannot also preserve the sign of all nonnegative triples. Adding
a small positive constant gives strictly positive samples and the same
failure. The interpolating polynomial is itself negative there. The
example concerns a condition on the samples alone. Whether the
thin-sheet target can be met for the restricted family of transported
fields remains open.

## What changes in the solver?

Keep the quadratic initial ψ, velocity, feet, time-step law, point
stencil, phase indicator and adaptive mesh settings. Two dictionary
choices distinguish the uniform candidate from Plain.

| Choice | Plain | Projection |
|---|---|---|
| `SL_RECONSTRUCTION` | `cubicLatticeWallTensorKeptInflow` | `cubicLatticeTensorInterpolant` |
| `SL_CORRECTION` | `direct` | `materialProjection` |

The parent interpolant evaluates a tensor product of quadratics on
a complete cubic stencil. It uses the parent wall treatment at a
physical boundary and the quadratic least-squares fit at a level
transition. The derivative fit stays the same. The change to the value
interpolant matters. In a controlled 64³ prototype comparison using
the same scalar projection, the original fit on both the scalar
and the labels gave 3,010 generated and 740 lost centers. Changing the label interpolant alone gave 2,854 and
726. Changing the direct scalar alone gave 1,712 and 578. Using
the tensor interpolant on both gave 1,649 and 558. See Section 72
for the analytical composition used to isolate the two effects.

### Two ways of evaluating the same quadratic

Let Q be a quadratic in material coordinates A, with symmetric Hessian
H and G = ∇Q(A). Write D = A − x and G₀ = ∇Q(x).
Initially A = x. For an interior foot with d = foot − x, the labels
advance as D_new = I(D) + d and G_new = I(G).
The fields are initialized from local fits to ψ. The correction does
not query the sphere center, radius, exact solution or a distant cell.
For the same linear interpolation I at one foot, define

    C(u,v) = I(u · v) − I(u) · I(v).

Because I preserves constants, the expansion of Q around I(A) gives

    I(Q(A)) − Q(I(A)) = C(A,G)/2.

For an exact quadratic fit, C(x,G₀) vanishes. Symmetry of H makes
C(A,G₀) = C(x,G). Thus C(A,G) = C(D,G + G₀). The second expression
vanishes directly for spatially constant displacement, including
translation. This form avoids relying on cancellation of two noisy
fits for the translation check.

The interior step advances the direct scalar B and a second scalar P,
both initially ψ₀. It evaluates a mapped estimate M and reports ψ.

    B_new = I(B)
    P_new = I(P) − C(D,G + G₀)/4
    M_new = 2 P_new − B_new
    ψ_new = B_new + (M_new − B_new)/(1 + |∇M_new|²)

In an interior stencil with M = Q(A), these equations give
M_new = I(M) − C(D,G + G₀)/2 = Q(I(A)).
To obtain the reported ψ, minimize δψ² + |δx|² subject to
B + δψ = M + ∇M · δx. Both ψ and x have length units. Rescaling
ψ changes this metric. No weight was fitted to the test case.

The code stores B − P and P − ψ. It transports D and G at the
same feet. The registry holds G₀ and its fitted derivative H₀. At physical
wall cells the scalar histories coincide. The wall update for
D and G − G₀ uses face fluxes of the foot displacement, with
increments d and H₀ d for d = foot − x. This treatment matters
in shear. The [implementation](../../../src/leiaLevelSet/semiLagrangian/materialProjectionCorrector.C)
is selected at run time. No reinitialization, filter, smoothing,
value bound or tuned gain was selected. The code retains the
parent's safety check. The reported cap counters were zero.

The identity is local. Boundary closure, adaptive transfer and
imperfect fits can break the exact material-coordinate interpretation.
In particular, at finest spacing 1/64 on blastAMR the volume-weighted
RMS error in the stored G₀ reaches 0.04875 near maximum deformation.
That error warrants separate attention before extending this approach.

### Which contribution changes?

Section 70 holds the projection coefficient fixed at its value for the
unsplit field. The transport of each scalar history, including the
material gradient, is then linear in the initial ψ for the prescribed
displacements. Apply it separately to ψ₀⁺ and ψ₀⁻. The recombined
fields have mean absolute errors below 5 × 10⁻¹⁵ in all three prototype
runs. Count a gas contribution as dominant in a false liquid center
when its negative exceeds the magnitude of the liquid contribution.

| N | Direct G | Direct gas dominant | Projected G | Projected gas dominant | G removed | New G |
|---|---|---|---|---|---|---|
| 32 | 708 | 648 | 526 | 464 | 192 | 10 |
| 64 | 2065 | 1848 | 1649 | 1463 | 424 | 8 |
| 128 | 5066 | 3734 | 3920 | 2842 | 1148 | 2 |

The direct field here uses the tensor interpolant. At 64³ the mean
increase in ψ in the 424 corrected centers is 0.03901 from gas and
0.00079 from liquid. The gas term also accounts for most remaining
false signs at maximum stretch. By T only 13 of the remaining 137
are dominated by gas. The two times measure different errors.

One limitation follows from the sign of the two estimates. If both
are negative, every convex combination remains negative. At 64³
there are 386 such jointly wrong gas centers and 326 jointly missed
liquid centers at maximum stretch. Adjusting the coefficient alone
cannot correct those signs (Section 63).

### Can an entirely gaseous stencil give a liquid value?

Yes, even with exact material positions. The following two local
examples start with the correct sphere profile on a deformed grid
of material positions. They isolate one step. They do not model
how often these positions occur in the reversal test.

Measure lengths in cell widths and take r = 9.6, d = 1/4,
s = x − d and Z = r + 0.26 + z/4. The foot is (d,0,0).
Take Q(A) = (|A|² − r²)/(2r), B = P = Q(A) and G = A/r.
Consider two maps with k = 20,

    A₁ = (s − k y², 4y, Z)
    A₂ = (s, 4y, Z + k s²).

Each has determinant one. Throughout [−1,1]³ the last coordinate
is at least r + 0.01. Thus the entire departure cube is in the gas.
The exact value at the foot is 0.263521 for either map.

For A₁ the fit assigns part of the mixed term xy² to the slope
in x. By parity this slope is the only nonzero coefficient in
the fit of xy². Its value is Σw x²y² / Σw x² = 7/13 with
w = 1/(x² + y² + z²) on the 26 neighbors. The bias at the foot
is −7kd/(13r). Tensor uses the three samples on the x axis
and avoids the transverse contribution.

For A₂ even the three samples along x give the wrong sign.
At −1, 0, 1 the powers x⁴ and x³ have the same values as x²
and x, respectively. Their contributions to the interpolated
(x − d)⁴ at d sum with the lower powers to −3d²(1 − d²).
The bias in Q is therefore −3k²d²(1 − d²)/(2r).

| Map | Original fit | Tensor B | M | Projection |
|---|---|---|---|---|
| A₁ | −0.016928 | 0.263521 | 0.263521 | 0.263521 |
| A₂ | −3.398589 | −3.398589 | 0.263521 | −0.556670 |

The [unit check](astra_gas_stencil.py) uses the prototype's original
quadratic fit and evaluates the covariance on every stencil needed
for ∇M. Both maps are quadratic, so M is exact here. For A₂ the
fitted gradient has only a z component, (r + 0.26 + 7k/13)/(4r).
The numerator M + B |∇M|² is negative. Improving the accuracy
of the material positions alone cannot prevent this sign change.

## What the measurements separate

G counts liquid centers in exact gas. L counts gas centers in exact
liquid. For the physical volume test let V₀ = 4πR³/3. Trace equal
weights in the initial sphere forward with the prescribed
divergence-free velocity. Bin them at the actual write time and
sum the bins belonging to each adaptive cell. If wᵢ is the fraction
of markers in cell i and αᵢ the computed liquid fraction, define

    eᵢ = αᵢ Vᵢ / V₀ − wᵢ
    excess = Σ max(eᵢ,0)
    missing = Σ max(−eᵢ,0).

The sum of these errors is the shape discrepancy against the forward
quadrature. Their difference gives V/V₀ − 1. This test is independent
of evaluating the same phase indicator on the traced center field.
The [solver tables](ASTRA-CUBIC-TABLES.md) also give comparisons to
that indicator. The latter is the reference used in the handover.
Even with exact center values at 64³ in the prototype, the indicator
missed 0.25868 V₀ at maximum stretch (Section 60). This result
is specific to the traced field and supplies no general lower bound.

### Deformation at finest spacing 1/64

The paired solver runs used 1,046 steps. The nearest write to T/2
was at 1.4975922. The table uses 3,706,160 forward samples. The
full tables report sensitivity to reducing the sampling density.
All errors below are in fractions of the analytical initial volume.

| Mesh | Write | Method | G | L | Excess | Missing |
|---|---|---|---|---|---|---|
| Uniform | near T/2 | Plain | 3733 | 742 | 0.75942 | 0.26730 |
| Uniform | near T/2 | Projection | 1651 | 558 | 0.24393 | 0.25022 |
| Uniform | T | Plain | 298 | 380 | 0.05223 | 0.09608 |
| Uniform | T | Projection | 137 | 251 | 0.02846 | 0.06140 |
| blastAMR | near T/2 | Plain | 3708 | 804 | 0.74856 | 0.27613 |
| blastAMR | near T/2 | Tensor | 2033 | 578 | 0.36170 | 0.23940 |
| blastAMR | near T/2 | Projection | 1688 | 630 | 0.24799 | 0.25900 |
| blastAMR | T | Plain | 286 | 408 | 0.05181 | 0.09892 |
| blastAMR | T | Tensor | 299 | 666 | 0.05021 | 0.16208 |
| blastAMR | T | Projection | 164 | 289 | 0.02700 | 0.06900 |

![Excess and missing liquid along the folded sheet on blastAMR](data/figures/astra-amr-volume.png)

The [figure](astra_amr_figure.py) sums the positive and negative
errors separately along z. Much of the excess in Plain is concentrated
along the folded rim. All three methods miss liquid along the thin
part of the sheet.

The improvement relative to Plain includes a large contribution
from changing the value interpolant. Tensor alone on blastAMR
misses less liquid at maximum stretch than Projection. It misses
more on return and does not halve generation. At the same write
near T/2, Projection removes another 345 false liquid centers and
loses another 52 relative to Tensor. The claim of simultaneously
reducing both errors is relative to Plain.

With the [original normalization](PROJECTION-TABLES.md) on uniform
cubes, the signed error against the traced indicator falls from
+0.75494 to +0.25157 near T/2. In shear the shape error falls from
0.14644 to 0.06687 near T/2 and from 0.005474 to 0.003021 at T.
The 64³ translation error relative to the remaining volume is
4.41 × 10⁻¹³ with zero wrong signs. Four and eight ranks agree
on the sign counts in all three uniform runs. At the same finest
spacing in adaptive deformation, they agree on the sign counts,
cell counts and both integrated errors to the written precision.

The adaptive cases use the repository travel band, two refinement
levels, quadratic transfer, balancing, corrected Laplacians and
snGrad, and one nonorthogonal corrector. At the midpoint the
adaptive candidate has 246,065 cells against 262,144 uniform
cells. At T it has 205,409. The travel band fills most of this
small domain. The 32³ adaptive deformation case is fully refined
at both writes. These cases give little evidence for a speedup
from adaptivity. On eight laptop ranks the 64³ deformation run
took 408 s against 86 s on static cubes and 1,436 s against
787 s with blastAMR.

Some final writes contain ψ and α without a new C and V write.
At 1/64 in adaptive deformation the last geometry is at 2.9996865.
[The reader](astra_amr.py) checks sizes rank by rank, the change in
ψ and the volume reconstructed from α against the solver CSV.
These checks support using that geometry. They do not prove that
every cell index stayed fixed. Diagnostic counters in the solver
cover scheduled writes and can restart on a mesh change.

## What changes with refinement?

The local solver ladder uses finest spacings 1/32, 1/48 and 1/64.
The initial radius spans 4.8, 7.2 and 9.6 cells at those spacings.
These runs test the requested under-resolution. None reaches ten
cells per initial radius.
At each resolution, both meshes reduce generated and lost centers
in deformation relative to Plain at both writes. The 48 midpoint
counts halve exactly on uniform cubes (2,396 to 1,198) and blastAMR
(2,426 to 1,213). Both paired forward quadratures also show smaller
excess and smaller missing volumes at these writes. At 48 the sampling
lattice has 144 or 288 samples per sphere diameter to align its spacing
with the grid at return. Section 71 records the aliasing seen with
96 and 192. The reference does not supply an error bound.

For each adjacent pair let p = log(e₁/e₂)/log(N₂/N₁). The table gives
the observed p at maximum stretch. The first two errors sum the volumes
of whole cells with the wrong center sign. Shape compares indicators
in units of the analytical sphere volume. The RMS gradient error uses
the same fit on both fields in the reference shell.

| Mesh | N | G volume | L volume | Shape | RMS gradient |
|---|---|---|---|---|---|
| Uniform | 32 to 48 | 0.97 | 0.94 | 0.49 | 0.05 |
| Uniform | 48 to 64 | 1.89 | 0.68 | 0.96 | −0.53 |
| blastAMR | 32 to 48 | 0.94 | 0.76 | 0.44 | 0.03 |
| blastAMR | 48 to 64 | 1.85 | 0.51 | 0.94 | −0.53 |

These short intervals give no evidence of a converged gradient.
The sign volume of generated liquid at return on blastAMR has order
only 0.14 from 48 to 64. All paired projection sign counts and step
counts agree on four and eight ranks. Consult the full tables for
differences in the integrated measures.

### Adaptive shear

The factor-two limit is met. At the finest spacing, however, shape
error at T increases from 0.005986 to 0.006391. The corresponding
G/L counts increase from 4/16 to 16/21. All false liquid centers
are on the finest level and within h of the returning sphere. Their
mean distance from that surface is 0.039 h. None is adjacent to a
physical wall.

At the preceding write t = 2.998937, substituting only the uniform
M in the adaptive readout gives 7/10 in place of 28/17. Substituting
only the uniform B gives 29/17. Evaluating Q directly on the adaptive
labels gives 18/14. These checks use the same positions and only
complete finest stencils. The change in M explains most of the new
false signs in this comparison. Both the transported positions and
their relation to M are affected. These [diagnostics](astra_closure.py)
do not establish that one particular mesh-transfer change will remove
the errors.

### Translation through the outlet

All uniform runs and the adaptive 32 and 48 controls keep zero wrong
signs and relative shape below 10⁻¹⁰. On blastAMR at 64 the two main
arms still give zero wrong signs, but both fail the roundoff check.
The relative error first rises above 10⁻¹⁰ at the write at 1.1982.
At T it is 9.3934 × 10⁻⁶ in Plain and 7.8086 × 10⁻⁶ in Projection.
The same discrepancy is present in Plain without load balancing.
Both decompositions give the same failure for Projection. In the
last two saved fields D agrees with the constant displacement at
the written precision. The scalar offsets are below 10⁻¹⁴ RMS.
The projection is inactive in this test.

The largest spatial concentration of the error lies toward the
outlet. A wall cell missing a quadratic fit uses a linear fit in
the original transfer. The [single-refinement test](astra_wall_transfer.py)
gives an RMS error of 0.001797 in ψ for the eight children of such
a cell at finest spacing 1/64. Extending an available interior fit
to that parent recovers the exact quadratic to roundoff. At an edge
or corner the same rule can lack an eligible face neighbor.

### A separate test with the existing interior wall fit

Changing only the transfer to `quadraticFitInteriorExtended` restores
the translation check at 64. The last seven outputs were retained to
inspect the wall cells. Relative shape errors on eight ranks are given
below. No center has the wrong sign.

| Finest N | Plain | Projection |
|---|---|---|
| 32 | 7.92 × 10⁻¹³ | 7.72 × 10⁻¹³ |
| 48 | 2.29 × 10⁻¹¹ | 1.85 × 10⁻¹¹ |
| 64 | 4.81 × 10⁻¹³ | 3.03 × 10⁻¹³ |

Projection on four ranks at 64 gives 5.34 × 10⁻¹³. In both eight-rank
64 controls the outlet cell width changes from 2h at t = 1.001326 to
h by t = 1.099764. The first large shape error with the original
transfer appears one output later. The evidence supports a transfer
error at the wall. It does not identify the first erroneous cell.

### One transfer setting for all three flows

The eight-rank pairs at 1/64 all used
`quadraticFitInteriorExtended`. Within each pair the rendered
tokens differ only in the two transport choices given above.
Step counts, write times and end geometry times match. Shape
and signed errors here use the analytical sphere volume.

| Flow | Steps to T | Write | G/L Plain | G/L Projection | Shape Plain | Shape Projection | Signed Plain | Signed Projection |
|---|---|---|---|---|---|---|---|---|
| Deformation | 1046 | 1.497592 | 3708/804 | 1688/630 | 0.97650 | 0.37290 | +0.72781 | +0.24438 |
| Deformation | 1046 | 3 | 286/408 | 164/289 | 0.15386 | 0.09545 | −0.03727 | −0.03217 |
| Shear | 703 | 1.516069 | 429/150 | 237/53 | 0.14365 | 0.06817 | +0.06882 | +0.05433 |
| Shear | 703 | 3 | 4/16 | 16/21 | 0.005986 | 0.006391 | −0.001181 | −0.000103 |
| Translation | 382 | 1.6 | 0/0 | 0/0 | 3.49 × 10⁻¹⁴ | 2.20 × 10⁻¹⁴ | −3.49 × 10⁻¹⁴ | −2.20 × 10⁻¹⁴ |

Both reversed flows reproduce the sign counts and integrated shape
errors reported with the original transfer. With the actual end
geometry written at T the independent deformation integrals also
agree at both times to all saved digits. This removes the ambiguity
about the final geometry for these comparisons. The transfer fixes
translation and leaves the shear return regression in place.
Only translation was also repeated on four ranks with this transfer.
The deformation and shear results here cover one resolution.

## Which alternatives failed?

The [literature comparison](ASTRA-LITERATURE.md) distinguishes
fragmentation, net mass and local sign errors. Griebel and Klitz
report thinning and fragmentation in this deformation with T = 3.
They measure mass at return. Li and coauthors discuss cancellation
under reversal. Those results motivated two independent tests here.

* The symmetric estimate P gave only 1,020 generated centers near
  reversal on 64³. Physical missing volume rose from 0.26730 to
  0.29222 and return shear failed. Better signs alone did not pass.
* In the turning-frame prototype, where the flow does not retrace
  its path, the projection diagnostic lowers the 128³ return shape
  error from 1.35834 to 0.86545. That is still most of one drop
  volume. Its observed return orders on 32–64 and 64–128 are both
  0.38, and the symmetric estimate does better in this test.
* Weighting by the ratio of unresolved quadratic fit energies reduces
  generation further. At 64³ this gives 1,483 generated and 574 lost
  centers against 1,649 and 558. Missing volume increases on all
  three grids compared with the point projection. This is a tradeoff,
  and the additional calculation has no advantage for the stated
  objective of keeping losses down.

[The independent prototype table](PROJECTION-PHYSICAL.md) gives
32³, 64³ and 128³ on the original doubling sequence. At 128³ the
projection gives 3,920 generated and 2,201 lost centers at T/2
against 8,248 and 2,810. At T the comparison is 522 and 856
against 632 and 1,162. The observed orders of the generated
sign volume at maximum stretch are 1.35 and 1.75, those of lost
volume 0.78 and 1.02. These are prototype results.

## Decision

Keep the correction available for kinematic experiments. The second
example generates liquid even with an exact map. A change that
only improves mesh transfer of the labels cannot repair that sign
error. Conversely, selecting M unconditionally would
lose 900 centers at 64³ against 738 in the baseline prototype,
even with the tensor interpolation (Section 35).
Both examples should be checked along with the actual half-time
losses before considering another way to combine B and M.
The current evidence is limited to cubic cells.
The implementation currently requires one advance per time step.
Restart, coupled momentum and capillary-force tests remain open.
The present tests prescribe the velocity, so there is no measured
pressure jump or spurious-current result.

The requested 32–64–128 solver comparison for the new correction
is incomplete. Lichtenberg was unavailable for this candidate.
The local static 48³ projection used roughly 2.4 million KiB of
summed process RSS. Scaling this run to 128³ would risk exceeding
the 12 GB laptop limit. The intermediate mesh at N = 48 gives two
shorter refinement intervals. It cannot validate the requested fine grid.
The 128³ statement above is confined to the prototype.

## Reproduction

The runs use OpenFOAM v2606 and the repository's blastAMR setup.
The static 32 and 64 binary is ba18d986. The later binary is
78929523 with the same solver, libraries and case sources.
The WSL blastAMR libraries were built privately from e0c8e00
in this clone under studies. Sections 54 and 68–80 of the
[log](ASTRA-LOG.md) give the launch history, checks and failures.

For a fresh clone with its own blastAMR build, set
`LEIA_BLASTAMR_DIR` to that build before sourcing the environment.
Run at the repository root with Snakemake available. Inspect the plan
before starting it. The listed commands are sequential and use
at most eight ranks. The case driver refuses to overwrite a run.
The mesh label `hex` selects the exact blockMesh cubes in these
three case templates. All adaptive studies use their cubic descendants.

```bash
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. ./etc/leia-env.sh
export WM_NCOMPPROCS=8
./Allwmake -j8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/sl-amr/thin-gap
python3 "$d/astra_gas_stencil.py"
mkdir -p studies
python3 "$d/astra_reproduce.py" --plan > studies/astra-commands.txt
bash -e studies/astra-commands.txt
python3 "$d/astra_reproduce.py" --read > studies/astra-tables.md
```

At 48 and 64 the plan selects M4 for Plain and Projection
to write C and V at T even when the solver only
forces ψ and α. M3 uses the same numerics and scheduled geometry
writes. The reader keeps the original measured CSVs when present.
Use a fresh destination for a new campaign. The controls with the extended wall
fit use a separate set of commands. Their reader reuses the 64³
forward quadrature generated by the preceding command.

```bash
python3 "$d/astra_reproduce.py" --plan --wall > studies/astra-wall-commands.txt
bash -e studies/astra-wall-commands.txt
python3 "$d/astra_reproduce.py" --read --wall > studies/astra-wall-tables.md
python3 "$d/astra_translation.py" Plain:8 FixedPlain:8 Projection:8 WallPlain:8 WallProjection:8
```

For the gas attribution run the following for N = 32, 64 and 128.
The binary output files use exclusive creation.

```bash
g++ -std=c++17 -O3 -march=native -fopenmp "$d/astra.cpp" -o studies/astra-source
for n in 32 64 128
do
    for part in Flux Positive Negative
    do
        OMP_NUM_THREADS=8 studies/astra-source "$n" deformation "project$part" \
            "studies/astra-project$part-$n-d"
    done
    python3 "$d/astra_provenance.py" studies "$n"
done
```
