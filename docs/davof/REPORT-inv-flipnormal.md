# Investigation flipnormal: cells with a reversed normal in resolved cases

Pre-registration, 2026-12-15, branch `davof-inv-flipnormal` (from `davof-iso-locate` d23536e4),
clone `$W/inv-flipnormal/leia`. Row under study: KCXL. Reference row: PLIC6 (isoAdvector with
plicRDF, six bounding passes). Main binaries: libleiaDavof.so dbf0bdea, davofAdvectorFoam
ff0180aa, davofInterIsoFoam 58b14668. The library of this branch is built by a Slurm job after
this commit. Its md5 is recorded in the tables file.

## The point

Round B12 Part N (REPORT-b12-tables.md, aec30bb5): at the end of the resolved cases D2_T2 (N 64,
128), D2_T4 (N 64, 128) and S1_N32 the DAVOF rows K, KCX and KCXL hold cells with
d = |n - n_exact| between 1.57 and 2.00. plicRDF's maximum is 0.11 to 0.33. On D2_T2_N128 one
cell with d = 2 carries the whole rms (0.1475^2 x 186 = 4.05).

## Sign convention (read from the code)

`davof::formAreaNormal` (davof.C 271 to 362) forms m_k = sum_f alpha_f S_f^out. By the Gauss
identity on the liquid part of the cell this vector points into the liquid. The gradient branch
of `ringLinear::fit` (ringLinearNormal.C 328 to 357) takes n = +grad alpha / |grad alpha|. The
exact normal of `reconstructionError::calcError` is `func->grad(x)` of OpenFOAM's implicit
function, which is positive inside the body. All three point into the liquid. A normal is
called opposed when n . grad alpha < 0.

## What the code can do (DERIVED, before any run)

The normal of an interface cell k of the row KCXL comes from one of three branches.

1. Gradient branch (`ringLinearGradAlpha true`, ringLinearNormal.C 328 to 357): if the ring of
   point neighbours does not hold alpha > 1/2 and alpha < 1/2, n is the least-squares gradient
   of alpha over the ring.
2. Fit branch (ringLinearNormal.C 359 to 554): a = sum_j w_j g_j m_j over the ring members j
   (cells whose explicit plane cuts the cell), with g_j the Gaussian kernel of width 0.75 and
   w_j = 1/W - theta (q_j - qbar).y. With `ringLinearLimit true` theta is chosen so that every
   w_j >= 0. The fit normal therefore lies in the convex cone of the members' area normals m_j.
   It can be opposed to grad alpha only if members with a large weight g_j |m_j| are opposed
   themselves.
3. Kept area normal (davofNormalModel.C 489 to 533, `noNormalFallback keep`): if the fit
   returns no normal (no member, W = 0, or a vanishing weighted mean) the cell keeps its own
   m_k / |m_k|. This is the `cellLocal` normal, whose sensitivity is 1/|m_k| (method-state,
   rejected route "own normal fed back"). The log line counts these cells as "kept m".

The final plane is positioned by CCS from alpha_k along this normal. Its area vector is the
field `normal()` that `reconstructionError` reads.

The face fractions of a near-empty cell are set by `isoAdvectorScheme::predictFaceFractions`
(isoAdvectorScheme.C 143 to 179) from the UPWIND cell's translated plane. A face between a
near-empty cell and an interface cell therefore takes the plane of whichever cell is upwind.
The area normal m_k of a near-empty or near-full cell is a sum of few small terms from planes
of different cells, so its direction is not controlled (HYPOTHESIS).

## Hypotheses, ranked

- H1 (first). The cells with d > 0.5 are not regular cut cells. They are cells with
  min(alpha, 1 - alpha) < 1e-3 next to the interface whose normal comes from branch 3 (kept
  m_k) or from a fit in which the cell itself is the only member with weight (branch 2 with its
  own reversed m_k).
- H2. They come from branch 1: a near-empty cell whose ring holds no alpha > 1/2 and whose
  least-squares gradient is set by other near-empty cells (a detached remnant, for which an
  exact normal at the plane centroid has no meaning).
- H3. They are regular cut cells whose fit is reversed by opposed members in the ring. Least
  likely on a resolved circle of radius 9.6 h (N 64) and 19 h (N 128).

## Read-outs (print only, keys default off)

- `ringLinearDiagFlip true` (ringLinearNormal.C): per reconstruction one line with the count of
  interface cells with n . g < 0, g the least-squares gradient of alpha over the ring, by
  branch (gradient, fit, kept m_k) and by class of a = min(alpha, 1 - alpha) (regular a >= 1e-3,
  sliver 1e-6 <= a < 1e-3, mist a < 1e-6), the liquid volume and the minority-phase volume in
  them, and the count of cells whose normal is opposed to the sum of the other ring members'
  m_j. One FLIPC line per such cell with alpha, the branch, the member count, theta,
  |m_k| / h^2, the cosines of m_k and of n with g, the ring's alpha values with their offsets
  and the cell's alpha_f values. `ringLinearDiagFlipAll true` prints the line for every
  interface cell at write times.
- `printCells true` in the `areaFractionError` dictionary (reconstructionError.C): one RECCELL
  line per cell with a plane at the end: d, n, n_exact, the plane centroid, and n . grad alpha
  with the Gauss linear gradient. This gives the cells with d > 0.5 for both rows and tells
  whether plicRDF holds a plane in the same cell.
- Function object `opposedNormal` (new, libleiaDavofFunctionObjects): per time step, for any
  reconstruction scheme, the count of cells with a plane whose normal is opposed to the Gauss
  linear gradient of alpha at the old time level (the state the planes of the step were
  reconstructed from), by the same classes, the volumes, and the counts of cells with the new
  alpha in (1e-8, 1e-6], (1e-6, 1e-2] and (1e-8, 1 - 1e-8). It is the first entry of the
  functions dictionary, so that the reconstruction of `areaFractionError` at the end does not
  replace the planes before it reads them.

## Stage 0 (gate, before any scored run)

- P0a. The library of this branch with every new key off reproduces the stored KCXL results of
  round KCXL in every printed digit of E_shape, E_mass and E_bound on D2_T2_N128 (4 ranks),
  S1_N32 (1 rank) and M1_2D_N64 (4 ranks), and the stored PLIC6 result on D2_T2_N128.
- P0b. The same runs with the read-outs on (`ringLinearDiagFlip`, `printCells`,
  `opposedNormal`) give the same digits. The read-outs do not change the state. For plicRDF
  this also checks that `opposedNormal` does not disturb the iteration from the previous
  normals.
- P0c. The RECCELL lines reproduce the stored end normal error: the maximum of d and the count
  of lines equal LNormalDiffInf and nInterface of the stored `error.dat`.

## Cases and rows

Q1 (per-cell table): D2_T2_N64, D2_T2_N128, D2_T4_N128 (4 ranks each), S1_N32 (1 rank), rows
KCXL and PLIC6, sources the stored run directories of round KCXL (`roundKCXL/a3`) and the PLIC6
directories of `roundKC/cases.tsv`. D2_T2_N128 also on 1 rank for KCXL, because the solver
prints the cell of the minimum of alpha only for the master's cells.
Q2 (histories): the four cases above, S3_N64 Co 0.5 and D_N64 (8 ranks), both rows.
Q4 (two-phase): one dam-break window (8 ranks, shared node, counts only), rows DP and DKCXL,
restarted from the stored time directories of `roundKCXL/dam` copied into this investigation's
folder.

## Predictions

- P1 (H1 or H2 against H3). In KCXL on the four Q1 cases every cell with d > 0.5 at the end has
  min(alpha, 1 - alpha) < 1e-3. Falsifier: one cell with d > 0.5 and min(alpha, 1 - alpha)
  >= 1e-2.
- P2 (the fit does not reverse a correctly oriented ring). No cell with d > 0.5 comes from a
  fit with three or more members in which the sum of the OTHER members' m_j has a positive
  component along the exact normal. Falsifier: one such cell. It would mean the mechanism is
  in the weights, not in the members.
- P3 (H1 against H2). At least half of the cells with d > 0.5 over the four cases come from
  branch 3 (kept m_k) or from a fit in which the cell's own m_k is opposed to grad alpha
  (cos(m_k, g) < 0). Falsifier: more than half from the gradient branch. Then H2 holds and the
  cells are detached remnants.
- P4 (plicRDF). In the PLIC6 runs no cell has d > 0.5 at the end (known from B12 for the
  maximum) and the per-step count of opposed cells of class regular is zero at every step of
  the four resolved cases. Less sure: the count of class sliver is also zero. Falsifier for the
  first part: a regular-class opposed cell in a PLIC6 run of a resolved case.
- P5 (when). In KCXL on the four resolved cases the count of opposed cells per step is at most
  5, it is non-zero in more than 10 % of the steps, and no opposed cell is of class regular.
  Falsifier: a regular-class opposed cell in a resolved case.
- P6 (does it matter, volume). The minority-phase volume held in opposed cells is at every
  step below 1e-3 of E_shape of the case (D2_T2_N128: 5.1e-6 x 1e-3 = 5e-9, that is 8e-5 of a
  cell volume). If so, the reversed cells cannot change E_shape by transport of their content.
  Falsifier: a step with more.
- P7 (bounds, less sure). On D2_T2_N128 (1 rank) the cell of the minimum of alpha at the step
  of the undershoot of -1.2e-5 is not an opposed cell of the three preceding steps and has no
  opposed cell among its face neighbours. Then the bound exception is not caused by a reversed
  normal. Falsifier: the cell or a face neighbour was opposed in the three preceding steps.
- P8 (dam break, less sure). In the window the DKCXL row holds more opposed cells than DP in
  every class, and at least 90 % of DKCXL's opposed cells are of class mist. The count of
  opposed cells of class regular per step is below 1 % of the planes in both rows. This would
  say the reversed normals sit in the mist and are its consequence. It does not say whether
  they also feed it. That needs the variant.

## How a read-out could mislead

- `reconstructionError` evaluates the exact normal at the plane centroid. For a cell that
  holds a remnant away from the interface (a near-empty cell outside the circle or a near-full
  cell inside) the radial direction is defined but the remnant has no interface to compare
  with. Such cells are reported apart from cut cells, by their distance to the exact interface
  in cell widths and by their class.
- The gradient branch sets n = g / |g| with the ring gradient g, so a gradient-branch cell is
  never opposed to the ring gradient by construction. A gradient that points away from the
  liquid is seen only against the exact normal (RECCELL) or against the other stencil (the
  Gauss linear gradient of `opposedNormal`).
- In a near-full cell inside the liquid or a mist cell the gradient of alpha is set by values
  of the order of the tolerance. Counts are therefore given by class and the classes regular
  and sliver carry the statement.
- `opposedNormal` compares planes of alpha at the old time level with the gradient of the same
  level. If the planes were replaced by another reconstruction in the step the comparison is
  off by one step. The object is first in the list for that reason.

## Variant (Q5)

Decided after Q1 to Q3 from the measured branch, in an addendum committed before its jobs: one
mechanism behind one key, default off, bit-identical when off, at most one dimensionless
number, no added pass over the mesh. Judged against KCXL as the brief states: maximum and rms
of d at the end of D2_T2 (N 64, 128), D2_T4 (N 64, 128) and S1 (N 32, 64) at plicRDF's level or
below, E_shape not above KCXL's by more than 1.05 (the main session's parity band) and below
plicRDF's on those cases and on the gates S3_N32 (1 rank), D_N64 (8), M3_S3_poly_N32 (1),
M2_S3_pert_N32 (1), M1_2D_N64 Co 0.5 (band over 1, 2, 4, 8 ranks) and D2_T8_N256 (4 ranks),
with bounds, mass error and plane counts next to every ratio.

## Decision rule (mine)

The investigation reports. A variant is proposed to Tomislav as a candidate only if it meets
every clause of Q5. Otherwise the tables are information and the open point stays on the list
with the measured mechanism.

## Addendum 1 (2026-12-15, before the jobs of the variant and of the dam-break window)

Jobs so far: 58639550 (build, library 6b06e925, function objects b5136278), 58640190 (Q1, 4
ranks), 58640191 (Q2, 8 ranks). The tables file is generated at the end. The numbers below are
read from the generated tables of these two jobs.

### Stage 0 and Q1 to Q3: what was measured

- P0a, P0b, P0c held (MEASURED). With every key off and with every read-out on the runs
  reproduce the stored E_shape, E_mass, E_bound and the last line of `error.dat` in every
  digit, for KCXL and for PLIC6. The RECCELL lines reproduce nInterface and LNormalDiffInf in
  the 2D and the serial runs.
- Q1 (MEASURED). On D2_T2 (N 64, 128), D2_T4 (N 64, 128) and S1_N32 the row KCXL ends with 9
  cells with d > 0.5. Every one of them is of class mist: min(alpha, 1 - alpha) lies between
  1.2e-8 and 1.2e-7. plicRDF holds no plane in any of them. Eight of the nine take their normal
  from the gradient branch. They lie 1.7 h to 11.3 h from the exact interface and the largest
  minority fraction among their ring cells is at most 2.0e-6. Six of the eight are the extremum
  of alpha in their ring. The least-squares gradient over the ring is then a difference of
  values of the order of the tolerance. Six of the eight normals are not opposed to the Gauss
  linear gradient of alpha either (cosines 0.60 to 0.985, the other two -0.14 and -0.50): they
  are reversed only against the exact normal of a body that the cell does not touch, so the
  read-out n . grad alpha < 0 of Q2 does not see them. In the five 2D cells one face carries
  alpha_f of 0.09 to 0.36. In the three 3D cells every alpha_f is zero.
  One cell (D2_T2_N64, 0.91 h outside the circle, alpha 4.2e-8) takes
  its normal from a fit with four members. Its own m_k is opposed to grad alpha (cosine -0.998)
  and has |m_k| = 0.116 h^2 from one face with alpha_f = 0.116, while a plane that holds its
  volume has an area of the order of 3e-4 h^2.
- P1 held. P2 is falsified by that one cell: its normal is opposed to the sum of the other
  members' m_j (cosine -0.997), so a fit reverses a correctly oriented ring when the cell's own
  m_k carries the weight. P3 is falsified: the gradient branch, not the kept m_k, produces 8 of
  the 9 cells. The kept m_k (branch 3) does not occur in any run (0 cell-steps). H2 holds for
  the end states. H1 was wrong as the first hypothesis.
- Without the cells of class mist the end normal error of KCXL is below plicRDF's in the mean
  in every case (0.0168 against 0.0239 on D2_T2_N128, 0.0242 against 0.0426 on D2_T2_N64,
  0.0248 against 0.0362 on D2_T4_N128, 0.0564 against 0.1000 on D2_T4_N64, 0.0292 against
  0.0475 on S1_N32) and in the maximum in every case but D2_T2_N128 (0.138 against 0.110).
- Q2 (MEASURED). plicRDF is not at zero. Opposed cell-steps over the run by the function
  object, KCXL against PLIC6: 2 against 1 (D2_T2_N128), 10 against 5 (D2_T2_N64), 77 against 5
  (D2_T4_N128), 97 against 20 (D2_T4_N64), 4 against 2 (S1_N32), 0 against 1 (S1_N64), 24
  against 7 (S3_N64 Co 0.5), 12093 against 1603 (D_N64). On the four Q1 cases, S1_N64 and
  S3_N64 they are of class mist except one sliver cell-step of KCXL (D2_T4_N128), one regular
  cell-step of PLIC6 (D2_T4_N128) and one sliver cell-step of PLIC6 (S3_N64). On D2_T4_N64 both
  rows hold regular and sliver cell-steps (KCXL 26 and 46, PLIC6 10 and 4). P4 is falsified in its second part by that regular cell-step. P5: the maximum
  per step is 3 (held), the share of steps with an opposed cell is 0.3 % to 3.7 % (the "more
  than 10 %" is falsified), no regular class in KCXL (held). P6 held: the minority volume in
  opposed cells is at most 9e-7 of E_shape on the four Q1 cases. P7 held: the minimum of alpha
  of -1.17e-5 on D2_T2_N128 (step 81) has no opposed cell in the steps 78 to 81.
- In the under-resolved runs the opposed cells are regular and sliver cells of the fit branch
  whose own m_k is opposed to grad alpha: 105 of 112 opposed cell-steps on D2_T4_N64, 833 of
  1119 on M1_2D_N64, 4628 of 5673 parsed lines on D_N64 (reconstruction read-out).
- Mist cells (alpha in (1e-8, 1e-6]) per step, mean over the run, KCXL against PLIC6: 2.44
  against 2.26, 1.91 against 1.41, 2.41 against 1.93, 1.51 against 1.33 (the four 2D cases),
  10.7 against 9.0 (S1_N32), 28.0 against 25.2 (S1_N64), 29.5 against 24.5 (S3_N64), 46.0
  against 33.7 (D_N64).

### Mechanism (DERIVED from the code, with the measured cells)

1. Gradient branch on a mist cell (ringLinearNormal.C, `if (!(aMax > 0.5 && aMin < 0.5))`,
   lines 363 to 382 of the read-out commit 4ffe1f25). A cell with alpha of 1e-8 to 1e-7 away
   from the interface is selected as an interface cell by `interfaceCellRule alphaOnly` with
   `surfCellTol 1e-8`. Its ring holds values that are smaller still, so the least-squares
   gradient points from the ring to the cell itself or along the difference of two tolerance
   values. Its direction has no relation to the interface. The exact normal evaluated at such a
   plane is the radial direction of a body the cell does not belong to. This is a defect of the
   read-out d over these cells as much as of the normal.
2. Face fractions that overstate the interface of a mist cell (isoAdvectorScheme.C 143 to 179,
   `predictFaceFractions`): alpha_f of a face is the wetted fraction of the face under the
   UPWIND cell's plane translated by u dt, taken as a half-space. For a plane that holds 1e-8
   of the cell the translated half-space wets up to 0.36 of a face (measured in the 2D cases,
   at most 0.034 h^2 in |m_k| at the end of the 3D cases), so |m_k| = |sum_f alpha_f S_f| is
   0.1 to 0.36 h^2 where the plane of the cell has an area of the order of sqrt(alpha) h^2.
   In the fit (ringLinearNormal.C 390 to 420) a member enters with
   the weight g_j |m_j|, and the cell itself with g = 1. Such a cell sets its own normal and
   pulls the normals of its neighbours.

### The variant (one mechanism, no number)

Key `ringLinearMemberPlaneArea` (default false). A ring member j enters the fit with the
direction of its m_j and with the area |Sigma_j| of its plane positioned by CCS from alpha_j
along m_j (the field `normal()` that `ringLinearExplicitCCS` has already filled and that the fit
already fetches) in place of |m_j|. The weight g_j |Sigma_j| is the interface area that the
member's volume fraction holds. For face fractions cut by one plane |m_j| = |Sigma_j| and the
fit is unchanged. No added pass over the mesh, no added exchange, no dimensionless number.
The variant addresses mechanism 2. It cannot change mechanism 1: a gradient-branch cell has no
fit.

Row V = KCXL + `ringLinearMemberPlaneArea true`.

Predictions:

- PV0 (inert when off). The new library with the key off reproduces the stored KCXL results in
  every digit on D2_T2_N128 (4 ranks), S1_N32 (1 rank), M1_2D_N64 (4 ranks) and S3_N64 Co 0.5
  (8 ranks). Falsifier: one differing digit. Then no V number is read.
- PV1 (the fit cell). On D2_T2_N64 the cell at (0.664062, 0.757812) no longer has d > 0.5, or
  holds no plane, or the run has moved the mist elsewhere (chaotic at the level of 1e-8). The
  robust form: the opposed cell-steps of the reconstruction read-out in the classes sliver and
  mist fall by at least half on D2_T4_N64 (KCXL: 36 + 10) and on M1_2D_N64 (KCXL: 127 + 13,
  4 ranks). Falsifier: they
  fall by less than half. Then the phantom face fractions are not what reverses these fits.
- PV2 (the judge of Q5 on max d, expected NOT to be met). The cells with d > 0.5 of the
  gradient branch remain: max d at the end stays above 0.5 on at least three of the five cases
  D2_T2_N128, D2_T2_N64, D2_T4_N128, D2_T4_N64, S1_N32. The variant is run although this clause
  is expected to fail, because mechanism 2 is the one that acts on cells with volume (regular
  and sliver classes of the under-resolved cases) and its effect on E_shape is not known.
- PV3 (accuracy). E_shape of V lies within 0.95 to 1.05 of KCXL's on every case of the Q5
  matrix and below plicRDF's on every case. Less sure: on D_N64 and M1_2D_N64, where the
  opposed fit cells are regular cells, E_shape falls by more than 1 %.
- PV4 (the mist is not made by the fit weights, HYPOTHESIS). The mean count of cells with alpha
  in (1e-8, 1e-6] changes by less than 10 % against KCXL on every case. Falsifier: a fall by
  more than 10 % on most cases. That would say the reversed fits feed the mist.
- PV5 (ranks). E_shape of V on M1_2D_N64 Co 0.5 over 1, 2, 4 and 8 ranks stays in a band of
  less than 1e-3 relative (KCXL: 8.2383e-5 to 8.2388e-5).
- Bounds and mass: min alpha over the run not below twice KCXL's, E_mass at KCXL's order.

Verdict rule: V is named a candidate only if PV0 holds, no E_shape ratio to KCXL exceeds 1.05,
every E_shape is below plicRDF's, the bounds clause holds and PV1 holds. The clause on max d
is reported as it comes out. If it fails as predicted, the answer to the reversed cells of the
resolved cases is the read-out (d over cells outside class mist, or weighted by |Sigma_k|),
not a change of the method, and that is a decision for Tomislav.

### Dam-break window (Q4)

Window t = 0.5 to 0.6 of the dam break of round KCXL (145152 cells, 8 ranks, shared node, no
`--exclusive`, counts only), every row restarted from the stored time directory 0.5 of its
source row: DP (plicRDF), DKCXL, and DV (DKCXL + `ringLinearMemberPlaneArea true`, from DKCXL's
state). The function object `opposedNormal` is appended to the controlDict. The DAVOF rows run
with `ringLinearDiagFlip true` and `ringLinearDiagFlipCells false` (the counts by branch, no
line per cell). Read: opposed cells by class against time, cells with alpha in (1e-8, 1e-6],
steps, p_rgh iterations.

P8 as registered needs one correction before the run: the dam break uses `surfCellTol 1e-6`,
so a cell of class mist holds no plane there and the clause "at least 90 % of class mist" is
badly posed. It is replaced by: at least 90 % of DKCXL's opposed cell-steps are of the classes
sliver and mist together, and DKCXL holds more opposed cell-steps than DP. For DV: the opposed
cell-steps of the fit branch fall against DKCXL, and steps and p_rgh iterations stay within
2 % of DKCXL's (less sure, the window is chaotic).

## Addendum 2 (2026-12-15): results of the variant and of the dam-break window, verdicts

Jobs: 58649992 (v1, 4 ranks, cancelled by me after 15 min, 18 of its 23 runs finished),
58649993 (v2, 8 ranks), 58649994 (dam window, 8 ranks), 58650497 (v3, 4 ranks, the remaining
runs of v1). Library f98a5b35, function objects 71e53ab3 (commit 9de6c59e). Every number is in
`REPORT-inv-flipnormal-tables.md` (generated by `inv-flipnormal/fn_tab.py` and `fn_q5.py`).

### Gates

- PV0 held (MEASURED). With the key off the new library reproduces the stored KCXL results in
  every digit on D2_T2_N128 (4 ranks), S1_N32 (1), M1_2D_N64 (4 and 2 ranks) and S3_N64 Co 0.5
  (8 ranks). The KCXL runs with the read-outs on reproduce the stored results on D2_T4_N64,
  M1_2D_N64, S3_N32, M3_S3_poly_N32, M2_S3_pert_N32, D_N64 and D2_T8_N256, the PLIC6 runs on
  S3_N32 and D2_T8_N256.
- Dam break (MEASURED). The rows DP and DKCXL restarted at t = 0.5 with the function object and
  the read-out reproduce the stored run up to t = 0.6 in the count of steps and of p_rgh
  iterations (DP 280 and 11664, DKCXL 271 and 12253). The read-outs are inert under the
  two-phase solver.

### The variant V (KCXL + `ringLinearMemberPlaneArea true`): refuted

- PV1 falsified. The opposed cell-steps do not fall, they rise. Reconstruction read-out, classes
  sliver and mist together, V against KCXL: 46 against 46 on D2_T4_N64, 321 against 140 on
  M1_2D_N64 (4 ranks). All classes, function object: 36 against 2 (D2_T2_N128), 179 against 97
  (D2_T4_N64), 186 against 77 (D2_T4_N128), 111 against 4 (S1_N32), 374 against 0 (S1_N64), 509
  against 70 (S3_N32), 1916 against 24 (S3_N64), 18927 against 12093 (D_N64), 6340 against 347
  (D2_T8_N256).
- PV2 held, as predicted against the variant. Max d at the end stays above 0.5 on the five
  cases (1.63, 1.06, 1.60, 1.97, 1.98) and rises where KCXL had none: S1_N64 1.86 against 0.45,
  S3_N64 1.56 against 0.53, S3_N32 1.93 against 0.72. The new cells are of the classes sliver
  and regular: fits within 1.3 h of the interface (S1_N32: alpha 7.0e-5 at 0.92 h with
  d = 1.98) and detached remnants of the gradient branch (D2_T2_N128: alpha 5.4e-4 at 10.1 h,
  D2_T4_N128: alpha 3.1e-3 at 12.7 h). The maximum of d outside class mist rises from 0.08 to
  0.22 (KCXL) to 0.72 to 1.98 (V) on the six resolved cases.
- PV3 falsified. E_shape of V over KCXL's: 1.040 (D2_T2_N64), 1.023 (D2_T2_N128), 0.985
  (D2_T4_N64), 0.998 (D2_T4_N128), 0.934 (S1_N32), 1.034 (S1_N64), 0.936 (S3_N32), 1.004
  (D_N64), 0.964 (M3_S3_poly_N32), 0.971 (M2_S3_pert_N32), 0.919 (S3_N64), 1.103 (D2_T8_N256),
  and 1.370, 3.084, 1.350, 1.465 on M1_2D_N64 over 1, 2, 4, 8 ranks. On M1_2D_N64 with 2 ranks
  V is above plicRDF (1.214). The parity band of 1.05 is exceeded on two cases.
- PV4 falsified in the direction that was not the falsifier. The mean count of cells with alpha
  in (1e-8, 1e-6] rises with V on 11 of 13 cases, by more than 10 % on five (D2_T4_N128 2.66
  against 2.41, S1_N32 12.1 against 10.7, S3_N32 12.6 against 10.9, M1_2D_N64 3.63 against 2.09,
  D2_T8_N256 8.50 against 3.33). More opposed normals come with more mist in the advection
  cases. Whether the one causes the other is not shown (HYPOTHESIS).
- PV5 falsified. E_shape of V on M1_2D_N64 over 1, 2, 4, 8 ranks: 1.129e-4, 2.541e-4, 1.112e-4,
  1.207e-4.
- Bounds: the clause fails on D2_T4_N128 (min alpha -8.0e-6 against -8.5e-17), on S3_N32
  (-2.6e-6 against -3.7e-17) and on M2_S3_pert_N32 (max alpha - 1 of 1.07e-2 against 2.6e-3).
- Verdict by the rule of addendum 1: V is not a candidate. The key stays off. Scaling the
  weight of a member to the area of its plane takes the weight from sliver and near-full cells
  at the interface, and their fits turn. Why the own m_k of such a cell is the better anchor is
  not derived here (HYPOTHESIS: the face fractions are the state that the advection continues
  from, and a normal that contradicts them makes the next step's fluxes inconsistent with it).

### Dam-break window t = 0.5 to 0.6 (MEASURED, one window, counts only)

| row | steps | p_rgh iterations | mean planes | opposed cell-steps (regular / sliver / mist) | per step | mean cells with alpha in (1e-8, 1e-6] |
|---|---|---|---|---|---|---|
| DP (plicRDF) | 280 | 11664 | 9255 | 10416 (7856 / 2560 / 0) | 37.2 | 8264 |
| DKCXL | 271 | 12253 | 9533 | 23364 (16874 / 6490 / 0) | 86.2 | 25135 |
| DV | 274 | 12395 | 9664 | 33137 (20790 / 12347 / 0) | 120.9 | 25331 |

- DKCXL holds 2.24 times the opposed cell-steps of DP (0.90 % of its planes per step against
  0.40 %) and 3.04 times the cells with alpha in (1e-8, 1e-6]. The excess of these cells exists
  at the start of the window (22692 against 7544 in the first tenth).
- All opposed cells of DKCXL come from the fit branch (19639 by the reconstruction read-out,
  none from the gradient branch, none with a kept m_k). In 17737 of them (90 %) the cell's own
  m_k is opposed to the ring gradient of alpha.
- P8 in its corrected form is falsified in its first clause: 72 % of DKCXL's opposed cell-steps
  are of class regular (the dam break is under-resolved in the sense of D_N64). The clause
  "more than DP" held. The clause of the first registration held: opposed regular cells per
  step are 0.65 % of the planes (DKCXL) and 0.30 % (DP).
- With `surfCellTol 1e-6` a cell with alpha in (1e-8, 1e-6] holds no plane, so a reversed
  normal cannot sit in the mist of the dam break. DV raises the opposed cell-steps by 42 % and
  changes the mist cells by 0.8 %, the steps by 1.1 % and the p_rgh iterations by 1.2 %. In
  this window the count of opposed normals does not set the mist, the steps or the pressure
  iterations (one window, chaotic flow).

### A finding outside the registered cases

On D2_T8_N256 (4 ranks) KCXL ends with three cells with d > 0.5 that are not of class mist:
alpha 1.9e-3 and 2.1e-3 (regular, 24 h and 37 h outside the circle, one at the domain boundary)
and 1.25e-6 (sliver, 25 h). They take the gradient branch and carry alpha_f up to 0.68 on one
face. They are detached remnants of the tail. plicRDF ends with none (max d 0.44). KCXL's
E_shape there is 0.614 of plicRDF's.

### Answer

1. Which cells (MEASURED): on D2_T2 (N 64, 128), D2_T4 (N 64, 128) and S1_N32 all nine cells
   with d > 0.5 hold 1.2e-8 to 1.2e-7 of a cell volume. Eight are detached from the interface
   (1.7 h to 11.3 h) and take the gradient of alpha over a ring of tolerance values. One is a
   fit turned by the cell's own m_k from a face fraction of 0.116. plicRDF holds no plane in
   any of them.
2. Why plicRDF has none (MEASURED for the count, HYPOTHESIS for the cause): at the end of the 2D
   cases plicRDF holds no plane in a mist cell farther than 1.5 h from the interface, KCXL holds
   one or two. Within 1.5 h both rows hold such planes. The median of d over all planes in
   mist cells is 0.02 to 0.37 for KCXL and 0.04 to 0.13 for plicRDF on these five cases.
3. Do they matter (MEASURED): their minority volume is at most 9e-7 of E_shape, they do not
   precede the minimum of alpha on D2_T2_N128, and without the cells of class mist KCXL's rms
   of d is below plicRDF's on every resolved case (0.028 against 0.033 on D2_T2_N128, 0.032
   against 0.056 on D2_T2_N64, 0.037 against 0.052 on D2_T4_N128, 0.080 against 0.131 on
   D2_T4_N64, 0.036 against 0.057 on S1_N32, 0.015 against 0.029 on S1_N64). They matter for
   the reported maximum and rms of d only.
4. The variant that reweights the fit is refuted. No change of the method follows from this
   investigation.

### Open points

- When the detached mist cells are shed and by which step of the face-fraction update. The
  read-out n . grad alpha < 0 does not see them (six of eight are not opposed to grad alpha).
- Whether the half-space face fractions of a translated mist plane (isoAdvectorScheme.C 143 to
  179) are the source of the detached mist and of the remnants on D2_T8_N256 (HYPOTHESIS, not
  tested).
- Why DKCXL holds three times plicRDF's count of cells with alpha in (1e-8, 1e-6] at t = 0.5 of
  the dam break. The opposed normals are not shown to be the cause.
- The cells whose normal is opposed to the sum of the other ring members' m_j (5292 cell-steps
  on S3_N64, of the 5294 parsed lines 5289 from the fit branch and 5123 of class regular, none
  opposed to grad alpha) are not examined. HYPOTHESIS: thin
  sheets whose two sides share a ring.
- Two runs of the jobs v1 and v3 ran 50 to 300 times slower than their twins on the shared
  nodes (M1_2D_N64 V on 2 ranks in v1 at 1 s per step, the same run in v3 in 4.9 s in total,
  M1_2D_N64 V on 4 ranks in v3 in 226 s). The cause is not determined. No timing is claimed.
- The read-out of d: a norm over the cells with min(alpha, 1 - alpha) >= 1e-6 next to the norm
  over all cells is a decision for Tomislav.
