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
