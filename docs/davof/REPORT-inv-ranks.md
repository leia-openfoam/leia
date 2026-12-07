# Investigation `ranks`: is the rank dependence of the DAVOF rows the summation order? (pre-registration, 2026-12-07)

Branch `davof-inv-ranks` (from `davof-iso-locate` fb0a92b1), cluster folder
`/work/scratch/tm83tomy/davof/agents/iterlin/inv-ranks/`. Written before the first scored job.
Everything here is mine (the investigating agent's) until Tomislav rules on it.

## Question

Measured before (`REPORT-n128-ranks-tables.md`, FINDINGS 2026-12-05): spread (max - min)/mean of
E_shape of G6xn over 1, 2, 4, 8 ranks: 7.4 % on shear 2D N 64 (T = 8, Co 0.5), 1.3 % on
deformation 3D N 32 (Co 0.5); plicRDF 1e-11 and 3e-12. Measured in cost 4
(`REPORT-cost4-tables.md`): a change of only the ORDER of zoneCPCStencil's entries changes E_shape
in a SERIAL run (D_N32 6.490e-3 against 6.502e-3, M1_2D_N64 9.33e-5 against 9.50e-5).

1. Is the rank spread a consequence of the summation order in the ring fit (round-off whose seed
   differs with the decomposition) rather than of a parallel inconsistency of the face fractions?
2. If a decomposition-independent order reduces the spread to round-off: what does it do to the
   current row (E_shape, planes, bounds, cost)?
3. If not: what else carries the decomposition into the result?

## Derivation (from the code of fb0a92b1, OpenFOAM v2606)

Sources of decomposition-dependent round-off in one step of the current row:

- (a) The fit (`ringLinear::fit`) sums over `stencil[celli]` of zoneDistribute in the order
  zoneCPCStencil merged it: first the cells of coupled boundary points (in the order of a hash
  table's `toc()`), then `cellPoints` -> `pointCells` in the processor's local numbering, as
  global indices of the decomposition. The sums W, msum, q1bar, q2bar, c11, c12, c22, a and the
  least-squares gradient of alpha are formed in that order. The order differs between
  decompositions (and, as cost 4 showed, between zones in one serial run). With explicit
  centroids the fit is the only ring sum of the current row (the ringArea sums are skipped).
- (b) The predictor (`isoAdvectorScheme::predictFaceFractions`) sets a processor face to the
  half-sum of the two sides' values. Each side clips its own copy of the face (the neighbour's
  copy has the reversed point order) with the upwind plane chosen from its own sign of phi. In
  serial the face is clipped once, from the owner's side. Both sides agree with each other
  (a + b = b + a), but the value differs from serial at round-off; at phi exactly 0 both sides
  take their own cell as upwind and the half-sum mixes two planes (a rule difference, not
  round-off; expected to be absent here, counted by the new key).
- (c) The mesh geometry of a processor (cell centres C, volumes V) is computed from the faces in
  the processor's face order; the processor faces were internal faces in serial. C and V may
  differ from serial at round-off.
- (d) m_k = - sum_f alpha_f S_f is summed in the cell's face order (processor-local).
- (e) OpenFOAM's isoAdvection: plicRDF spreads by 1e-11 over the ranks, so it carries round-off
  seeds of its own; plicRDF does not amplify them.

A seed of relative size 1e-16 that grows by about 13 % per step (measured, FINDINGS 2026-12-01)
reaches 1e-2 after ln(1e14)/ln(1.13) = 265 steps; reducing the seed by two orders of magnitude
delays this by about 38 steps of 1331 (shear 2D) or 480 (deformation 3D). Hence, if any of (b)
to (e) is a seed of the same size as (a), making (a) independent of the decomposition will NOT
reduce the end spread materially: the spread is set by the amplification, not by which seed
starts it. A deterministic order makes runs comparable only if it removes EVERY seed.

## The discriminators (two keys, default off, bit-identical when off)

- `ringLinearStencilOrder none | ascending | descending` (default `none`): before the fit, the
  ring of each interface cell is sorted by the cell index in the undecomposed mesh
  (`cellProcAddressing`; the own index in a serial run), exchanged through zoneDistribute; the
  cell itself stays first. The sums of the fit and of the gradient of alpha then run in an order
  independent of the decomposition and of the zone. `ascending` and `descending` are two
  different decomposition-independent orders.
- `davofCoupledFaceRule halfSum | owner` (default `halfSum`, read from the advection scheme's
  dictionary like `faceFractionPredictor`): on a processor face the predictor takes the value of
  the side whose cell has the smaller undecomposed index (the owner in the undecomposed mesh,
  the side whose sign of phi and whose clip a serial run uses); the other side contributes 0 to
  the sync. Prints the number of processor faces of interface cells with phi exactly 0.

## Rows and cases

Cases (source rows as round Q): M1_2D_N64 (shear 2D, N 64, T = 8, OF Co 0.5;
`roundXb/M1_2D_N64/G6xn`) and D_N32 (deformation 3D, N 32, Co 0.5; `roundXb/D_N32/G6xn`). Scotch
decomposition as in round Q (only `numberOfSubdomains` changed). One job per case, all rows one
after the other on one node, one new binary.

| Row | keys added to the G6xn row | ranks |
|---|---|---|
| O0 | none (gate of inertness) | 1, 2, 4, 8 |
| SA | `ringLinearStencilOrder ascending` | 1, 2, 4, 8 |
| SD | `ringLinearStencilOrder descending` | 1, 2, 4, 8 |
| SAO | SA + `davofCoupledFaceRule owner` | 2, 4, 8 (1 = SA) |
| O0O | `davofCoupledFaceRule owner` alone | 2, 4, 8 (1 = O0) |

Geometry check in the same job: `writeCellCentres` and `writeCellVolumes` at t = 0 (ASCII, 17
digits) serial and on 8 ranks, compared cell by cell through `cellProcAddressing`.

Read-outs: E_shape, E_mass, E_bound, min alpha, max alpha - 1, planes at the end, ExecutionTime
(table script `ir_tab.py`); the per-step series of the two printed global maxima
`max |alpha_plane - alpha|` (explicit-plane defect) and `max |W (q - qbar).y|` (fit), compared
between a parallel run and the serial run with the same keys: the first step at which they
differ at all, and the first steps at which the relative difference exceeds 1e-9 and 1e-3.

## Predictions (each with its falsifier)

- **P0 (inertness).** The new binary with both keys off reproduces E_shape, E_mass and E_bound of
  the stored round-Q rows G6xn_np1, np2, np4, np8 in every printed digit, both cases. Falsifier:
  any digit differs.
- **P6 (the sort is only a reordering).** SA_np1 and SD_np1 agree with O0_np1 in the per-step
  maxima to a relative 1e-12 in the first 10 steps. Falsifier: a larger difference at step 1 (the
  key would change more than the order: a bug).
- **P1 (round-off without decomposition).** The serial ensemble O0_np1, SA_np1, SD_np1 (three
  summation orders, no decomposition) spreads in E_shape by 1 to 15 % on M1_2D_N64 and by 0.1 to
  3 % on D_N32, i.e. the order of magnitude of the rank spread (7.4 %, 1.3 %). Falsifier: below
  0.74 % / 0.13 % (a tenth of the rank spread): then the rank spread needs a source beyond the
  summation order.
- **P2 (a decomposition-independent fit order does not remove the rank dependence).** SA over
  1, 2, 4, 8 ranks spreads by at least 1 % (M1_2D_N64) and at least 0.1 % (D_N32); the same for
  SD. Falsifier: spread below 1e-8 in both cases (the fit order was the only seed that grows;
  then question 2 is run, see below).
- **P3 (the coupled-face rule is a seed of the same kind).** SAO over 1, 2, 4, 8 ranks spreads by
  at least 1 % / 0.1 %, and O0O by the same order as O0. Falsifier: SAO below 1e-8 in both cases
  (fit order plus half-sum were the only seeds).
- **P4 (seeds from the first steps, amplified).** In every parallel run the per-step maxima differ
  from the serial run of the same keys within the first 20 steps (nonzero relative difference),
  and the step at which the relative difference first exceeds 1e-3 lies within 80 steps of the
  O0 pair of the same rank count. Falsifier: an SAO pair equal in every digit for 100 steps or
  more (then most seeds are removed and the onset names the remaining one).
- **P5 (geometry is a seed).** On 8 ranks the cell centres or the cell volumes differ bitwise from
  the serial ones in at least one cell (D_N32). Falsifier: all equal in both cases (then seed (c)
  is absent and (d), (e) remain).
- **P7 (zero flux on processor faces).** The count of processor faces of interface cells with phi
  exactly 0 is 0 in every step of every SAO / O0O run. Falsifier: any nonzero count (then (b) is
  a rule difference, not only round-off).

How a prediction could pass for the wrong reason: P1 and P2 could hold because the sort changes
more than the order (guarded by P6); a large serial spread could come from a decision that flips
(gradient rule, interface-cell rule) rather than from growth: the per-step series shows whether
the difference grows smoothly or jumps.

## Question 2, run only if P2 or P3 is falsified (spread at round-off)

Then the ordered row is a candidate for comparability across rank counts: E_shape, planes,
bounds of SA / SAO against O0 on the lower rungs of the matrix (D_N64 8 ranks, S3_N64 8 ranks,
M1_2D_N128, M3_S3_poly_N64 8 ranks) and an interleaved timing at N 64, 8 ranks (A B A B A B).
Prediction then: E_shape within the existing rank spread of O0 (a different seed, not a better
method), cost of the sort at most 2 % of the run. Not run if P2 and P3 hold.

## What the answer can and cannot say

On an under-resolved case the spread is amplified round-off: a deterministic order makes runs
comparable across rank counts only if every seed is removed, and it does not make a run more
accurate. Both statements are part of the answer, whatever the outcome.

## Addendum before the second scored job (2026-12-07, after jobs 58220566, 58220567)

The first jobs gave: P0 held; P5 falsified (C and V of the 8-rank meshes are bitwise equal to the
serial ones: seed (c) is absent on these blockMesh meshes); P7 held (no zero-flux processor face);
the ordered rows still differ from serial at step 1 to 8 (onset table). Question 3 therefore asks
which field differs first. Step localisation (job script `irs.sbatch`, comparison `fieldcmp.py`):
rows O0, SA on 1, 4, 8 ranks and SAO on 4, 8 ranks, three steps with a write after every step;
alpha.water, areaNormalDavof.water (m_k), pPlane.water and alphaf.water (internal and processor
faces) of every parallel run compared bitwise with the serial run of the same keys through
cellProcAddressing / faceProcAddressing.

- **P8.** In SAO on 4 and 8 ranks, at the first step at which any field differs, m_k
  (areaNormalDavof) differs in at least one cell (seed (d), the face order of the sum
  - sum_f alpha_f S_f in cells next to a processor boundary), and alpha_f differs on at least one
  face. Falsifier: m_k bitwise equal at that step while alpha differs (then isoAdvection's own
  processor-face handling, seed (e), is the first seed).

## Judgement (2026-12-07, tables `REPORT-inv-ranks-tables.md`, generated by `inv-ranks/ir_tab.py`)

Jobs: build 58220513 (libleiaDavof.so bbbb96c2, davofAdvectorFoam ff0180aa; two earlier build
attempts 58220299 and 58220412 failed on the generated stamp file and a missing lnInclude, no
runs used them), runs 58220566 (M1_2D_N64), 58220567 (D_N32), step localisation 58220963,
58220964. Clone head cbe447d9 / fb7de398 (the addendum only).

- **P0 held.** O0 on 1, 2, 4, 8 ranks reproduces E_shape, E_mass, E_bound of round Q in every
  digit, both cases.
- **P6 badly posed.** On D_N32 SA_np1 and O0_np1 are equal in every printed digit at steps 1
  and 2 (no step-1 change, so the key is a reordering), but reach a relative 2.8e-11 by step 10,
  above my 1e-12; the parallel O0 pairs reach 3.4e-11 in the same steps. On M1_2D_N64 3.4e-14.
- **P1 held in the direction that matters, above my band on M1_2D_N64.** Serial ensemble
  O0 / SA / SD (no decomposition, three summation orders): 20.2 % on M1_2D_N64 (band 1 to 15 %:
  exceeded), 0.92 % on D_N32 (held). The order of the fit alone, in serial, moves E_shape as much
  as the decomposition does (7.4 % / 1.3 %).
- **P2 held.** SA over 1, 2, 4, 8 ranks: 19.1 % / 0.85 %; SD: 18.1 % / 0.87 %.
- **P3 held.** SAO: 15.3 % / 1.41 %; O0O: 19.9 % / 1.06 %.
- **P4 first clause held** (every parallel run differs from its serial twin within steps 1 to 8);
  **second clause falsified on M1_2D_N64 at 4 and 8 ranks and badly posed**: the step at which the
  relative difference exceeds 1e-3 scatters from 673 to 921 among the O0 pairs themselves; no
  key delays it systematically. D_N32: 268 to 273 for every pair. Growth of the relative
  difference of the printed global maxima between 1e-9 and 1e-3: 1.02 to 1.05 per step
  (M1_2D_N64), 1.08 to 1.13 (D_N32).
- **P5 falsified.** Cell centres and volumes of the 2-, 4-, 8-rank meshes are bitwise equal to the
  serial ones (blockMesh hexahedra): the mesh geometry is not a seed here.
- **P7 held.** No processor face of an interface cell has phi exactly 0 in any step.
- **P8 falsified.** At step 1 m_k (areaNormalDavof) is bitwise equal in every parallel run, and on
  M1_2D_N64 so is pPlane, while alpha differs in 3 to 7 cells (at most 3.7e-15) and alpha_f on
  3 to 4 faces. The first seed on M1_2D_N64 is OpenFOAM's isoAdvection step itself (flux
  integration or bounding across processor faces), which the keys do not touch. On D_N32 pPlane
  differs at step 1 in 6 (4 ranks) and 13 (8 ranks) cells in O0 and SA alike, with m_k equal:
  a second seed in the reconstruction that is not the fit order (hypothesis: the face order of
  the cell cut in the positioning). The fit order is the largest seed by count on D_N32: with SA
  the cells whose alpha differs at step 1 fall from 257 to 47 (4 ranks) and from 281 to 129
  (8 ranks); the end spread does not fall with it.

**Answer.** The rank dependence of G6xn on the under-resolved cases is amplified round-off and
not a parallel inconsistency of the face fractions (measured: the serial ensemble of summation
orders spreads as much as the rank counts; every parallel run agrees with its serial twin to
1e-14 at step 1; the coupled-face rule that copies the serial value changes nothing measurable).
The fit's summation order is one seed among several; a decomposition-independent order does not
make the runs comparable across rank counts because isoAdvection (both cases) and a second
reconstruction seed (D_N32) still carry the decomposition. It would not make a run more accurate
either: across all 18 runs E_shape lies in 8.93e-5 to 1.11e-4 on M1_2D_N64 (0.43 to 0.53 of
plicRDF's stored 2.093e-4) and in 6.418e-3 to 6.522e-3 on D_N32 (0.83 to 0.84 of 7.765e-3), with
mass error at most 4e-16, min alpha at least -5.9e-14 and max alpha - 1 at most 6.7e-16 in every
run. Question 2 is not run (P2 and P3 held). Both keys stay in the code, default off, as
diagnostics; I do not propose them for the current row.
