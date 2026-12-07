# inv-debris: why the DAVOF row sheds small liquid in the coarse jet (pre-registration)

Branch `davof-inv-debris` (clone `$W/inv-debris/leia`, from `davof-iso-locate` fb0a92b1), 2026-12-07.
Agent investigation of open point 8 of method-state (the jet). Nothing here changes the current row.

## The measurement to explain

Round JU (`REPORT-jet-upwind-tables.md`, FINDINGS 2026-12-05 and 2026-12-06): coarse jet in cross flow,
100 x 50 x 50 cells (h = 0.4 mm), Euler and upwind for the momentum, dt = 1e-6, 8 ranks, nOuterCorrectors 2,
nCorrectors 3. Rows JSu (stock interIsoFoam, plicRDF, nAlphaBounds 3) and JGu (davofInterIsoFoam, G3xn).
DAVOF holds 1.6 to 2 times as many cells with alpha in (1e-8, 1e-2] from the first written time on, its liquid
leaves the inflow law between 6e-4 and 9e-4, it needs 2.5 % more p_rgh iterations.

## Read-outs already taken (no new run; diagnostic D0, job 58219845, on copies of the stored fields)

1. Pairing of (alpha, alpha_f) over the outer correctors: in all 2700 steps of JGu the reconstruction line of
   outer iteration 2 (after the reset) equals that of iteration 1 in every printed digit (interface cells,
   gradient cells, plane defects, positioning counters). Two apparent differences were an artefact of my
   parser at the segment restarts (the constructor's line of the next segment). Processor patches are copied
   by the field assignment. No evidence of a pairing defect.
2. Where the low cells are (D0, serial postProcess on the reconstructed fields; "far" = no cell with
   alpha > 0.5 within two face rings, i.e. detached liquid):

| t | row | alpha <= 1e-2 | of them far | partially filled |
|---|---|---|---|---|
| 1e-4 | JSu | 10 | 0 | 58 |
| 1e-4 | JGu | 37 | 10 | 91 |
| 2e-4 | JSu | 12 | 0 | 94 |
| 2e-4 | JGu | 70 | 37 | 176 |
| 3e-4 | JSu | 18 | 2 | 134 |
| 3e-4 | JGu | 61 | 14 | 200 |
| 1.8e-3 | JSu | 412 | 85 | 1617 |
| 1.8e-3 | JGu | 790 | 458 | 2097 |

   At 1.8e-3 the attached low cells are equal (327 against 332); the whole excess is detached liquid. Up to
   3e-4 every low cell of both rows lies below y = 4 mm, in the root region of the jet (the jet is 2 to 7 cells
   tall then).
3. The DAVOF state on the jet inlet (16 faces, alpha fixedValue 1): alpha_f is 1 on all faces from 9e-4 on,
   0.79 / 0.96 / 0.96 on the two downstream corner faces at 1e-4 / 2e-4 / 3e-4. The inflow face fraction is not
   the boundary value (the predictor clips the owner's plane there; isoAdvector fluxes alpha_b phi dt), but the
   deviation is small and transient. Hypothesis H4 below.

## Hypotheses (ranked by what they could explain, cost to test)

- H1 (normal model): the ringLinear normal of the cells at the sides of the under-resolved liquid column
  (4 x 4 cells at the nozzle) is oriented so that the plane wets the downstream faces, the cross flow
  (65 m/s, Co 0.16) fluxes thin liquid off every step. Test: the same solver and DAVOF machinery with the
  plicRDF normal (`normalModel plicRDF`, the helper plicRDF reconstruction).
- H2 (two-phase coupling): the store and reset of alpha_f under the outer correctors or the velocity
  coupling. Read-out 1 speaks against the pairing part. Test: frozen velocity (`frozenFlow true`, U and phi of
  JSu at 2e-4) for plicRDF and DAVOF from t = 0; and H1's control row runs in davofInterIsoFoam with the
  same coupling.
- H3 (rules inside the ring fit): the gradient-of-alpha cells (`ringLinearGradAlpha`) or the explicit
  centroids (`ringLinearExplicitCentroids`). Test: one key off per row.
- H4 (inflow face fraction): alpha_f on the jet inlet differs from alpha_b. Small (read-out 3); tested only if
  H1 to H3 leave the excess unexplained.

## Rows (one variable each; binaries of this clone; 8 ranks; t = 0 to 3e-4, 300 steps; writes every 1e-4)

| Row | Solver | Difference to its source |
|---|---|---|
| P | interIsoFoam | none (JSu's case) |
| G | davofInterIsoFoam | none (JGu's case, G3xn) |
| GnP | davofInterIsoFoam | `normalModel plicRDF` |
| GnoGrad | davofInterIsoFoam | `ringLinearGradAlpha false` |
| GnoX | davofInterIsoFoam | `ringLinearExplicitCentroids false` |
| FP, FG, FGnP | as P, G, GnP | `PIMPLE/frozenFlow true`, U and phi from JSu at 2e-4 |

Read-out per row and written time: cells with alpha <= 1e-2, far cells, partially filled cells, liquid
volume, liquid in far cells (D0 function object, serial, on the reconstructed fields); p_rgh iterations;
execution time.

## Predictions (with falsifiers)

- Q0 (reproduction): P and G reproduce JSu's and JGu's counts at 1e-4, 2e-4, 3e-4 exactly (10/12/18 and
  37/70/61). Falsifier: any difference (then the binaries differ from round JU's in results, and the keys
  "bit-identical when off" since 2026-12-05 are in question).
- Q1 (H1): GnP has at most 1.3 times P's low cells and at most 3 far cells at each of the three times.
  Falsifier: GnP at least 2 times P at two of the three times (then the excess comes from DAVOF's machinery
  other than the normal, or from the coupling).
- Q2 (H2): FG has at least 2 times FP's low cells at 2e-4 and 3e-4 (the excess is a property of the
  advection, not of the coupling). Falsifier: FG below 1.3 times FP at both times.
- Q3 (H3, information): if a key-off row brings the low cells to at most 1.3 times P, that rule produces
  them. I expect neither to: GnoGrad has at least as many far cells as G (the gradient rule was introduced
  against detached debris), GnoX within 0.7 to 1.3 of G.

How a prediction could pass for the wrong reason: GnP could match P because the helper plicRDF positions its
own planes and the DAVOF positioning differs only in tolerance; then the positioning and the face-fraction
predictor are not tested by GnP (alpha_f enters GnP only through the selection's diagnostics). This is
intended: GnP isolates the normal. A frozen field at 2e-4 is not the field the liquid would see later; Q2
judges only the early root region.

## Fix (round 2, only if Q1 holds)

A candidate behind a new key, default off, bit-identical when off, one sentence with a mathematical criterion,
judged on: the jet's low cells, far cells, liquid volume and p_rgh iterations (to 3e-4 and, if it holds, to
9e-4), and E_shape, planes and cost on the advection gates (shear 3D N 32, deformation 3D N 32, shear 2D
N 128, Co 0.5, against PLIC and G3xn). Its pre-registration is appended here before its runs.

## Round 1 outcome (jobs 58220694, 58220700, 58220708; lib 50494a3b, davofInterIsoFoam 58b14668; tables in REPORT-inv-debris-tables.md)

- Q0 held: P and G reproduce JSu and JGu in every printed count (10/12/18 and 37/70/61 low cells).
- Q1 held: GnP (davofInterIsoFoam, DAVOF machinery, plicRDF normal) gives 10/12 low cells and 407 394
  p_rgh iterations against P's 10/12 and 407 399: the excess is the normal model, not the coupling,
  the positioning or the face-fraction predictor.
- Q2 held at 3e-4 (frozen U, phi of JSu at 2e-4: FG 58 against FP 21, 15 far against 0), not at 2e-4
  (8 against 10). FGnP equals FP in every printed count. The mechanism exists in pure advection.
- Q3: GnoGrad sheds catastrophically (16 845 low cells at 3e-4, almost all detached): the gradient rule is
  what keeps the current row near plicRDF. GnoX (positioned centroids) gives 14/15/27 low cells
  (P 10/12/18), 0/0/5 far, and 408 407 p_rgh iterations (1.002 of P; G 1.040). My expectation "GnoX
  within 0.7 to 1.3 of G" is falsified: the explicit centroids produce most of the excess.

## Round 2 (pre-registered before its runs)

Candidate `ringLinearExplicitNewton true` (key read by davof, default false, bit-identical when off): the
ring's explicit centroids are the centroids of the explicit plane moved by one Newton step on the cut
volume, p_1 = p_0 + (alpha_k - alpha_plane(p_0)) V_k / |A(p_0)|; member iff the moved plane cuts the cell.
One cut more per interface cell; the fluxed plane is still the CCS plane. Mechanism (hypothesis): where
(alpha_k, alpha_f) are not consistent with one plane (the under-resolved root, new interface cells with
stale face fractions) the explicit plane lies far from the volume (defects up to 0.99 in the jet log), and
its centroid shifts the fit's weights; the Newton step moves it towards the alpha_k-positioned plane at
the cost of one cut instead of a CCS positioning.

Rows: GxN (G + the key), GnoX (G with positioned centroids, the existing key), controls P and G.
Tests: (a) frozen U, phi of JSu at 2e-4 to 3e-4 (G must repeat round 1, inertness of the new binary);
(b) frozen U, phi of JSu at 9e-4 to 9e-4 (developed jet; P, G, GnoX, GxN); (c) two-phase GxN and GnoX
from t = 0 to 9e-4, compared with the stored JSu and JGu (round JU, same case, same rank count; G
reproduces JGu exactly, Q0).

Predictions:

- N0 (inertness): with the new binary, G (key off) repeats round 1's frozen counts 8/8/58 exactly.
- N1 (frozen 2e-4): GxN has at most 1.3 times FP's low cells at 3e-4 (at most 27) and at most 3 far
  cells. Falsifier: GxN at least 0.8 times G (at least 46): the Newton step does not remove the mechanism
  (then membership or the orientation of the explicit plane is the cause, not the centroid's offset).
- N2 (two-phase to 9e-4): GxN and GnoX each have at most 1.3 times JSu's low cells at 9e-4 (at most 110;
  JGu 165), at most 20 far cells (JSu 10, JGu 63), liquid volume at 9e-4 within 0.1 % of JSu's, p_rgh
  iterations over the 900 steps within 0.99 to 1.01 of JSu's.
- N3 (cost, single runs on a shared node, information only): reconstruction time of GxN within 1.10 of
  G's, GnoX 1.2 to 1.4 of G's (one CCS positioning more per interface cell).
- If N2 holds for GxN: advection gates shear 3D N 32, deformation 3D N 32, shear 2D N 128, OF Co 0.5,
  rows PLIC, G3xn, G3xn + key: E_shape of the key row within 0.95 to 1.05 of G3xn's, planes within 1.05,
  mass error and bounds at G3xn's level.

## Round 2, first read (frozen rows; written before the two-phase rows finish)

- N0 held: G with the new binary (lib 2449701e) repeats 8/8/58 low cells on the frozen 2e-4 testbed.
- N1 falsified: GxN 25/21/54 low cells (G 8/8/58), far 5/7/23 (G 0/0/15). The Newton step does not
  remove the mechanism.
- Frozen U, phi of JSu at 9e-4, t = 0 to 9e-4 (developed jet; not pre-registered as a judged test, an
  observation): P 79 low / 4 far at 9e-4, G 214 / 109, GnoX 195 / 108. On this testbed the positioned
  centroids do NOT remove the excess. My reading of round 1 ("the explicit centroids produce most of the
  excess") holds only for the first 300 two-phase steps; it is not the mechanism.

## Round 3 (diagnostic, information; pre-registered before its run, job 58221642)

Frozen 9e-4 testbed to 9e-4, rows GnP (plicRDF normal in DAVOF), Gyo (`normalModel youngs`, the Gauss
gradient of alpha), Gw10 (kernel width 1.0). Expectations: GnP within 1.1 of P (79); Gyo within 1.3 of P
(a gradient normal does not shed); Gw10 between G and P. If Gyo sheds like G, the excess is not specific
to the ring fit but to DAVOF's positioning or selection with any non-plicRDF normal.

## Round 3 outcome (job 58221642) and the frozen GxN row (job 58221459)

Frozen U, phi of JSu at 9e-4, t = 0 to 9e-4, low cells / far cells at 9e-4:
P 79 / 4, GnP 79 / 4 (equal to P), G 214 / 109, GnoX 195 / 108, GxN 156 / 64, Gw10 105 / 36,
Gyo 3972 / 3841.

- GnP within 1.1 of P: held (equal in every printed count).
- Gyo within 1.3 of P: falsified, catastrophically (50 times P): a plain Gauss gradient of alpha in DAVOF's
  selection and positioning sheds like the ring fit without the gradient rule (GnoGrad). plicRDF's normal
  is what keeps the low-alpha cells attached, not "any gradient".
- Gw10 between G and P: held, 105 (1.33 of P). The kernel width is the strongest single factor seen: width
  0.75 (the current row) sheds about three times the excess of width 1.0 on this testbed.

## Round 4 (pre-registered before its run, job 58221828)

Two-phase Gw10 (G3xn with `ringLinearKernelWidth 1.0`, i.e. the row G3x of before 2026-12-05) from t = 0
to 9e-4 against the stored JSu / JGu. Predictions: low cells at 9e-4 at most 1.3 times JSu's (at most 110),
far cells at most 25, p_rgh iterations over 900 steps within 0.99 to 1.015 of JSu's (JGu 1.037), liquid
volume at 9e-4 within 0.1 % of JSu's (JGu -0.19 %).

## Round 2 and 4 two-phase outcome (jobs 58221473, 58221828), to 9e-4 against the stored JSu / JGu

| row | low at 9e-4 | far | p_rgh iterations, 900 steps (/ JSu) | Phase-1 volume fraction at 9e-4 |
|---|---|---|---|---|
| JSu (round JU) | 85 | 10 | 1 215 172 (1) | 0.00103789 |
| JGu (round JU) | 165 | 63 | 1 260 697 (1.037) | 0.00103595 |
| GxN | 217 | 103 | 1 247 281 (1.026) | see tables |
| Gw10 | 176 | 78 | 1 262 687 (1.039) | 0.0010379 |

- N2 falsified for GxN (217 low cells, 103 far). GxN is rejected.
- Round 4 falsified for Gw10 (176 low cells, 78 far, 1.039 of the pressure iterations); its liquid volume
  at 9e-4 equals JSu's to the printed digits (JGu -0.19 %). The frozen testbed (Gw10 1.33 of P there)
  does not predict the two-phase count: the two-phase coupling changes the velocity the liquid sees.
- Only the plicRDF normal (GnP) has matched plicRDF in two-phase so far (to 3e-4).

## Round 5 (pre-registered before its build and run)

Candidate `ringLinearExcludeSelf true` (key read by ringLinear, default false, bit-identical when off): the
cell k is not a member of its own fit (j != k). Mechanism (hypothesis): with kernel width 0.75 the
cell's own member carries weight g = 1 against exp(-(1/0.75)^2) = 0.17 for a face neighbour one cell
away (0.37 at width 1.0); in a low-alpha cell beside under-resolved liquid its own m_k (from face
fractions that one plane cannot reproduce) then sets the normal, the sensitivity of the rejected own
normal (`cellLocal`) re-enters through the weight, and the plane hands thin liquid to the cross flow.
Excluding the own member removes that weight without widening the kernel for the other members.

Tests: (a) frozen U, phi of JSu at 9e-4, t = 0 to 9e-4, rows G (inertness of the new binary: must repeat
214 / 109) and GxS; (b) two-phase GxS from t = 0 to 9e-4; (c) two-phase GnoX from t = 0 to 9e-4 (does
the near-plicRDF count of GnoX to 3e-4 persist?).
Predictions: GxS frozen at most 1.3 times P's low cells at 9e-4 (at most 103), at most 20 far.
GxS two-phase at most 1.3 times JSu's low cells at 9e-4 (at most 110), at most 25 far, p_rgh within 1.015
of JSu's. Falsifier: GxS two-phase at least 0.8 times JGu (at least 132 low cells). GnoX two-phase
(information): I expect it to rise towards JGu after 3e-4 as on the frozen testbed (at least 130).
If GxS holds, it is a candidate only: the advection gates (E_shape, planes, cost) are not run in this
investigation's budget.

## Round 5 outcome and the verdicts (jobs 58222401, 58222410, 58222419; lib 687ac9f3)

- Inertness of lib 687ac9f3: frozen G repeats 214 / 109 at 9e-4: held.
- GxS frozen 143 / 49 (prediction at most 103 / 20): falsified. GxS two-phase 151 low / 61 far at 9e-4,
  p_rgh 1.0325 of JSu: the falsifier (at least 132) fired. GxS is rejected.
- GnoX two-phase to 9e-4 (information): 111 low / 26 far (JSu 85 / 10, JGu 165 / 63), p_rgh iterations
  1 223 528 = 1.007 of JSu (JGu 1.037), Phase-1 volume fraction 0.00103789 = JSu's (JGu 0.00103595).
  My expectation (at least 130) is falsified in the favourable direction. On the frozen testbed GnoX did not
  help (195 against G's 214): the frozen testbed does not rank two-phase rows.

Answer (measured on this case, 100 x 50 x 50, 8 ranks, to 9e-4):
1. The excess comes from the ringLinear normal. With DAVOF's selection, CCS positioning, face-fraction
   predictor and davofInterIsoFoam's coupling unchanged and the plicRDF normal (GnP), every count equals
   plicRDF's. Within the ring fit, the explicit centroids (`ringLinearExplicitCentroids true`) carry most
   of the two-phase excess and of the additional pressure iterations: with positioned centroids the low
   cells are 1.31 of plicRDF's instead of 1.94, the p_rgh iterations 1.007 instead of 1.037, the liquid
   volume equal to plicRDF's at 9e-4. The gradient rule is indispensable (without it 16 845 low cells at
   3e-4). Narrower kernel, own member, Newton-moved centroids: tested, no two-phase gain.
2. Not specific to the coupling: alpha and alpha_f stay paired over the outer correctors (printed digits,
   2700 steps), GnP in the same solver equals plicRDF, and frozen-velocity advection shows the excess.
3. No new key removes the excess. The existing key (positioned centroids) reduces it to 1.3 of plicRDF on
   the jet; it reverses the decision of 2026-12-05 ("keep explicit centroids") and costs one CCS positioning
   per interface cell; its effect on E_shape and cost in the advection matrix (G3xn-type width 0.75 with
   positioned centroids) and on the dam break is not measured here. Tomislav's decision.
