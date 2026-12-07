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
