# inv-wisps: the source of the DAVOF row's extra wisps on the 3D dam break (pre-registration)

Branch `davof-inv-wisps` (from `davof-iso-locate` cf350fcc). Agent investigation of 2026-12-07, open
point 8b of method-state. Folder `$W/inv-wisps/` (W = /work/scratch/tm83tomy/davof/agents/iterlin).
Written and pushed before the first scored job.

## Known (round DB2, centroids 2, inv-debris)

- A wisp: a cell with alpha in (1e-8, 1e-2] ("low"); detached ("far"): no cell with alpha > 0.5
  within two face rings.
- DB2 (`REPORT-dambreak2-tables.md`, 8 ranks, tutorial settings: Euler, `Gauss limitedLinearV 1`,
  `clip true`, `snapTol 1e-12`, isoFaceTol and surfCellTol 1e-6, nAlphaBounds 3, maxCo and
  maxAlphaCo 0.5, `nOuterCorrectors 1`): low cells DK (current row) / DP (plicRDF):
  0.26 s 2939 / 1594, 0.28 s 5095 / 1679, 0.30 s 8119 / 1584, 0.36 s 22539 / 6132.
- Jet: with plicRDF's normal inside the DAVOF loop (GnP) the counts equal plicRDF's.

## Derivation before the runs (from the code, leia cf350fcc)

1. `nOuterCorrectors 1` on the dam break: the store and reset of alpha_f in `alphaEqnSubCycle.H`
   is not executed. It cannot be the source here. (DERIVED)
2. With `normalModel plicRDF` (`davofNormalModels::plicRDF`) alpha_f no longer enters any plane:
   the normal is plicRDF's, the position is CCS from alpha_k, the interface cells are selected
   from alpha alone (`interfaceCellRule alphaOnly`, surfCellTol 1e-6, the same set as plicRDF's
   surface cells). The predictor still runs but its alpha_f is read by nothing that fluxes.
   The DAVOF loop with plicRDF's normal therefore differs from plicRDF only in the positioning
   (CCS to 1e-14 against vofCutCell to isoFaceTol 1e-6). If this row matches plicRDF, the
   predictor, its fallback, the selection and clip/snap are cleared as sources, and the normal
   (with alpha_f as its input) is the source. (DERIVED)
3. In the DB2 logs at t = 0.30 the time step is set by maxCo (Courant max 0.500, interface
   Courant max 0.25 in both rows), not by maxAlphaCo; DK's deltaT is 4.44e-4 against DP's
   5.13e-4. The statement in FINDINGS 2026-12-07 ("the time step is limited by maxAlphaCo over the
   interface cells") is then wrong at least in this window; the read-out below records which
   limit is active at every step. (MEASURED from the logs, to be confirmed)

## Read-out (both rounds)

A coded function object (`$W/inv-wisps/wispsFO`, appended to the restart rows' controlDict,
read-only, parallel two-ring maximum) prints at every step: partial, low, near / far, mid-far,
liquid in low and far cells, low cells touching a wall, low cells by height (10 bins of 0.0584 m),
low cells in the first cell layer, births of low cells (from empty, from fuller) and deaths (to
empty, to fuller), the Courant number, the interface Courant number (0.01 <= alpha <= 0.99, as
alphaCourantNo.H), the largest Courant number among low cells; and the cell with the largest
Courant number (alpha, two-ring maximum, |U|, position). Mean lifetime of a wisp: population over
the death rate (Little's law).

## Round W1 (one job, 8 ranks, shared node, no timing claim): the discriminator, Q1 and Q2

Restart at 0.26 s, end 0.36 s, the binary of the main clone (libleiaDavof.so b6576693).
Job script `$W/inv-wisps/ww.sbatch`.

| Row | Fields at 0.26 from | fvSolution |
|---|---|---|
| K | DK | DK (current row) |
| KnP | DK | DK + `normalModel plicRDF` |
| KP | DK | DP's (plicRDF, everything else as DP) |
| P | DP | DP's |

Predictions:

- **W0** (reproduction): K's low counts at 0.28 and 0.30 equal DB2's DK (5095, 8119) to within
  1 % (the binary changed from 278ffa40 to b6576693; PC0 of centroids 2 says bit-identical).
  Falsifier: more than 1 % off: the restart or the binary changes the run; then all rows are
  compared only among themselves.
- **W1** (the discriminator): KnP / KP of the low count within 0.8 to 1.25 at 0.30 and 0.36 s
  (same initial state): the normal is the source. Falsifier: KnP / KP above 1.5 at 0.30 or 0.36:
  a part of the loop other than the normal produces the excess; then the next round turns those
  parts off one at a time (predictor fallback, selection tolerance, clip / snapTol).
  Could pass for the wrong reason: if the excess needed the K state built up since t = 0, K itself
  would fall to KP's level too; W3 guards this.
- **W2** (lifetime of the inherited excess): KP / P of the low count below 1.5 at 0.30 and below 1.3
  at 0.36 (the 1.84 times excess at 0.26 decays under plicRDF within 0.1 s). Falsifier: above 1.5 at
  0.36: the wisps live long, the state difference persists.
- **W3** (the loop produces the excess, not the state): K / KP of the low count at least 3 at 0.30 s.
  Falsifier: below 2.
- **W4** (time step): in every row the Courant number of the step is 0.5 within 1 % at more than
  90 % of the steps between 0.27 and 0.36 s, the interface Courant number below 0.5; K's number of
  steps at least 8 % above KP's. Falsifier: the interface Courant number reaches 0.5 in more than
  10 % of K's steps. Hypothesis to be read (no prediction on its direction): the cell that sets the
  Courant number in K is an air or wisp cell (alpha <= 1e-2) near low cells.

## Round W2 (second job, parallel to W1): Q3, per step or per unit time

Rows K25 and KP25: K and KP with `maxCo 0.25; maxAlphaCo 0.25`, same restart and window.

Derivation: a wisp is born when a plane's flux wets a dry cell. If the births are a per-step event
(each step's planes leak a fixed set of corners into dry cells, independent of dt), births per unit
time double when dt halves. If they follow the flow (liquid that physically breaks up, or a leak
whose volume per step scales with dt and wets the same cells), births per unit time do not depend
on dt.

- **C1**: the excess births of K over KP per unit time between 0.26 and 0.36 s, at Co 0.25 divided
  by that at Co 0.5: about 2 (1.6 to 2.4) means per step; 0.8 to 1.25 means per unit time; in
  between: mixed. Both readings stated before the run, no favoured outcome.
- **C2**: low count of K25 / K at 0.30 s, same bands.

## Later rounds (designed after the verdicts of W1 and W2)

If W1 holds, the normal is the source: decompose the ring-fit normal on the dam break (gradient
rule cells against fit cells, the selection of fit members; the explicit centroids were measured
in centroids 2) with one variable per row, derive the mechanism, and only then a fix behind a key
(default off), judged on: the dam break (low cells, steps, p_rgh iterations), the jet (low cells
at 6e-4 or 9e-4), and the advection gates (E_shape of the current row at S3_N32, D_N64, M1_2D_N128
not above 1.05 of its value). Addenda are appended to this file before their jobs.

Budget: at most 15 jobs, 8 ranks, 30 minutes, at most 3 in the queue.

## Addendum 1 (2026-12-07, about 19:40, before rounds W3 and W4): verdicts of W1 and W2, next rounds

Jobs 58234607 (W1) and 58234608 (W2), node mpsd0002, libleiaDavof.so b6576693, davofInterIsoFoam
58b14668. Numbers from `ww_tab.py` (tables file follows at the end of the investigation).

Verdicts:

- W0 held exactly: K's low counts 5095, 8119, 12067, 17878, 22539 at 0.28 to 0.36 are DB2's DK in
  every digit; P reproduces DB2's DP (1679, 1584, 1920 at 0.28 to 0.32).
- W1 held (KnP / KP 1.06 at 0.30, 1.12 at 0.36), but it does not answer the question as posed: W3
  and W2 fired.
- W3 FALSIFIED: K / KP 1.27 at 0.30 (falsifier: below 2), 1.52 to 1.71 at 0.32 to 0.36.
- W2 FALSIFIED: KP / P 4.03 at 0.30, 6.72 at 0.36. plicRDF started from the current row's state at
  0.26 produces almost as many wisps as the current row. The excess over P after the impact is
  carried mostly by the STATE at 0.26, not by the reconstruction inside the window. Inside the
  window the DAVOF loop adds 1.27 to 1.71 times, and with plicRDF's normal only 1.06 to 1.12 times:
  the in-window part is the normal's, as on the jet.
- W4 FALSIFIED as written: the Courant number is at 0.5 within 1 % in 70 % of K's steps (the rest
  are recovery steps after drops of dt), but the interface Courant number never reaches 0.5 (max
  0.33 in K, 0.45 in KP): maxAlphaCo never sets the time step in this window. K takes FEWER steps
  than KP (508 against 542) and 1.03 times P's (494). The cell that sets the Courant number is an
  air cell (alpha <= 1e-8) in 91 % of K's steps; at 0.33 to 0.34 s it sits at the right wall with
  |U| up to 105 m/s (K), median over the window 19 m/s (K), 23 (KP), 3 to 4 m/s (P).
- C1: excess births of K over KP per unit time at Co 0.25 / at Co 0.5 = 0.89; C2: K25 / K of the
  low count at 0.30 = 1.09: per unit time (both in the band 0.8 to 1.25). The births follow the
  flow, not the number of steps.
- Measured: the wisps are detached (far / low 0.86 to 0.89 at 0.36 in K, KP, KnP; 0.60 in P), high
  in the splash (y 0.23 to 0.47 m), hold 8e-5 of the liquid; their mean lifetime is 74 to 91 steps
  (14 to 18 ms) in K, KP, KnP against 9 steps (4 ms) in P. The far cells at 0.26 hold 4.5e-9 m^3 in
  DK against 6.5e-12 in DP: DK's detached cells carry 700 times the liquid of DP's.

Reading (HYPOTHESIS): detached liquid seeds in the air above the splash, present at 0.26 in the
DAVOF state, are multiplied after the impact by any isoAdvector reconstruction; P lacks the seeds.
Two questions follow: (a) are the seeds (alpha) the carrier, or the velocity field of the state;
(b) where do the seeds come from before 0.26.

### Round W3 (restart at 0.12 s from DK and DP, end 0.26 s): who seeds

Rows K, KnP, KP from DK at 0.12 (DK / DP low counts at 0.12: 124 / 108), P from DP at 0.12; the
read-out extended by decades of the low cells ((1e-8, 1e-6] are not interface cells at surfCellTol
1e-6 and are fluxed upwind; (1e-6, 1e-4]; (1e-4, 1e-2]), the same for the far cells and their liquid,
and the largest |U| in cells with alpha <= 1e-2.

- **S0**: K at 0.26 reproduces DB2's DK (low 2939) exactly.
- **S1** (the normal seeds before the impact): KnP / KP of the low count within 0.8 to 1.25 at 0.20
  and 0.26, K / KP at least 1.5 at 0.26, and the liquid in the far cells at 0.26 of K at least 30
  times KP's while KnP's is within 3 times KP's. Falsifiers: KnP / KP above 1.5 at 0.26 (another part
  of the loop seeds); K / KP below 1.3 at 0.26 (the seeds come from before 0.12).

### Round W4 (restart at 0.26 s from DK, end 0.36 s): are the seeds the carrier

Rows Kc and KPc: K and KP with the detached low cells removed at 0.26 by `cleanDict` (diagnostic
only: alpha set to 0 where 0 < alpha <= 1e-2 and no alpha > 0.5 within two face rings, alpha_f
zeroed on faces whose two cells then hold alpha <= 1e-2 and one of which was cleaned; liquid
removed printed, expected below 1e-5 of the liquid). Velocity, pressure and the rest of alpha
unchanged.

- **R1** (seeds carry it): KPc / P of the low count at most 1.5 at 0.30 and at 0.36. Falsifier: KPc /
  KP at least 0.8 at 0.36 (the velocity field or the attached wisps carry it).
- **R2**: Kc / KPc between 1.0 and 1.7 (the loop's own share, as K / KP).

## Addendum 2 (2026-12-07, about 20:00, before rounds W5 and W6): corrections, verdicts of W3 and W4

Jobs 58235022 (W3), 58235023 (W4, failed in the cleaning step: the inletOutlet patch needs phi;
no run), 58235067 (W4 resubmitted with phi loaded). Binary as before.

**Corrections of addendum 1 (my error):** the table of addendum 1 was generated while row P was
still running; for P at 0.34 and 0.36 it repeated an earlier line. Complete: P's low count 3829 at
0.34 and 6132 at 0.36 (DB2's values exactly). Hence KP / P is 4.03 at 0.30, 2.74 at 0.34, **2.34**
at 0.36 (not 6.72); K / P 5.13, 4.67, **3.68**; W2 stays falsified (above 1.5 at 0.36). P's mean
wisp lifetime over the whole window is 26 steps (5 ms), not 9; far / low at 0.36 is 0.68, not 0.60;
the median |U| of P's Courant cell is 22.6 m/s, not 3 to 4: P has the same fast air at the right
wall after 0.33 s. The statement "K's Courant cell is faster than P's" is withdrawn.

Verdicts:

- **S0 FALSIFIED (restart perturbation):** K restarted at 0.12 gives 3081 low cells at 0.26
  against DB2's continuous 2939 (+4.8 %); P restarted at 0.12 gives 1682 against 1594 (+5.5 %). A
  restart at 0.12 is not bit-identical to the continuous run (state not in the written fields);
  the restart at 0.26 was (W0) because DB2's window 2 itself restarted there. Rows are compared
  only within one restart.
- **S1 (normal seeds before the impact): held for the liquid in detached cells, not for the count.**
  At 0.26 K / KP of the low count 1.73 (held, at least 1.5); KnP / KP 1.45 (outside 0.8 to 1.25,
  falsifier above 1.5 not fired). Liquid in far cells at 0.26: K 4.3e-9 m^3, KP 6.9e-12, KnP
  1.3e-11 (K 620 times KP; KnP 1.9 times KP: held). Far cells with alpha above 1e-6 at 0.26: K 23,
  KP 0, KnP 0, P 0. 88 to 93 % of all low cells before the impact are in (1e-8, 1e-6]: not
  interface cells at surfCellTol 1e-6, fluxed upwind.
- **R1 mostly held:** KPc / P 1.63 at 0.30 (above 1.5), 1.35 at 0.36 (held); KPc / KP 0.35 to
  0.58 (falsifier at least 0.8 not fired). Removing the detached cells of the state at 0.26
  (22 296 cells, 8.7e-7 of the liquid) removes most of plicRDF's inherited excess.
- **R2 FALSIFIED:** Kc / KPc 1.18 at 0.27 rising to 2.75 at 0.32, 2.32 at 0.36 (band 1.0 to 1.7):
  the DAVOF loop re-seeds within 0.04 s after the cleaning (Kc / K 0.62 at 0.30, 0.85 at 0.36).
- Information: cleaning changes neither steps nor pressure iterations in 0.26 to 0.36 (Kc 515
  steps, 22 663 iterations against K's 508, 22 559; KPc 541, 23 786 against KP's 542, 23 865).
  In this window the wisps do not set the time step. In DB2's logs maxAlphaCo is reached in 0 to
  5 steps of windows 3 and 4 in either row: after the impact the step is set by maxCo (air or
  liquid velocity), never by the interface Courant number.

Reading (DERIVED from W1 to W4, HYPOTHESIS on the geometry): the ringLinear normal puts liquid
into detached cells (alpha 1e-6 to 1e-2) before and after the impact, plicRDF's normal in the same
loop does not; each detached cell then sheds a cloud of cells below surfCellTol (1e-6) that
isoAdvection fluxes upwind; that cloud is most of the count. plicRDF multiplies seeds it is given
(KP), but makes few of its own.

### Round W5 (restart at 0.12 from DK, end 0.26): which part of the ring fit seeds

One variable per row against K and KP of W3 (same restart, same binary):
Kc0 (`ringLinearCorrection false`: the kernel-weighted ring mean of m_j, no linear correction),
KxF (`ringLinearExplicitCentroids false`), KxC (`ringLinearExplicitCCS true`), Kw10
(`ringLinearKernelWidth 1.0`), KrA (`normalModel ringArea`), KnPv (`normalModel plicRDF` and
`positioning vofCutCell`: plicRDF's normal and positioning inside the DAVOF loop).
Metric: the mean over the window of the far cells with alpha in (1e-6, 1e-2] and of their liquid
(new table section), and the low count at 0.26.

- **F1**: a row whose change removes the seeding has its mean far-seed liquid within 3 times KP's;
  a row that does not, within a factor 2 of K's. My expectation (not a prediction with a
  falsifier): KxF and KxC between the two (they halved the jet's wisps), Kc0 unknown, Kw10 and KrA
  at K or above, KnPv at KnP.
- **F2**: KnPv / KnP of the low count at 0.26 within 0.8 to 1.25 (CCS against vofCutCell does not
  matter for the count).

### Round W6 (restart at 0.5 s, end 0.6 s, two jobs): do the wisps cost steps where DB2 lost them

DB2's window 3 (0.5 to 0.76): DK 1408 steps, DP 1223 (1.15), set by maxCo. Rows K and Kc (cleaned
as in W4) from DK at 0.5 (job W6a), KP from DK and P from DP at 0.5 (job W6b).

- **T1**: K / P of the steps in 0.5 to 0.6 at least 1.08.
- **T2** (the wisps drive the step): Kc / K of the steps at most 0.95. Falsifier: at least 0.99 (the
  wisps do not set the time step; the extra steps come from the velocity field of the state).
- **T3**: KP / P of the steps: at least 1.08 means the state at 0.5 (velocity) carries the extra
  steps; within 1.03 means the DAVOF loop makes them.

## Addendum 3 (2026-12-07, about 20:15, before rounds W7 and W8): verdicts of W5 and W6

Jobs 58236017 (W5), 58236018 (W6a), 58236019 (W6b); binary as before.

Mean over 0.12 to 0.26 of the liquid in detached cells with alpha in (1e-6, 1e-2] (the seeds),
restart at 0.12 from DK (W3 and W5): K 2.89e-9 m^3, KP 5.1e-11, KnP 2.0e-10, P (from DP) 8.9e-11;
Kc0 (no linear correction) 8.0e-10, Kw10 (width 1.0) 1.35e-9, KxF (positioned centroids)
2.68e-9, KxC (explicit planes by CCS) 3.86e-9, KrA (ring sum) 4.5e-11, KnPv (plicRDF's normal and
positioning) 5.1e-11.

- **F1:** no single key brings the seeds to KP's level except replacing the fit: KrA (the ring
  sum of the m_j, no fit, no kernel, no gradient rule) 4.5e-11, at KP. The linear correction is the
  largest single part (Kc0: 3.6 times fewer seeds than K, still 16 times KP); the kernel width
  next (Kw10: 2.1 times fewer); the centroids not at all (KxF, KxC at K). KrA has the most low
  cells of all rows at 0.26 (3580): cells below 1e-6, not seeds.
- **F2 FALSIFIED:** KnPv / KnP of the low count at 0.26 = 0.74: with plicRDF's normal, CCS
  positioning gives 1.34 times the low cells of vofCutCell positioning (KnPv is within 1.08 of
  KP). The count excess of KnP over KP is the positioning's, the seeds' excess (2.0e-10 against
  5.1e-11) as well.
- **T1 held:** K / P of the steps in 0.5 to 0.6 = 322 / 280 = 1.15.
- **T2 FALSIFIED:** Kc / K = 325 / 322 = 1.01: the wisps do not set the time step (Kc has 0.28 of
  K's mean low count over the window, the same steps and p_rgh iterations 15 975 against 16 004).
- **T3:** KP / P = 322 / 280 = 1.15, p_rgh 15 358 / 11 664 = 1.32: plicRDF run from the DAVOF
  state at 0.5 takes as many steps as DAVOF. The extra steps and pressure iterations after the
  impact are carried by the flow state, not by the reconstruction inside the window and not by
  the wisps.

### Round W7 (two jobs): is the extra cost after the impact systematic or one realization

The restart at 0.12 perturbs the run (S0: +5 % low cells at 0.26). Rows Kr (K from DK at 0.12)
and Pr (P from DP at 0.12), each run to 0.6 s; steps and p_rgh iterations counted in 0.26 to 0.36,
0.36 to 0.5 and 0.5 to 0.6 and compared with the continuous DB2 rows (0.5 to 0.6: K 322, P 280
from the restarts W6).

- **V1** (systematic): Kr / Pr of the steps in 0.5 to 0.6 at least 1.08 and Pr within 5 % of 280.
  Falsifier (one realization): Pr differs from 280 by more than 10 %, or Kr / Pr below 1.03.

### Round W8 (after a build of the clone): key `ringLinearConvex` (default false)

Mechanism to test (DERIVED from F1: the linear correction is the largest part): the fit's weights
1/W - (q_j - qbar).y become negative where x_k lies off the cloud of the ring's centroids (a
low-alpha cell beside a curved or thin interface); the fit then extrapolates the normal field
beyond the ring and turns the plane of the cell towards the air, so that its liquid is fluxed
away from the interface. The key clips the weights at zero: the normal is a non-negative
combination of the ring's area vectors g_j m_j (one rule, no parameter). Code: branch
davof-inv-wisps, `ringLinearNormal.[HC]`.

- **X0** (inertness): with the key off the clone's binary reproduces W3's K (every WISP line equal)
  and D_N32 serial E_shape 6.50226869488197690e-03.
- **X1**: KX (K + `ringLinearConvex true`, restart at 0.12 from DK, end 0.26) has mean seed liquid
  at most 0.3 of K's (2.89e-9). Falsifier: at least 0.7 of K's (the negative weights are not the
  mechanism).
- **X2** (only if X1 holds): E_shape of the current row with the key on, S3_N32, D_N64 and
  M1_2D_N128 (T = 8, band over the rank counts as rounds Q and P5), at most 1.05 of the current
  row's.
- **X3** (cost, expected no change from W4 and W6): steps and p_rgh iterations of KX within 3 % of
  K's over 0.12 to 0.26.

## Addendum 4 (2026-12-07, about 20:05, before the last job): verdicts of W7 and W8, round X4

Jobs 58236470 (build, failed: the git-ignored stamp file `leiaStamp_leiaDavof.C` is written by
`etc/leia-stamp.sh`, which my build script did not call), 58236554 (build, libleiaDavof.so
26b16db5; the applications are the main clone's, copied, linking the clone's library),
58236471 (W7 Kr), 58236472 (W7 Pr), 58236579 (W8), 58236690 (gates).

- **V1 held (systematic):** in 0.5 to 0.6 the perturbed realizations give Kr 310 steps / 15 244
  p_rgh iterations, Pr 283 / 11 887 (Pr within 1.1 % of 280): Kr / Pr 1.095 steps, 1.28 p_rgh
  (continuous DB2 restarts: 1.15, 1.37). In 0.26 to 0.36: 1.07 / 1.07; 0.36 to 0.5: 1.03 / 1.06.
  The extra steps and iterations of the DAVOF row after the impact are reproducible over two
  realizations, while (T2, T3) they sit in the flow state, not in the wisps or in the
  reconstruction of the window.
- **X0 held:** key off, the clone's binary reproduces W3's K in every printed number (318 steps,
  4925 p_rgh iterations, every WISP line), and D_N32 serial E_shape 6.50226869488197690e-03.
- **X1 neither held nor falsified:** KX's mean seed liquid 1.57e-9 m^3 = 0.54 of K's (band at most
  0.3; falsifier at least 0.7). Low count at 0.26: 0.64 of K's. The negative weights carry about
  half of the seeding.
- **X2 held:** E_shape KX / K: S3_N32 (1 rank) 1.0006, D_N64 (8 ranks) 1.016, M1_2D_N128 (T = 8)
  band 1.0411e-5 to 1.0496e-5 over 1, 2, 4, 8 ranks against K's 1.2190e-5 to 1.2202e-5 (0.85 to
  0.86).
- **X3 held:** KX 322 steps / 5002 p_rgh iterations against K's 318 / 4925 (+1.3 %, +1.6 %).

### Round X4 (last job): the key on the coarse jet

Row JX = round P5's JK (jetU/JGu with the two cost keys) + `ringLinearConvex true`, t = 0 to
6e-4, 8 ranks, the D0 read-out at 3e-4 and 6e-4; references JK 143 low / 67 far, JSu (plicRDF)
50 / 0 at 6e-4 (jetC, round P5).

- **X4:** JX's low count at 6e-4 at most 0.75 of JK's (107). Falsifier: at least 0.9 of JK's (129).
  p_rgh iterations to 6e-4 reported against JK's and JSu's (no prediction; one shared node, counts
  only).

## Addendum 5 (2026-12-07, about 20:15): verdict of X4, judgement, open points

Job 58237193 (JX, node mpsd0001, libleiaDavof.so 26b16db5).

- **X4 held:** JX 85 low cells / 35 far at 6e-4 against JK's 143 / 67 (0.59; band at most 0.75) and
  JSu's 50 / 0. p_rgh iterations to 6e-4 (600 steps each): JX 821 011, JK 846 671, JSu 810 293:
  JX / JSu 1.013 against JK / JSu 1.045.

### Judgement

1. Source of the dam break's excess (MEASURED): most of the excess after the impact is carried by
   the state, not produced inside the window: plicRDF run from the DAVOF state has 2.3 to 4.0
   times plicRDF's own low count (KP / P), the DAVOF loop adds 1.27 to 1.71 times in the window,
   plicRDF's normal in the DAVOF loop only 1.06 to 1.12. The state carries detached liquid
   (seeds: cells with alpha in (1e-6, 1e-2] and no alpha > 0.5 within two face rings), which the
   ringLinear fit makes before and after the impact (mean seed liquid over 0.12 to 0.26 s: current
   row 2.9e-9 m^3; with plicRDF's normal 2.0e-10; with plicRDF's normal and positioning 5.1e-11;
   with the plain ring sum 4.5e-11; plicRDF 5.1e-11 to 8.9e-11). Removing the detached cells at
   0.26 s brings plicRDF's continuation to 1.35 to 1.63 times P.
2. What the wisps are (MEASURED): 88 to 97 % of the counted low cells hold alpha in (1e-8, 1e-6]:
   below surfCellTol 1e-6, not interface cells, fluxed upwind by isoAdvection. They are a mist
   shed by the seeds; all low cells together hold 4e-5 to 2e-4 of the liquid, the far ones 1e-6 to
   5e-5. They sit high in the splash (y 0.23 to 0.47 m at 0.36 s), 73 to 89 % detached, 11 to 15 %
   touching a wall; mean lifetime 14 to 18 ms in the DAVOF state against 5 ms in plicRDF's
   (0.26 to 0.36 s), 35 to 52 ms after 0.5 s.
3. Mechanism (DERIVED and partly MEASURED): births per unit time do not depend on the Courant
   number (0.89 and 1.09 for Co 0.25 against 0.5): a kinematic process that follows the flow.
   Seeds come from planes whose fitted normal turns liquid away from the interface; the linear
   correction of the fit carries 46 % (convex weights) to 72 % (no correction) of the seed liquid,
   the kernel width 0.75 against 1.0 about half; the explicit centroids nothing on the dam break.
   Each detached seed sheds cells below 1e-6 whose upwind flux spreads them through the fast air.
4. Cost (MEASURED): the wisps do not set the time step and do not cost pressure iterations on the
   dam break: removing them at 0.26 or 0.5 s changes neither (Kc / K 1.01 steps, 1.00 p_rgh);
   maxAlphaCo is never the active limit after the impact (maxCo is). The 10 to 15 % more steps and
   28 to 37 % more p_rgh iterations of the DAVOF row in 0.5 to 0.6 s are reproducible over two
   realizations and carried by the flow state at 0.5 s (plicRDF from that state takes as many).
   **My statement of 2026-12-07 (DB2) "removing the debris would remove the extra steps" is
   wrong**, and so is "the time step is limited by maxAlphaCo over the interface cells".
5. The key `ringLinearConvex` (fit weights clipped at zero; default off, inert when off): halves
   the seed liquid on the dam break (0.54), no change of steps or iterations there (+1.3 %,
   +1.6 %); on the coarse jet 0.59 of the low cells and p_rgh 1.013 instead of 1.045 of plicRDF's
   to 6e-4; advection E_shape 1.0006 (S3_N32), 1.016 (D_N64), 0.85 to 0.86 (M1_2D_N128 band)
   of the current row's. Candidate behind its key; whether it enters the current row is
   Tomislav's decision. Not measured: the 28-case matrix, N 128, cost of the advection rows (the
   clipping adds one comparison per member), the jet beyond 6e-4, the dam break beyond 0.26 s.

### Open points (added to method-state 8b by the main session)

- What in the DAVOF state at 0.5 s makes 10 to 15 % more steps: the Courant cell is a fast air or
  low-alpha cell in both rows; which flow feature differs is not identified.
- The other half of the seeding with convex weights (kernel width 0.75; the cell's own member).
- With plicRDF's normal, CCS positioning gives 1.34 times the low cells of vofCutCell (F2): not
  examined.
- A restart at 0.12 s is not bit-identical to the continuous run (+5 % low cells at 0.26 s in both
  rows); the field that is not written was not identified.
- The low-cell metric with the bound 1e-8 counts the upwind mist below surfCellTol; a seed count
  (alpha > surfCellTol, detached) describes the reconstruction better (my reading).

Correction to judgement 2 (same evening, my error in summarising the tables): the share of the low
cells in (1e-8, 1e-6] is 88 to 96 % in the rows that were not cleaned, from 0.26 s on; it is lower
before the impact (51 % in P at 0.13 s, 84 to 88 % at 0.26 s) and right after a cleaning (76 % in
Kc at 0.52 s). The liquid in all low cells at the end of a window is 3e-5 to 2e-4 of the liquid; in
the far cells 2e-9 (plicRDF before the impact) to 5e-5.
