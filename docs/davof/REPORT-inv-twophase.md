# inv-twophase: why the DAVOF rows need more time steps and p_rgh iterations than plicRDF on the 3D dam break (pre-registration)

Date 2026-12-13. Branch `davof-inv-twophase` from `davof-iso-locate` 622bc444. Agent
investigation of open point 8 / 8b of method-state. Folder `$W/inv-twophase/`
(W = /work/scratch/tm83tomy/davof/agents/iterlin). Binaries: a copy of the main clone's
`platforms/` (libleiaDavof.so dbf0bdea, davofInterIsoFoam 58b14668), no code change in round 1.
Written and pushed before the first scored job. Scripts in `docs/davof/inv-twophase/`.

## Solver-source facts (DERIVED from the code, leia 622bc444 and OpenFOAM v2606)

1. `applications/solvers/davofInterIsoFoam/createFields.H` lines 135 to 143: the only
   difference to the stock `interIsoFoam` is the advector object
   (`davofAdvectionScheme::New(alpha1, phi, U)` instead of `isoAdvection advector(alpha1, phi, U)`).
   `diff` of the two solver directories shows nothing else but the store and reset of alpha_f
   in `alphaEqnSubCycle.H` lines 14 and 24, which runs only for `nOuterCorrectors > 1`
   (the dam break has 1).
2. Mass flux: `alphaEqn.H` line 19, `rhoPhi = advector.getRhoPhi(rho1f, rho2f)`, in both solvers.
   leia `src/davof/advection/davofAdvectionScheme.H` line 211:
   `(rho1 - rho2)*alphaPhi_ + rho2*phi_`, with `alphaPhi_ = iso_.alphaPhi()`
   (`isoAdvectorScheme.H` lines 136 and 152). The DAVOF rows and the plicRDF row build rhoPhi from
   isoAdvection's alpha flux in the same way.
3. Density: `alphaEqnSubCycle.H` line 66, `rho == alpha1*rho1 + alpha2*rho2`, both rows.
4. Surface tension and gravity: `UEqn.H` lines 27 to 29 and interFoam's `pEqn.H` lines 28 to 34 use
   `mixture.surfaceTensionForce()` of `interfaceProperties` (curvature from the gradient of
   alpha) and `ghf*fvc::snGrad(rho)`. Neither row takes a normal, a centroid or a face fraction
   from the reconstruction for the momentum or the pressure equation.
5. Both rows of every stored dam-break round ran the SAME solver binary `davofInterIsoFoam`
   (the plicRDF row with `reconstructionScheme plicRDF` inside leia's `isoAdvectorScheme`).

Consequence (DERIVED): the flow solver sees the reconstruction only through alpha_k and
alphaPhi. The candidates of the brief "normal or centroid for the surface tension force or
rho_f" and "rhoPhi built differently" are closed by the source. What remains is the alpha field
itself (its fragments, its band, its bounds before `clip true`).

## Part 0: the stored logs (MEASURED, no job, `hist.py` on the logs of rounds DB2 and KCX)

Case: 145 152 cells (h = 6.35 mm, 3 mm in y below the obstacle height), 8 ranks, scotch,
Euler, `div(rhoPhi,U) Gauss limitedLinearV 1`, `momentumPredictor no`, `nCorrectors 3`,
p_rgh GAMG with `relTol 0.05` in correctors 1 and 2 and `tolerance 1e-9, relTol 0` in the final
one, `maxCo 0.5`, `maxAlphaCo 0.5`, `nAlphaBounds 3`, `clip true`, `snapTol 1e-12`,
isoFaceTol and surfCellTol 1e-6, sigma 0.07.

- Whole run: DP 3038 steps, 139 774 p_rgh iterations (46.0 per step). DK 3381 (1.113),
  159 761 (1.143), 47.3 per step (1.027). DKCX 3191 (1.050), 151 276 (1.082), 47.4 (1.030).
- 94 % of all p_rgh iterations are spent in the final corrector (8 to 116 iterations per
  step against 1 and 2 to 5 in the first two).
- The step count per 0.02 s is set by bursts: 7 to 60 steps per bin before the impact, 171 to
  192 in 0.32 to 0.36 s (all rows, the impact at the right wall), 100 to 240 per bin in
  0.60 to 0.76 s. Outside the bursts 30 to 80.
- Per bin the ratio to DP scatters between 0.71 and 2.08 (DKCX) and 0.72 and 1.76 (DK) after
  0.32 s, in both directions, and DKCX and DK disagree with each other in sign in many bins
  (0.56 to 0.62 s: DKCX 0.78 to 0.81, DK 1.04 to 1.41). In 0.5 to 0.6 s, the window the wisps
  investigation called systematic (K 322 steps against P 280), DKCX takes 272 steps (0.97).
- `maxAlphaCo` equals `maxCo`, and the interface Courant number is a maximum over a subset of
  the cells, so it can never be the smaller limit. The question "maxCo or maxAlphaCo" is the
  question whether the cell with the largest Courant number has 0.01 <= alpha <= 0.99. After
  0.10 s it has not, in every row, except in 0.42 to 0.50 s (DP 56 to 85 % of the steps,
  DKCX 30 to 74 %, DK 5 to 84 %).
- The runs differ from the eighth step on (bin 0.02 to 0.04 s: DK 8 steps, DP 7).

Reading (HYPOTHESIS, the object of round 1): the flow after the impact is chaotic at this
resolution, and the whole-run ratios 1.05 and 1.11 are a small difference of sums of bursts whose
timing differs between any two realizations. Four DAVOF variants measured so far (K 1.113,
KC 1.084, KP 1.081, KCX 1.050) are all above one plicRDF realization. Whether that is a shift
of the mean or the position of that one plicRDF realization in its own distribution has not been
measured: no row was ever run twice from t = 0 with a perturbation.

## Read-out (round 1)

`tpFO` (coded function object, appended to controlDict, read-only, every step). Line `TPH`:
the counts of cells with alpha in (0, 1e-6], (1e-6, 1 - 1e-6), [1 - 1e-6, 1) and in
[0.01, 0.99], under-resolved liquid (alpha >= 0.01 and no alpha > 0.5 within two face rings:
count and volume), enclosed gas (alpha < 0.5 and not connected to the patch atmosphere through
cells with alpha < 0.5: count and volume), the number of faces with a density ratio above 10
between owner and neighbour, kinetic energy in gas (alpha < 0.01) and liquid (alpha > 0.99), and
per class of cells the largest Courant number, the number of cells with a Courant number above
0.25 and the largest |U|. Line `TPC`: the cell with the largest Courant number: its class,
alpha, the largest and smallest alpha within one, two and three face rings, U, position, wall
patch. Classes: ATM (touches the open top), LIQ (alpha > 0.99), BAND (0.01 to 0.99), and for gas
cells ENTR (enclosed), GRES (a cell with alpha > 0.5 within two rings), GFRAG (largest alpha
within two rings in (1e-6, 0.5]), GFAR (at most 1e-6). From the solver log: steps, p_rgh
iterations per corrector, the initial residual of the first p_rgh solve.

## Round 1: histories and realization spread (7 jobs, 8 ranks, shared nodes, no timing claim)

Job script `tp.sbatch`: set-up as `roundKCXL/winxl.sbatch`, t = 0 to 1 in the stored windows
(restarts at 0.26, 0.5, 0.76), one row per job.

| Row | Reconstruction | first deltaT |
|---|---|---|
| P_e0 | plicRDF (DP) | 0.001 (stored set-up) |
| P_e1, P_e2 | plicRDF | 0.0010001, 0.0009999 |
| X_e0 | KCXL (K + `ringLinearExplicitCCS`, `ringLinearConvex`, `ringLinearLimit`) | 0.001 |
| X_e1, X_e2 | KCXL | 0.0010001, 0.0009999 |
| K_e0 | K (current row until 2026-12-13) | 0.001 |

One variable per row: the reconstruction between P and X and K, the first time step between
the members of a row. The perturbation changes only the first step by 1e-4 of its length, the
time-step law (`maxCo 0.5`) is the same. Same mesh, decomposition, binaries, initial alpha.

Predictions:

- **R0** (reproduction): P_e0 has 398 / 794 / 1223 / 623 steps in the four windows and 139 774
  p_rgh iterations (DP of rounds DB2 and KCX). K_e0 has 398 / 832 / 1408 / 743 and 159 761 (DK of
  DB2, library 278ffa40 then, dbf0bdea now). X_e0 equals round KCXL's DKCXL in the windows that
  round has finished (window 1: 392 steps). Falsifier: any count differs. Then the set-up or
  the binary differs and nothing else is read before the cause is found.
- **E1** (realization spread of plicRDF): the whole-run step count of P_e0, P_e1, P_e2 spreads by
  (max - min) / mean between 2 % and 8 %, and the members' step counts per 0.02 s first differ
  before 0.40 s. Falsifiers: below 1 % (single runs can be compared directly) or above 8 %
  (a single-run ratio of 1.05 to 1.11 carries no information on the row).
- **E2** (the shift is systematic): mean steps of X_e0, X_e1, X_e2 over mean steps of the P
  members between 1.03 and 1.10, and every X member above every P member. Falsifier: the two
  ranges overlap, or the ratio of the means is below 1.02. Then "KCXL needs more time steps" is
  not established on this case, and the budget goes into more members instead of variants.
- **E3** (p_rgh iterations per step): ratio of the means X / P between 1.01 and 1.06 and no
  overlap of the ranges. Falsifier: overlap.
- **Q1a**: in every row the cell with the largest Courant number is a gas cell (alpha < 0.01)
  in more than 80 % of the steps after 0.32 s.
- **Q1b** (my first hypothesis H-A, fast gas next to under-resolved liquid, weight 0.45): the
  share of steps after 0.32 s whose Courant cell is of class GFRAG is at least 0.15 higher in
  X_e0 and in K_e0 than in P_e0. Falsifier: difference below 0.05.
- **Q1c** (second hypothesis H-B, enclosed gas squeezed through closing gaps, weight 0.25):
  in the bins with more than 100 steps the class ENTR sets the Courant number in at least 30 %
  of the steps in every row. Falsifier: below 10 %. The remaining weight: inflow or outflow at
  the open top (ATM, 0.15), other (0.15).
- **Q2a**: the number of faces with a density ratio above 10 and the count of cells in
  (1e-6, 1 - 1e-6) are 1.3 to 2.6 times P_e0's in X_e0 and K_e0, mean over 0.5 to 1 s.
- **Q2b**: within each row the final corrector's iterations per step (means per 0.02 s after
  0.3 s) correlate with the number of enclosed gas cells: Spearman rank correlation at least
  0.5. Falsifier: below 0.3. Computed alongside without a prediction: the correlation with the
  faces above ratio 10, with the partially filled cells, with the under-resolved liquid and with
  the initial residual.

How a prediction could hold for the wrong reason: E2 holds trivially if the perturbed members
stay correlated with their e0 (perturbation too small to decorrelate before the end). Guard:
the bin of first difference (E1) and the scatter of the per-bin ratios between members of one
row, which must be as wide as between rows after 0.4 s. Q1b could hold only because a DAVOF row
has more cells of class GFRAG, without these cells being faster: the class-wise largest Courant
numbers and |U| are printed for that.

## Decision rule (mine)

- E2 falsified: the answer to Q1 is the realization spread. Report the mean shift with its
  range, enlarge the ensemble if the budget allows, no variant.
- E2 held: round 2 tests the mechanism of the leading class with one-variable rows on P and X
  from case files first (surface tension off if GFRAG leads, the momentum convection scheme and
  `clip` if the momentum balance is suspected), pre-registered in an addendum before their jobs.
  A key in leia only if the mechanism lies in the DAVOF reconstruction, default off, gated
  bit-identical when off, judged on the ensemble mean of steps and p_rgh iterations and on the
  advection gates of the brief.

Budget: at most 15 jobs, 8 ranks, 30 minutes, at most 3 in the queue.

## Addendum 1 (2026-12-13, about 11:55, before the resubmitted ensemble members): my perturbation was ineffective

Jobs so far: 58569798 (P_e0), 58569831 (X_e0), 58569832 (K_e0), all on mpse0001, library dbf0bdea,
solver 58b14668. 58570308 (P_e1), 58570309 (P_e2), 58570412 (X_e1): cancelled by me, see below.

- **R0 held** for P and K: P_e0 398 / 794 / 1223 / 623 steps and 139 774 p_rgh iterations, K_e0
  398 / 832 / 1408 / 743 and 159 761, the stored DP and DK in every count. The read-out does not
  change the run, and library dbf0bdea reproduces 278ffa40 on the dam break with the new keys off.
  X_e0: 392 / 839 / 1349 / 667 = 3247 steps (1.069 of P_e0), 156 138 p_rgh iterations (1.117).
  Round KCXL's DKCXL has window 1 so far (392 steps, equal).
- **My error:** the perturbed first deltaT (0.0010001, 0.0009999) does not perturb the run.
  MEASURED: P_e1 (1304 steps until cancelled), P_e2 (1280) and X_e1 (981) equal their e0 row in
  every `Time =` line and every p_rgh residual line. DERIVED from `Time::adjustDeltaT` and
  `setDeltaT.H`: with zero initial velocity the first step is 1.2 times deltaT and is then
  snapped to (time to the next write) / round(n), which is 0.02 / 17 = 0.00117647 for all three
  values. I did not derive what the solver does with the first deltaT before I used it. Three
  jobs are lost to this. Side result (MEASURED): the dam-break rows are bit-reproducible between
  jobs on the same node.

New perturbation (members m1, m2): alpha = 1 - delta in the top cell layer of the water column
(368 cells with centre y = 0.2873 m, set by a second `boxToCell` region of `setFieldsDict`),
delta = 1e-4 (m1) and 2e-4 (m2). The liquid volume changes by 2.2e-6 and 4.4e-6 of the column.
The z-symmetry of the set-up is kept. Everything else as the e0 row. The ensembles of E1 to E3
are P_e0, P_m1, P_m2 and X_e0, X_m1, X_m2. The predictions and falsifiers E1, E2, E3 stand as
written. Guard as before: a member that does not differ from its e0 row in the steps per 0.02 s
before 0.4 s is not counted as a member.

Read-out extended for the new runs (function object name twophaseTP2): `asymZ`, the odd moment
of alpha about the mid plane in z over (liquid volume times the width), which is zero for a
z-symmetric state, and `KEw`, the kinetic energy of the z-velocity. No prediction. Reading to be
made (HYPOTHESIS H-C, added now): if the DAVOF row loses the z-symmetry earlier than plicRDF
(amplified round-off in thin liquid, method-state open point 1), its splash becomes
three-dimensional earlier. This is read from the time at which |asymZ| first exceeds 1e-6 in
X_m1, X_m2 against P_m1, P_m2.

First verdicts of the e0 rows (tables follow in the tables file, numbers from `tp_tab.py`):
Q1a held (gas cell in 95.2 %, 96.4 %, 97.8 % of the steps after 0.32 s for P_e0, X_e0, K_e0).
Q1b falsified for KCXL (GFRAG share 0.119 against 0.113) and undecided for K (0.194, difference
0.08). Q1c falsified (ENTR share in the bursts 0.000, 0.000, 0.063). In the bursts the Courant
cell is open gas (classes GFAR and GRES 0.77 to 0.92) with a median speed of 16 to 17 m/s and a
90th percentile of 39 to 43 m/s in all three rows. Q2a falsified: faces with a density ratio
above 10 are 1.02 (X) and 1.04 (K) of P_e0's over 0.5 to 1 s, the cells in (1e-6, 1 - 1e-6) 1.12
and 1.17. Q2b: Spearman 0.36 (P_e0), 0.47 (X_e0), 0.63 (K_e0): held for K only.

## Addendum 2 (2026-12-15, about 00:20, before the jobs of round 2): verdicts of round 1, hypothesis M1, round 2

The session stopped on 2026-12-13 at about 12:10 (usage limit) and resumed on 2026-12-15. State
checked on resumption (MEASURED): all four member jobs COMPLETED on mpse0001 (58570587 P_m1,
58570588 P_m2, 58570864 X_m1, 58570977 X_m2), library dbf0bdea, solver 58b14668, every run folder
complete with 3038 to 3381 `TPH` lines. Job 58570589 (X_m1) had landed on mpse0021, where it took
531 s of wall clock for window 1 and 18 steps of window 2. I cancelled it and resubmitted it with
`--exclude=mpse0021,mpse0025,mpse0046` (58570864). Jobs so far: 11, of which 4 are lost (three to
my first-deltaT error of addendum 1, one to the slow node).

Round KCXL's stored dam break (`roundKCXL/dam/DP`, `DKCXL`, read only) equals P_e0 and X_e0 in every
count (MEASURED: 398 / 794 / 1223 / 623 and 139 774, 392 / 839 / 1349 / 667 and 156 138). R0 holds
for X as well.

### Verdicts of round 1 (numbers from `tp_tab.py`, tables file)

| Run | steps w1 / w2 / w3 / w4 | steps | p_rgh iterations | per step |
|---|---|---|---|---|
| P_e0 | 398 / 794 / 1223 / 623 | 3038 | 139 774 | 46.01 |
| P_m1 | 398 / 783 / 1217 / 655 | 3053 | 132 121 | 43.28 |
| P_m2 | 398 / 785 / 1224 / 702 | 3109 | 141 916 | 45.65 |
| X_e0 | 392 / 839 / 1349 / 667 | 3247 | 156 138 | 48.09 |
| X_m1 | 393 / 815 / 1333 / 638 | 3179 | 148 661 | 46.76 |
| X_m2 | 392 / 861 / 1432 / 657 | 3342 | 153 554 | 45.95 |
| K_e0 | 398 / 832 / 1408 / 743 | 3381 | 159 761 | 47.25 |

- **E1 held.** Steps of the plicRDF members 3038, 3053, 3109: (max - min) / mean = 2.3 %. First
  bin with another step count 0.30 to 0.32 s (P_m1) and 0.32 to 0.34 s (P_m2). The p_rgh
  iterations spread by 7.1 %, the iterations per step by 6.1 %.
- **E2 held.** Steps of the KCXL members 3247, 3179, 3342 (spread 5.0 %). Ratio of the means
  1.062, every KCXL member above every plicRDF member (3179 against 3109). The guard holds: the
  KCXL members differ from X_e0 from the bins 0.24 to 0.26 s and 0.20 to 0.22 s on, and the
  per-bin step ratio between members of one row after 0.4 s spans 0.62 to 1.97, as wide as
  between the rows. p_rgh iterations: ratio of the means 1.108, ranges separated (148 661 against
  141 916).
- **E3 falsified** by its falsifier. Iterations per step: ratio of the means 1.043 (46.93 against
  44.98), ranges 45.95 to 48.09 against 43.28 to 46.01, which overlap by 0.06. With three members
  per row the excess of the iterations per step is not separated from the realization spread
  over the whole run. It is separated in 0.20 to 0.32 s (final corrector 15.73 against 14.47 per
  step, 1.087) and in 0.32 to 0.5 s (67.51 against 65.77, 1.027), and not in 0.5 to 1 s.
- Q1a held, Q1b falsified for KCXL, Q1c falsified, Q2a falsified, Q2b held for K only
  (addendum 1). With all members: gas cell in 87.5 % to 97.8 % of the steps after 0.32 s. Share of
  the class GFRAG 0.113, 0.163, 0.219 (P) against 0.119, 0.182, 0.135 (X): no difference.

Where the excess of the ensemble mean accumulates (MEASURED, X minus P, steps): 0 to 0.2 s -2.0,
0.2 to 0.32 s +5.7, 0.32 to 0.36 s +31.3 (17 %), 0.36 to 0.5 s +10.3, 0.5 to 0.6 s +30.7 (16 %),
0.6 to 0.76 s +119.3 (63 %), 0.76 to 1 s -6.0. Total +189.3. p_rgh iterations +14 847, of which
51 % in 0.6 to 0.76 s and 17 % in 0.32 to 0.36 s.

What is separated between the two ensembles (MEASURED, ranges of three members each):

- Time-weighted means over 0.5 to 1 s, X / P: kinetic energy of the gas cells 1.171, of the
  liquid cells (alpha > 0.99) 0.944, cells in (0, 1e-6] 1.190, in (1e-6, 1 - 1e-6) 1.112, in
  [0.01, 0.99] 1.092, under-resolved liquid (alpha >= 0.01 and no alpha > 0.5 within two rings)
  0.423, faces with a density ratio above 10 1.019. Not separated: enclosed gas cells 1.082,
  the largest gas speed 1.019, final corrector iterations per step 1.044.
- In 0.2 to 0.32 s, before the impact, while the members of a row are still within 1 % of each
  other: kinetic energy of the gas cells 1.162, largest gas speed 1.033, cells in [0.01, 0.99]
  1.032, liquid kinetic energy 0.988, final corrector iterations 1.087. The cell with the
  largest Courant number is a gas cell of class GFAR at x = 0.315 m at a height of 0.255 to
  0.300 m in X_e0 against 0.236 to 0.268 m in P_e0.
- The impact bin 0.32 to 0.34 s: 203 steps (190 to 212) against 169 (167 to 171), largest gas
  speed 51.3 m/s (45.1 to 54.7) against 35.0 (34.7 to 35.6).
- Steps each class of cells would need alone (sum over the steps of the class's largest
  Courant number over the largest of all cells, which is the time integral of the class's
  largest Courant rate over 0.5), X / P: gas cells 1.056, cells in [0.01, 0.99] 1.054, class GFAR
  1.098, class GFRAG 1.058, all separated. Liquid cells 1.018 and class GRES 1.028, not
  separated. The interface cells alone would need 1693 (P) and 1784 (X) steps of the 3067 and
  3256. DERIVED estimate, not a run: under `maxAlphaCo 0.5` with `maxCo 1` the counts would be
  1897 and 1988 (0.62 and 0.61 of the present ones, ratio 1.048).
- The cell with the largest Courant number lies within one cell of a z side wall in 0.369,
  0.361, 0.303 of the steps after 0.32 s (X) against 0.172, 0.194, 0.242 (P), and has a wall face
  in 0.475, 0.537, 0.507 against 0.289, 0.337, 0.386. K_e0: 0.350 and 0.456.
- Final corrector (tolerance 1e-9, `relTol 0`): in 0.2 to 0.32 s it starts 0.089 decades higher
  (-3.861 against -3.950) and converges 6.3 % slower per iteration (0.3425 against 0.3657 decades
  per iteration, separated). Of the +1.26 iterations per step +0.24 come from the start and
  +1.01 from the rate. In 0.32 to 0.5 s: +1.74, of which +0.82 from the start and +0.92 from the
  rate (0.0691 against 0.0701, separated). In 0.5 to 1 s the rate is not separated.
- H-C (z-symmetry): |asymZ| exceeds 1e-6 at 0.159 and 0.162 s (X_m1, X_m2) against 0.2265 and
  0.2270 s (P_m1, P_m2), and 1e-5 at 0.205 and 0.242 s against 0.334 and 0.315 s. The KCXL row
  loses the z-symmetry 0.07 to 0.11 s earlier. After 0.5 s the largest |asymZ| (5.5e-3 to 6.9e-3)
  and the share of the z-velocity in the kinetic energy (0.091 to 0.100) are the same.

### Hypothesis M1 (mine, HYPOTHESIS)

The DAVOF rows transport thin liquid structures (the tongue behind the obstacle, sheets, the
edges of the splash) as connected structures of partially filled cells where plicRDF sheds
under-resolved fragments (0.42 of the fragments, 1.09 to 1.11 of the partially filled cells).
The connected structures reach further and displace the gas faster. The gas cells and the
interface cells then carry larger peak velocities (time integral of the largest Courant rate
+5 % to +7 % in both), the largest Courant number is reached earlier, and the time step is
smaller. The same structures are what the final p_rgh corrector converges more slowly on (thin
liquid between gas, more faces with a density jump). If M1 is right, the excess of steps is a
property of the transported state and not a defect of a single rule of the reconstruction, and
a key that removes it would have to shed the thin structures, which costs advection error.

A second reading that the wall statistics suggest (H-W, HYPOTHESIS, my weight 0.25): the excess
is carried by the cells at the walls, where the ring of a DAVOF cell is one-sided.

### Round 2 (3 jobs, 8 ranks, shared nodes, no timing claim)

Second read-out `tpFO2` (line `TPW`, every step, read-only, in the same functions block): the
largest Courant number over the cells within one cell of a z side wall, over all other cells,
over the cells with a wall face and over the cells without. Kinetic energy of the cells with
alpha <= 1e-6 at the gas density (KEg0), of the cells with 1e-6 < alpha < 0.01 at the mixture
density (KEg1), gas part and liquid part of the kinetic energy of all cells. Thin liquid: cells
in [0.01, 0.99] with no alpha > 0.99 within one face ring (and within two), count and liquid
volume. Tongue region (x > 0.33 m, y > 0.06 m): liquid volume, cells in [0.01, 0.99], cells above
0.99, and the largest y and x of the cells with alpha > 0.5 and with alpha > 0.01. Shares of
KEg0, of the band cells and of the liquid volume in the two cell layers at the z side walls.

| Row | Reconstruction | Member | Read-out |
|---|---|---|---|
| X_w | KCXL | e0 (stored set-up) | tpFO + tpFO2 |
| P_m3 | plicRDF | alpha = 1 - 3e-4 in the top layer | tpFO + tpFO2 |
| X_m3 | KCXL | alpha = 1 - 3e-4 in the top layer | tpFO + tpFO2 |

Predictions:

- **W0** (the second read-out does not change the run): X_w has 392 / 839 / 1349 / 667 steps and
  156 138 p_rgh iterations. Falsifier: any count differs. Then P_m3 and X_m3 are not counted as
  members.
- **E2 with four members**: X_m3 lies above every plicRDF member including P_m3, and the ratio
  of the means stays between 1.03 and 1.10. Falsifier: the ranges overlap.
- **W1** (H-W): the share of steps the cells away from the z side walls would need alone,
  after 0.32 s, is at least 0.04 lower in X_m3 and X_w than in P_m3. Falsifier: lower by less than
  0.02. Then the wall cells hold the largest Courant number more often in the KCXL row but by a
  small margin, and the excess is not carried by them.
- **W2** (M1, the gas is faster, not heavier): KEg0 of X_w and X_m3 over P_m3 in 0.22 to 0.32 s
  is at least 1.10 (the kinetic energy of the gas cells at mixture density is 1.162). Falsifier:
  below 1.05. Then the excess of the gas kinetic energy is the mixture density of cells with a
  little liquid, and "faster gas" is not shown by it.
- **W3** (M1, the tongue is ahead): the largest y of the cells with alpha > 0.5 right of the
  obstacle is at least 6 mm higher in X_w and X_m3 than in P_m3 in each of the bins 0.24, 0.26,
  0.28 s. Falsifier: within 3 mm in all three bins.
- **W4** (M1, thin connected liquid): the liquid volume in thin liquid (no alpha > 0.99 within
  one face ring), time mean over 0.5 to 1 s, is at least 1.2 times P_m3's in X_w and X_m3.
  Falsifier: at most 1.05.

How a prediction could hold for the wrong reason: W3 compares single runs, which is admissible
only while the members of a row agree (until about 0.30 s, read from X_w against X_m3). W4 could
hold through the count of thin cells at the walls alone, which the z-layer shares show.

Decision rule: a key in leia only if W1 holds and a single rule at the walls can be named. The
gates of a key (bit-identical when off, S3_N32, D_N64, M1_2D_N64 over four rank counts, the dam
break ensemble) need about ten jobs and do not fit the remaining budget of about four. In that
case the report names the rule and the test, and stops. If W1 is falsified and W2 to W4 hold,
the report recommends no variant.

## Addendum 3 (2026-12-15, about 00:50, before the jobs of round 3): first verdicts of round 2, hypothesis H-S, round 3

Jobs of round 2: 58638749 (X_w, mpse0011), 58638750 (P_m3, mpse0013), 58638751 (X_m3, mpse0041).
The three nodes were slower than mpse0001 (window 2 of the KCXL row 259 to 262 s of execution
time against 165 to 178 s). X_w and X_m3 COMPLETED. P_m3 reached the time limit of 30 minutes in
window 3 or 4. It is run on with `cont.sbatch`: the windows after the last stored window end
start again from the stored state, as in the protocol, and the partial log is kept aside as
`log.partial.<n>`. This is the finishing of a member and no new design.

- **W0 held.** X_w has 392 / 839 / 1349 / 667 steps and 156 138 p_rgh iterations, the counts of
  X_e0 and of round KCXL's DKCXL, on another node. The second read-out does not change the run.
- X_m3: 392 / 828 / 1419 / 743 = 3382 steps, 166 920 p_rgh iterations (49.36 per step). The KCXL
  ensemble is now 3247, 3179, 3342, 3382.
- **W2 held.** Kinetic energy of the cells with alpha <= 1e-6 at the gas density, time mean over
  0.2 to 0.32 s: 24.67 mJ (P_m3) against 28.81 (X_m3, 1.168) and 28.63 (X_w, 1.160). The cells with
  1e-6 < alpha < 0.01 hold 0.44 to 0.48 mJ at the mixture density. The excess is kinetic energy of
  gas.
- **W3 falsified, with the opposite sign.** The largest y of the cells with alpha > 0.5 right of
  the obstacle is 7.1, 7.5 and 8.3 mm LOWER in X_m3 than in P_m3 in the bins 0.24, 0.26, 0.28 s
  (0.3708 against 0.3779 m, 0.4175 against 0.4250, 0.4598 against 0.4681). X_w equals X_m3 within
  0.5 mm. The largest x agrees within 0.3 mm, the liquid volume in the tongue region within
  0.2 % (600.4e-6 against 599.2e-6 m^3 in the bin 0.24 s). The tongue of the KCXL row is not ahead.
  This part of M1 ("the connected structures reach further") is wrong.
- Thin liquid before the impact (MEASURED, time mean over 0.2 to 0.32 s, X_m3 and X_w over P_m3):
  cells in [0.01, 0.99] with no alpha > 0.99 within one face ring 1.208 and 1.210 (825 against
  683), their liquid volume 1.732 and 1.726. With no alpha > 0.99 within two face rings: cells
  4.08 and 4.05 (223 against 55), liquid volume 5.42 and 5.40 (23.5e-6 against 4.3e-6 m^3). In the
  tongue region the KCXL row holds 1.037 of the cells in [0.01, 0.99] and 0.977 of the cells above
  0.99 at the same liquid volume.
- W1 and W4 need the complete P_m3 and are judged after its continuation.

### Hypothesis H-S (mine, HYPOTHESIS, weight 0.5)

The solver takes the surface tension force from `interfaceProperties` (curvature from the
gradient of alpha, solver-source fact 4). Liquid that is thinner than two cells has no resolved
curvature, and the force on it drives velocities in the gas, whose density is 1 kg/m^3. The
velocity scale sqrt(sigma / (rho_gas h)) is 3.3 m/s for sigma 0.07 N/m and h 6.35 mm, the size of
the largest gas speeds before the impact (4.3 to 4.6 m/s). The KCXL row holds 1.7 times (one
ring) to 5.4 times (two rings) the liquid volume in thin liquid before the impact. H-S: the
excess of the gas kinetic energy (1.16), of the final corrector's iterations (1.087) and of the
steps of the impact bin (203 against 169) is driven by the surface tension force on thin
liquid. The alternative (M1 without the tongue): the gas is displaced by the liquid itself, and
the excess does not depend on sigma.

### Round 3 (1 job with both rows one after the other on the same node, 8 ranks, to 0.5 s)

| Row | Reconstruction | sigma | Windows | Read-out |
|---|---|---|---|---|
| P_s0 | plicRDF | 0 | 0.26, 0.5 | tpFO + tpFO2 |
| X_s0 | KCXL | 0 | 0.26, 0.5 | tpFO + tpFO2 |

One variable against P_e0 and X_e0 (and X_w, P_m3 for the second read-out): `sigma 0;` in
`constant/transportProperties`, set by `foamDictionary`. The audit of `tp.sbatch` prints the
difference. The comparison uses the phase in which the members of one row agree (0.2 to 0.32 s)
and the impact bin, in which the two ensembles are separated (steps 167 to 178 against 190 to
212, largest gas speed 34.7 to 35.6 m/s against 45.1 to 54.7 m/s).

Predictions (H-S):

- **S1**: kinetic energy of the cells with alpha <= 1e-6, time mean over 0.2 to 0.32 s, X_s0 over
  P_s0 below 1.05 (with sigma 0.07: 1.16). Falsifier: at least 1.10.
- **S2**: final corrector iterations per step in 0.2 to 0.32 s, X_s0 over P_s0 below 1.03 (with
  sigma 0.07: 1.087). Falsifier: at least 1.06.
- **S3**: impact bin 0.32 to 0.34 s: steps of X_s0 over P_s0 below 1.07 (with sigma 0.07: 1.20 in
  the ensemble means), largest gas speed (bin mean of the step maxima) below 1.15 (1.47).
  Falsifier: steps at least 1.12 and gas speed at least 1.30.
- **S4** (the state stays, its consequence goes): the liquid volume in thin liquid (two rings)
  of X_s0 stays at least 3 times P_s0's in 0.2 to 0.32 s. Falsifier: below 1.5. Then sigma changes
  the transported state itself and S1 to S3 do not separate the two readings.

Read without a prediction: the change of P_s0 against P_e0 and P_m3 in the same quantities (how
much of plicRDF's own gas kinetic energy and iterations is driven by the surface tension
force), and the steps of 0.36 to 0.5 s.

How a prediction could hold for the wrong reason: S1 to S3 compare single runs. Admissible for
0.2 to 0.32 s, where the members of a row agree within 1 % in these quantities, and for the
impact bin only against the measured member ranges. A run without surface tension is a
diagnostic of the mechanism and no proposed set-up.

Decision rule: if S1 to S3 hold, the mechanism lies in the coupling (the curvature of
`interfaceProperties` on thin liquid) and not in a rule of the DAVOF reconstruction. Then no
key in leia is tested here. The report names the candidates that need Tomislav's decision. If
S1 to S3 are falsified, H-S is wrong and the excess is carried by the displacement of the gas.

## Addendum 4 (2026-12-15, about 01:15): verdicts of rounds 2 and 3, state at the end of the investigation

Jobs: 58639521 (P_s0 and X_s0 one after the other, mpse0024, COMPLETED), 58639945 (window 4 of
P_m3 from the stored state at 0.76 s, mpse0042, COMPLETED). 58638750 (P_m3) ended in TIMEOUT in
window 4 at t = 0.80 s after windows 1 to 3 were complete. 16 job ids in all, of which 4 lost and
1 run on. All numbers below are in `REPORT-inv-twophase-tables.md` (generated by `gen.sh`).

### Ensembles with four members (MEASURED)

| Run | steps w1 / w2 / w3 / w4 | steps | p_rgh iterations | per step |
|---|---|---|---|---|
| P_e0, P_m1, P_m2 | see addendum 2 | 3038, 3053, 3109 | 139 774, 132 121, 141 916 | 46.01, 43.28, 45.65 |
| P_m3 | 398 / 806 / 1279 / 638 | 3121 | 147 031 | 47.11 |
| X_e0, X_m1, X_m2 | see addendum 2 | 3247, 3179, 3342 | 156 138, 148 661, 153 554 | 48.09, 46.76, 45.95 |
| X_m3 | 392 / 828 / 1419 / 743 | 3382 | 166 920 | 49.36 |

- **E2 with four members held.** Steps: mean 3288 (KCXL) against 3080 (plicRDF), ratio 1.067,
  ranges 3179 to 3382 against 3038 to 3121. p_rgh iterations: 156 318 against 140 210, ratio 1.115,
  ranges 148 661 to 166 920 against 132 121 to 147 031. Both separated.
- **E3 stays falsified.** Iterations per step 47.54 against 45.51 (1.045), ranges 45.95 to 49.36
  against 43.28 to 47.11.
- Where the step excess of the ensemble means accumulates (+207.2 steps): 0 to 0.2 s -2.0,
  0.2 to 0.32 s +5.2, 0.32 to 0.36 s +21.2, 0.36 to 0.5 s +13.5, 0.5 to 0.6 s +24.2,
  0.6 to 0.76 s +123.2 (59 %), 0.76 to 1 s +21.8.
- Steps each class would need alone, X / P: gas cells 1.064, cells in [0.01, 0.99] 1.057, class
  GFAR 1.098, class GFRAG 1.059 (all separated). Liquid cells 1.014, class GRES 1.038 (not
  separated). DERIVED estimate for `maxAlphaCo 0.5` with `maxCo 1`: 1905 and 2005 steps (0.62 and
  0.61 of the present counts, ratio 1.052).
- Position of the cell with the largest Courant number after 0.32 s: within one cell of a z
  side wall in 0.303 to 0.369 of the steps (KCXL) against 0.172 to 0.242 (plicRDF), with a wall
  face in 0.427 to 0.537 against 0.289 to 0.386. Class GFAR 0.309 to 0.395 against 0.192 to 0.272,
  class GRES 0.295 to 0.421 against 0.438 to 0.496. All separated.

### Round 2

- **W0 held** (addendum 3).
- **W1 undecided.** Share of the steps that the cells away from the z side walls would need
  alone, after 0.32 s: 0.971 (P_m3) against 0.943 (X_m3) and 0.942 (X_w). The difference of 0.028
  and 0.029 lies between the falsifier (0.02) and the prediction (0.04). In 0.6 to 0.76 s: 0.954
  against 0.901 and 0.904. Read as a single pair: without the two cell layers at the z side
  walls the ratio of the steps after 0.32 s would be 2685 / 2514 = 1.068 for X_m3 and
  2557 / 2514 = 1.017 for X_w against P_m3, where all cells give 1.100 and 1.048. The z side walls
  carry between a third and two thirds of the excess, measured against one plicRDF member.
  Share of the kinetic energy of the gas cells in the two z layers over 0.5 to 1 s: 0.154 (P_m3)
  against 0.188 and 0.194 (0.125 for a z-invariant state).
- **W2 held**, **W3 falsified with the opposite sign** (addendum 3).
- **W4 held.** Liquid volume in thin liquid (no alpha > 0.99 within one face ring), time mean
  over 0.5 to 1 s: 1.206 (X_m3) and 1.267 (X_w) of P_m3's. Within two face rings: 1.253 and 1.247.
  In 0.32 to 0.5 s: 1.120 and 1.171.

### Round 3: surface tension off

| Quantity (0.2 to 0.32 s unless stated) | P_m3 | X_w | X_w / P_m3 | P_s0 | X_s0 | X_s0 / P_s0 |
|---|---|---|---|---|---|---|
| Kinetic energy of the cells with alpha <= 1e-6 (mJ) | 24.67 | 28.63 | 1.160 | 24.56 | 28.80 | 1.173 |
| Final corrector iterations per step | 14.48 | 15.64 | 1.080 | 14.34 | 15.95 | 1.112 |
| log10 of its initial residual | -3.954 | -3.863 | +0.092 | -3.958 | -3.847 | +0.111 |
| Decades per iteration | 0.3656 | 0.3444 | 0.942 | 0.3693 | 0.3400 | 0.920 |
| Liquid volume in thin liquid, one ring (1e-6 m^3) | 31.81 | 54.91 | 1.726 | 31.45 | 55.91 | 1.778 |
| Liquid volume in thin liquid, two rings (1e-6 m^3) | 4.347 | 23.48 | 5.40 | 3.337 | 23.07 | 6.91 |
| Steps of the bin 0.32 to 0.34 s | 178 | 212 | 1.191 | 189 | 219 | 1.159 |
| Largest gas speed in that bin (m/s) | 38.1 | 54.7 | 1.436 | 42.2 | 54.8 | 1.299 |
| Steps to 0.5 s | 1204 | 1231 | 1.022 | 1220 | 1270 | 1.041 |
| p_rgh iterations to 0.5 s | 55 438 | 59 300 | 1.070 | 53 540 | 59 043 | 1.103 |

- **S1 falsified** (1.173, falsifier at least 1.10). **S2 falsified** (1.112, falsifier at least
  1.06). **S3 falsified**: the prediction (steps below 1.07, gas speed below 1.15) failed with
  1.159 and 1.299. The falsifier is met for the steps (at least 1.12) and reached within
  rounding for the gas speed (1.299 against 1.30). **S4 held** (6.91).
- **H-S is wrong.** Without the surface tension force the KCXL row keeps the excess of the gas
  kinetic energy, of the final corrector's iterations, of the slower convergence per iteration
  and of the steps of the impact bin. plicRDF itself does not change either (P_s0 over P_m3 in
  0.2 to 0.32 s: gas kinetic energy 0.995, final corrector iterations 0.990). The agreement of
  sqrt(sigma / (rho_gas h)) with the gas speeds was a coincidence of magnitude. I gave H-S a
  weight of 0.5.

### State of the answer

MEASURED: the KCXL row needs 6.7 % more time steps and 11.5 % more p_rgh iterations than plicRDF
on this case (four members each, ranges separated). The excess is absent until 0.2 s and
appears with the tongue behind the obstacle. From 0.22 s on, before any impact and while the
members of a row agree within 1 %, the KCXL state holds the same liquid volume with the same
reach in x, a tongue top that is 7 to 8 mm lower, 3 % more cells in [0.01, 0.99], 1.7 times (one
ring) to 5.4 times (two rings) the liquid volume in thin liquid, 16 % more kinetic energy in the
cells without liquid, a final corrector that starts 0.09 decades higher and converges 6 %
slower per iteration. None of this depends on the surface tension force. The cell with the
largest Courant number is a gas cell in 88 % to 98 % of the steps after 0.32 s in every run.

DERIVED: the solver takes only alpha_k and the alpha flux from the reconstruction
(solver-source facts). The property of the DAVOF state that the measurements single out is the
liquid in cells that have no full cell next to them.

HYPOTHESIS (untested): thin liquid moves gas because the one-fluid velocity of a partially
filled cell is the liquid's, so that more thin liquid at equal volume means more gas carried at
the liquid's speed and larger gas velocities where it closes on a wall. Not examined: which of
the two states is closer to the converged one (a finer mesh), what the DAVOF rows do in the
cells at the z side walls (W1 undecided), the excess of the iterations per step over the whole
run (E3), an ensemble for K, the jet with a read-out.

No variant was tested. By the decision rules of addenda 2 and 3 a key in leia needs a single
rule of the reconstruction that carries the excess. None was isolated.

### Coarse jet (stored logs of rounds KCX and KC, no job, `jet_tab.py`)

MEASURED: p_rgh iterations of JKCX over the plicRDF row JSu 1.0134 (1 231 488 against 1 215 162),
by window 1.0009, 1.0121, 1.0274. JKC: 1.0187. Per solve JKCX needs +3.02 iterations of 225.03, of
which +2.44 come from a higher initial residual (mean log10 -3.295 against -3.389) and +0.58
from the rate (0.03831 against 0.03840 decades per iteration). JKC: +4.20, of which +3.50 from
the start. On the jet the excess is a higher start of each solve and not a slower solver.
