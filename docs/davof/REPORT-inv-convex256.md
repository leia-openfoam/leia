# Investigation convex256: why the convex fit weights hurt the resolved 2D filament at N 256

Pre-registration, 2026-12-12, branch `davof-inv-convex256` (from `davof-iso-locate` a7d3efae).
Binaries of stage 1: the main clone's libleiaDavof.so 52a859da, davofAdvectorFoam ff0180aa. Stage 1b
uses this branch's library (md5 recorded in the tables), built from the commit that adds the keys
below.

## The point

KCX (KC + `ringLinearConvex true`) is 1.288 of plicRDF (PLIC6) on shear 2D T = 8, N 256, OF Co 0.5,
4 ranks (KCX/K 2.11), while it removes KC's failure at N 64 (KC 1.33, KCX 0.556). Questions: where
and when KCX departs, whether the convex weights alone (KX) or their combination with the
CCS-positioned ring planes (KCX) cause it, the mechanism, and a KISS variant if one follows.

## What the stored runs already show (MEASURED before any job of this round)

Read from the stored run directories roundXa/D2_T8_N256/G6xn (K), roundKC/A5/D2_T8_N256_KC (KC),
roundKCX/A5/D2_T8_N256_KCX (KCX), roundD2/D2_T8_N256/PLIC6 and the stored N 64 / N 128 logs, with
`inv-convex256/ft.py` (fields) and awk over the logs (`negative weight in`, printed with
`ringLinearDiag true` in every row):

1. Field difference D = sum |alpha_KCX - alpha_KC| V at the write times: t = 2: 2.8e-11 (0.0005
   cell volumes), t = 4: 2.0e-9 (0.03), t = 6: 1.72e-6 (28.9 cell volumes, 100 % in one 1/8 x 1/8
   block x in (0.75, 0.875), z in (0.125, 0.25), the tail of the filament on its way back), t = 8:
   2.12e-6 (35.6), 98 % in the top of the circle. KCX departs from KC between t = 4 and t = 6.
2. The end error by polar sectors of 45 degrees around the circle's centre: KCX's excess over KC
   lies entirely in the two top sectors (45 to 135 degrees: 1.36e-6 and 1.11e-6 against KC's
   3.4e-7 and 4.7e-7); the other six sectors agree with KC's to three digits.
3. Cells with a negative weight (what the clipping acts on) per interface cell and step: N 64
   7.6e-3 (K and KCX), N 128 1.5e-3 (KCX) / 1.6e-3 (K), N 256 1.9e-4 (KC), 2.5e-4 (K), 3.6e-4 (KCX).
   Per unit interface length and unit time about constant (82, 64, 62 for KCX at N 64, 128, 256).
   At N 256 the clipping acts in 0.04 % of the interface cells of a step (0 to 3 cells per step).
4. KC and KCX have the same counts per time bin up to t = 2.5; KCX's count rises above KC's from
   t = 4.5 (5.0 to 5.5: 721 against 126) and at the end (7 to 8: 525 against 122).

Consequence for the hypothesis of the brief ("on a resolved interface negative weights are
legitimate; clipping puts the first-order bias back"): its two predictions are falsified by the
stored data: the clipping acts in FEWER cells per interface cell at N 256 than at N 64 (factor 21)
and about equally per unit length, and the departure is not distributed along the resolved arm but
sits in the filament's tail during the reversal. The working hypothesis of this round is H1: the
clipping acts in a few cells of the thin tail during the reversal (t about 4.5 to 5.5) and changes
the tail's fate (a piece of the tail is lost or misplaced, about 30 cell volumes of N 256); at
N 256 that event is visible because the rest of the interface is resolved and E_shape is only
about 27 cell volumes. H1 makes no statement yet on WHY the clipped normal is worse there.

## Rows (stage 1, main binaries)

Keys inserted after `ringLinearExplicitCentroids true;` of the source G6xn (roundXa/D2_T8_N256/G6xn):
- K: `davofFewSyncs true; ringLinearStencilWhenNew true;` (the current row)
- KC: K + `ringLinearExplicitCCS true;`
- KCX: KC + `ringLinearConvex true;`
- KX: K + `ringLinearConvex true;`
- PLIC6: roundD2/D2_T8_N256/PLIC6 unchanged (Co 0.2 only; Co 0.5 stored).
Every run adds a `writeObjects` function object that writes alpha.water every 0.25 (runTime);
nothing else differs from the source but the keys and, for Co 0.2, deltaT 0.0006009615384
(0.4 times the Co 0.5 step, as the stored N 128 Co 0.2 case). The job prints the diff of
fvSolution and controlDict against the source for every run.

Jobs: S1a: K, KC, KCX, KX on 4 ranks and on 1 rank, Co 0.5. S1b: PLIC6, K, KC, KCX, KX on 4 ranks,
Co 0.2.

## Stage 1b (this branch's library, after the build)

New keys, all default off, print-only or diagnostic unless stated:
- `ringLinearDiagCells true`: one line `NEGW` per interface cell with a negative weight: time
  index, t, cell centre, alpha, members, members opposed to the ring mean (g_j m_j . abar < 0),
  |qbar| / sigma, the smallest weight times W, the angles between the linear, the clipped and the
  limited normal and the ring mean, |m_k| / V^(2/3), whether the clipping acted, theta.
- `ringLinearConvexFrom t0` / `ringLinearConvexUntil t1`: the clipping acts only for t0 <= t < t1
  (diagnostic).
- `ringLinearConvexOpposed true` (candidate V2): with ringLinearConvex, clip only in a cell whose
  ring holds a member opposed to the ring mean (both sides of a filament in the ring). No number.
- `ringLinearLimit true` (candidate V1): instead of clipping each negative weight, scale the linear
  correction y by theta = min(1, min_j (1/W) / ((q_j - qbar).y)), so that the smallest weight is
  zero and the fit stays a linear fit with a reduced slope (a limiter in the sense of T. J. Barth,
  D. C. Jespersen, "The design and application of upwind schemes on unstructured meshes", AIAA
  paper 89-0366 (1989), doi:10.2514/6.1989-366). No number.

Runs: gate (KCX and K with every new key off against S1a in every digit), KCd and KCXd (diag cells)
at N 256 Co 0.5 and KCXd at N 64 and N 128 Co 0.5 (4 ranks), KCX with the clipping only before
t = 4 (KCX-U4) and only from t = 4 on (KCX-F4) at N 256 Co 0.5.

## Predictions

- P0a. S1a's K, KC and KCX on 4 ranks reproduce the stored E_shape at t = 8 in every printed digit
  (1.5791963e-06, 1.6761001e-06, 3.3343818e-06): the extra alpha writes do not change the state.
  Falsifier: any digit.
- P0b. This branch's library with every new key off reproduces S1a's K and KCX on 4 ranks in every
  digit.
- P1. Departure: D(KCX, KC) stays below 1 cell volume up to t = 4.5 and exceeds it by t = 5.5;
  more than half of D at the first write time with D > 1 cell volume lies in the tail block
  (x in (0.625, 1), z in (0, 0.375)). Falsifier: D > 1 cell volume at t <= 4.25, or the
  majority outside that block.
- P2. KX: under H1 (generic to the clipping, the counts of K and KC being alike) KX/K at N 256
  Co 0.5 is at least 1.3. Falsifier: below 1.15 (then the combination with the CCS-positioned
  ring planes matters, and H1 is not generic).
- P3. Rank: each of K, KC, KCX, KX agrees between 1 and 4 ranks to a relative 1e-4 in E_shape.
  Falsifier: a larger difference in any row (then N 256 T = 8 is reported as a band too).
- P4. Co 0.2: under H1 as a property of the clipping KCX/K at N 256 Co 0.2 is at least 1.3.
  Falsifier: at most 1.1 (then the Co 0.5 failure is one trajectory's event of the
  under-resolved tail, not a systematic defect, and is reported as such).
- P5. Window: KCX-F4 has at least 0.9 of KCX's E_shape and KCX-U4 is within 10 % of KC's.
  Falsifier: otherwise.
- P6. Classes: in KCd's NEGW lines in the tail block for 4.5 <= t < 5.5 and in KCXd's NEGW lines at
  N 64, at least two thirds have an opposed member. If both hold, the opposed criterion cannot
  separate the N 64 benefit from the N 256 harm, and V2 is not pursued.

How a prediction could hold for the wrong reason: P1 could hold while the event is set off earlier
by a sub-cell difference that is amplified (D grows from 2e-9 at t = 4); the finer writes and the
window runs (P5) separate the two. P2 could hold because KX takes another trajectory of the
sensitive tail rather than through the same mechanism; the NEGW lines and the location of D decide.

## Stage 2 (variant; pre-registered as an addendum before its jobs)

Only if stage 1b names a mechanism: one variant behind its key (V1, V2 or another with at most one
dimensionless number for every case), judged on shear 2D T = 8 at N 64, 128, 256, Co 0.5 and 0.2
(bands over 1, 2, 4, 8 ranks at N 64 and N 128), the gates S3_N32, D_N64, D_N32, and the dam break
in one window around the impact. Decision rule (mine): a candidate if below plicRDF in every case
(band maximum), at most 0.70 of plicRDF at N 64 Co 0.5 (KCX 0.556, KC 1.33), within 1.05 of KCX on
the gates (my parity band), and the dam-break window not dearer than KCX's by more than 3 %.
Otherwise information. Adoption is Tomislav's.

## Addendum 1 (2026-12-12, before the jobs named here)

The first submission of S1a / S1b (jobs 58536097, 58536098) ran the 1-rank runs of S1a but every
parallel run stopped at once (rc 127): the cluster's default module path moved to
spmodules_2026_02, so `module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv` failed and the system
mpirun was taken. The run script now adds `module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core`
before the load (the main clone's scripts carry the same defect). The 1-rank runs of S1a are kept
(group s1a, main binaries 52a859da / ff0180aa); the 4-rank runs of S1a are rerun as group s1a4,
S1b as group s1b.
Stage 1b (library 1642df50 of this branch, 6784406d) adds, as information only (no verdict, first
look before stage 2): KCL (KC + `ringLinearLimit true`), KCXO (KCX + `ringLinearConvexOpposed
true`) and KXd (KX + diag cells) at N 256 Co 0.5, 4 ranks.

## Addendum 2 (2026-12-12, after stage 1 and 1b, before the stage 2 jobs)

Stage 1 and 1b in short (tables follow in REPORT-inv-convex256-tables.md): P0a and P0b held to
every digit. KX at N 256 Co 0.5 is 1.015 (4 ranks) / 1.061 (1 rank) of K: the convex weights
alone do not fail (P2 falsified). KCX/K at Co 0.2 is 0.94 (P4 falsified): no failure at Co 0.2.
KCX departs from KC between t = 4.75 (0.22 cell volumes) and t = 5.25 (24 cell volumes): the
thin end of the tail (two cells thick) pinches near x = 0.57, z = 0.11 at t of about 4.92 in KCX
and rolls into a blob; in KC it stays a filament. Clipping only before t = 4 gives KC's result
(0.95 of KC), clipping only from t = 4 on gives 0.72 of KCX's E_shape (P5 falsified in its first
clause: the outcome depends on the state at t = 4 to 0.03 cell volumes). 1 and 4 ranks differ by
0.8 % (KCX) and 4.5 % (KX) at N 256 (P3 falsified for the convex rows). Reading (mine): a
threshold event (pinch-off of an under-resolved neck) that the clipping tips over, not a bias of
the resolved interface. First looks at N 256 Co 0.5, 4 ranks: KCX + ringLinearConvexOpposed 0.609
of plicRDF, KC + ringLinearLimit 0.614. The diag column "angle linear-limited" is meaningless when
ringLinearLimit is off (theta is computed only with the key); noted, not used.

Stage 2 rows (library 1642df50): KCXO = KCX + `ringLinearConvexOpposed true` (V2), KCXL = KCX +
`ringLinearLimit true` (V1; the limit replaces the clipping, ringLinearConvex is then inert).
Cases: shear 2D T = 8 at N 64 and N 128, Co 0.5 and 0.2, on 1, 2, 4, 8 ranks (sources: the
stored KCX run directories of round KCX); N 256 Co 0.5 on 1 and 4 ranks, N 256 Co 0.2 on 4 ranks;
gates S3_N32 (1 rank), D_N64 (8), D_N32 (1, 2, 4, 8). References: stored K, KCX, PLIC6 of the
same case and rank count; N 256 Co 0.2 from this round's S1b.

Predictions:
- P7. KCXO: below plicRDF in every case (band maximum); N 64 Co 0.5 band maximum at most 0.70;
  N 256 Co 0.5 at most 0.70 on 1 and 4 ranks; gates within 1.05 of KCX. Reason: 62 % of the
  negative-weight cells at N 64 have an opposed member (75 of the 101 whose clipped normal turns
  by more than 10 degrees), while the cells that the clipping turned in the N 256 neck before the
  pinch had none in most lines.
- P8. KCXL: below plicRDF in every case; N 64 Co 0.5 band maximum at most 0.70 (less sure: the
  limiter turns the normal toward the ring mean in every negative-weight cell, also at N 64).
- P9. Both: rank independence of the thin 2D cases at N 64 and N 128 as KCX's (spread below
  1e-6 relative); falsifier: a spread above 1 %.
Decision rule as pre-registered in stage 2 above; the dam break window is run only for a row that
passes it.

## Addendum 3 (2026-12-12, after stage 2's advection jobs, before the dam-break job)

Stage 2 advection (tables file, jobs 58537026 / 58537027): KCXO and KCXL are below plicRDF in every
case of the family and the gates, N 64 Co 0.5 at 0.32 to 0.33 (KCXO) and 0.394 (KCXL), gates within
1.03 of KCX. By the decision rule both go to the dam-break check. The two stage 2 jobs shared node
mpse0001 with 8 ranks each; their execution times are not comparable (two 8-rank KCXO runs took
320 to 384 s against 5 to 33 s), so no time is read from them.

Dam-break check: window t = 0.24 to 0.34 (around the impact) restarted from the stored KCX run
(roundKCX/dam/DKCX at 0.24), davofInterIsoFoam 58b14668 with this branch's library 1642df50, 8 ranks,
exclusive node, rows DKCX (stored keys), DKCXL (+ ringLinearLimit), DKCXO (+ ringLinearConvexOpposed),
order DKCX DKCXL DKCXO DKCXO DKCXL DKCX. Prediction P10: steps, p_rgh iterations and execution time
of DKCXL and DKCXO within 3 % of DKCX (medians of two); falsifier: above 1.03 in steps or time.

## Verdicts (2026-12-12, tables in REPORT-inv-convex256-tables.md)

- P0a held (K4, KC4, KCX4 equal the stored E_shape in every digit). P0b held (library 1642df50 with
  the new keys off, and with only ringLinearDiagCells on, equal in every digit).
- P1: timing held (D = 0.02, 0.22, 2.36, 24.3 cell volumes at t = 4.5, 4.75, 5.0, 5.25, 1 rank);
  location clause falsified as posed: at t = 5.0 100 % of D lies in x 0.5 to 0.625, z 0 to 0.125,
  the tail at the start of its way back, outside the block I had taken from the t = 6 location.
- P2 falsified: KX/K = 1.015 (4 ranks), 1.061 (1 rank). The convex weights alone do not fail.
- P3: K (2e-8) and KC (6e-5) held; falsified for KCX (0.78 %) and KX (4.5 %).
- P4 falsified: KCX/K = 0.94 at Co 0.2 (KCX 0.453 of plicRDF). No failure at Co 0.2.
- P5: KCX-U4 within 10 % of KC held (0.947); KCX-F4 at least 0.9 of KCX falsified (0.72).
- P6 falsified (48.5 % and 62.5 % with an opposed member, below two thirds): V2 not excluded.
- P7 (KCXO): below plicRDF everywhere held, N 64 Co 0.5 0.32 to 0.33 held, N 256 Co 0.5
  0.609 / 0.633 held, gates within 1.05 of KCX held (at most 1.009).
- P8 (KCXL): below plicRDF everywhere held, N 64 Co 0.5 0.394 held, gates within 1.026 of KCX.
- P9 falsified for both: KCXL spreads 6.6 % on N 128 Co 0.5 (rank independent to 1e-10 or
  better on the other thin cases, N 256 included); KCXO spreads 2 % (N 64), 10 % (N 128 Co 0.5),
  4 % (N 256).
- P10 held for both: dam-break window 0.24 to 0.34, medians of two, against DKCX: KCXL steps
  1.005, time 1.013, p_rgh iterations 1.016; KCXO 0.997, 0.996, 0.992.

Mechanism (derived from the code and the NEGW lines; the hypothesis of the brief is falsified):
the fit's weight of member j, 1/W - (q_j - qbar).y with C y = qbar, is negative iff
qbar.(q_j - qbar) > sigma^2 (2D), i.e. when the cell's own centroid lies at an end of its ring's
member set (median |qbar|/sigma 0.54 to 0.60 at every N). That happens at the ends of member chains:
near-empty cells next to the interface (alpha < 0.03, three members), filament ends and rings that
hold both sides of a filament. Its frequency per interface cell and step falls as about N^-2
(7.6e-3, 1.5e-3, 3.6e-4) and is about constant per unit length and time: it is a property of the
under-resolved structures, not of the resolved interface. The clipping turns the normal by a median
0.2 to 0.3 degrees (p90 3 to 4) at every N. At N 256 Co 0.5 these small turns, in the near-empty
end cells of the two-cell neck of the tail between t = 4.7 and 4.92, tip the neck over a pinch-off
(KCX: the end of the tail rolls into a blob at x = 0.57, t = 4.92; KC: it stays a filament); about
24 N 256 cell volumes of liquid then return to the wrong place on the top of the circle, which
doubles an E_shape of only about 27 cell volumes. It is a threshold event of one trajectory: KX,
Co 0.2, clipping only from t = 4 on and 1 against 4 ranks all change its outcome.

Judgement by the decision rule: KCXO and KCXL are both candidates (awaiting Tomislav). My
recommendation: KCXL (`ringLinearLimit true`): one mechanism without a rule or a number (the
linear correction scaled so that the smallest weight is zero), better rank independence than KCXO,
at the dam-break window within 1.3 % of KCX's time. Its catch: shear 2D T = 8 N 128 Co 0.2 is
0.453 of plicRDF against KCX's 0.360 and K's 0.40 to 0.43.
