# KCXL: the volume-consistent ring planes with the limited linear correction

Pre-registration, 2026-12-13, branch `davof-iso-locate`. Tomislav, 2026-12-13: "Go with KCXL, run
the matrix, dam break and N 128". The jet is not part of this order and is not run here.

## Mechanism

KC (`ringLinearExplicitCCS true`) positions the ring members' explicit planes by CCS from alpha,
so the centroids the fit uses belong to volume-consistent planes. The linear fit's weight of
member j is 1/W - (q_j - qbar).y with C y = qbar. It is negative iff qbar.(q_j - qbar) > sigma^2,
that is when the cell's own centroid lies at an end of its ring's members (near-empty cells next
to the interface, filament ends, rings that hold both sides of a filament; investigation
convex256, branch `davof-inv-convex256`, 8c11aa09). KCX clips each negative weight at zero.
On shear 2D T = 8 at N 256 and Co 0.5 these clipped normals tipped a two-cell neck into a
pinch-off (1.29 of plicRDF). `ringLinearLimit true` scales the linear correction y by one factor
theta in [0, 1] per cell so that the smallest weight is exactly zero. The fit stays linear, the
weights stay non-negative and sum to one, and no rule and no number enters. The code is commit
6784406d of the investigation branch, brought into this branch unchanged (all its keys default
off).

## Rows

- K: the current row (G6xn source + `ringLinearStencilWhenNew true` + `davofFewSyncs true`).
- KCXL: K + `ringLinearExplicitCCS true` + `ringLinearConvex true` + `ringLinearLimit true`
  (the investigation's row; with the limit on the clipping is inert).
- KCX and PLIC6: stored (round KCX, library 52a859da; PLIC6 as in `roundKC/cases.tsv`).
- Dam break: DP (plicRDF) and DKCXL = the `dambreak2/DK` set-up + the three KCXL keys, three
  bounding passes as DK.

Binaries: the library built from this branch after the cherry-pick (md5 printed by every job and
stated in the tables), davofAdvectorFoam and davofInterIsoFoam rebuilt in the same job.

## Stage 0: inertness and reproduction

- PL0. With the new keys off the new library reproduces K on D_N32 (1 rank) and M1_2D_N64
  (8 ranks) and KCX on M1_2D_N64 Co 0.5 (4 ranks) in every digit of E_shape. Falsifier: any
  digit differs. Then nothing else runs.
- PL1. KCXL on M1_2D_N64 Co 0.5 (4 ranks) and D2_T8_N256 (4 ranks) reproduces the
  investigation's E_shape (its run directories under `inv-convex256/`) in every digit: same
  source, same decomposition. Falsifier: a difference above 1e-12 relative. Then the build
  difference is found before the matrix runs.

## Part A: lower rungs (28 cases of `roundKC/cases.tsv`, stored rank counts, Co 0.2 and 0.5)

Bands over 1, 2, 4, 8 ranks for the under-resolved cases (M1_2D_N64, M1_2D_N128, D_N32, each at
Co 0.5 and 0.2) and, because the rows with limited or clipped weights are trajectory sensitive
there, for D2_T8_N256 on 1 and 4 ranks.

- PA1. KCXL is below plicRDF's E_shape in all 28 cases, with the band maximum for the banded
  cases. Falsifier: one case (band maximum) at or above 1.00.
- PA2. Where the interface is resolved (the 3D N 64 cases, D2_T2, D2_T4, S1) KCXL is within
  0.95 to 1.05 of KCX (the band 1.05 is mine). The investigation found 1.000 on S3_N32 and 1.026
  on D_N64.
- PA3. Thin 2D cases: M1_2D_N64 Co 0.5 at most 0.45 of plicRDF, M1_2D_N128 Co 0.5 0.66 to 0.72,
  M1_2D_N128 Co 0.2 0.43 to 0.48 (worse than KCX's 0.360, the known catch), D2_T8_N256 0.60 to
  0.63.
- PA4. Bounds and mass: min alpha above -1e-5 and max alpha - 1 below 1e-5 in every case on
  planar-faced meshes, mass error at round-off there. On the perturbed meshes at K's level
  (within a factor 3). Less sure: KCX had min alpha -2.6e-5 on M1_2D_N128. Falsifier: a bound
  exception above 1e-4, or above 3 times K's on the same case where K's is above 1e-6.
- PA5. Planes at the end within 1.3 times K's in every case (a lower E_shape must not come from
  a diffused filament, and a higher plane count is debris).

## Part B: 3D N 128, 64 ranks, exclusive nodes, seven cases, K and KCXL paired in one job

As round KCX Part B (sources `roundN/<case>/G6xn_r1`, PLIC6 from REPORT-n128-tables.md, three
interleaved repeats for S3_N128 Co 0.5 and D_N128 Co 0.5).

- PB1. E_shape of KCXL over PLIC6 between 0.68 and 0.85 in every case (KCX: 0.697 to 0.829,
  K: 0.683 to 0.825). Falsifier: any case at or above 1.00.
- PB2. Time KCXL / K between 1.10 and 1.33 (KCX: 1.11 to 1.30, the limit adds one pass over the
  members per cell). With K at 0.315 to 0.627 of plicRDF this puts KCXL at 0.35 to 0.83 of
  plicRDF's time. Falsifier of the goal: KCXL's time at or above plicRDF's in any case
  (KCXL / K times the stored K / PLIC6 of the same case at or above 1.00).
- PB3. Bounds as PA4. The known undershoot of deformation 3D Co 0.5 (2.5e-5 with six passes,
  one event, from isoAdvection's redistribution) is expected to stay.

## Part D: 3D dam break, 8 ranks, exclusive nodes, one chain of four windows, DP and DKCXL

As round KCX Part D (window ends 0.26, 0.5, 0.76, 1, DP first in windows 1 and 3).

- PD1. Whole run: time DKCXL / DP between 0.70 and 0.77 (K 0.724, KCX 0.727, the investigation's
  window gave 1.013 of KCX). Falsifier: at or above 0.85.
- PD2. Steps at most 1.08 and p_rgh iterations at most 1.10 of DP's (KCX: 1.05 and 1.08).
- PD3. Bounded as DK, liquid volume within 0.5 % of DP's at every write time.

## How a prediction could pass for the wrong reason

- A lower E_shape from a filament that the limited fit diffuses or breaks earlier: PA5 and the
  bounds stand next to every ratio, and the bands show whether one run is one trajectory.
- The N 256 result of the investigation is one threshold event. PL1 only shows that this build
  reproduces it. The 1-rank and 4-rank pair in Part A shows whether it holds on a second
  trajectory. Co 0.2 at N 256 was run by the investigation (0.433) and is reused, not rerun.
- A time ratio from two jobs: only ratios of runs in one job are used. KCXL against plicRDF at
  N 128 is the product of two same-job ratios (KCXL / K here, K / PLIC6 of round N) and is
  marked as such.

## Decision rule (mine, the decision is Tomislav's and he has chosen KCXL)

KCXL stands as the row if PA1, PB1, the goal clause of PB2 and PD1 hold. A falsified clause goes
to Tomislav with the case and the numbers. No second parameter is added to rescue it.

## Verdicts (2026-12-13, tables in REPORT-kcxl-tables.md, ebc5601d, library dbf0bdea)

- PL0 held: K on D_N32 (1 rank) and M1_2D_N64 (8 ranks) and KCX on M1_2D_N64 (4 ranks) equal the
  stored E_shape, E_mass and E_bound in every digit.
- PL1 held: KCXL on M1_2D_N64 Co 0.5 and D2_T8_N256 (4 ranks) equals the investigation's runs
  in every digit.
- PA1 held: KCXL is below plicRDF in all 28 cases. The largest ratio is 0.958 (D2_T2_N128), the
  largest band maximum 0.853 (D_N32).
- PA2 falsified in one case: KCXL / KCX is 1.077 on D_N64 at Co 0.2 (0.648 of plicRDF against
  KCX's 0.602 and K's 0.750). The other resolved cases lie between 0.994 and 1.026.
- PA3 held: M1_2D_N64 Co 0.5 0.3937 (all four rank counts), M1_2D_N128 Co 0.5 0.664 to 0.709,
  M1_2D_N128 Co 0.2 0.453 (rank independent), D2_T8_N256 0.614 on 1 and on 4 ranks.
- PA4: the falsifier did not fire (no exception above 1e-4 on planar-faced meshes, none above
  3 times K's where K's is above 1e-6). The first clause (1e-5) was badly posed: K itself has
  min alpha down to -8.2e-5 (D2_T8_N256) and KCXL sits at K's level in every case (-8.3e-5
  there, -2.6e-5 on M1_2D_N128, -1.8e-5 on S3_N64 Co 0.5, -1.2e-5 on D2_T2_N128, -1.0e-5 on
  S1_N64). New against K: an overshoot of 2.3e-6 on M1_2D_N128 (KCX 2.5e-6, K round-off).
  Against plicRDF the undershoot is larger in M1_2D_N128 (plicRDF -7.4e-7), S1_N64 (-1.4e-6),
  D2_T8_N256 (-4.1e-5) and smaller overshoots in D2_T8_N256 and D2_T4_N128.
- PA5 held: planes at the end are 0.67 to 1.03 of K's. The 0.67 is M1_2D_N64 at Co 0.2 (84
  against K's 125, KCX 88). 84 to 89 is the plane count of the circle at N 64 (D2_T2_N64: 88
  to 89), so K's 125 was debris and KCXL's count is not a diffused filament.
- Rank spread on the thin cases (max over min - 1): KCXL 6e-5 (M1_2D_N64 Co 0.5), 6.8 %
  (M1_2D_N128 Co 0.5), 1e-7 and 0 (the two Co 0.2 cases), 0.9 % and 0.6 % (D_N32), 0 at N 256.
  K: 7.6 %, 0.1 %, 5.4 %, 6.9 %, 1.4 %, 1.0 %.
- PB1 held: 0.689 to 0.829 of plicRDF's E_shape on the seven N 128 cases (K: 0.683 to 0.825).
- PB2 held: time KCXL / K 1.105 to 1.246 (medians per case, same job). Product with the stored
  K / PLIC6 time ratio of round N: 0.393 to 0.723 of plicRDF's time. The goal clause held in
  every case.
- PB3 held: the undershoot of deformation 3D Co 0.5 stays (-2.49e-5, K -2.45e-5, plicRDF
  -1.7e-6). On the two perturbed cases KCXL's bounds are tighter than K's.
- PD1 held: whole-run time 0.745 of plicRDF's (KCX 0.727, DK chain 0.763).
- PD2: steps 1.069 held. p_rgh iterations 1.117 falsified (predicted at most 1.10, KCX 1.082,
  K 1.146).
- PD3 held: alpha bounded as printed, liquid volume within 0.36 % of plicRDF's at every write
  time.

Judgement by the decision rule: PA1, PB1, the goal clause of PB2 and PD1 hold. KCXL stands as
the row. Its catches, measured: on shear 2D T = 8 at N 128 it is 1.24 to 1.32 of K's E_shape at
Co 0.5 (0.66 to 0.71 of plicRDF against K's 0.54) and rank dependent there (6.8 %). It costs
1.11 to 1.25 of K's time at N 128. On the dam break it needs 6.9 % more steps and 11.7 % more
p_rgh iterations than plicRDF. Its undershoots are K's.
