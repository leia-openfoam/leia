# KCX: the volume-consistent ring planes (KC) with convex fit weights

Pre-registration, 2026-12-08, branch `davof-iso-locate`. Tomislav, 2026-12-08: "Go with option
3" = test KC combined with `ringLinearConvex`, first on the case where KC fails, then the matrix.

## Mechanism

KC (`ringLinearExplicitCCS true`, the ring members' explicit planes positioned by CCS from
alpha) is below plicRDF in 34 of 35 advection cases (round KCM); on shear 2D N 64 T = 8 at OF Co
0.5 it is 1.33 of plicRDF with twice the current row's planes. `ringLinearConvex` (from branch
`davof-inv-wisps`, ff593964; brought into this branch unchanged) clips the fit's weights
1/W - (q_j - qbar).y at zero, so the normal stays a non-negative combination of the ring's area
vectors and cannot extrapolate beyond the ring. In the wisps investigation it halved the seed
liquid on the dam break, cut the jet's low cells to 0.59 and brought the current row to 0.85 of
itself on shear 2D N 128. Hypothesis (mine): KC's failure on the thin 2D filament is an
extrapolating fit (negative weights) that the volume-consistent centroids make more frequent;
convex weights remove it.

## Rows

K (current row with both cost keys), KC (K + `ringLinearExplicitCCS true`), KCX (KC +
`ringLinearConvex true`), KX (K + `ringLinearConvex true`, information). PLIC6 stored.

## Stage 1 (this pre-registration)

- Gate: `ringLinearConvex` off reproduces K in every digit (D_N32 serial, M1_2D_N64 8 ranks).
- The failing case M1_2D_N64 Co 0.5: KCX and KX on 1, 2, 4, 8 ranks (band).
- Gates: S3_N32 (1 rank), D_N64 (8), M1_2D_N128 Co 0.5 (1, 2, 4, 8), D_N32 Co 0.5 (1, 2, 4, 8),
  M1_2D_N64 Co 0.2 (4), rows KCX and KX.

PX0. Convex off: every digit of K reproduced.
PX1. M1_2D_N64 Co 0.5: KCX below plicRDF on every rank count (E_shape / 2.093e-4 < 1.00), planes
     at most 1.3 times K's (104). Falsifier: any rank count at or above 1.00; then stage 2 is not
     run and the case goes to Tomislav.
PX2. Gates: KCX / K within 0.85 to 1.10 on S3_N32 and D_N64; KCX below 0.86 of plicRDF on
     M1_2D_N128 Co 0.5 (KC: 0.845 to 0.852) and below plicRDF on M1_2D_N64 Co 0.2; the D_N32 band
     overlapping K's (0.827 to 0.838); bounds and mass error at K's level (within a factor 3, or
     below 1e-12).

## Stage 2 (pre-registered here, run only if PX1 and PX2 hold)

KCX through the 28 lower-rung cases (bands for the under-resolved ones), the seven N 128 cases at
64 ranks paired with K on exclusive nodes, the jet to 9e-4 in three windows, and the dam break in
four windows paired with plicRDF. Decision rule: if KCX is below plicRDF in every case, KCX
becomes the current row; its cost is reported with it.
