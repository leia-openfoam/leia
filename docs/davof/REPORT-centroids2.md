# Centroids 2: the explicit planes made volume consistent by CCS, against the debris

Pre-registration, 2026-12-07, branch `davof-iso-locate`. Tomislav, 2026-12-07: "start the
measurement, but use the explicit positions as initial data for CCS."

## Mechanism

Investigation `debris` (branch `davof-inv-debris`, FINDINGS 2026-12-07) found that the excess of
low-alpha cells of the DAVOF row in two-phase runs comes from the ring-fit normal, most of it
from the explicit centroids: the ring's centroids are those of the explicit planes (normal
m_k/|m_k|, closed-form position), which do not carry the cells' volumes (realizability defect).
Positioned centroids (ring-sum normal, then CCS) bring the jet near plicRDF but cost a
positioning per interface cell.

New key `ringLinearExplicitCCS` (default false; code commit in this round): with explicit
centroids, every ring member's explicit plane is positioned by CCS from alpha_k along its own
m_k, starting from the explicit position (the closed form is the start value, as for every
plane). The orientation stays the explicit one, the centroid becomes that of a plane that
carries the cell's volume. Expected cost: one CCS per interface cell from a close start (about
two cuts; the final positioning costs about three).

My reading of the instruction is stated here: "the explicit positions as initial data for CCS"
= the explicit plane (own normal) positioned by CCS from the explicit position. The earlier
positioned-centroid variant (ring-sum normal) is run alongside as information.

## Rows

- PLIC6 / PLIC: plicRDF, six / three bounding passes (two-phase cases: the case's own passes).
- K: the current row (G6xn or G3xn, width 0.75, gradient rule, explicit centroids,
  `ringLinearStencilWhenNew true`, `davofFewSyncs true`).
- KC: K + `ringLinearExplicitCCS true`.
- KP: K with `ringLinearExplicitCentroids false` (positioned centroids along the ring-sum
  normal; information).

## Cases

1. Gate: K with the new binary equals the stored G6xn rows in every digit (D_N32 serial,
   M1_2D_N64 8 ranks).
2. Advection, OF Co 0.5: S3_N32 (serial), D_N64 (8 ranks), and the under-resolved D_N32 and
   M1_2D_N128 (T = 8) as bands over 1, 2, 4, 8 ranks (Tomislav, 2026-12-07). Timing: D_N64,
   8 ranks, exclusive node, K, KC, KP interleaved, three repeats.
3. Jet, coarse copy, Euler and upwind, from t = 0 to 9e-4, 8 ranks: one exclusive job per pair
   (JSu with K, JSu with KC, JSu with KP). Read-outs: steps, p_rgh iterations, ExecutionTime,
   liquid volume, cells with alpha in (1e-8, 1e-2] and of those the detached ones ("far": no
   cell with alpha > 0.5 within two face rings), at 3e-4, 6e-4, 9e-4.
4. Dam break (as REPORT-dambreak2.md): two chains of four windows on exclusive nodes, DP with
   DKC and DP with DKP in each window; read-outs as round DB2.

## Predictions

PC0. K with the new binary reproduces the stored G6xn rows in every digit.
PC1. Advection: E_shape of KC within 0.95 to 1.05 of K on S3_N32 and D_N64; the KC band on
     D_N32 and M1_2D_N128 overlaps K's band and stays below PLIC6; planes within 0.95 to 1.05
     of K.
PC2. Cost, D_N64: median ExecutionTime KC / K between 1.03 and 1.10; KP / K between 1.05 and
     1.15.
PC3. Jet at 9e-4: KC at most 120 low cells and 35 detached (JSu 85 / 10, K 165 / 63 in the
     investigation), p_rgh iterations KC / JSu at most 1.015, liquid volume within 0.05 % of
     JSu's. Falsifier: KC 150 low cells or more (no better than K).
PC4. Dam break: time steps DKC / DP at most 1.05, cells with alpha in (1e-8, 1e-2] at most 1.5
     times DP's at every write time, whole-run ExecutionTime DKC / DP at most 0.72 (DK: 0.724
     with 1.11 times the steps).

## Decision rule (mine)

If KC removes most of the debris (PC3, PC4) at advection parity (PC1) and lowers the dam break's
total, I recommend KC as the current row. If only KP does, I report the cost of KP. Tomislav
decides.
