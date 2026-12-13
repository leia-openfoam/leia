# Investigation kcxlcost: where the extra time of KCXL over K goes, and what of it is redundant

Pre-registration. 2026-12-13, branch `davof-inv-kcxlcost` (from `davof-iso-locate` 622bc444),
clone `$W/inv-kcxlcost/leia` on Lichtenberg. Binaries: main `libleiaDavof.so` dbf0bdea, own
`libleiaDavof.so` 33c00a3b (build job 58569652), `davofAdvectorFoam` ff0180aa for both.
Written before the first scored job. The build job is not scored.

## Question

The row KCXL (K + `ringLinearExplicitCCS` + `ringLinearConvex` + `ringLinearLimit`) costs more
than the row K. Which sections carry the difference on the rank with the most interface cells,
which part of that work is redundant, and how much time does a variant save that leaves every
digit of the result unchanged.

## Mechanism (DERIVED from the source at 622bc444, to be measured)

Per interface cell and time step the reconstruction makes these cell cuts
(`cutCellPLIC::calcSubCell`):

1. Section B of `davof::reconstruct`: one cut of the explicit plane, at the explicit position
   `pPlane_` along m_k/|m_k| (object `cutCell_`), for the explicit centroid and the defects.
2. KCXL only, `ringLinear::modelNormals`: the CCS positioning of every cell whose explicit plane
   cuts it, along m_k, start `pPlane_` (object `cutCellPos_`). Its first cut is the cut of item
   1: same cell, same position, same unit normal, same cut class. Then `positionPlanes`
   evaluates every patch of `interfaceNormal` and `interfaceCentre`
   (`correctBoundaryConditions`, two exchanges over the processor patches).
3. Section D: the CCS positioning of every interface cell along the fitted normal.

DERIVED from stored single runs (logs of `roundP5/a3/D_N64_K_r1`, `roundKCX/s1b/D_N64_KCX`,
`roundXa/*/G6xn`, `roundKCX/A1`, `A2`, line `positioning ccs`): cuts of the positionings per
interface cell and step, item 1 not included.

| case | K | KCX | positionings per interface cell, KCX |
|---|---|---|---|
| D_N64 (8 ranks) | 3.24 | 6.12 | 1.968 |
| M3_S3_poly_N64 (8 ranks) | 3.27 | 6.27 | 1.969 |
| M2_S3_pert_N64 (8 ranks) | 9.05 | 16.87 | 1.917 |

With item 1 the cuts per interface cell and step are about 4.2 (K) and 7.1 (KCX) on the
hexahedral and the polyhedral mesh, 10.1 and 17.9 on the perturbed mesh. No positioning ends
with one cut (histograms), so the explicit plane is never volume consistent to
`positioningTol`.

Redundant work, ranked (DERIVED):

- R1. The first cut of item 2 repeats the cut of item 1. One cut per positioned cell: 1 of about
  7.1 cuts on the hexahedral and polyhedral mesh (14 %), 1 of about 17.9 on the perturbed mesh
  (6 %).
- R2. The two exchanges after item 2. The fit reads the ring through `zoneDistribute`
  (`getValue`): cell values, and the values of boundary faces that are not coupled
  (`zoneCPCStencil`, `validBoundaryFaces`). It reads no coupled patch value, and
  `davof::reconstruct` evaluates the patches at its end.
- R3. Cells positioned in item 2 that no fit reads: only cells whose whole ring takes the
  gradient of alpha (0.05 to 2 % of the interface cells take it). Not pursued.
- R4. The limit pass computes the linear correction of every member twice. One loop over at
  most about 27 members with two multiplications each. Expected below 0.5 % of the step. Measured
  as the difference of the section `ringLinear::fit::loop` between KCX and KCXL, not pursued
  unless P5 fails.
- R5. A start value of item 3 taken from item 2 changes the iterate sequence and with it the
  last bits of the plane. That is class (b) and is not part of this pre-registration.

## Code (own clone, new behaviour behind keys, default off)

- `ringLinearExplicitCCSReuseCut` (class a, R1): section B keeps the status, the volume and the
  area vector of the explicit cut. `ccsPositionPlane` takes them as its first point where the
  start equals `pPlane_` (not clamped, target inside (0, V_k)). If the iteration ends without a
  cut of its own, the plane is the explicit cut's.
- `ringLinearExplicitCCSNoSync` (class a, R2): after item 2 only the patches that are not
  coupled are evaluated.
- `ringLinearPosDiag` (print only): one line per rank and reconstruction with the interface
  cells of the rank and the counters of the two positionings (cells, cuts, CCS steps by kind,
  reused first cuts). No reduction.
- Profiling sections `ringLinear::explicit CCS`, `ringLinear::positionPlanes::loop`,
  `ringLinear::positionPlanes::boundary conditions`.

## Rows

All rows: the G6xn source rows of `roundKC/cases.tsv` plus keys. PLIC6: the stored source rows.

| row | keys added to the G6xn source |
|---|---|
| K | `ringLinearStencilWhenNew true`, `davofFewSyncs true` |
| KCX | K + `ringLinearExplicitCCS true`, `ringLinearConvex true` |
| KCXL | KCX + `ringLinearLimit true` |
| R | KCXL + `ringLinearExplicitCCSReuseCut true` |
| S | KCXL + `ringLinearExplicitCCSNoSync true` |
| RS | KCXL + both |
| PLIC6 | `reconstructionScheme plicRDF`, `nAlphaBounds 6` (source row) |

## Cases

| tag | flow, mesh | ranks | use |
|---|---|---|---|
| D_N32 | deformation 3D, N 32, Co 0.5 | 1 | gate |
| M1_2D_N64 | shear 2D T = 8, N 64, Co 0.5 | 8 | gate |
| D_N64 | deformation 3D, N 64, Co 0.5 | 8 | gate, profile, timing |
| M3_S3_poly_N64 | shear 3D, polyhedral, Co 0.5 | 8 | gate, profile, timing |
| M2_S3_pert_N64 | shear 3D, perturbed hexahedral, Co 0.5 | 8 | profile, timing |

Shared nodes, no `--exclusive`. Timing rows interleaved in one job, three repeats, medians,
minimum and maximum next to every ratio. The busiest rank is the rank with the largest sum of
interface cells over the steps (POSDIAG lines of a KCXL run of the same job and decomposition).

## Predictions

- P0. With the three new keys off the own library reproduces the main library for K and for
  KCXL on the four gate cases: E_shape, E_mass, E_bound at the end, min alpha and max alpha - 1
  over all steps, the number of interface cells at the first and the last step, and the md5 of
  all bounding lines and of the interface-cell counts of every step. Falsifier: any difference.
- P1. R, S and RS reproduce KCXL (own library) in the same read-outs on the four gate cases.
  Falsifier: any difference. A pass for the wrong reason would be a key that is not read or
  never acts. Check: the key lines in the log, the reused first cuts of the POSDIAG lines (R),
  the section `positionPlanes::boundary conditions` (S).
- P2. Counts of the first positioning (item 2), from POSDIAG: 0.95 to 0.98 positionings per
  interface cell, 2.8 to 3.2 cuts per positioning on D_N64 and M3_S3_poly_N64, 7.5 to 9.5 on
  M2_S3_pert_N64. With R exactly one cut less in at least 99 % of these positionings.
  Falsifier: reused first cuts below 95 %.
- P3. Share on the busiest rank: the section `ringLinear::explicit CCS` is 5 to 10 % of the
  KCXL time loop on D_N64 and M3_S3_poly_N64 and 8 to 20 % on M2_S3_pert_N64, and it is at
  least 70 % of the difference KCXL - K of the reconstruction on that rank. Falsifier: below
  50 % of the difference (then the difference is elsewhere and the profile names it).
- P4. The boundary evaluations after item 2 are below 1 % of the KCXL time loop on the busiest
  rank at 8 ranks. Falsifier: above 2 %.
- P5. The limit pass: `ringLinear::fit::loop` of KCXL exceeds that of KCX by less than 0.5 % of
  the time loop on the busiest rank (D_N64, one pair, different trajectories). Falsifier:
  above 1 %.
- P6. Attainable saving of class (a), stated before it is measured: R removes one of about
  three cuts of item 2, so about one third of the section of P3, 1.5 to 3.5 % of the KCXL
  execution time on D_N64 and M3_S3_poly_N64 and 0.5 to 2 % on M2_S3_pert_N64. S adds at most
  1 %. Prediction for the medians of ExecutionTime: RS / KCXL 0.96 to 0.99 on D_N64 and
  M3_S3_poly_N64, 0.98 to 1.00 on M2_S3_pert_N64. KCXL / K 1.05 to 1.15 on D_N64 and
  M3_S3_poly_N64, 1.15 to 1.30 on M2_S3_pert_N64. Falsifier for "RS saves time": the median
  ratio RS / KCXL at or above 1, or RS not below KCXL in every interleaved repeat.

## Decision rule (mine)

A key is a candidate for the row KCXL (a cost key, Tomislav's decision) if P0 and P1 hold on
all four gate cases and the falsifier of P6 does not fire on D_N64 and M3_S3_poly_N64. If P1
fails for a key, the key is class (b) and information. If the falsifier of P6 fires, the keys
stay in the code, default off, as measured but not worth a switch. The matrix is not rerun for a
class (a) key.

## Not in this pre-registration

Class (b) variants (a start of the second positioning from the first, an iteration for warped
faces that needs fewer cuts than 9 per positioning). If the budget allows one, it gets an
addendum here before its first job.

## Results of the pre-registered round (2026-12-13)

Jobs 58569795 (kc_gate), 58569796 (kc_tD), 58569797 (kc_tP), 58570070 (kc_tQ), all on the shared
node mpse0001 (AMD EPYC 9965). The tables are in `REPORT-inv-kcxlcost-tables.md`, generated by
`kc_tab.py` from the job outputs. Two statements about the runs. The library 33c00a3b was built
from the working tree before commit 94ae231c existed (stamp `622bc444-dirty`), and its sources
are those of 94ae231c. The timing jobs ran partly at the same time on the same node, which adds
noise to every ExecutionTime.

### Predictions

- P0 held (MEASURED). Own K = main K and own KCXL = main KCXL in every read-out: D_N32 1/1 and
  2/2 runs, M1_2D_N64 1/1 and 2/2, D_N64 4/4 and 4/4, M3_S3_poly_N64 4/4 and 4/4. Also on
  M2_S3_pert_N64 (4/4 and 4/4, not a pre-registered gate).
- P1 held (MEASURED). R = KCXL in 1/1, 1/1, 3/3, 1/1 runs on the four gates, S = KCXL in 1/1,
  1/1, 3/3, 1/1, RS = KCXL in 2/2, 2/2, 4/4, 4/4, and RS = KCXL in 3/3 on M2_S3_pert_N64. The
  keys act: 100.00 % of the first positionings took the explicit cut as their first point (R),
  and the boundary evaluations after the first positioning fell from 1.25 s to 0.11 s on the
  busiest rank of D_N64 (S).
- P2 held for the cuts and the reuse, falsified for one count (MEASURED). Cuts per first
  positioning 2.982 (D_N64), 3.091 (M3_S3_poly_N64), 8.526 (M2_S3_pert_N64). Reused first cuts
  100.00 %. First positionings per interface cell 0.969, 0.969 and 0.917: the perturbed mesh is
  below the predicted 0.95 to 0.98. The prediction was badly posed for that case, since the table
  of the mechanism section already gave 1.917 positionings per interface cell there.
- P3 held on D_N64, falsified upward on the two other cases (MEASURED). The section
  `ringLinear::explicit CCS` is 9.3 % of the KCXL time loop on the busiest rank of D_N64
  (predicted 5 to 10 %), 14.3 % on M3_S3_poly_N64 (predicted 5 to 10 %) and 23.6 % on
  M2_S3_pert_N64 (predicted 8 to 20 %). It is 129 %, 117 % and 110 % of the difference KCXL - K
  of the reconstruction (predicted at least 70 %). The share exceeds 100 % because the fit of K
  is 0.51, 0.30 and 0.30 s longer than the fit of KCXL on that rank.
- P4 falsified (MEASURED). The boundary evaluations after the first positioning are 4.16 %,
  4.57 % and 7.86 % of the KCXL time loop on the busiest rank (predicted below 1 %, falsifier
  2 %). With the key S they fall to 0.11, 0.13 and 0.12 s, and the fit grows by 1.10, 0.83 and
  1.42 s on the same rank (D_N64 S, M3_S3_poly_N64 S, M2_S3_pert_N64 RS). The time is waiting
  for the other ranks, and it moves to the first collective call of the fit. DERIVED: the rank
  with the most interface cells over the run is not the rank with the most interface cells in
  every step, so it waits too. The exchange itself costs at most the difference, 0.04 to 0.24 s.
- P5 held (MEASURED). `ringLinear::fit::loop` 1.30 s (KCXL, median of three) against 1.30 s
  (KCX, one run) on the busiest rank of D_N64: -0.02 % of the time loop.
- P6 (MEASURED). The falsifier did not fire: RS is below KCXL in every interleaved repeat of the
  three cases. Medians of the ratios RS / KCXL of ExecutionTime (minimum to maximum): D_N64
  0.9916 (0.9721 to 0.9942), predicted 0.96 to 0.99, above the band by 0.0016. M3_S3_poly_N64
  0.9743 (0.9572 to 0.9921), inside the band. M2_S3_pert_N64 0.9688 (0.9079 to 0.9806),
  predicted 0.98 to 1.00, a larger saving than predicted. KCXL / K 1.0867 (1.0774 to 1.1042),
  1.1302 (1.1087 to 1.1368) and 1.2420 (1.2366 to 1.2868), all inside the bands. The single keys
  on D_N64: R / KCXL 0.9867 (0.9766 to 0.9971), S / KCXL 0.9821 (0.9731 to 0.9909). The timing
  does not separate R, S and RS on D_N64: one row spreads by 1 to 2 % over its repeats.

### Where the time goes (MEASURED, busiest rank, medians of three runs, seconds over the run)

| case, rank (share of the interface cells) | loop K | loop KCXL | KCXL - K | first positioning | of it: loop over the cells | of it: boundary evaluations | fit, KCXL - K | all other sections, KCXL - K |
|---|---|---|---|---|---|---|---|---|
| D_N64, rank 0 (24.0 %) | 27.69 | 30.08 | 2.39 | 2.79 | 1.54 | 1.25 | -0.51 | 0.11 |
| M3_S3_poly_N64, rank 2 (43.7 %) | 23.18 | 26.29 | 3.11 | 3.75 | 2.54 | 1.20 | -0.30 | -0.34 |
| M2_S3_pert_N64, rank 7 (43.8 %) | 17.03 | 21.57 | 4.54 | 5.10 | 3.34 | 1.70 | -0.30 | -0.26 |

The difference KCXL - K is the first positioning (the CCS positioning of the explicit plane
along m_k). Its boundary evaluations are waiting that K spends in the fit. The limit pass costs
nothing that the profile resolves. Sections A, B, D, E, the predictor, the fluxes and the
limiter differ by at most 0.15 s.

Counts (MEASURED, POSDIAG lines, sums over the ranks, per time step):

| case | row | interface cells | first positionings | cuts per first positioning | Newton / cubic / bisection steps per first positioning | cuts per second positioning | Newton / cubic / bisection steps per second positioning | cuts per interface cell, section B included |
|---|---|---|---|---|---|---|---|---|
| D_N64 | K | 4493 | 0 | - | - | 3.237 | 1.011 / 1.141 / 0.084 | 4.237 |
| D_N64 | KCXL | 4424 | 4286 | 2.982 | 1.000 / 0.968 / 0.014 | 3.227 | 1.012 / 1.133 / 0.082 | 7.117 |
| D_N64 | RS | 4424 | 4286 | 1.982 | 1.000 / 0.968 / 0.014 | 3.227 | 1.012 / 1.133 / 0.082 | 6.148 |
| M3_S3_poly_N64 | K | 2895 | 0 | - | - | 3.275 | 1.041 / 1.197 / 0.036 | 4.275 |
| M3_S3_poly_N64 | KCXL | 2894 | 2805 | 3.091 | 1.002 / 1.082 / 0.007 | 3.276 | 1.042 / 1.197 / 0.036 | 7.271 |
| M3_S3_poly_N64 | RS | 2894 | 2805 | 2.091 | 1.002 / 1.082 / 0.007 | 3.276 | 1.042 / 1.197 / 0.036 | 6.302 |
| M2_S3_pert_N64 | K | 3245 | 0 | - | - | 9.053 | 1.111 / 6.238 / 0.669 | 10.053 |
| M2_S3_pert_N64 | KCXL | 3244 | 2973 | 8.526 | 1.023 / 6.127 / 0.360 | 9.046 | 1.112 / 6.233 / 0.667 | 17.861 |

### Redundant work and the attainable saving

- R1 (the repeated first cut) is redundant and removed by `ringLinearExplicitCCSReuseCut`
  (class a). It takes 0.44 s of the 1.54 s of the loop of the first positioning on the busiest
  rank of D_N64 (R), 0.63 s of 2.54 s on M3_S3_poly_N64 (RS) and 0.34 s of 3.34 s on
  M2_S3_pert_N64 (RS).
- R2 (the two exchanges) is redundant and removed by `ringLinearExplicitCCSNoSync` (class a).
  Its own cost is at most 0.24 s on the busiest rank, the rest of the section is waiting.
- R4 (the limit pass) is not measurable.
- What remains of KCXL - K is the method's own work: two cuts per cell on the hexahedral and
  the polyhedral mesh and 7.5 cuts on the perturbed mesh, 1.10 s (3.7 % of the KCXL loop),
  1.91 s (7.3 %) and 3.00 s (13.9 %) on the busiest rank. No class (a) variant removes it.

### Verdict by the decision rule

P0 and P1 hold on all four gate cases and the falsifier of P6 did not fire. The keys
`ringLinearExplicitCCSReuseCut` and `ringLinearExplicitCCSNoSync` are candidates for the row
KCXL as cost keys (Tomislav's decision). They save 0.8 % (D_N64), 2.6 % (M3_S3_poly_N64) and
3.1 % (M2_S3_pert_N64) of the ExecutionTime of KCXL. KCXL with both keys stays 7.3 %, 8.8 % and
21.3 % above K (RS / K 1.0734, 1.0881, 1.2127).

A finding outside the question (MEASURED): a CCS positioning takes 8.5 to 9.1 cuts on the
perturbed mesh and 3.0 to 3.3 on the two other meshes. The two positionings are 7.16 s of the
21.57 s of the KCXL loop on rank 7 of M2_S3_pert_N64 (33.2 %) and 3.85 s of 17.03 s for K
(22.6 %). This is the subject of the addendum.

## Addendum W (class b): fewer cuts per positioning on non-planar faces

Written 2026-12-13 after the results above and before the first job with the library that
carries the key. Class (b) by the brief: information for Tomislav.

### Mechanism (DERIVED from the cut code of OpenFOAM v2606, HYPOTHESIS for the convergence)

`cutFace::calcSubFaceCentreAndArea` builds the sub-face of a cut face as a fan about the average
of its own points, and `cutCell::calcCellData` sums pyramids over these fans. On a non-planar
face the fan of the sub-face is not a part of the fan of the face, so the derivative of the cut
volume V(p) is not -|A_cut(p)|. CCS takes -|A_cut| as the slope in Newton's step and in the
cubic Hermite interpolant. HYPOTHESIS: with a slope that is wrong by a fixed relative amount the
iteration converges linearly. The counts agree with it: 6.1 to 6.2 cubic steps and 0.36 to 0.67
bisection steps per positioning on M2_S3_pert_N64 against 1.0 to 1.2 and 0.01 to 0.08 on D_N64,
which is 12 digits in about 7.2 steps, a factor of about 0.02 per step.

### Variant

Key `positioningSlopeFree none | warped | all` (default none). After one cubic step that did not
end the iteration, the next iterate is the root of the inverse quadratic interpolant p(r)
through the last three points (R. P. Brent, An algorithm with guaranteed convergence for finding
a zero of a function, The Computer Journal 14 (1971) 422-425, doi:10.1093/comjnl/14.4.422),
taken where it lies inside the bracket and the last step reduced |r|. No slope enters. The
bracket, the bisection safeguard, the tolerance and the floor exit are unchanged. `warped`: only
in cells with a non-planar face, that is a face with a point farther than 1e-10 sqrt(|S_f|) from
the plane through the face centre along S_f. This is the one number of the variant. It is mine,
chosen far above round-off and far below any warp of a mesh. `all`: every cell. V(p) and the
tolerance 1e-14 V_k are unchanged, so the planes agree with the planes of the current iteration
to the tolerance and differ in the last bits.

Rows: KW = K + `positioningSlopeFree warped`, KCXLW = KCXL + it, RSW = RS + it.

### Predictions

- PW0. Without the key the new library reproduces the main library's K and KCXL on the four
  gate cases in all read-outs of P0. Falsifier: any difference.
- PW1. `warped` flags no cell on D_N32, M1_2D_N64 and D_N64 (blockMesh hexahedra), and KW,
  KCXLW and RSW reproduce K, KCXL and KCXL there in all read-outs. Falsifier: a flagged cell or
  any difference. On M3_S3_poly_N64 I do not know whether the faces are planar. HYPOTHESIS: its
  3.1 to 3.3 cuts per positioning say that a warp, if there is one, does not slow the cubic. If
  cells are flagged there, the cuts per positioning change by less than 0.1 and E_shape by less
  than 1e-6 relative.
- PW2. On M2_S3_pert_N64 at least 99 % of the cells are flagged, and the cuts per positioning
  fall from 8.53 (first) and 9.05 (second) to 4.8 to 6.2. Falsifier: above 7.0.
- PW3. ExecutionTime on M2_S3_pert_N64, 8 ranks, medians of three interleaved repeats: KW / K
  0.88 to 0.95, KCXLW / KCXL 0.83 to 0.92, RSW / KCXL 0.80 to 0.90. Falsifier for "W saves time
  on the perturbed mesh": a median ratio KCXLW / KCXL at or above 0.97, or KCXLW not below KCXL
  in every repeat.
- PW4. Results on M2_S3_pert_N64 against the same row without the key: E_shape differs by less
  than 1e-5 relative, E_mass and E_bound stay within a factor 1.5. Falsifier: E_shape differs by
  more than 1e-3 relative, or E_mass or E_bound grows by more than a factor 2. The same read-out
  on M2_D_pert_N64 (single runs, references K and KCXL of the same library and job).
- PW5 (information). `all` on D_N64, where V(p) is an exact cubic between two vertex levels:
  the cuts per positioning change by less than 0.1.

### Rule (mine)

W stays information. I name it to Tomislav as a candidate for meshes with non-planar faces only
if PW0 and PW1 hold and the falsifiers of PW3 and PW4 do not fire. A decision needs the
perturbed cases of the matrix at both Courant numbers, which this round does not run.

### Runs

Job kc_wG: K, KCXL, KW, KCXLW, RSW on D_N32 (1 rank), M1_2D_N64, D_N64 and M3_S3_poly_N64
(8 ranks), KCXLW with `ringLinearPosDiag` on M3_S3_poly_N64, KCXL with `positioningSlopeFree
all` and `ringLinearPosDiag` on D_N64. Job kc_wT: M2_S3_pert_N64, rows K, KW, KCXL, KCXLW, RSW
interleaved in three repeats with profiling, KW, KCXLW and RSW with `ringLinearPosDiag`, then
M2_D_pert_N64 in single runs K, KW, KCXL, KCXLW.
