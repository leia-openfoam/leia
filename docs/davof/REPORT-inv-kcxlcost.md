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
