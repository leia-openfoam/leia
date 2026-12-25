# Round F: the fan cell cut on the matrix, and the perturbed cases with the corrected flux integration and a solenoidal phi

Pre-registration, 2026-12-25, branch `davof-iso-locate`, head 5328124e. Written before any job
of the round is submitted.

Tomislav's decisions of 2026-12-25 that this round carries out: "(2) leia carries a corrected
flux integration until upstream is fixed. (3) The paper's perturbed-mesh cases take phi from a
vector potential. (4) `cellCut fan` is merged to the main branch and run on the matrix with a
rank band." The thresholds, the choice of cases for the rank bands and the decision rule below
are mine.

## What is tested and why

1. `cellCut fan` (investigation `warpedcut`, branch `davof-inv-warpedcut`): the plane is
   positioned in the polyhedron whose faces are the fans of triangles (x_f, p_i, p_{i+1}), the
   polyhedron that has OpenFOAM's V_k. Its cut volume is continuous and monotone in the plane
   position. OpenFOAM's cut of a cell with non-planar faces jumps at the vertex levels, and 2.5
   to 3.5 % of the CCS positionings on perturbed meshes end at `positioningMaxIter` with a
   residual up to 3.8 % of V_k. The investigation measured the fan row on six perturbed cases at
   one rank count each and on four planar gates. Not measured: the planar part of the matrix,
   the rank dependence, the bounds with the corrected flux integration, the time on more than
   one case per mesh type.
2. The perturbed cases in the setup the paper will use: `isoFluxIntegration corrected` and phi
   from a vector potential (`davofInitShearFlow3D -solenoidal`,
   `davofInitDeformationFlow3D -solenoidal`). Every row of a comparison has the same
   initialisation. The stored perturbed numbers of plicRDF and KCXL (point-wise phi, OpenFOAM's
   flux integration) carry a mass error of about 1e-6 and overshoots of about 1e-2 that are not
   properties of a reconstruction.
3. Open from the code task: on the perturbed shear at N 64 plicRDF with `corrected` overshoots
   by 9e-14 to 2.8e-3 depending on the rank count (point-wise phi) and by 1.3e-6 to 9.5e-5 with
   the solenoidal phi. Hypothesis (untested): six bounding passes leave an overfilled cell
   above 1.

## Binaries and scripts

Main clone `$W/leia`, 5328124e, built by job 59778269: libleiaDavof.so cd2f24f9,
davofAdvectorFoam ff0180aa, davofInitShearFlow3D b8477c3b, davofInitDeformationFlow3D 69e0bc49,
davofInitFields 813e1475. Every job stops if one of them differs. Run script
`roundF/rf.sbatch`, run list `roundF/queue.txt` written by `roundF/rf_specs.py` (23 jobs, 169
runs, copies in `docs/davof/round-fan-scripts/`). Jobs of at most 30 minutes and 8 cores on
shared nodes, no top rung. A run copies a stored run directory and inserts keys into
`solvers."alpha.water.*"` of `system/fvSolution`. The job prints the diff of the dictionary
against its source and skips the run if the number of changed lines is not the expected one.

## Rows

| Row | Source directory | Keys added |
|---|---|---|
| K0, P0 (Stage 0) | stored KCXL run (round KCXL), stored plicRDF run with six passes | none |
| F | stored KCXL run | `cellCut fan` |
| Pc, Kc, Fc (new setup) | stored plicRDF, KCXL, KCXL | `isoFluxIntegration corrected` (Fc also `cellCut fan`), phi from the vector potential, `advectDiag true` (print key) |
| Pc12, Kc12, Fc12 | as Pc, Kc, Fc | `nAlphaBounds 12` instead of 6 |
| Pc12std | stored plicRDF | `isoFluxIntegration corrected`, `nAlphaBounds 12`, point-wise phi |
| timing rows | as K, F, P or Kc, Fc, Pc | no print key |

References without a new run: the stored KCXL and plicRDF runs of the 28 lower-rung cases with
their bands (round KCXL, `REPORT-kcxl-tables.md`), and the runs of the investigation and of the
code task in `$W/inv-warpedcut`.

## Stage 0: the new build

Keys off, 12 runs (KCXL on S3_N32 Co 0.5, M2_S3_pert_N32, M3_S3_poly_N32, D_N32, M1_2D_N64 on
1 rank, S3_N64 Co 0.5 and M2_S3_pert_N64 on 8 ranks, D2_T2_N64 on 4 ranks. plicRDF on S3_N32
Co 0.5, M2_S3_pert_N32, D_N32 on 1 rank and M2_S3_pert_N64 on 8 ranks).

- G0. E_shape, E_mass, E_bound and every bounding line of the log equal the stored run in every
  digit, 12 of 12. A difference stops the round. No scored job is submitted before G0 is read.

Gates read from scored runs:

- G1. The fan runs of Part A that the investigation ran with the same rank count (seven runs)
  equal the investigation's in every digit. The investigation's runs carried two print keys
  more, so a difference would also show that a print key is not inert.
- G2. The new-setup runs of Part B that the code task ran with the same rank count (twelve
  runs) equal its runs in every digit.
- G3. The timing runs Kc, Fc, Pc of M2_S3_pert_N64 and M2_D_pert_N64 (no print key) equal the
  Part B runs on 8 ranks (with `advectDiag`) in every digit.

A failed G1, G2 or G3 is reported and located before the affected numbers are used.

## Part A: `cellCut fan` on the 28 lower-rung cases, stored setup

F at the stored rank count of every case (D2_T8_N256 on 1 and on 4 ranks). Bands over 1, 2, 4,
8 ranks on the six cases where liquid is one to two cells thick (M1_2D_N64, M1_2D_N128, D_N32
at Co 0.5 and 0.2), next to KCXL's stored bands.

- PA1. Planar-faced meshes, resolved cases (S1, S3, D2_T2, D2_T4, the polyhedral cases, 13
  cases): E_shape of F within 0.99 to 1.01 of KCXL's. On planar faces the fan polyhedron is the
  cell and the two cuts differ by round-off. Deformation 3D at N 64 (two cases): within 0.98 to
  1.02, because that flow amplifies round-off to 0.5 to 0.9 % of E_shape. Falsifier: a ratio
  outside the interval. Then the fan cut is not a round-off change on planar faces and the
  difference is located before the fan cut is proposed for planar meshes.
- PA2. The six banded cases: the band of F overlaps the band of KCXL, and the band maximum of F
  is below plicRDF's E_shape in each. D2_T8_N256: information only (its E_shape hangs on one
  pinch-off event).
- PA3. F is below plicRDF's stored E_shape in all 28 cases (band maxima in the banded ones).
  Falsifier: one case above.
- PA4. Perturbed cases (six, stored setup): E_shape F / KCXL within 0.98 to 1.01 (investigation:
  0.982 to 1.005), no positioning ends at `positioningMaxIter`, residual at most 1e-13 V_k, 3.0
  to 3.7 cuts per positioning (KCXL 8.5 to 9.1).
- PA5. On planar-faced meshes mass error, min alpha, max alpha - 1 and the plane count at the
  end equal KCXL's to the printed precision of the bounds (relative difference of the plane
  count at most 1 %). On planar faces no positioning of KCXL or F ends at `positioningMaxIter`.

## Part B: the perturbed cases in the new setup

Rows Pc, Kc, Fc. Bands over 1, 2, 4, 8 ranks at Co 0.5 on M2_S3_pert_N32, M2_D_pert_N32,
M2_S3_pert_N64, M2_D_pert_N64. The two Co 0.2 twins at N 64 on 8 ranks. Polyhedral check: Pc
and Kc with the point-wise phi on M3_S3_poly_N32 (1 rank) and M3_S3_poly_N64 (8 ranks) against
the stored runs.

- PB1. E_mass at most 1e-11 for every row and rank count (code task: 1e-12 on the shear, 1e-16
  on the deformation). Falsifier: above 1e-10.
- PB2. Deformation, N 32 and N 64: max alpha - 1 at most 1e-12 for the three rows on every
  rank count (code task: 4e-16 to 7e-16 at the stored rank counts). Shear N 64: Kc at most
  1e-12 on every rank count (8.9e-16 on 1 and 8). Pc and Fc on the shear are information: Pc
  1.3e-6 to 9.5e-5 on 1, 4, 8 ranks and Fc 5.1e-7 on 8 are the open point that Part C tests.
- PB3. E_shape: Kc and Fc below Pc on every case, in the sense max over ranks of the DAVOF row
  below min over ranks of Pc. Expected ratio to Pc 0.64 to 0.85. Falsifier: one case where the
  bands touch or cross.
- PB4. E_shape Fc / Kc within 0.98 to 1.01, band against band (the bands overlap or their
  nearest ends differ by at most 2 %).
- PB5. Rank dependence of Fc, the unknown of the fan cut: spread (max - min) / min of E_shape
  over the four rank counts at most the larger of 1 % and twice Kc's spread on the same case.
  plicRDF's spread on the perturbed shear was 0.23 %. Falsifier: a larger spread. Then the fan
  cut amplifies round-off more than OpenFOAM's cut and it is not recommended before the cause
  is known.
- PB6. Bounds of Fc: min alpha above -1e-5 and max alpha - 1 below 1e-5 on every case and rank
  count. Where Kc's bounds are tighter by more than a factor 10 this is reported as a cost of
  the fan cut. Planes at the end: Fc 4 to 9 % below Kc (investigation). The plane count of Fc
  is also compared with Pc's.
- PB7. Polyhedral meshes: the corrected flux integration finds no triangle-path face
  (`FLUXINT triangleFaces 0`) and the runs equal the stored ones in every digit. If the count is
  above zero, the polyhedral cases belong to the new setup as well and are rerun for all rows.

## Part C: twelve bounding passes on the perturbed shear, N 64

Pc12, Kc12, Fc12 with the solenoidal phi and Pc12std with the point-wise phi, each on 1, 2, 4,
8 ranks.

- PC1. With twelve passes max alpha - 1 of plicRDF is at most 1e-8 on every rank count, with
  both phi (round B12 on planar meshes: largest exception 3.9e-9). Falsifier: above 1e-6 on
  any rank count. Then the number of passes is not the cause. The next step is the `ADVDIAG`
  read-out of the step and cell where the overshoot arises (the lines are printed in these
  runs), no further variant.
- PC2. Kc12 and Fc12: max alpha - 1 at most 1e-8, min alpha above -1e-8, E_shape within 0.99
  to 1.01 of Kc and Fc on the same rank count.

## Part T: time

One job per case, 8 ranks, the rows K, F, P interleaved three times, medians of the execution
time with min and max, node and load printed. M2_S3_pert_N64 and M2_D_pert_N64 in the new
setup, S3_N64 Co 0.5 and M3_S3_poly_N64 in the stored setup.

- PT1. M2_S3_pert_N64: Fc / Kc 0.65 to 0.80 (investigation, old setup, one job on a loaded
  node: 0.708), Fc / Pc 0.28 to 0.40 (0.328), Kc / Pc 0.40 to 0.55 (0.463).
- PT2. M2_D_pert_N64: Fc / Kc below 0.85 (not measured before).
- PT3. Planar meshes: F / K within 0.95 to 1.03 on the hexahedral and on the polyhedral case
  (investigation: 0.967 on deformation 3D N 64). Falsifier: F slower than K by more than 3 %
  on a planar mesh. Then the fan cut costs on planar meshes what it saves on warped ones, and
  that is reported with the recommendation.

A ratio whose three repeats spread by more than 10 % of the median, or a job on a node with a
load above its core count, is reported as not measured and repeated once.

## How a prediction could pass for the wrong reason

- A lower or equal E_shape of the fan row with 4 to 9 % fewer planes can be a lost part of the
  interface. E_shape is read next to the plane count at the first and the last step, the
  bounds, the mass error and the end normal error.
- The rank bands of two rows overlap trivially when they are wide. The tables give the spread
  of each row, and PB5 is judged on the spread, not on the overlap.
- Bounds at round-off in one run per rank count do not show that a rank-dependent event is
  absent. Four rank counts are four realizations, no more.
- Equal E_shape of F and K on planar meshes does not show equal cost. The time is PT3.
- Shared nodes: a time ratio is used only from one job and with its spread.
- The deformation flow amplifies round-off. A difference below 1 % between rows there is not a
  result of one run.

## Decision rule (mine)

If G0 to G3 hold, PA1 to PA3, PB3 to PB6 hold and PT3 does not fire, I recommend to Tomislav
the row KCXL with `cellCut fan` for every mesh type, and the new setup as the reference of the
perturbed cases. Otherwise the tables are information and the failed prediction names the next
step. Whether `nAlphaBounds 12` becomes the setting of both rows stays his open decision of
round B12. Part C adds the perturbed case to its evidence. Nothing becomes a default without
him.

## Not in this round

3D N 128, the dam break and the jet with the fan cut. The end normal error with a mist-cell
filter (his decision on the read-out is open). An exclusive-node timing.
