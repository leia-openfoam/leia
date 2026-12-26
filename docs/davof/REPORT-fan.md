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

## Verdicts (2026-12-27)

Tables: `REPORT-fan-tables.md` (commit 31169c78), generated by
`round-fan-scripts/rf_tab.py`. All numbers below are read from that file. The judgement is
mine.

### How the round ran, and what deviated from the plan

- The executor stopped at its usage limit after it had submitted the 23 jobs. I read the state
  of the clone, the ledger and the logs, finished the table script and judged the tables.
- Job B6 (4 ranks, 12 runs) reached the 30 minute limit after 4 runs on a node where single
  runs took 20 to 80 times their execution time. Its 8 missing runs ran as B6b and B6c.
- Part T, first attempt (T1 to T4): the ratio of at least one pair of rows spread by more than
  10 % of its median over the three repeats in every job (3.6 to 39 %). By the pre-registered
  rule these ratios are not measured and the jobs were repeated once (T1b to T4b).
- My statement of 2026-12-26 that these nodes carried a load above their core count is not
  supported: Slurm counts 384 CPUs with one thread per core on them and the load was 243 to
  306. Whether the hardware has 384 cores or 192 cores with two threads I did not read. The
  repeat rests on the spread criterion alone.
- Deviation: B6b, B6c and T1b to T4b were placed with `sbatch -w` on nodes that were idle at
  submission (shared, not exclusive). These nodes have another processor (Intel Xeon Platinum
  8470Q, the first attempt ran on AMD EPYC 9965). Whether `-w` is routine is not decided by
  Tomislav. Six resubmitted jobs were cancelled by their ids while pending, five because my
  node filter had taken drained nodes for idle ones and one because its node was stuck. None
  of them had started.
- The table script gained four read-outs that the pre-registration needs: the ratio of each
  timing repeat with its spread, the clock time, the plane ratio Fc / Kc per rank count, and
  gate G3 for both timing attempts.

### Gates

- G0 held, 12 of 12. G1 held, 7 of 7. G2 held, 12 of 12. G3 held for both timing attempts, 12
  of 12 comparisons. G3 of the repeat also shows that the two processor types give the same
  result in every digit. All 206 dictionary checks passed, no run was skipped, every run
  ended with return code 0.

### Part A (stored setup)

- PA1. Held on the 13 resolved planar cases: F / KCXL between 1.0000 and 1.0001. Held on
  deformation 3D N 64 at Co 0.5 (0.99793). FALSIFIED on deformation 3D N 64 at Co 0.2:
  0.95827 on 8 ranks, with 3.0 % fewer planes at the end. The pre-registered consequence
  applies: the difference is located before the fan cut is proposed for planar meshes
  (follow-up `REPORT-fan-band.md`).
- PA2. Held on five of the six banded cases. FALSIFIED as posed on deformation 3D N 32 at
  Co 0.5: the band of F (6.648e-3 to 6.662e-3, spread 0.20 %) lies 0.33 % above the band of
  KCXL (6.566e-3 to 6.627e-3, spread 0.92 %). The band maximum of F is below plicRDF in all
  six (0.318 to 0.858). On shear 2D T = 8 N 128 at Co 0.5 the spread of F is 1.9 % where
  KCXL's is 6.8 %. D2_T8_N256 (information): F / KCXL 1.0000 on 1 and on 4 ranks.
- PA3. Held: F is below plicRDF in all 28 cases, ratio 0.318 to 0.958.
- PA4. Held on the six perturbed cases: F / KCXL 0.9817 to 1.0053, no positioning of F ends
  at `positioningMaxIter` (KCXL: 2.4 to 2.9 % of them), largest residual 1.2e-14 V_k, 3.24 to
  3.56 cuts per positioning (KCXL 8.46 to 8.80).
- PA5. Mass error and bounds: held (equal to the printed digits wherever they are above
  round-off). Plane count at the end: equal in 18 of the 23 planar rows, within 1 % in three,
  FALSIFIED in two (deformation 3D N 32 at Co 0.5: 1.9 % fewer, N 64 at Co 0.2: 3.0 % fewer).
  The statement on `positioningMaxIter` is FALSIFIED for KCXL on the polyhedral meshes: 619
  of 392628 positionings at N 32 (residual up to 9.7e-5 V_k), 9 and 28 at N 64. F has none
  on any mesh. The cells of the polyhedral mesh are therefore not exactly planar-faced for
  OpenFOAM's cut, although the corrected flux integration finds no triangle-path face there
  (PB7).

### Part B (new setup: corrected flux integration, phi from a vector potential)

- PB1. Held: E_mass at most 1.4e-12 for every row and rank count (shear 1e-13 to 1.4e-12,
  deformation at most 4.7e-15).
- PB2. Shear N 64, Kc: held (8.9e-16 on the four rank counts). Deformation: FALSIFIED by one
  run: Kc on N 64 at 4 ranks has one cell-step above 1 by 1.3e-7. The other 23 deformation
  runs at Co 0.5 are at 4.4e-16 to 6.7e-16, the three at Co 0.2 at most 8.9e-16. Information on the shear at N 64: Pc 1.3e-6, 3.0e-6, 1.4e-5,
  9.5e-5 on 1, 2, 4, 8 ranks (34, 235, 666, 3 cell-steps above 1). Fc 5.08e-7 from one
  cell-step, the same on the four rank counts.
- PB3. Held: max over ranks of the DAVOF row / min over ranks of Pc is 0.654, 0.863, 0.673,
  0.728 for Kc and 0.653, 0.853, 0.672, 0.708 for Fc (shear N 32, deformation N 32, shear
  N 64, deformation N 64). The deformation at N 32 lies at the upper end of the expected
  range.
- PB4. Held: the bands overlap on the two deformation cases, and on the two shear cases the
  band of Fc lies 0.12 % and 0.16 % below the band of Kc.
- PB5. Held: spread of Fc 1.1e-5, 0.51 %, 1.4e-6, 4.5 % against Kc's 2.3e-4, 2.0 %, 6.4e-4,
  3.6 % and Pc's 9.6e-4, 0.71 %, 4.2e-3, 3.8 %. On the shear the fan row is the least rank
  dependent of the three rows by two orders of magnitude. On the deformation at N 64 all
  three rows spread by 3.6 to 4.5 %.
- PB6. Bounds: held (min alpha at least -3.5e-6, max alpha - 1 at most 5.1e-7). Cost of the
  fan cut as pre-registered: on the shear its bounds are not at round-off where Kc's are
  (N 32: min alpha -1.3e-6 against -9.7e-14, N 64: max alpha - 1 5.1e-7 against 8.9e-16). At
  N 64 Kc's undershoot (-1.1e-5) is larger than Fc's. Planes at the end, Fc against Kc: 7.0 to
  8.2 % fewer on the shear at N 32, 7.3 to 7.5 % at N 64, 6.4 to 8.7 % fewer on the
  deformation at N 64. The predicted 4 to 9 % is FALSIFIED on the deformation at N 32 (-2.3
  to +3.3 %) and on the two Co 0.2 cases (-3.3 %, +1.1 %). Against Pc the fan row holds 10 %
  fewer planes on the shear at N 64 and 16 to 20 % fewer on the deformation at N 64.
- PB7. Held: no triangle-path face on the polyhedral meshes, four of four runs equal the
  stored ones.

### Part C (twelve bounding passes, perturbed shear N 64)

- PC1. Held: plicRDF's max alpha - 1 is 6.7e-16 to 1.1e-15 on the four rank counts with the
  solenoidal phi and 6.7e-16 with the point-wise phi. The hypothesis of the code task holds
  for this case: six passes leave an overfilled cell above 1, twelve do not.
- PC2. Held: Kc12 8.9e-16, Fc12 1.4e-14, min alpha at least -9.2e-14 for the three rows,
  E_shape 0.9964 to 1.0009 of the six-pass run for plicRDF, 0.9995 to 1.0005 for Kc and
  1.0000 for Fc. Twelve passes also remove the undershoots of 1e-5 that the six-pass runs
  show.

### Part T (8 ranks, rows interleaved three times, repeat on nodes idle at submission)

Spread of every ratio over the three repeats at most 0.7 % (2.3 % for the ratios with
plicRDF on the polyhedral case).

| Case | F / K | F / plicRDF | K / plicRDF |
|---|---|---|---|
| Shear 3D perturbed N 64, new setup | 0.654 | 0.279 | 0.428 |
| Deformation 3D perturbed N 64, new setup | 0.597 | 0.235 | 0.393 |
| Shear 3D hexahedral N 64, Co 0.5 | 0.937 | 0.507 | 0.541 |
| Shear 3D polyhedral N 64 | 0.961 | 0.647 | 0.673 |

- PT1. Fc / Kc held (0.654), Kc / Pc held (0.428). Fc / Pc is 0.279, below the interval of
  0.28 to 0.40: outside as posed, on the side of the goal.
- PT2. Held (0.597).
- PT3. The falsifier did not fire. The hexahedral ratio (0.937) is below the interval of 0.95
  to 1.03, the polyhedral one (0.961) inside. The fan row is 6 % and 4 % faster than KCXL on
  planar meshes, which I had not predicted.
- The first attempt on the loaded nodes gave medians of 0.85, 0.80, 0.99, 0.99 for F / K. It
  is not a measurement by the pre-registered rule. It differs from the repeat in the load and
  in the processor type, and the two were not separated.

### How the predictions could have passed for the wrong reason, checked

- Fewer planes with an equal or lower E_shape: the mass error of the fan row is at round-off
  in the new setup, and its largest end normal error on the perturbed shear is 0.70 to 0.82
  where Kc has 1.73 to 1.93 and Pc 0.84 to 2.00. A value near 2 is a cell with a reversed
  normal, which the investigation `flipnormal` identified as mist cells. The reading that the
  missing planes are mist cells is consistent with this and is not tested cell by cell.
- The overlap of bands (PB4) was not trivial on the shear: the bands are 1e-5 to 6e-4 wide
  and lie 0.12 to 0.16 % apart.

### Verdict on the variant, by the pre-registered rule

G0 to G3 hold, PA3 holds, PB3 to PB6 hold in their E_shape, spread and bound parts, PT3 did
not fire. PA1 failed on one case and PA2 on one, both on the deformation flow. By the rule
round F alone does not carry the recommendation of `cellCut fan` for every mesh type. The
perturbed-mesh part stands on its own: with the fan cut every positioning converges, E_shape
equals KCXL's within the rank bands, the rank spread on the shear falls by two orders of
magnitude and the time is 0.60 to 0.65 of KCXL's and 0.24 to 0.28 of plicRDF's. The planar
part waits for the follow-up on the deformation at N 64.

Open after this round:

1. The one cell-step of the fan row above 1 by 5.08e-7 on the perturbed shear at N 64, the
   same on four rank counts and gone with twelve passes. Not located.
2. KCXL's one cell-step above 1 by 1.3e-7 on the perturbed deformation at N 64 on 4 ranks.
3. Whether the planes that the fan row does not hold are mist cells (read-out per cell).
4. KCXL's positionings that end at `positioningMaxIter` on polyhedral meshes.
5. The time ratios on the processor type of the first attempt, on an idle node.
6. 3D N 128, the dam break and the jet with the fan cut (not in this round).
