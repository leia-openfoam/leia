# inv-thinliquid: the 3D dam break before the impact, which state is closer to the finer one and what makes the thin liquid (pre-registration)

Date 2026-12-25 (drafted 2026-12-15, a usage limit stopped the agent before the commit and
before any job). Branch `davof-inv-thinliquid` from `davof-iso-locate` d23536e4. Agent
investigation of open point 12 (d) of method-state. Folder `$W/inv-thinliquid/`
(W = /work/scratch/tm83tomy/davof/agents/iterlin). Binaries: a copy of the main clone's
`platforms/` (libleiaDavof.so dbf0bdea, davofInterIsoFoam 58b14668), no code change.
Written and pushed before the first scored job. Scripts in `docs/davof/inv-thinliquid/`
(`tl.sbatch`, `tl_post.py`, `tlFO`, and verbatim copies of `tpFO` and `tpFO2` of the
investigation `twophase`, branch `davof-inv-twophase` 8ab16f8a).

## What is known (MEASURED by `twophase`, not repeated here)

3D dam break, 145 152 cells, 8 ranks, `maxCo 0.5`, `maxAlphaCo 0.5`, `nAlphaBounds 3`,
`clip true`, `snapTol 1e-12`, `isoFaceTol 1e-6`, `surfCellTol 1e-6`, every row on the solver
`davofInterIsoFoam`. In 0.2 to 0.32 s, before the impact at the right wall, the row KCXL holds
the liquid volume of the tongue (0.2 %) and the reach in x (0.3 mm) of plicRDF, 1.73 times
(one ring) and 5.4 times (two rings) its liquid volume in thin liquid, a tongue top 7 to 8 mm
lower, 16 % more kinetic energy in the cells without liquid and 8 % more iterations of the
final pressure corrector. `sigma 0` changes none of it.

## Set-up facts read from the case files and the source (DERIVED)

- Mesh: five blocks, (46 16 16), (38 16 16), (46 84 16), (8 84 16), (38 84 16), `simpleGrading
  1`. Spacing 6.35 mm in x left of the obstacle, 3.0 mm over it and 7.05 mm right of it, 3.0 mm
  in y below the obstacle's top (0.048 m) and 6.38 mm above, 6.39 mm in z. The mesh "h/2"
  doubles the three counts of every block (1 161 216 cells). Every cell of h is the union of
  eight cells of h/2 with equal volumes, so the restriction R by volume averaging is the
  arithmetic mean over the eight children and is exact for the liquid volume.
- The initial column (`boxToCell (0 0 -1) (0.1461 0.292 1)`) ends on faces of both meshes
  (x = 0.146 m, y = 0.290476 m). The initial alpha of h/2 restricts exactly to that of h.
- The z side walls are the patch `defaultFaces` (wall, `noSlip`). The other walls are
  `fixedValue (0 0 0)`.
- Keys, names and defaults from `src/davof/normalModels/ringLinearNormal.C` lines 58 to 75
  and `reconstruction/davof.C` lines 412 to 444: `ringLinearKernelWidth` (0),
  `ringLinearGradAlpha` (false), `ringLinearExplicitCentroids` (false),
  `ringLinearExplicitCCS` (false), `ringLinearConvex` (false), `ringLinearLimit` (false),
  `surfCellTol` (1e-8, the dam-break files set 1e-6 in both rows), `isoFaceTol` (1e-8, files
  1e-6). `nAlphaBounds` is isoAdvection's (files 3).
- `ringLinearExplicitCentroids false` also switches the explicit CCS positioning off, because
  `ringLinearExplicitCCS` is read only inside the branch of the explicit centroids
  (`ringLinearNormal.C` lines 622 to 659). That row is "positioned centroids with the limit".

## Read-outs

Per step, from the function objects (read only): lines `TPH` and `TPW` of `twophase`
(definitions unchanged: thin liquid = cells with 0.01 <= alpha <= 0.99 and no alpha > 0.99
within one or two face rings, count and liquid volume `vThin1`, `vThin2`. Tongue region
x > 0.33 m and y > 0.06 m. `yTip`, `xTip` the largest y in the tongue region and the largest
x of the cells with alpha > 0.5. `KEg0` the kinetic energy at the gas density of the cells
with alpha <= 1e-6) and a line `TLA` (liquid volume, `asymZ` as in `tpFO`, extremes of alpha).
On h the three function objects run, on h/2 `TPW` and `TLA` (the flood fill of `TPH` is not
needed there). From the log: steps, p_rgh iterations per corrector.

From the written fields at t = 0.1, 0.2, 0.24, 0.28, 0.3 (`tl_post.py`, then the table
script): alpha on the cells of h, for an h/2 run the restricted field R alpha. On these
fields the same definitions as `TPW` are evaluated with the connectivity of h, so that "thin"
means the same on both meshes. The kinetic energy of the gas is restricted as an energy (sum
over the children), a cell of h counts as without liquid if R alpha <= 1e-6. Check of the
script: its values on a field of h equal the `TPW` line of the same step.

L1(a, b) = sum over the cells of h of |a_k - b_k| V_k (m^3), also over the tongue region and
over the rest separately.

## Rows (all from t = 0, 8 ranks, shared nodes, no timing claim)

Windows with a restart from the stored state at 0.1, 0.2 and 0.26 s, end 0.3 s, for every
row on both meshes (a window fits one job on h/2). The stored protocol restarts at 0.26 s
only. Two control rows keep it.

| Row | Base | One variable | Mesh |
|---|---|---|---|
| F_P, F_X | plicRDF (DP), KCXL (DKCXL) | none | h/2 |
| F_X2 | KCXL | none, another node | h/2 |
| C_P, C_X | plicRDF, KCXL | none | h |
| C_P2, C_X2 | plicRDF, KCXL | none, a second job | h |
| C_Pw26, C_Xw26 | plicRDF, KCXL | windows "0.26 0.3" (stored protocol) | h |
| C_K | K | no `ringLinearExplicitCCS`, `ringLinearConvex`, `ringLinearLimit` | h |
| C_KCX | KCX | no `ringLinearLimit` (clipping of the weights) | h |
| C_Xga | KCXL | `ringLinearGradAlpha false` | h |
| C_Xw10 | KCXL | `ringLinearKernelWidth 1.0` | h |
| C_Xpc | KCXL | `ringLinearExplicitCentroids false` | h |
| C_Xb6, C_Xb12 | KCXL | `nAlphaBounds 6`, `12` | h |
| C_Xs8 | KCXL | `surfCellTol 1e-8` | h |
| C_Pb6, C_Pb12, C_Ps8 | plicRDF | `nAlphaBounds 6`, `12`, `surfCellTol 1e-8` | h |
| C_Pslip, C_Xslip | plicRDF, KCXL | U on the z side walls `slip` instead of `noSlip` | h |

The job prints for every row the difference of its files to the stored row and to its base
row.

Field output (file quota, rule of 2026-12-25): `writeInterval 0.02` stays, because
`adjustDeltaT` snaps the time step to the write times and the stored rows used it. After every
window the job removes all time folders but the restart states and the compared times. When a
row is finished its fields are stored on the cells of h in one file `npz/<row>.npz`
(`tl_post.py`) and the job removes the row's processor folders, reconstructed fields and, on
h/2, the mesh. Logs stay. The processor folders of the `twophase` runs no longer exist, so no
field of an old run is read. Their logs exist and serve R0.

## Predictions

Reproduction and determinism:

- **R0**: C_Xw26 has 392 steps and C_Pw26 398 steps to 0.26 s. Every `TPH` line of C_Pw26 to
  0.3 s equals twophase's P_e0, every `TPH` and `TPW` line of C_Xw26 equals X_w. Falsifier: any
  difference. Then nothing else is read before the cause is found.
- **D1**: C_P2 and C_X2 equal C_P and C_X in every `TPH`, `TPW` and `TLA` line to 0.3 s. F_X2
  equals F_X in every `TPW` and `TLA` line as far as both reach. Falsifier: a difference. Then
  the time of the first difference bounds the comparison.
- **D2** (the two added restarts are no variable): between C_X and C_Xw26, and between C_P
  and C_Pw26, `vThin2` and `KEg0` at 0.24 and 0.28 s differ by less than 2 %, `yTip` by less
  than one cell, and L1 of the pair at 0.28 s is below 0.05 of L1(C_P, C_X). Falsifier: L1
  above 0.2 of L1(C_P, C_X). Then the restarts are a variable, and every comparison is made
  between rows with the same windows only (which the design already does).

Q1, which state is closer to the finer one (times 0.2, 0.24, 0.28, 0.3 s):

- **Q1-0**: the parent map is right (largest distance between the mean centre of the eight
  children and the centre of the cell of h below 1e-9 m) and L1(alpha_h, R alpha_h/2) = 0 at
  t = 0.
- **Q1-1** (the two reconstructions approach each other): L1(R F_P, R F_X) is below 0.7 of
  L1(C_P, C_X) at each time. Falsifier: at or above 1.0 at 0.28 s or 0.3 s. Then the h/2 runs
  are not a common reference, and the answer is given against each of them separately.
- **Q1-2** (L1): my expectation, weight 0.5, is that L1 does not rank the rows: the ratio
  L1(C_X, R F) / L1(C_P, R F) lies in 0.9 to 1.1 against both references F_P and F_X, because
  the difference to h/2 is led by the resolution error of the flow, which both rows share.
  Weight 0.25 each that KCXL (below 0.9) or plicRDF (above 1.1) is closer. A ranking counts
  only if it has the same sign against BOTH references at 0.24, 0.28 and 0.3 s.
- **Q1-3** (thin liquid, the read-out that separates the rows on h): `vThin2` of both
  restricted h/2 fields is at least 2.3 times C_P's at 0.24 and 0.28 s (2.3 is the geometric
  mean of 1 and 5.4, so the finer state is nearer to KCXL's level than to plicRDF's). My
  weight 0.55. Reason (HYPOTHESIS): the tongue is a sheet that thins as it stretches, KCXL keeps
  a sheet thinner than one cell as connected partially filled cells (as on the 2D shear flow,
  where its E_shape is 0.3 to 0.7 of plicRDF's), and plicRDF collects it into full cells.
  Falsifier: both below 2.3. Then plicRDF's level is the finer state's and the excess of KCXL on
  h is an error of the DAVOF row.
- **Q1-4** (tongue top): `yTip` of both restricted h/2 fields lies more than 4 mm below C_P's
  at 0.24 and 0.28 s, that is nearer to C_X's. Weight 0.5. Falsifier: within 4 mm of C_P's in
  both.
- **Q1-5** (gas): `KEg0`, time mean over 0.2 to 0.3 s of the per-step values of each run's
  own mesh, is in both h/2 runs at least 8 % above C_P's. Weight 0.4. Falsifier: both within
  8 % of C_P's or below.
- **Q1-6** (the difference between the rows shrinks with h): on h/2, F_X over F_P: `vThin2`
  of the restricted fields below 3 (h: 5.4), final-corrector iterations per step over 0.2 to
  0.3 s below 1.05 (h: 1.08). Falsifier: at or above the ratios of h.
- **Q1-7** (reading, no falsifier): the times at which |asymZ| first exceeds 1e-6 and 1e-5 on
  h/2 against h. If an h/2 run loses the z-symmetry by more than 1e-4 before 0.3 s, the
  comparison is made before that time.

Q2, where the thin liquid is (C_X against C_P at 0.24 and 0.28 s, split of `vThin2` and
`vThin1` by region: tongue region, z side-wall layers, bottom wall, left wall, column and
free surface, detached). Written before any field was read:

- **Q2-1**: at least 60 % of the excess `vThin2`(C_X) - `vThin2`(C_P) lies in the tongue
  region. Falsifier: below 40 %.
- **Q2-2**: the two cell layers at the z side walls (2 of 16 layers, 12.5 % for a
  z-invariant state) hold at most 25 % of the excess. Falsifier: above 40 %. Then the walls
  lead (hypothesis H-W of `twophase`, my weight 0.3) and the rows C_Pslip and C_Xslip decide.

Q3, which ingredient makes it (`vThin2`, time mean of the per-step values over 0.2 to 0.3 s):

- **I1**: C_K, C_KCX and C_X each hold at least 3 times C_P's. The excess belongs to the
  ringLinear base row, not to the three keys of KCXL. Weight 0.7. Falsifier: C_K or C_KCX
  below 2.
- **I2**: C_Xpc (positioned centroids) holds at most 0.6 of C_X's. Weight 0.4 (the explicit
  centroids made most of the jet's wisps). Falsifier: at least 0.8.
- **I3**: C_Xw10 (kernel width 1.0) holds 0.6 to 1.0 of C_X's. Weight 0.4.
- **I4**: C_Xga (`ringLinearGradAlpha false`) within 20 % of C_X's. Weight 0.5.
- **I5**: `nAlphaBounds 6` and `12` and `surfCellTol 1e-8` change `vThin2` by less than 10 %
  in the KCXL rows and in the plicRDF rows. Weight 0.7.
- **I6**: over the DAVOF rows on h the final-corrector iterations per step (0.2 to 0.3 s)
  rise with `vThin2`: Spearman rank correlation at least 0.6. Falsifier: below 0.3. And the
  row with the smallest L1 against the h/2 references has the fewest iterations (reading).

Q4 (walls): the code facts of the ring fit and of plicRDF in a cell with a wall face are
written into the report after the runs. Run: C_Pslip and C_Xslip.

- **Q4-1**: with slip z side walls the ratio of `vThin2`, C_Xslip over C_Pslip, stays at or
  above 3. Then the boundary layers at the z side walls do not make the excess. Falsifier:
  below 2.

## How the L1 difference could mislead

1. A reference that is one of the two rows favours its own row. Therefore both h/2 runs are
   references and a ranking counts only if it holds against both.
2. The restriction is an exact average. It does not smear: a cell of h that the h/2 interface
   does not cut restricts to 0 or 1. But "alpha > 0.99" on a restricted field needs all eight
   children nearly full, which is the same statement as on h.
3. L1 is led by the position error of the bulk interface that both rows share (the flow is
   first to second order). A small difference of two large numbers decides. Therefore the
   split into tongue region and rest, and the read-outs of Q1-3 to Q1-5 next to L1.
4. h/2 is not the converged state. The answer is "closer to the finer state". A third level
   only if the two levels disagree in sign between the two references.
5. A different decomposition (scotch on another mesh) and round-off amplification in thin
   liquid can make the h/2 runs three-dimensional earlier (Q1-7).

## Decision rule (mine)

A variant behind a key is built only if one key of Q3 or the wall run of Q4 isolates a single
mechanism, that is one change that brings `vThin2` to the level Q1 identifies as the finer
state's (within a factor 1.5) and does not raise L1 against both references. Otherwise nothing
is built and the report says what is excluded. No default changes.

Budget: about 20 jobs, 8 ranks, 30 minutes, at most 3 at a time.
