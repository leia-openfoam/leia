# Dam break 3D with the current row: the two-phase cost case of the paper

Pre-registration, 2026-12-07, branch `davof-iso-locate`, head 8a9f4d92. Binaries: libleiaDavof.so
278ffa40, davofInterIsoFoam 58b14668 (both cost keys compiled in). Tomislav, 2026-12-07: "Put
both cost keys in the current row, go with dam break."

## Case and rows

The 3D dam break of REPORT-dambreak.md, unchanged: OpenFOAM v2606 tutorial
multiphase/interIsoFoam/damBreak, 9072 cells per layer, 16 cells over a depth of 0.102 m
(145 152 cells), front and back walls, maxCo 0.5, maxAlphaCo 0.5, end time 1 s, the tutorial's
solver and scheme settings (Euler, `div(rhoPhi,U) Gauss limitedLinearV 1`, `nOuterCorrectors 1`,
`nCorrectors 3`) and alpha keys (isoFaceTol 1e-6, surfCellTol 1e-6, snapTol 1e-12, clip true,
nAlphaBounds 3), 8 ranks, `davofInterIsoFoam` for both rows.

- DP: `reconstructionScheme plicRDF`.
- DK: the current row with three passes (G3xnK): `ringLinear`, `ringLinearKernelWidth 0.75`,
  `ringLinearGradAlpha true`, `ringLinearExplicitCentroids true`, `interfaceCellRule alphaOnly`,
  CCS, `ringLinearStencilWhenNew true`, `davofFewSyncs true`.

The tutorial's limited convection scheme and `clip true` are not the consistent pairing of Liu
et al. (Comput. Fluids 281 (2024) 106375). They are kept because this is the published case and
both rows share them; the dam break's density ratio is about 830 and the stock solver runs it.

## Timing design

The whole run takes about 840 s (DP) on 8 ranks, two rows do not fit one 30-minute job. The run
is cut into four time windows (0 to 0.25, 0.25 to 0.5, 0.5 to 0.75, 0.75 to 1 s), one chained job
per window on an exclusive node, both rows in each job one after the other (order DP, DK in
windows 1 and 3, DK, DP in windows 2 and 4), each row continuing from its own end state of the
previous window. Ratio per window from the two runs of one job.

## Measures

Per write time (0.02 s): liquid volume, min alpha, max alpha - 1, cells with 1e-8 < alpha <
1 - 1e-8 and with alpha in (1e-8, 1e-2], centre of volume (x, y). Per window: time steps,
p_rgh iterations, ExecutionTime, profiled sections (time loop, p_rgh solve, advection call,
reconstruction, face-fraction predictor) of the processor with the largest reconstruction time.

## Predictions

PE1. DK runs to t = 1 s; min alpha and max alpha - 1 within 1e-6 at every write time
     (`clip true`).
PE2. Liquid volume of DK within 0.5 % of DP's at every write time (both lose about 1 % through
     the open top by 1 s).
PE3. Centre of volume of DK within 1 % of the domain width (0.584 m) of DP's up to t = 0.3 s.
PE4. Reconstruction DK/DP at most 0.30 in every window; advection call at most 0.40.
PE5. p_rgh iterations DK/DP within 0.97 to 1.03 in every window; time steps within 1 %.
     Falsifier of the cost claim: above 1.05 in a window (the jet's lesson).
PE6. ExecutionTime DK/DP per window 0.65 to 0.85, over the whole run 0.70 to 0.82.
PE7. Cells with alpha in (1e-8, 1e-2] in DK at most 1.5 times DP's at every write time
     (falsifier: above 2, the jet's debris).

## Gate of the cost keys on the cases not yet gated

Rows G6xn (keys off) and G6xnK (both keys on) on D_N32 serial, M3_S3_poly_N64 (8 ranks),
M1_2D_N64 (8 ranks): E_shape, E_mass and E_bound equal in every printed digit (PG-K).

## Decision rule (mine)

The dam break is the paper's two-phase cost case if PE1, PE2, PE5 and PE6 hold. If PE5 fails the
total saving is reported with the pressure iterations as its cause.
