# N 128: the 0.75 row against plicRDF on the top rung, and its rank dependence on the lower rungs

Pre-registration, 2026-12-05, branch `davof-iso-locate`, head 7f127c1f. Binaries as built
(md5, first 8 characters): libleiaDavof.so ad41430e, davofAdvectorFoam ff0180aa. No code change
in this round.

Tomislav, 2026-12-05: "Go with width 0.75, keep explicit centroids, run N 128."

## Mechanism

No new mechanism. The current row is G6xn: `normalModel ringLinear`, `ringLinearKernelWidth
0.75`, `ringLinearGradAlpha true`, `ringLinearExplicitCentroids true`, `interfaceCellRule
alphaOnly`, `positioning ccs`, `nAlphaBounds 6`. The round measures it on the top rung of the
standing protocol (3D N 128, 64 ranks) and closes the open point "rank dependence of the 0.75
row on the lower rungs".

What is known below N 128 (E_shape of G6xn over PLIC6): shear 3D T = 3: 0.643 (N 32, Co 0.2),
0.641 (N 32, Co 0.5), 0.671 (N 64, Co 0.2). Deformation 3D at Co 0.2: 0.821 (N 32), 0.750
(N 64). The ring fit without kernel lost ground with N (1.05, 1.22, 1.42 at N 32, 64, 128), the
kernel rows much less (width 1.0: 0.858, 0.905; width 0.75: 0.676, 0.685 with three bounding
passes). The fit's bias scales with the ring size in mesh units, plicRDF's error with kappa h,
so the ratio is expected to rise slowly with N.

## Rows

- PLIC6: `reconstructionScheme plicRDF`, `nAlphaBounds 6` (reference).
- G6xn: the current row (above).
- G6x: G6xn with `ringLinearKernelWidth 1.0` (information: what the width decision is worth on
  the top rung; one run per case, no repeats).

Identical in all rows of a case: mesh, initial alpha from `davofInitFields`, fixed time step,
`snapTol 0; clip false`, 64 ranks, scotch decomposition, binaries.

## Part N: cases on the top rung

| Tag | Flow | Mesh | OpenFOAM Co |
|---|---|---|---|
| S3_N128_co0.5, S3_N128_co0.2 | shear 3D, T = 3 | hexahedral 128^3 | 0.5, 0.2 |
| D_N128_co0.5, D_N128_co0.2 | deformation 3D, T = 3 | hexahedral 128^3 | 0.5, 0.2 |
| M2_S3_pert_N128_co0.5 | shear 3D, T = 3 | perturbed hexahedral 128^3 (one mesh, copied into every row) | 0.5 |
| M2_D_pert_N128_co0.5 | deformation 3D, T = 3 | perturbed hexahedral 128^3 (the same mesh) | 0.5 |
| M3_S3_poly_N128_co0.5 | shear 3D, T = 3 | polyhedral, cfMesh pMesh at the N 128 cell size (about 4 million cells), if the mesh can be generated within one 30-minute job | 0.5 |

One job per case on one node, 64 ranks, `--exclusive` (my choice for the top rung, so that the
times are not disturbed by other users' jobs on the node; 96 cores are blocked for at most 30
minutes per job). Run order inside the job: PLIC6 r1, G6xn r1, G6x, PLIC6 r2, G6xn r2, PLIC6
r3, G6xn r3; a repeat is skipped when the time left in the job is shorter than the measured
duration of that row's first run plus two minutes. Times: `ExecutionTime` of the solver log;
ratio = median over the repeats that ran, with minimum and maximum printed.

## Predictions, part N

PN0 (reproducibility). The repeats of a row in one job reproduce E_shape in every printed digit
    (same decomposition, same binary). Falsifier: any difference; then the spread is reported as
    the error bar of the rung.
PN1 (accuracy, hexahedral). E_shape(G6xn)/E_shape(PLIC6) lies in 0.60 to 0.85 for shear 3D and
    in 0.65 to 0.95 for deformation 3D, at both Courant numbers. Falsifier of the goal's
    accuracy clause: a ratio above 1.00 in any hexahedral case (parity band 1.05 is mine).
PN2 (accuracy, perturbed). The ratio lies in 0.60 to 0.90 in both perturbed cases.
PN3 (width 1.0, information). E_shape(G6x)/E_shape(PLIC6) lies in 0.88 to 1.05 on shear 3D:
    above its N 64 values (0.82 to 0.97), because the fit's bias grows against plicRDF's error
    with N. If it exceeds 1.00 the width decision matters on the top rung.
PN4 (conservation and bounds, hexahedral). Mass error of G6xn below 1e-11 (absolute, as
    printed), min alpha above -1e-6, max alpha - 1 below 1e-5, in every hexahedral case. On the
    perturbed mesh both rows are expected at mass error 1e-7 to 1e-5 and max alpha - 1 up to
    1e-2 (plicRDF's own level there); G6xn within a factor 3 of PLIC6.
PN5 (planes). Cells with a plane at the end: G6xn within 0.90 to 1.15 of PLIC6 in every case.
PN6 (cost). Median ExecutionTime(G6xn)/ExecutionTime(PLIC6) lies in 0.45 to 0.75 in every case.
    Falsifier of the goal's cost clause: a median ratio above 0.90 in any case.
PN7 (order). The order of E_shape from N 64 to N 128 (shear 3D, Co 0.2, where N 64 exists for
    both rows: 1.342e-3 PLIC6, 9.001e-4 G6xn) is 1.7 to 2.3 for PLIC6 and not more than 0.3
    lower for G6xn.
PN8 (polyhedral, if the mesh exists). The ratio of E_shape lies in 0.70 to 1.00, the time
    ratio in 0.55 to 0.85.

How a prediction could hold for the wrong reason: a low E_shape ratio from a diffused filament
(deformation 3D thins the liquid): read it together with PN5 and the bounds. A low time ratio
from an imbalanced decomposition (most ranks hold no interface cell and wait in both rows): the
ratio is still the measured one, but the report states the number of ranks that hold interface
cells if the log gives it.

## Part Q: rank dependence of the 0.75 row on the lower rungs

Cases: M1_2D_N64 (shear 2D, T = 8, Co 0.5) and D_N32 (deformation 3D, Co 0.5), row G6xn on 1,
2, 4, 8 ranks, as the earlier rank rounds (REPORT-ranks-tables.md). Stored for comparison:
spread (max - min)/mean of E_shape of G6x 0.40 (M1_2D_N64) and 1.6e-2 (D_N32), PLIC6 1e-11 and
3e-12.

PQ1. M1_2D_N64: spread of G6xn between 0.05 and 0.60 (the film is one to two cells thick; the
     amplification of round-off does not depend on the width).
PQ2. D_N32: spread of G6xn between 0.005 and 0.05.
PQ3. In every rank count of both cases E_shape(G6xn) stays below E_shape(PLIC6) (stored: 2.093e-4
     and 7.765e-3). Falsifier: any rank count above PLIC6.

## Decision rule (mine)

The 0.75 row is confirmed on the top rung if PN1, PN2, PN4, PN5 and PN6 hold in their goal
clauses (ratio of E_shape at most 1.00, bounds and planes as stated, median time ratio at most
0.90). A failure of one clause is reported with the case and stops nothing by itself: the row is
Tomislav's decision. Part Q is information for the statement of rank counts in the paper.
