# Rows G3 / G6 against plicRDF: timing with repeats (T), lower rungs and Co 0.2 (R), the 2D case (D2): pre-registration

Written 2026-12-01 after the seven cases of REPORT-gradalpha-transport-tables.md (fc1d8e74) and before any
run of the rounds below. Rows: PLIC / PLIC6 (plicRDF, nAlphaBounds 3 / 6), G3 / G6 (ringLinear, kernel 1.0,
interfaceCellRule alphaOnly, ringLinearGradAlpha true, nAlphaBounds 3 / 6), K10 (kernel 1.0,
interfaceCellRule normalOnly, nAlphaBounds 3, no gradAlpha). No method change in these rounds.

## What the seven cases showed (N 64, 2D N 128, OpenFOAM Co 0.5), G6 against PLIC6

E_shape ratio: 0.903 (shear3D), 0.974 (shear3D T = 1), 0.979 (deformation3D), 0.903 and 0.912 (perturbed
shear3D, deformation3D), 1.053 (polyhedral shear3D), 1.157 (shear2D N 128). Planes at the end within
0.88 to 1.12 of PLIC6's in all seven (K10a6: up to 17 times); detached low-alpha cells at PLIC6's level;
mass error and bounds at PLIC6's level in all seven (on the perturbed meshes both rows have mass errors of
7e-7 to 2e-6 and max alpha - 1 of 5e-3 to 8e-3). Single-run execution times G3/PLIC: 0.50 to 0.83 in six
cases and 1.02 in the short shear3D T = 1 run; execution times of identical setups differ between jobs by
up to 50 %, so the cost is not established by these runs.

## Round T: cost, with repeats and profiling

The seven cases, rows PLIC and G3, each run three times in the order PLIC, G3, PLIC, G3, PLIC, G3 inside one
job per case (8 ranks, 2D 4 ranks), OpenFOAM profiling active in every run. Measures: ExecutionTime of the
solver (median and minimum of three), the profiled time of the reconstruction (plicRDF::reconstruct; the
davof reconstruction's entry) and of isoAdvection::advect.

PT-1  Median ExecutionTime G3/PLIC at most 0.80 in the five 3D cases with period 3 (shear3D hexahedral,
      perturbed, polyhedral; deformation3D hexahedral, perturbed), at most 1.00 in shear3D T = 1 and in 2D.
PT-2  Profiled reconstruction time, davof/plicRDF: at most 0.50 on the hexahedral and perturbed meshes, at
      most 0.70 on the polyhedral mesh.
PT-3  The three repeats of a row agree within 10 % in ExecutionTime in at least five of seven cases
      (otherwise the timing needs exclusive nodes).

## Round R: lower rungs and Co 0.2

Cases (rows PLIC, G3, PLIC6, G6): S3_N32_co0.2, S3_N32_co0.5, S3_N64_co0.2, S1_N32, D_N32 (hexahedral);
M1_2D_N64; M2_S3_pert_N32, M2_D_pert_N32; M3_S3_poly_N32 (61k cells); new at Co 0.2: M2_S3_pert_N64_co0.2,
M3_S3_poly_N64_co0.2.

PR-1  Hexahedral 3D: E_shape G6/PLIC6 at most 1.00 in all five.
PR-2  Perturbed: at most 0.95 in the three cases.
PR-3  Polyhedral: 0.95 to 1.05 at 61k cells; 1.00 to 1.08 at 513k cells and Co 0.2.
PR-4  In every case: planes at the end within 0.8 to 1.3 of plicRDF's; mass error and min alpha, max alpha
      - 1 within one decade of plicRDF's at the same nAlphaBounds or below it.
PR-5  M1_2D_N64: G6/PLIC6 between 0.6 and 1.2 (K10 with the normalOnly rule: 0.40; see D2).

## Round D2: the 2D sheared disc

Finding to explain: at N 128, T = 8 the rows with the alphaOnly rule have 1.16 to 1.21 of plicRDF's E_shape
(G6, G3, K10a6, K10a), the row with the normalOnly rule (K10) 0.59. The gradient rule changed this by 2 %:
debris is not the cause. Hypothesis: the excess arises in the filament once it is thinner than about two
cells (T = 8, N <= 128), where plicRDF's and DAVOF's planes fragment it differently; the normalOnly rule
gives no plane to low-alpha cells, which spreads the under-resolved tail by the upwind flux and lowers
E_shape at t = T at the price of bounds, mass error and wisps.

Cases: shear2D, Co 0.5, T = 2, 4 (end time T) at N 64 and 128; T = 8 at N 256. Rows PLIC, PLIC6, K10, G3, G6.

PD-1  T = 2 and T = 4, N 64 and 128: E_shape G6/PLIC6 at most 1.00.
PD-2  T = 8, N 256: G6/PLIC6 at most 1.05.
PD-3  T = 2: K10 within 3 % of G3 in E_shape (no under-resolved liquid, the rule does not matter).
Falsifier of the hypothesis: G6/PLIC6 above 1.05 at T = 2 (either N) or above 1.10 at N 256.

## Decision rule

As REPORT-gradalpha.md ("beat is same or lower errors, lower CPUh", Tomislav Maric, 2026-11-30; the 5 %
band and the one-decade band are the session's).

## Limitations

OpenFOAM Co 0.2 and 0.5; N 128 in 3D not run (64 ranks, waits for Tomislav Maric); one perturbation
amplitude, one polyhedral mesh family; shared nodes.
