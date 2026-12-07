# The volume-consistent ring planes (KC) through the whole matrix

Pre-registration, 2026-12-07, branch `davof-iso-locate`, head d4d9a04a or later. Binaries:
libleiaDavof.so b6576693, davofAdvectorFoam ff0180aa, davofInterIsoFoam 58b14668.

Tomislav, 2026-12-07, after the centroids-2 round: "The increase in cost is marginal." and "Yes,
but with CCS we have guaranteed volume conservation for reconstruction." His reason for the row:
with `ringLinearExplicitCCS` every plane of the reconstruction, the ring members' planes that
the normal is fitted to as well as the fluxed plane, is positioned by CCS from alpha and carries
its cell's volume. (The fluxed plane was CCS-positioned before as well; the change makes the
fit's input volume consistent.)

## Rows

- K: the current row (G6xn: ringLinear, width 0.75, gradient rule, explicit centroids,
  `interfaceCellRule alphaOnly`, CCS, nAlphaBounds 6, `ringLinearStencilWhenNew true`,
  `davofFewSyncs true`). Its E_shape equals the stored G6xn rows in every digit (gated); stored
  values are used where they exist.
- KC: K + `ringLinearExplicitCCS true`.
- PLIC6: plicRDF with six passes, stored values (OpenFOAM's plicRDF; unaffected by the library).

## Cases

A. Lower rungs: every case with a G6xn run in rounds Xa, Xb and C (the 28 cases of the matrix at
   3D N 32 / 64 and 2D N 64 / 128 / 256, OF Co 0.2 and 0.5, hexahedral, perturbed hexahedral,
   polyhedral), at the stored rank count. Under-resolved cases (shear 2D T = 8 at N 64 and N 128,
   deformation 3D N 32, both Courant numbers) as bands over 1, 2, 4, 8 ranks for K and KC
   (Tomislav, 2026-12-07).
B. Top rung: the seven N 128 cases at 64 ranks, exclusive nodes, K and KC interleaved in one job
   per case (PLIC6 from round N). Three interleaved repeats on S3_N128_co0.5 and D_N128_co0.5.
C. Jet, coarse copy, Euler and upwind, t = 0 to 9e-4, JSu and KC (three passes) in three chained
   windows of 3e-4, exclusive nodes, both rows per job; low and detached cells at 3e-4, 6e-4, 9e-4.

## Predictions

PK1. KC below plicRDF's E_shape in every case and every band member of A and B (the claim of
     the paper for the new row). Falsifier: any case at or above 1.00.
PK2. Resolved cases: E_shape KC / K within 0.85 to 1.10 (centroids 2: 1.013 on S3_N32, 0.909 on
     D_N64).
PK3. Under-resolved 2D shear at T = 8: KC / K 1.3 to 1.7 at N 64 and N 128 (centroids 2: 1.58 at
     N 128, Co 0.5); deformation 3D N 32: bands overlapping.
PK4. Mass error, bounds and planes of KC at K's level: mass error within a factor 3 of K's,
     min alpha and max alpha - 1 within a factor 3 of K's or below 1e-12, planes at the end 0.90
     to 1.05 of K's.
PK5. Cost: median ExecutionTime KC / K 1.04 to 1.10 at N 128 (64 ranks) and N 64.
PK6. Jet at 9e-4: KC at most 110 low cells and 35 detached (JSu 85 / 10, K 219 / 123 in round
     P5), p_rgh iterations KC / JSu at most 1.02.

## Decision rule

If PK1 holds, KC becomes the current row (Tomislav's stated preference); the other read-outs are
reported with it. If PK1 fails in some case, that case is reported to Tomislav before a switch.
