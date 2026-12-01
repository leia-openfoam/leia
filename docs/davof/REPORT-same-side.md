# ringLinear: ring members that face the other way are not samples of the cell's interface (pre-registration)

Written 2026-12-01 after rounds R and D2 (REPORT-protocol-rungs-tables.md 6579bce1, REPORT-protocol-2d-tables.md
6c343167) and before any run with the key. This is an experiment of the independent-research stage; it adds a
rule to the fit and is not adopted without Tomislav Maric's decision.

## Problem

Row G6 (ringLinear, kernel 1.0, alphaOnly, gradAlpha) is at or below plicRDF's E_shape wherever the interface
is resolved, and above it where a filament or film is one to two cells thick: shear2D T = 8 at N 64 and 128
(1.23, 1.16; 0.88 at N 256; at or below 1.00 for T = 2 and 4); the end normal error is above plicRDF's on
deformation3D N 32 and in 2D. In such a ring the fit's members come from both sides of the filament: their
m_j are nearly opposite, the weighted sum cancels and the linear model fits two surfaces with one normal
field. The Gaussian weight does not remove them (a member at distance h still has the weight 0.37).
plicRDF excludes such neighbours by angle tolerances (cos <= 0.98 against the estimate, 15 degrees mean
angle).

## Method change (key ringLinearSameSide, default false, bit-identical when false)

In the fit of the cell k a ring member j is skipped when m_j . m_k < 0 (m_k the cell's own area vector
sum_f alpha_f S_f). No tolerance: a member is a sample of the cell's interface only if its area vector lies
in the half space of the cell's own. With m_k = 0 nothing is skipped. On an interface resolved by the mesh no
member is skipped (the normals of a ring differ by an angle of the order kappa h), so the fit is unchanged
there.

Row G6s = G6 + ringLinearSameSide true (G3s likewise).

Side rows without a method change, for information only (the width stays 1.0 by Tomislav Maric's decision of
2026-11-30): G6n = G6 with ringLinearKernelWidth 0.75, to show what the fixed width costs now that the
gradient rule exists (the earlier 0.75 rows ran with the normalOnly rule and had flipped normals and more
planes on deformation3D).

## Predictions

PS0  Key off: bit-identical (S3_N64_co0.5 G3).
PS1  Static, exact alpha, N 64: sphere and s = 1/pi: no member skipped in at least 99 % of the cells, L1
     |n - n_e| unchanged within 1 %; s = 3/pi: members skipped in 2 to 20 % of the cells and L1 lower than
     without the key.
PS2  Transport, cases without thin structures (S3 and S1 N 64 hexahedral, perturbed S3, polyhedral):
     E_shape of G6s within 1 % of G6.
PS3  shear2D T = 8: G6s/PLIC6 at most 1.10 at N 64 and N 128 (G6: 1.23, 1.16) and at most 0.90 at N 256.
PS4  deformation3D N 64 hexahedral and perturbed: E_shape of G6s at most that of G6; end normal error lower.
PS5  Planes at the end within 0.8 to 1.3 of PLIC6's in every case; mass error and bounds as G6.
PS6  G6n (width 0.75), E_shape against PLIC6: below G6's ratio in every case; polyhedral at most 0.95;
     planes within 0.8 to 1.3 of PLIC6's in every case (the gradient rule holds the state that the 0.75 rows
     lost before).
Falsifiers: G6s above 1.15 on shear2D T = 8 N 128 (the opposite side is not the cause of the 2D deficit);
E_shape of G6s more than 2 % above G6 in any case of PS2 (the rule is not neutral on resolved interfaces).

## Limitations

N 64 (2D N 64 to 256), Co 0.5, one run per row. The reference direction is the cell's own m_k, which is
itself perturbed in a cell that holds both sides of a filament.


## Addendum, 2026-12-01, before any run with the key: the baseline is now the explicit-centroid row

REPORT-explicit-centroids-tables.md (032ff5f9) arrived after this pre-registration was written. Row G3x (G3 +
ringLinearExplicitCentroids true) against PLIC at N 64: E_shape 0.891, 0.965, 0.857, 0.892, 0.867, 1.040
(polyhedral), 0.819 (shear2D N 128, T = 8; G3: 1.192); median ExecutionTime 0.43 to 0.70; reconstruction
0.23 to 0.35 of plicRDF's. The 2D deficit that motivated the same-side rule is gone at N 128 without it.
Reading (not tested): in a thin filament the ring-sum normal of stage 1 cancels, the planes positioned along
it carry wrong centroids, and the fit inherits them; the explicit plane of a cell uses the cell's own m_k and
p_k and is not affected.

The rounds below therefore use the rows

    PLIC6    existing runs (kgrad, roundR, roundD2), not recomputed
    G6x      G6 + ringLinearExplicitCentroids true
    G6xs     G6x + ringLinearSameSide true
    G6xn     G6x with ringLinearKernelWidth 0.75 (information only, the width stays 1.0)

on 23 cases: the seven of REPORT-gradalpha.md, the eleven of round R and the five of round D2.

Predictions replacing PS2 to PS6 (PS0 and PS1 stay, the static check run with explicit centroids):

PX1  G6x against PLIC6, E_shape: at most 1.00 in every hexahedral and perturbed 3D case; polyhedral 0.97 to
     1.05; shear2D T = 2 and 4 at most 1.00; T = 8: at most 1.05 (N 64), 0.90 (N 128), 0.90 (N 256). Planes
     at the end within 0.8 to 1.3 of PLIC6's; mass error and bounds within one decade of PLIC6's or below.
PX2  G6xs against G6x, E_shape: within 2 % in every case except shear2D T = 8 at N 64, where it is lower.
     (The same-side rule is expected to matter little once the centroids are explicit.)
PX3  G6xn against PLIC6: below G6x's ratio in every case; polyhedral at most 0.95; planes within 0.8 to 1.3
     of PLIC6's.
Falsifiers: G6x above PLIC6 by more than 5 % in any 3D hexahedral or perturbed case; G6xs more than 2 % above
G6x in any case (the rule is then not neutral).


## Addendum 2, 2026-12-01, after round X (REPORT-roundX-n64-2d-tables.md 8bdadbfa, REPORT-roundX-rungs-tables.md 5f9dd14c)

Verdicts. PS0 held. PS1 held on the sphere and at s = 1/pi (no member skipped); at s = 3/pi members are
skipped in 29 to 30 % of the cells (predicted 2 to 20 %), L1 lower by 5 % on the first evaluation.
PX1 held: G6x against PLIC6 is at or below 1.00 in E_shape in all 17 hexahedral and perturbed 3D cases and in
all nine 2D cases (T = 8: 0.753, 0.790, 0.614 at N 64, 128, 256), and 0.976, 1.040, 1.038 on the polyhedral
meshes; planes at the end 0.89 to 1.16 of PLIC6's. The bounds clause fails on hexahedral shear3D N 64
(max alpha - 1 of 1.6e-6 against round-off) and shear2D N 128 (min alpha -1.5e-5 against -7e-7).
PX2 falsified, the falsifier fired: the same-side rule raises E_shape by a factor 2.8 on shear2D T = 8 at
N 128 and N 256 and by 25 % at N 64, raises max alpha - 1 to 2.5e-2 on the perturbed meshes and the mass
error to 1e-8 on hexahedral shear3D. The rule is rejected (it lowers E_shape only on deformation3D N 64,
by 6 and 10 %).
PX3 held: with the gradient rule and the explicit centroids the width 0.75 is below the width 1.0 in E_shape
in 22 of 23 cases (equal on shear2D N 256), 0.43 to 0.84 of PLIC6's, polyhedral 0.78 to 0.82, with the planes
at 0.93 to 1.21 of PLIC6's.

Information rows added before they are run (no method change; the width stays at Tomislav Maric's 1.0 until
he decides otherwise): G6xw06 and G6xw05 = G6x with ringLinearKernelWidth 0.6 and 0.5, on the twelve cases of
REPORT-roundX-n64-2d-tables.md, to bracket where narrowing stops paying.

PW1  Width 0.6: E_shape below the width 0.75 in at least 8 of 12 cases; planes within 0.8 to 1.3 of PLIC6's.
PW2  Width 0.5: the fit loses support somewhere: E_shape above the width 0.6 in at least 4 of 12 cases, or
     planes above 1.3 times PLIC6's in at least one case.
