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
