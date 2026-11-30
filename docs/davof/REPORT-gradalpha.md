# ringLinear: the gradient of alpha where the ring holds no resolved interface (pre-registration)

Written 2026-12-01 before any run with the key. Decision of Tomislav Maric (2026-11-30): the least-squares
gradient of alpha in an interface cell without a resolved interface around it; kernel width fixed at 1.0;
test on the seven cases of the bounds round (REPORT-kernel-bounds.md) at N 64 (2D: N 128), OpenFOAM Co 0.5.

## Problem

With interfaceCellRule alphaOnly and nAlphaBounds 6 the kernel row (K10a6) has plicRDF's mass error and
bounds, but on deformation3D, on the perturbed meshes and on shear2D the number of planes grows to 12 to 17
times plicRDF's. REPORT-kernel-wisps-tables.md: the cells with min(alpha, 1 - alpha) >= 1e-2 agree with
plicRDF's within 1 to 6 %; the excess consists of cells with alpha < 1e-2 that have no such cell as a face
neighbour. Reading (not tested there): the ring of such a cell holds no interface, the m_j of its members
do not sample one surface, the linear fit of the normal has nothing to fit and its direction is arbitrary;
the liquid of the cell then leaves through faces set by an arbitrary plane and the cells multiply.

## Method change (key ringLinearGradAlpha, default false, bit-identical when false)

In ringLinear::fit, for the interface cell k with the point-neighbour ring R_k (zoneDistribute's stencil,
k included, every ring cell whether it holds a plane or not):

    resolved(k)  :=  max_{j in R_k} alpha_j > 1/2  and  min_{j in R_k} alpha_j < 1/2 .

If not resolved(k): n_k = g/|g|, g the least-squares gradient of alpha over R_k (OpenFOAM's
leastSquareGrad<scalar>, polyDegree1, cell centres relative to the centre of k: the computation of
reconstruction::gradAlpha). g points into alpha = 1 like m_k. If |g| = 0 (or not finite) the fit of the
cell stays. Otherwise the fit is unchanged. The plane is positioned by alpha_k along n_k by CCS as before.

The criterion uses no tolerance: the ring is resolved when it holds a cell in which the liquid is the
majority and a cell in which the gas is the majority, that is, when the level alpha = 1/2 passes through
the ring. A cell on an interface resolved by the mesh always has both (for a plane the ring neighbour
along sign(n) is full and the opposite one is empty). A film that fills more than half of one layer of
cells stays with the fit. Debris (alpha << 1 with no liquid-majority cell within the ring) and thinner
films take the gradient, as plicRDF does in the cells it marks as too coarse (there by angle tolerances).

Diagnostics: the number of interface cells that took the gradient (reduced), printed per reconstruction
when the key is on. Test application: option -gradAlpha.

## Rows (all: isoAdvector flux, normalModel ringLinear, ringLinearKernelWidth 1.0, no corrector)

    PLIC, PLIC6        plicRDF, nAlphaBounds 3 / 6                    existing runs, not recomputed
    K10a, K10a6        interfaceCellRule alphaOnly, 3 / 6             existing runs, not recomputed
    G3, G6             K10a / K10a6 + ringLinearGradAlpha true        new

Cases: S3_N64_co0.5, S1_N64, D_N64, M2_S3_pert_N64, M2_D_pert_N64, M3_S3_poly_N64, M1_2D_N128; 8 ranks
(2D: 4), deflt_short. Measures: E_shape, mass error, min alpha, max alpha - 1, cells with alpha in
(1e-8, 1 - 1e-8), planes, L1 and Linf normal error at the end, wall clock; the wisp classes of
REPORT-kernel-wisps.md at the end for PLIC6 (PLIC where PLIC6 was not classified) and G6; the number of
gradient cells per step (mean, maximum, at the end).

## Predictions

PG0  Key off: alpha at the end of S3_N32_co0.5 K10 (kernel transport round) reproduced bit for bit by the
     new library.
PG1  Static, exact alpha (davofTestCorrector, kernel 1.0): on the sphere (s = 0, N 64) no cell takes the
     gradient; at s = 1/pi fewer than 1 % of the interface cells do and L1 |n - n_e| changes by less than
     2 %; at s = 3/pi (film of the order of h) 1 to 15 % do and the error is not predicted.
PG2  S3_N64_co0.5, S1_N64, M3_S3_poly_N64 (no debris in K10a6): G6 equals K10a6 within 2 % in E_shape,
     the planes within 5 %, bounds and mass error at K10a6's level (mass 1e-12 or lower, min alpha above
     -1e-4).
PG3  D_N64, M2_S3_pert_N64, M2_D_pert_N64, M1_2D_N128: the planes of G6 at the end are below 1.5 times
     PLIC6's (K10a6: 17, 12, about 12 and about 2 times); the detached cells are below 3 times PLIC's.
     Falsifier of the reading: detached cells of G6 above half of K10a6's in any of these cases.
PG4  E_shape of G6 against PLIC6: at most 1.00 in the six 3D cases; on M1_2D_N128 between 1.00 and 1.18
     (K10a6: 1.176; the gap there is not attributed to debris alone and is not predicted to close).
PG5  Mass error of G6 at most 1e-11 and min alpha above -1e-4 in all seven cases; on the perturbed meshes
     max alpha - 1 at PLIC6's level (5e-3 to 8e-3), not better.
PG6  Wall clock of G6 against PLIC6 at most 0.85 in all seven cases (K10a6: 0.62 to 0.98), at most 0.75
     in the cases of PG2.
PG7  G3 against PLIC (three bounding passes each): E_shape ratio within 0.03 of G6/PLIC6; mass error and
     min alpha worse than G6 by at most two decades.

Decision rule (Tomislav Maric, 2026-11-30: "beat is same or lower errors, lower CPUh"): a row qualifies in
a case when E_shape, mass error, bounds and end normal error are at or below plicRDF's of the same
nAlphaBounds and the wall clock at equal ranks is lower. "Same" is read as within 5 % for E_shape and
within one decade for round-off-level mass and bound errors (the band is the session's, not his).

## Limitations

One resolution per case; OpenFOAM Co 0.5 only; one perturbation amplitude; one polyhedral mesh; no
tetrahedra. The criterion is not compared with alternatives in this round.
