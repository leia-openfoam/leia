# DAVOF reconstruction without transported face fractions: alpha_f induced from alpha in every step (pre-registration)

Written 2026-12-01 before any run. An experiment of the independent-research stage; not adopted without
Tomislav Maric's decision.

## Problem

Row G6x transports the face fractions alpha_f as state next to alpha: after every advection alpha_f is set to
the clip of the faces by the translated planes of the step (the predictor of isoAdvectorScheme), and the next
reconstruction takes its area vectors m_k = sum_f alpha_f S_f from them. Findings of this night:
(i) where liquid is one to two cells thick, perturbations of round-off size grow by about 13 % per step and
the result depends on the rank count (shear2D N 64, T = 8: E_shape spread 40 %; deformation3D N 32: 1.6 %),
plicRDF's does not; three corrector iterations reduce the spread to 3 % (REPORT-ranks-corrector-tables.md),
so the transported alpha_f carries most of the amplification; (ii) under a two-phase solver the update of
alpha_f after every advection and its store/reset over the outer correctors cost more than the reconstruction
saves when the interface cells are few (coarse jet: 9 s against 5.5 s, REPORT-jet-tables.md and the same-job
run of 2026-12-01); (iii) the transported state is the reason OpenFOAM's own solvers cannot use the scheme.
Static result of 2026-11-30 (REPORT-sheared-tables.md): one fit from face fractions induced by planes of
linearly interpolated alpha_f ("start B", first evaluation) is already at the accuracy of the iterated fixed
point (sphere 7.7e-4 against 6.5e-4, sheared interface equal).

## Method change (key faceFractionPredictor of the advection scheme isoAdvector: planes (default) | interpolate)

With interpolate the predictor does not clip the translated planes: after the advection every face takes the
linear interpolation of the new alpha, alpha_f = (alpha_o + alpha_n)/2 (a boundary face the owner's alpha, a
coupled face the mean of the two sides). With faceFractionCorrector mean and one iteration (existing code) the
scheme then reconstructs planes from (alpha, that alpha_f): the area vector of this first reconstruction is
m_k = (1/2) sum_f alpha_n S_f, the Green-Gauss gradient of alpha times V_k/..., passed through the ring fit;
replaces alpha_f by the fractions the planes induce (mean of the two clips per face); and reconstructs again.
The face fractions and the planes that enter the next step are then functions of alpha^{n+1} alone. Nothing
of the previous step's alpha_f or planes enters.

Row G6xm = G6x + faceFractionPredictor interpolate + faceFractionCorrector mean, correctorIterations 1.
Default planes: bit-identical to the present code.

## Predictions

PM0  Key at its default: bit-identical (S3_N64_co0.5 G6x).
PM1  Rank spread of E_shape, (max - min)/mean over 1, 2, 4, 8 ranks: below 1e-6 on shear2D N 64 (T = 8) and on
     deformation3D N 32 (G6x: 0.40 and 1.6e-2; plicRDF: 1e-11).
     Falsifier: above 1e-2 on shear2D N 64 (the amplification then lives in the reconstruction itself, not in
     the transported alpha_f).
PM2  E_shape against G6x at N 64: within 5 % on hexahedral, perturbed and polyhedral shear3D (resolved
     interface); not predicted on deformation3D and shear2D T = 8. Against PLIC6: at most 1.00 on every
     hexahedral and perturbed 3D case.
PM3  Planes at the end within 0.8 to 1.3 of PLIC6's; mass error and bounds in G6x's decade.
PM4  Cost at N 64 (single runs in one job, PLIC6, G6x, G6xm in sequence): reconstruction-related time of
     G6xm between 1.6 and 2.4 times G6x's; ExecutionTime G6xm/PLIC6 between 0.6 and 0.9 on shear3D and
     deformation3D.

## Limitations

One iteration only; the first normal is a Green-Gauss gradient through the fit, not compared with a
least-squares gradient start. N 32 and 64, Co 0.5. The two-phase solver is not changed in this round (the
store/reset of alpha_f would become unnecessary).
