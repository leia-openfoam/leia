# Does the face-fraction memory carry the rank dependence? (pre-registration)

Written 2026-12-01; the jobs were submitted a few minutes before this file was committed, no result had been
read. Findings so far (REPORT-ranks-tables.md 671a4e8b, REPORT-ranks-locate-tables.md 0811d67f): row G6x gives
E_shape that depends on the rank count on shear2D N 64, T = 8 (spread 40 %) and deformation3D N 32 (1.6 %),
plicRDF does not (1e-11). The serial and the parallel runs differ by round-off from step 1 (3e-15), stay at
round-off for 300 steps and then separate by about 13 % per step (3e-7 at step 400, 1e-2 at step 500) in
interior cells, none on a processor boundary. The row with positioned centroids (G6) shows the same on
shear2D (29 %) and much less on deformation3D (5e-6). So this is an amplification of perturbations where the
filament is under-resolved, not a parallel inconsistency.

Hypothesis: the amplification is carried by the face fractions alpha_f, which DAVOF transports as state next
to alpha: the normal follows from alpha_f and alpha_f from the plane, a feedback that the ring fit damps on a
resolved interface and not in a filament one to two cells thick (the own-normal instability of 2026-10 in
another form). plicRDF's state is alpha alone.

Test: rows G6xc1 and G6xc3 = G6x + faceFractionCorrector mean with 1 and 3 iterations (alpha_f replaced after
every step by the fractions the reconstructed planes induce, which makes alpha_f a function of alpha at the
fixed point), on 1, 2, 4, 8 ranks, shear2D N 64 (T = 8) and deformation3D N 32.

Predictions: (max - min)/mean of E_shape over the rank counts on shear2D N 64: G6xc3 below 1e-3, G6xc1 below
5e-2; on deformation3D N 32 both below 1e-4. E_shape of the corrected rows is not predicted.
Falsifier: G6xc3 with a spread above 10 % on shear2D (the memory of alpha_f is then not the carrier).
