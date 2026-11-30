# The ring linear fit with distance weights under isoAdvector (pre-registration, main session, 2026-11-30)

Static result (REPORT-kernel-tables.md, b5cb8ba4): with the weight exp(-(d/(w L))^2) the fit's normal error
on the exact sheared interface at N 64 is 0.57 (w = 1.0) and 0.37 (w = 0.75) of plicRDF's at s = 1/pi,
0.69 and 0.49 at s = 2/pi, 0.94 and 0.81 at s = 3/pi, and at or below plicRDF in every bin of kappa h below
0.6 at s = 1/pi and 2/pi. By the rule fixed before that test both widths go to transport.

Rows: PLIC; LIN0 (ringLinear, key off); K10 (LIN0 with ringLinearKernelWidth 1.0); K075 (0.75); K10c (K10
with the face-fraction corrector, one iteration). Hexahedral, N 32 serial and N 64 on 8 ranks.
Cases: shear3D T = 3 at N 32 and 64, Co 0.2 and 0.5; shear3D T = 1 at N 32 and 64, Co 0.5; deformation3D
at N 32 and 64, Co 0.5.
Known E_shape(LIN0)/E_shape(PLIC): shear3D T = 3: 1.055 (N 32), 1.222 and 1.226 (N 64, Co 0.2 and 0.5);
T = 1, Co 0.5: 1.423 (N 32), 1.603 (N 64); deformation3D: 1.117 (N 32), 1.144 (N 64).

PT1: shear3D T = 1, N 64: E_shape(K10)/E_shape(PLIC) at most 1.0. Falsifier: above 1.2.
PT2: shear3D T = 3, N 64, both Co: K10 at most 1.05; K075 not above K10. Falsifier: K10 above 1.15.
PT3: shear3D T = 3, N 32, both Co: K10 at most 1.0.
PT4: deformation3D N 64: K10 at most 1.10; cells with a plane at the end not more than LIN0's.
PT5: wall clock of K10 within 5 % of LIN0's in the same job (N 64).
PT6: every K row completes with min alpha at least -1e-2 and with at most twice LIN0's cells with a plane
     at the end. Falsifier: an abort, or more than twice.
PT7: K10c within 2 % of K10 in E_shape on shear3D T = 3.
Decision rule, fixed now: a row whose E_shape is at most 1.05 times PLIC's in every shear3D cell, at most
LIN0's in both deformation3D cells, and whose wall clock is at most 0.8 of PLIC's at N 64, is the candidate
for the perturbed hexahedral and polyhedral meshes. The band 1.05 is the main session's. Verdicts are the
main session's.