# The ring linear fit with distance weights: 2D shear, perturbed hexahedral and polyhedral meshes (pre-registration, main session, 2026-11-30)

Measured on hexahedral meshes in 3D (REPORT-kernel-transport-tables.md, 003bc366): E_shape over plicRDF's
0.86 to 1.06 (K10) and 0.68 to 0.89 (K075) on shear3D and deformation3D at N 32 and 64, at 0.47 to 0.75 of
plicRDF's wall clock. Goal (Tomislav, 2026-11-30): same or lower errors at lower CPU hours, on hexahedral,
perturbed hexahedral and polyhedral meshes.

Rows PLIC, LIN0, K10, K075; OpenFOAM Co 0.5.
M1. shear2D, hexahedral, N 64 and 128.
  PM1a: E_shape(LIN0)/E_shape(PLIC) at most 0.75 (the fork measured 0.58 at both N).
  PM1b: K10 at most 1.15 times LIN0's E_shape, and below PLIC's. Falsifier: K10 above PLIC.
M2. shear3D (T = 3) and deformation3D on perturbed hexahedral meshes, N 32 and 64.
  PM2a: every row completes. PM2b: K10 at most 1.0 of PLIC's E_shape on shear3D, at most 1.05 on
  deformation3D. Falsifier: above 1.1, or an abort.
M3. shear3D (T = 3) on polyhedral meshes, two resolutions near the cell counts of N 32 and N 64.
  PM3a: every row completes. PM3b: K10 at most 1.05 of PLIC's E_shape.
PM4: wall clock of K10 at most 0.8 of PLIC's at the larger resolution of each 3D mesh type.
Thresholds and verdicts are the main session's.
