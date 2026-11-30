# Locating where the ring linear fit loses to plicRDF under isoAdvector (pre-registration, main session, 2026-11-30)

Known (leia davof-iter-linfit 4050fd89, fork 8e5ffc3): on shear3D the linear fit has 1.05, 1.22, 1.42 of
plicRDF's E_shape at N 32, 64, 128, with or without the face-fraction corrector, at 0.4 to 0.7 of the wall
clock; on shear2D it has 0.43 to 0.66. On the static sphere its fixed-point normal is 20 times more accurate
than plicRDF's. A sphere's normal is a linear function of position, which is the fit's model, so the sphere
is a best case. plicRDF replaces its normal by the least-squares gradient of alpha where neighbouring
normals differ by more than 11 to 15 degrees (plicRDF.C: interpolateNormal, tooCoarse); the fit has no
counterpart. Not known: where the deficit arises.

Rows: PLIC (isoAdvector + plicRDF), LIN0 (ringLinear, no corrector), LIN1 (ringLinear, corrector mean, one
iteration), LIN0a (LIN0 with interfaceCellRule alphaOnly, no corrector). Hexahedral meshes, OpenFOAM Co 0.2
and 0.5, N 32 and 64, rank counts of the matrix of 2026-11-25.

A1. Period scan, shear3D, Co 0.5, N 32 and 64, T = 0.5, 1, 2 (T = 3 measured: LIN0/PLIC 1.055, 1.226).
  PA1: at N 64, T = 0.5, E_shape(LIN0)/E_shape(PLIC) is at most 0.95. Falsifier: above 1.05.
  PA2: at N 64 the ratio rises with T over 0.5, 1, 2, 3. Falsifier: a decrease of more than 0.03 between
       consecutive T.
  PA3: LIN1/LIN0 in E_shape within 2 % in the six cells.
  Reading rule, fixed now: ratio at most 0.95 at T = 0.5 and rising: the deficit is acquired in the strongly
  deformed stage, and the next step is the fit in thin and strongly curved regions. Ratio above 1.05 at
  T = 0.5: the deficit exists on a weakly deformed, resolved 3D interface, the thin-film hypothesis is
  dropped, and the next step is the fit's response to transported alpha on resolved surfaces.

A2. Interface-cell rule, shear3D N 64, T = 3, Co 0.2 and 0.5, rows PLIC, LIN0, LIN0a, LIN1 in one job.
  PA4: E_shape(LIN0a) within 1 % of LIN0's.
  PA5: cells with alpha in (1e-8, 1 - 1e-8) at the end for LIN0a within 5 % of PLIC's; min alpha at least
       -1e-3, max alpha - 1 at most 1e-3.
  PA6: wall clock of LIN0a at most that of LIN0 in the same job. Falsifier: above 1.1 times.

A3. deformation3D, Co 0.5, N 32 and 64, rows PLIC, LIN0, LIN0a, LIN1.
  PA7: LIN1 at N 64: interface cells at the end at most 1.5 times PLIC's, y = 0 in fewer than 1 % of the
       interface cells (the fork's LIN: 5 to 8 times, up to 31 %).
  PA8: E_shape(LIN1)/E_shape(PLIC) between 1.0 and 1.2 at N 64; LIN0 between 1.05 and 1.25.

B. Static normals on exact ellipsoids (serial; rows plicRDF, ringArea, ringLinear at its corrector fixed
   point, pass 20, start B = face fractions induced by the ring-normal planes; norms L1 |n - n_e| and
   L1 1 - n.n_e on the interface cells; n_e the exact normal of the ellipsoid as the test application
   evaluates the sphere's).
  B1, resolved ellipsoid, semi-axes (0.30, 0.20, 0.12), axes along the mesh, N 32 and 64.
  PB1: at N 64 ringLinear/plicRDF is between 0.1 and 0.55 in L1 |n - n_e| (sphere: 0.053). Falsifier:
       above 1.
  PB2: order N 32 to 64 in L1 |n - n_e|: ringLinear at least 1.3, plicRDF between 0.9 and 1.3.
  B2, thin oblate ellipsoid, N 64, a = b = 0.30, full thickness 2c/h = 8, 6, 4, 3, 2, 1.5 (h = 1/64).
  Cells split by the exact normal: flat part |n_e . e_c| >= 0.9 (e_c the short axis), rim the rest.
  PB3: on the flat part ringLinear/plicRDF in L1 |n - n_e| is below 1 for 2c/h >= 4 and above 1 for
       2c/h <= 2. Falsifier: below 1 at 2c/h = 2 (the ring is then not degraded by the opposite sheet
       relative to plicRDF).
  PB4: on the rim both rows exceed 0.1 in L1 |n - n_e| for 2c/h <= 4 and ringLinear is the larger.

These thresholds are the main session's. Verdicts are the main session's.
