# The kernel row with plicRDF's bounds and mass conservation: interface-cell rule and bounding passes (pre-registration, main session, 2026-11-30)

Measured (REPORT-kernel-transport-tables.md, REPORT-kernel-meshes-tables.md): row K10 (ring linear fit,
kernel width 1.0) has 0.40 to 1.05 of plicRDF's E_shape on hexahedral, perturbed hexahedral and polyhedral
meshes at 0.49 to 0.75 of its wall clock (N 64). Its bounds, its mass error and its end state are not
plicRDF's: min alpha to -8.5e-3, mass error 1e-8 against 1e-11 (hexahedral), 5e4 to 1e5 cells with
0 < alpha < 1 against 2e3, flipped normals at the end on the perturbed and polyhedral meshes. On shear3D
(hexahedral) the interface-cell rule alphaOnly gave the old fit plicRDF's bounds, cell count and mass error
at unchanged E_shape and cost; on deformation3D it raised E_shape and the number of planes.

Rows: PLIC; PLIC6 (PLIC with nAlphaBounds 6); K10; K10_6 (K10 with nAlphaBounds 6); K10a (K10 with
interfaceCellRule alphaOnly); K10a6 (both). Co 0.5.
Cases: hexahedral shear3D T = 3 and T = 1 and deformation3D at N 64; perturbed hexahedral shear3D T = 3 and
deformation3D at N 64; polyhedral shear3D T = 3 at the larger mesh; hexahedral shear2D at N 128.

PB1 (hexahedral shear3D T = 3): K10a has E_shape within 1 % of K10's, mass error at most 1e-9, cells with
     0 < alpha < 1 within 5 % of PLIC's, min alpha at least -1e-3, wall clock at most 1.05 of K10's.
PB2 (hexahedral deformation3D): K10a has a larger E_shape than K10 and more than twice K10's planes at the
     end; K10a/PLIC lies between 1.0 and 1.15.
PB3 (hexahedral cases): K10_6 has min alpha at least -1e-4 and max alpha - 1 at most 1e-4, E_shape within
     1 % of K10's, wall clock within 5 % of K10's.
PB4 (perturbed and polyhedral shear3D): the end-of-run L1 |n - n_e| of K10a is at most 1.5 times PLIC's.
     Falsifier: above 2 times.
PB5 (perturbed hexahedral): PLIC6 has max alpha - 1 at most 1e-3 (PLIC: 8e-3).
Decision rule, fixed now: the K row that has, in all seven cases, E_shape at most 1.05 of PLIC's, mass error
at most 10 times PLIC's or at most 1e-10, min alpha and max alpha - 1 within 3 times those of the PLIC row
with the same nAlphaBounds (or within 1e-6), and wall clock at most 0.8 of that PLIC row's, is the row for
the comparison section. If none, the table says which criterion fails where. The bands are the main
session's. Verdicts are the main session's.
