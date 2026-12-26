# Round F, follow-up: rank band of KCXL and of the fan row on the deformation 3D, N 64

Pre-registration, 2026-12-27, branch `davof-iso-locate`. Written after the tables of round F
(`REPORT-fan-tables.md`) were read and before any job of this follow-up is submitted. The
thresholds and the reading below are mine.

## Why

Round F predicted (PA1) that on planar-faced meshes the fan cut changes E_shape by round-off
only, with an interval of 0.98 to 1.02 for the deformation 3D at N 64. Measured on 8 ranks:
F / KCXL = 0.99793 at Co 0.5 and 0.95827 at Co 0.2, with 0.3 % more and 3.0 % fewer planes at
the end. The falsifier of PA1 fired on the Co 0.2 case. Its consequence is pre-registered: the
difference is located before the fan cut is proposed for planar meshes.

Two readings:

- R1 (round-off). On a hexahedral mesh every face is planar, the fan polyhedron is the cell, and
  the two cuts differ in the last digits of the cut volume. The deformation flow stretches the
  liquid to a film of one to two cells at N 64 and amplifies such differences. Then KCXL alone
  changes by a comparable amount when only the rank count changes. Evidence for R1 so far: on
  the perturbed twin in the new setup the spread over 1, 2, 8 ranks is 3.8 % for plicRDF, 3.1 %
  for KCXL and 4.5 % for the fan row (round F, table B2), and the 13 resolved planar cases agree
  to at least four digits.
- R2 (systematic). The fan cut changes the result on planar faces by more than the case's own
  noise. Then the fan row's band lies apart from KCXL's.

The stored band of KCXL on the deformation exists only at N 32. My interval of 0.98 to 1.02
came from the 0.5 to 0.9 % seen there. It was never measured at N 64.

## Runs

Deformation 3D, hexahedral, N 64, OpenFOAM Co 0.5 (960 steps) and Co 0.2 (2400 steps), stored
setup. Rows K (the stored KCXL run directory, no key) and F (the same with `cellCut fan`), on
1, 2 and 4 ranks. The runs on 8 ranks exist: the stored KCXL runs `roundKCXL/a2/D_N64_KCXL` and
`roundKCXL/a2/D_N64_co0.2_KCXL`, and the fan runs of job A1 of round F. Twelve new runs in four
jobs (X1 to X4) with `roundF/rf.sbatch` unchanged, the binaries of round F (library cd2f24f9,
solver ff0180aa), at most 4 cores and 30 minutes per job. plicRDF's stored values on 8 ranks:
3.0186e-3 (Co 0.5) and 3.0652e-3 (Co 0.2).

Job placement: the jobs ask for the node type of the idle part of the cluster
(`--constraint=i02`). On the loaded nodes of the default placement single runs of round F were
20 to 80 times slower than their execution time and one job ran into the time limit. The
constraint changes where a job runs, not what it computes: the timing repeats of round F on
this node type reproduced the earlier results in every digit (gate G3).

## Predictions

- PX1 (R1). At each Courant number the band of F over 1, 2, 4, 8 ranks overlaps the band of
  KCXL, or their nearest ends differ by at most 1 %. Falsifier: a gap above 2 %. Then R2 holds
  and the first step at which the plane counts of K and F differ on one rank is read from the
  logs before any further run.
- PX2. The spread (max - min) / min of KCXL over the four rank counts is at least 2 % at Co 0.2.
  If it is below 1 % while F / KCXL stays near 0.96, R1 is refuted even where the bands touch.
- PX3. The band maximum of F and of KCXL is below 0.75 of plicRDF's stored E_shape at both
  Courant numbers (round F on 8 ranks: 0.62 to 0.68).
- PX4. Mass error at most 1e-14, min alpha above -1e-12, max alpha - 1 at most 1e-14 for both
  rows on every rank count (round F on 8 ranks: 2e-16, -8e-14, 7e-16).
- PX5. Spread of F at most the larger of 1 % and twice KCXL's spread (the rule PB5 of round F).

## How a prediction could pass for the wrong reason

- Wide bands overlap trivially. PX1 is read together with the spreads of PX2 and PX5 and with
  the plane counts per rank count.
- Four rank counts are four realizations. A band from four values bounds the noise from below.
- A lower E_shape with fewer planes can be a lost film. The plane count at the end, the bounds
  and the end normal error are in the tables for every run.

## Decision rule (mine)

If PX1, PX3, PX4 and PX5 hold, the difference of round F on the deformation at N 64 is the
case's own rank noise and PA1's interval was too narrow for this case. The deformation at N 64
then joins the cases that are reported as bands. If PX1 fails, the fan cut is not proposed for
planar meshes until the first differing step is explained.
