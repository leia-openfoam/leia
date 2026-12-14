# B12: twelve bounding passes for KCXL and plicRDF on the lower rungs, and the end normal error

Pre-registration, 2026-12-13, branch `davof-iso-locate`. Independent work during Tomislav's
absence ("research independently towards the goal of DAVOF - isoAdvector combination that beats
plicRDF in all aspects"). `nAlphaBounds 12` is a candidate setting, not a decision.

## The two aspects

1. Boundedness. With six bounding passes KCXL has undershoots at K's level, in five cases above
   1e-5 (round KCXL: -8.3e-5 on D2_T8_N256, -2.6e-5 on M1_2D_N128, -1.8e-5 on S3_N64 Co 0.5,
   -1.2e-5 on D2_T2_N128, -1.0e-5 on S1_N64) and in three of them several times plicRDF's.
   On deformation 3D N 128 the undershoot is one event from isoAdvection's redistribution, and
   twelve passes bound both rows to round-off at +0.6 % E_shape and +1.2 % time (branch
   `davof-inv-undershoot`). That setting is unchecked on the other cases.
2. Normal error. The end normal error of the DAVOF rows was above plicRDF's in the
   short-period 2D cases and on deformation 3D N 32, with E_shape below (open point 2). It has
   not been tabulated for KCXL.

## Part N: end normal and centroid error from the stored runs (no jobs)

For the 28 lower-rung cases (stored rank counts) and the seven N 128 cases: the last line of
`postProcessing/reconstructionError/*/error.dat` of K, KCX, KCXL and PLIC6, every error column
with its header name, and the ratios KCXL / PLIC6 and KCXL / K. For the three resolution
ladders that exist at one Courant number (S3 hexahedral N 32, 64, 128 at Co 0.5 and 0.2,
deformation 3D N 32, 64, 128 at Co 0.5 and 0.2, shear 2D T = 8 N 64, 128, 256 at Co 0.5) the
order of the L1 normal error of KCXL and PLIC6 between successive rungs.

- PN1 (less sure, information): KCXL's end L1 normal error is at or below plicRDF's on the 3D
  N 64 and N 128 cases on hexahedral and perturbed meshes and above it on D2_T2, D2_T4 and
  D_N32. No falsifier decides anything here. The table closes or keeps open point 2.

## Part B: twelve passes

Rows: KCXL12 = KCXL with `nAlphaBounds 12`, PLIC12 = PLIC6 with `nAlphaBounds 12`, nothing else
changed. References: stored KCXL (round KCXL) and PLIC6 of the same case and rank count.
Cases: the 28 lower-rung cases at the stored rank counts. Bands over 1, 2, 4, 8 ranks for
KCXL12 on M1_2D_N64 and M1_2D_N128 at Co 0.5 (twelve passes change the trajectory of a thin
filament, so one run is not a result there). Timing: KCXL, KCXL12, PLIC6, PLIC12 interleaved
three times in one job on S3_N64 Co 0.5 and on D_N64 (8 ranks, shared node, medians and
spread).

- PB12-1. On planar-faced meshes (hexahedral 2D and 3D, polyhedral) both rows are bounded with
  twelve passes: min alpha above -1e-8 and max alpha - 1 below 1e-8 in every case. Falsifier:
  an exception above 1e-6 in a planar-faced case. Then twelve passes are not a general answer
  and the remaining events are located before anything else is proposed.
- PB12-2. E_shape KCXL12 / KCXL within 0.98 to 1.02 on the cases without a thin filament.
  KCXL12 below PLIC12 in all 28 cases (band maximum for the two banded cases).
- PB12-3. Time: KCXL12 / KCXL and PLIC12 / PLIC6 at most 1.03 (medians of three).
- PB12-4. On the perturbed meshes the overshoot of about 1e-2 stays within a factor 2 for both
  rows. It comes from the cell cut on warped faces, not from the number of passes.

## How a prediction could pass for the wrong reason

More passes move liquid between neighbours. A bounded field with a larger E_shape or a larger
mass error is not a gain: E_shape, the mass error and the plane count stand next to the bounds.
The time of a pass that finds nothing to do is small, so a low time ratio says nothing about
cases where the passes act: the count of bounding passes that changed a cell is printed where
the log has it.

## Decision rule (mine)

If PB12-1 and PB12-2 hold and the time ratios are within PB12-3, `nAlphaBounds 12` is
recommended to Tomislav as the setting of both rows. Otherwise the table is information.

## Verdicts (2026-12-15, tables in REPORT-b12-tables.md, aec30bb5, library dbf0bdea)

The round was interrupted by a usage limit on 2026-12-13 after jobs J1 to J3 and finished on
2026-12-15 with the two timing jobs. 88 runs, every fvSolution diff shows only nAlphaBounds.

- PB12-1 held: with twelve passes both rows are bounded on every planar-faced case. The
  largest remaining exception is min alpha -3.9e-9 (KCXL12) and -2.4e-9 (PLIC12) on S3_N64 at
  Co 0.5. Every other undershoot and every overshoot is at 1e-13 or below (with six passes:
  KCXL down to -8.3e-5 and up to 4.4e-5, plicRDF down to -4.1e-5 and up to 2.4e-4).
- PB12-2 held: E_shape KCXL12 / KCXL is 1.000 to within 1e-6 on the planar-faced cases without
  a thin filament, 0.987 to 1.0002 on the perturbed meshes, 0.980 on M1_2D_N128. KCXL12 is
  below PLIC12 in all 28 cases (0.318 to 0.958). The band of M1_2D_N128 narrows from 0.664 to
  0.709 (six passes, spread 6.8 %) to 0.677 to 0.695 (twelve passes, 2.7 %). M1_2D_N64 does
  not change in any digit.
- PB12-3: KCXL12 / KCXL 1.0035 and 1.0071 held. PLIC12 / PLIC6 0.987 held on S3_N64 and 1.038
  on D_N64, above my 1.03, with PLIC12's three repeats between 67.8 and 83.2 s on a shared
  node. That clause is not decided by this measurement.
- PB12-4 held: on the perturbed meshes max alpha - 1 stays between 2e-3 and 1.2e-2 for both
  rows (KCXL12 / KCXL 0.72 to 1.68, PLIC12 / PLIC6 0.75 to 1.16). The undershoots of the
  perturbed cases go to round-off with twelve passes. The mass error of the perturbed cases
  changes by at most 14 %, the plane counts by at most 5 %.
- Same-job time KCXL / PLIC6 at N 64 on 8 ranks of a shared node, medians of three: 0.648
  (shear 3D, Co 0.5) and 0.770 (deformation 3D, Co 0.5).
- PN1 held in the main: the end L1 normal error of KCXL is below plicRDF's on all 3D N 64 and
  N 128 cases (0.70 to 0.96) and above it on D2_T2 (1.13, 1.47), D2_T4_N128 (1.18), D_N32
  (1.09, 1.06), M2_D_pert_N32 (1.03) and M1_2D_N128 (1.01). Not as predicted: D2_T4_N64 is
  below (0.82). Over all 35 cases KCXL is below plicRDF in 28. Orders of the L1 normal error
  between rungs: shear 3D 1.09 and 1.40 (plicRDF 1.08 and 1.28), deformation 3D 0.67 and 1.44
  (0.20 and 1.67), shear 2D T = 8 0.80 and 2.23 (0.86 and 1.76).
- New defect found by Part N (not predicted): in the resolved short-period 2D cases the DAVOF
  rows K, KCX and KCXL have a maximum normal error of 2.0, that is a cell whose normal is
  reversed, where plicRDF's maximum is 0.11 to 0.24. On D2_T2_N128 the L2 norm gives
  0.1475^2 x 186 = 4.05, the contribution of exactly one cell with error 2. Without that cell
  the L1 error would be 0.0166 against plicRDF's 0.0241. The DAVOF rows hold one to four more
  planes than plicRDF in these cases. This goes to an investigation of its own.
- The centroid columns (LCentreDiff*) hold values of 10 to 1e4 in a unit domain. They are not
  a distance as written and are not used.

Judgement by the decision rule: PB12-1 and PB12-2 hold and KCXL's time ratio is within
PB12-3. `nAlphaBounds 12` is recommended to Tomislav as the setting of both rows. Not run with
twelve passes for KCXL: the 3D N 128 rung and the dam break.
