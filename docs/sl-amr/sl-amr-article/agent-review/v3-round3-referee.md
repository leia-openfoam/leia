# Referee report, pre-print v3, round 3 (independent)

Documents: `ms.tex` (commit 5c3fd960, 1946 lines), `slAmrTechnicalReport.tex` (TR, 657 lines),
`data/tables/*.csv`. Line numbers are those of the `.tex` sources. Evidence is marked MEASURED (a
number in a CSV or in a study output), DERIVED (a closed form given here) or READING (a comparison
of two statements).

Every number in the abstract, the contributions, Section 9 and the conclusions was checked against
the CSV files. The numbers that agree are not listed. The defects are below, the most severe first.

---

## MAJOR

### 1. The main statement is contradicted by the only coupled test whose shape evolves

- **Document, line:** ms.tex 117-119 (abstract), 201-203 (main statement, emphasized), 1892-1894
  (conclusions); TR 99-101, 247-254.
- **Quoted text:** "so that a quadratic level-set function can replace the signed distance".
- **Problem:** The paper states this as a result. The oscillating droplet is the only coupled test in
  which the interface shape changes. In that test, the quadratic level-set function damps the
  oscillation about five times more strongly than the signed distance on the same mesh. The
  pre-registered read-outs D3 and D4 fail (TR 247-254). The cause is not separated (TR 315-322, the
  discriminating run is not done). So the data do not support the statement for an evolving
  non-spherical interface. The abstract gives the over-damping, but it does not say that the
  signed distance does not show it.
- **Evidence (MEASURED):** `droplet_decision.csv`, N_f = 80: damping rate 26.93 1/s (quadratic,
  per cell) against 5.62 1/s (signed distance), ratio 4.8. Lamb: 5 nu/R^2 = 5.0 1/s. Period error
  -0.0535 against -0.0213. `droplets_oscillating.csv`: 44.2, 26.9, 20.0 1/s, i.e. 8.8, 5.4 and 4.0
  times the Lamb rate.
- **Correction:** Either run the discriminator of TR 441-443 (the signed distance with the
  per-cell foot-point curvature, N_f = 80, one run) before submission, or restrict the main
  statement to what was verified: the static shapes, the kinematic tests, the stationary droplet
  and the translating droplet. Then state in the abstract that the signed distance reproduces
  Lamb's damping and the quadratic function does not.

### 2. At T/2 the shape error of the deformation flow is normalized by an under-resolved reference

- **Document, line:** ms.tex 1427-1428 (definition of E_g), 1444-1446, 1579-1580, 1595, table
  lines 1621-1624; table 1746-1752 (adapted meshes, T/2 ratios).
- **Quoted text:** "alpha_c^e and the volume V^e of Omega^- follow from the exact phi^e on the same
  mesh ..., so that E_g and E_v contain the error of the transport only."
- **Problem:** The value E_g(T/2) = 3.50 at N = 32 is not possible with the definition if the
  denominator is the volume of the droplet: |alpha - alpha^e| <= alpha + alpha^e gives
  E_g <= 2 + E_v. The reference alpha^e is the volume fraction of the exact phi^e sampled at the
  cell centers. At T/2 the sheet is thinner than a cell, so the reference loses a large part of its
  volume. Then the denominator changes with N, and E_g(T/2) is not "the error of the transport
  only". The orders 1.40, 1.91, 1.91 at T/2 and the adapted/uniform ratios at T/2 inherit this.
- **Evidence (MEASURED):** `studies/slAmr/exactDeformation3D` (same values of E_g(T/2) as the table:
  3.50, 1.32, 0.352): E_GEOM_ALPHA / E_GEOM_ALPHA_REL at t = 1.497 gives the denominator
  sum(V alpha^e) = 0.496, 0.745 and 0.901 times the exact volume 4/3 pi 0.15^3 at N = 32, 64,
  128. E_VOL_ALPHA_SIGNED_REL at T/2 is +2.75, +1.00, +0.22 against that reference.
- **Correction:** Normalize E_g by the exact volume V^e, or compute alpha^e by integration of the
  exact indicator. Report sum(V alpha^e)/V^e at T/2. Restate the T/2 orders, or report only the
  error at T for the deformation flow and say why.

### 3. "Within 0.1 %" holds only for some columns and only at two of the three meshes

- **Document, line:** ms.tex 124-126 (abstract), 228 (contribution iv), 1822-1823, 1902-1903
  (conclusions).
- **Quoted text:** "the adapted mesh reproduces the errors of the uniform mesh of its finest cells
  within 0.1 %, and the curvature error of a stationary droplet is below 10^-7".
- **Problem:** (a) The table rule "no ratio for a value below 1e-7" removes three of the five
  columns of the stationary droplet, among them the curvature error that the same sentence
  quotes. Those columns differ by much more than 0.1 %. (b) No uniform run exists at N_f = 104.
  (c) At t = 0 the curvature error of the stationary droplet is 1.19e-7, above 1e-7.
- **Evidence (MEASURED):** `droplets_stationary.csv`, adapted/uniform: N_f = 60: E_kappa
  1.449e-8 / 8.853e-9 = 1.64, ||v|| 3.46e-10 / 1.07e-9 = 0.32, E_v 1.34e-11 / 1.10e-13 = 122;
  N_f = 80: E_kappa 1.02, ||v|| 1.05, E_v 1.81. `droplet_decision.csv`: kappaForceErr0 =
  1.192e-7 (stationary, quadratic, N_f = 80).
- **Correction:** Write "the errors above 10^-7 agree within 0.1 % at N_f = 60 and 80; the errors
  at round-off level (curvature, velocity, volume of the stationary droplet) agree in order of
  magnitude only". Write "below 10^-7 at the end time" or "about 10^-7".

### 4. The shape error of the translating droplet leaves the bias of the measure on the finest mesh

- **Document, line:** ms.tex 1819; TR 326-327.
- **Quoted text:** "The translating droplet keeps E_R close to the bias of the measure".
- **Problem:** The TR restricts this to N_f <= 80. The pre-print drops the restriction. On the
  finest mesh, E_R of the translating droplet is 42 % above the bias (the E_R of the stationary
  droplet on the same mesh), and its order is 1.42 against 2.02. So a true shape error appears on
  the finest mesh, at the same rung where the volume error stalls and the curvature error grows.
  The reader then gets a wrong picture of the convergence of this case.
- **Evidence (MEASURED):** `droplets_translating.csv` / `droplets_stationary.csv`, E_R:
  N_f = 60: 9.481e-4 / 9.342e-4 (+1.5 %); 80: 5.484e-4 / 5.433e-4 (+0.9 %); 104: 4.364e-4 /
  3.072e-4 (+42 %).
- **Correction:** "E_R is within 1.5 % of the bias at N_f <= 80 and 42 % above it at
  N_f = 104", and list the shape error with the volume and the curvature errors that stop
  converging on the finest mesh.

### 5. The test "without strain" does not isolate the transfer, and its error at T is not the departure-point error

- **Document, line:** ms.tex 1680-1697; table 1730-1735.
- **Quoted text:** "The merge and the transfer are therefore exact for a quadratic phi in this
  flow, and the remaining shape error is the error of the departure point in a velocity that
  depends on time. This test has no uniform run."
- **Problem:** (a) Both arms refine, so the refinement transfer (the child formula of eq.
  transfer) is in both arms. Without a uniform run, no arm is free of the adapted-mesh
  operations. (b) The departure-point error does not explain the error at T.
- **Evidence:** DERIVED: for v = cos(pi t/T) uniform in space, eq. (departure) has the local
  error -v'' dt^3/12. The sum over the steps is -(dt^2/12)(v'(t) - v'(0)), and v'(T) = v'(0) = 0.
  So the leading departure-point error is zero at T. At T/2 it is a shift
  delta = (dt^2/12)(pi/T) = 3.0e-6 at N_f = 64 (dt = 0.3 h). The shape error of a shift is about
  1.5 delta/R = 3.0e-5. MEASURED (`amr_translation.csv`): E_g(T/2) = 8.18e-5 (2.7 times the
  estimate) and E_g(T) = 3.27e-5 (prediction about 0). The order between N_f = 64 and 128 is 1.89
  at T/2 and 1.55 at T, not 2.
- **Correction:** Add the uniform runs at N = 64 and 128 with the same time step (cheap), or a
  time-step study. Until then, remove "therefore exact" and "the remaining shape error is the
  error of the departure point".

### 6. The wall-symbol table compares two different analysis models

- **Document, line:** ms.tex 934-938 (prose), 945-954 (caption of the table "wall_symbol"),
  969-977.
- **Quoted text:** "For 0.1 <= Co <= 0.75, the least-squares fit of the wall cell amplifies in this
  analysis with each kind of wall data ... With the interpolant ..., we find no growth".
  Caption: "In the first three rows, the analysis model lets the cells of the second layer also
  read the wall-face values, which the implementation does not do."
- **Problem:** The least-squares rows use a stencil model that is not the implementation, and the
  tensor rows use another model. The CSV holds the tensor interpolant under the SAME model as the
  least-squares rows (variant `faceUnknownsTensorI`), and that row grows. The table leaves it out.
  So the contrast "least squares amplifies, tensor interpolant does not" mixes the wall-cell
  method with the analysis model. Contribution (ii) rests on this contrast.
- **Evidence (MEASURED):** `wall_symbol.csv`, row `faceUnknownsTensorI` ("inner cells read wall
  faces"): growth - 1 = 4.92e-3 for 0.1 <= Co <= 0.75, 1.18e-3 at Co = 0.0164, 1.04 at Co = 1.
  The row `faceUnknownsTensorI2` (implementation model): 2.2e-16.
- **Correction:** Evaluate the least-squares rows with the stencil of the implementation, or show
  the omitted row and state how much of the growth of the least-squares rows comes from the
  model.

### 7. The headline curvature comparison uses two different metrics, and the two reports disagree on what the reference metric measures

- **Document, line:** ms.tex 225-227 (contribution iv), 1800-1805; TR 94-98, 142-146, 196-197,
  215-219, 393-397.
- **Quoted text:** ms.tex: "all on the face curvature of the force". TR 215: "Every curvature error
  in it is the |S_f|-weighted L_2 norm of the face curvature that the force uses". TR 393: "The
  droplet metrics kErrL2Band and kappaMean/StdDevActiveFaces score the cell field kappa."
- **Problem:** (a) The quadratic arm uses `kErrL2ForceFaces`, the signed-distance arm uses
  sqrt((kappaMeanActiveFaces - 2/R)^2 + kappaStdDevActiveFaces^2) (header of
  `droplet_decision.tex`). The two agree only if the mean and the standard deviation are
  |S_f|-weighted population values of the linearly interpolated face field; neither document
  says so, and TR 393 says that these metrics score the cell field. (b) The arms ran on different
  commits (TR 219). (c) TR 196-197 calls the reference "the configuration of version 2", and the
  TR table "config" gives version 2 in the droplets as the Gauss gradient and the per-cell fit.
  But `config/slAmr/dropDecTransAmrWall.yaml` sets `SL_FOOT_INTEGRATOR taylorCellGradient` and
  `SL_RECONSTRUCTION cubicLatticeWallTensorKeptInflow`, which are the version-3 settings. The
  reader cannot tell which settings differ between the arms.
- **Evidence (READING):** the lines above; the header of `droplet_decision.tex`; the two config
  files.
- **Correction:** Run the three signed-distance arms again on the commit of the quadratic arms,
  with the column `kErrL2ForceFaces` (three runs at N_f = 80). List the tokens that differ
  between the arms in the caption of the decision table. Remove the contradiction between TR 215
  and TR 393.

---

## MINOR

### 8. The Gauss-gradient arm of the rotation also degrades the interface cells, which the prose does not explain

- **Document, line:** ms.tex 1489-1492, 609-611; table 1522-1524.
- **Quoted text:** "With the Gauss gradient ..., the error in the wall cells is only of first order
  in dt, which isolates the role of the velocity gradient of eq. (lsgrad) there."
- **Problem:** Section 4 says that the Gauss gradient is exact for a linear velocity in the
  interior. The interface lies at least 0.1 (12.8 cells at N = 128) from every wall. But the
  interface-cell error of this arm also loses its order. So the arm differs in more than the
  wall-cell gradient, or the wall error reaches the interior. The three arms also use three
  commits (4435f37c, 4a946d2e, ad336930).
- **Evidence (MEASURED):** `rotation_dt.csv`, Gauss arm, E_L1(I): 2.63e-4, 7.66e-5, 4.65e-5,
  orders 1.78 and 0.72, against 2.00 and 2.00 for the method.
- **Correction:** Explain the loss of order in the interface cells, or state that the arms differ
  in more than the velocity gradient.

### 9. The static curvature test does not reproduce the curvature error of the solver on the same function

- **Document, line:** ms.tex 1632-1633, 1645-1648; TR 296-300.
- **Quoted text:** "This test isolates the evaluation of Section 6".
- **Problem:** The static sphere gives 1e-12 to 1e-11. The coupled solver gives 1.19e-7 at t = 0
  for the same quadratic sphere (stationary droplet, N_f = 80), four orders larger. So the static
  test does not verify the evaluation that the solver uses. The pre-print does not mention this.
- **Evidence:** MEASURED: `static_geometry.csv`, `droplet_decision.csv` (kappaForceErr0).
  DERIVED: the foot-point tolerance of 1e-6 of the stencil radius sqrt(3) h shifts the foot point
  by up to 1.7e-6 h, which changes 2/R relatively by about 1.7e-6 h/R = 1.3e-7 at R/h = 13.3.
  This agrees with the measured value and supports the TR hypothesis.
- **Correction:** State the tolerance of the static test and of the solver, and state that the
  tolerance sets the floor of the coupled curvature error (about 1e-7).

### 10. The "further layer" of the band is justified by a case that the method excludes

- **Document, line:** ms.tex 1187-1189 against 1025-1026 and 1177-1178.
- **Quoted text:** "We keep one further layer, so that a volume fraction that also cuts the corner
  cells, whose point neighbor is in the seed, is covered." Against: "A cell that the interface cuts
  near a corner, without a change of sign across one of its faces, is not in N and keeps
  alpha_c in {0,1}."
- **Problem:** Item (a) and Section 6.1 say that only seed cells get a fractional volume fraction.
  Then no corner cell carries a fractional alpha, and the reason for the "+1" in eq. (band) does
  not hold. Contribution (iii) says that the width "follows from the stencils".
- **Correction:** Give the true reason for the extra layer, or remove it and say that it is a
  margin without derivation, like the guard.

### 11. Orders: two definitions, orders of non-monotone sequences, and orders promised but not given

- **Document, line:** ms.tex 1452-1453, 1831-1832, 1847, 1863, 1879; 1649-1650; caption
  1654-1656.
- **Problem:** (a) Section 9 defines the order between two meshes. The droplet tables give a
  least-squares slope over three meshes. (b) The droplet tables give orders for non-monotone data:
  translating E_v "1.36" while the last pair has -0.01; E_Delta_p "1.11" while the first pair has
  -0.20; oscillating E_v "0.20". (c) The caption of the static table says "with the observed
  orders", but it gives orders only for the volume. The prose gives "between 1.6 and 3.7" for the
  ellipsoid, but the L2 orders fall monotonically, 3.68, 2.61, 1.56, which does not show the
  asymptotic order.
- **Evidence (MEASURED):** `droplets_translating.csv`; `static_geometry.csv`, E_L2_REL of the
  ellipsoid: 3.28e-2, 6.36e-3, 1.87e-3, 8.99e-4.
- **Correction:** Define the least-squares order in Section 9. Give no order, or the pair orders,
  for non-monotone data. Add the pair orders of the curvature to the static table and write
  "the order falls from 3.7 to 1.6".

### 12. The identity of the two wall classes on the shear flow is stated in three different ways

- **Document, line:** ms.tex 1606-1608 (caption); TR 110-112 (summary item 7), 156-158.
- **Quoted text:** caption: "equal errors in every printed and stored digit"; TR 112:
  "bit-identical on three shear meshes"; TR 157: "except one maximum-norm entry that differs by
  6x10^-12 relative".
- **Problem:** The three statements contradict each other. The table script uses the N = 256 run
  only "if qvShear is bit-identical" (docstring of `make_sl_amr_v3_tables.py`).
- **Correction:** Write one statement in both documents: "equal in every column except the
  maximum norm, which differs by 6e-12 relative", and say that the gate skips that column.

### 13. TR: "improves every error except E_R" is wrong for the translating droplet

- **Document, line:** TR 220-221.
- **Quoted text:** "On the stationary and the translating droplet it improves every error except
  E_R".
- **Evidence (MEASURED):** `droplet_decision.csv`, translating: E_R 2.03e-3 (signed distance)
  against 5.48e-4 (quadratic), a factor 3.7 better. Only the stationary E_R is worse (1.77 times).
- **Correction:** "except E_R of the stationary droplet".

### 14. Numbers in the prose without a table, and a hand-typed cost table

- **Document, line:** ms.tex 1494 ("97 % of the wall cells"), 939 ("1.15 to 1.29"), 1597-1598
  ("gives the errors of the unit-cube fit ... in every printed digit"), 1209-1210 ("1.6 times");
  TR 362-380 (table "cost").
- **Problem:** No table or CSV holds these numbers. The kept-value variant is not in
  `wall_symbol.csv`. The TR cost table is typed by hand; its uniform wall-clock times (101 s, 1608 s,
  FE host) are not in any CSV, and `amr_deformation.csv` holds other times for the same uniform
  rows (115 s, 1961 s, Lichtenberg).
- **Correction:** Put each number into a generated CSV, or cite the file that produces it. Generate
  the cost table and name the machine in the CSV column.

### 15. The oscillating-droplet read-outs are not defined, and one comparison crosses meshes

- **Document, line:** ms.tex 1794-1797, 1816-1818.
- **Quoted text:** "the period T_2 from the zero crossings of the deformation ... and the damping
  rate lambda of the amplitude"; "On the finest mesh, its damping rate is four times the rate ...,
  whereas the signed distance gave a rate close to it".
- **Problem:** "The deformation" and the fit of lambda (which amplitude, which window, which
  model) are not defined. The second sentence compares the quadratic function at N_f = 104 with
  the signed distance at N_f = 80. Also, ||v||_L2 of the oscillating droplet is a physical
  velocity and not an error, but the table lists it with the errors.
- **Correction:** Define the deformation measure and the fit. Compare at the same N_f (80: 26.9
  against 5.6 1/s).

### 16. "No clipping" while an uncounted safety cap is active in the code

- **Document, line:** ms.tex 674-677, 1391-1392, Table "method".
- **Quoted text:** "we use no slope limiter, no clipping to the range of the stencil values ... The
  implementation keeps a wide safety cap ..., We expect that the cap does not act for smooth fields,
  and we did not count its activity."
- **Problem:** The cap is a clip. The claim "without ... clipping" (Section 9) needs a count. This
  matters most where the field is not smooth on the mesh: the deformation flow at T/2, N = 32.
  Also a typo: "range, We".
- **Correction:** Count the cap activations in the runs (one counter in the log) and report that
  the count is zero, or state where the cap acts.

### 17. The stationary droplet: "none of them decreases" does not describe the data

- **Document, line:** ms.tex 1810-1812; TR 296.
- **Quoted text:** "none of them decreases with the resolution"; TR: "about 10^-8".
- **Problem:** The sequences are non-monotone. N_f = 80 is the largest value of the curvature, the
  velocity and the volume error, and N_f = 104 has the smallest velocity (1.00e-10 against
  3.46e-10 at N_f = 60). The TR value "about 1e-8" does not cover 6.9e-8 at N_f = 80.
- **Correction:** "they vary without a trend between 1e-11 and 1e-7".

### 18. Small textual errors

- ms.tex 1825-1826: a second, stray `\citep{slamr_tr}.` after the sentence ends gives
  "walls. [n]." in the PDF.
- ms.tex 676: "range, We" (comma for a full stop).
- ms.tex 1496: "dt = 2pi/(20.8 N)": the table gives 1500, 2125 and 3000 steps, i.e.
  dt = 2pi/(20.83 N) = 12 pi/(125 N); 20.8 x 72 = 1497.6.
- ms.tex 1777: "on 16 processes" for all droplets; the caption of the droplet table (1834) gives 32
  processes for the translating droplet at N_f = 104.

---

## Verdict

**Ready for the author's first revision: no.** Items 2, 3, 4, 12 and 13 are claims that the
authors' own CSV files contradict. They can be corrected in the text in a few hours, and the
author should not spend revision time on them. Items 5 and 7 need cheap runs (two uniform
translations, three signed-distance droplets on the current commit).

**The one change that matters most:** item 1. Either run the discriminating oscillating-droplet
case (the signed distance with the per-cell foot-point curvature at N_f = 80) or restrict the
main statement ("a quadratic level-set function can replace the signed distance") to the tests
that verify it. Then state in the abstract that, for the oscillating droplet, the signed
distance gives Lamb's damping and the quadratic function does not.
