# Referee report, results and consistency, version 3, round 2: technical

Documents, read on 2026-12-15:

- Pre-print `docs/sl-amr/sl-amr-article/ms.tex` (2019 lines; `_build/ms.pdf`, 25 pages, 12:42).
- Technical report (TR) `docs/sl-amr/sl-amr-technical-report/slAmrTechnicalReport.tex`
  (602 lines; PDF 8 pages, 12:47).
- Tables `docs/sl-amr/sl-amr-article/data/tables/*.{tex,csv}`, configurations
  `config/slAmr/qv*.yaml` (RESULT blocks), `STATUS.md` 11.49.

"ms" is the pre-print and "TR" is the report. Line numbers refer to the files above. An order
written "computed" is ln(E1/E2)/ln(h1/h2) from the .csv, done by the referee. No simulation
was run. The items are sorted by severity. Sections 2 to 8 of the pre-print were read only for
contradictions with the results.

---

1. **MAJOR. The pre-print describes an adapted deformation rung N_f = 256 that did not run, and
   it hides the trend of the coarsening error.**
   - ms 1786-1788: "with two levels on base meshes with 16, 32 and 64 cells per unit length,
     N_f in (64, 128, 256), and the comparison arm switches the coarsening off on the two
     coarser meshes". Caption ms 1804-1805: "16 processes (48 at N_f = 256)".
   - Problem: Table 8 has no N_f = 256 row. TR 322-323 and the TR study list (line 592,
     `qvAmrDeformationB64`, "not run") say that this rung did not run. The "48 processes"
     belong to the run that did not happen. The uniform N = 256 run (`qvDeformationN256`) used
     96 processes, and it is also not in Table 8.
   - The coarsening ratio grows with the resolution: 1.014 at N_f = 64, 1.114 at N_f = 128
     (`amr_deformation.csv`, final_ratio). The prediction in `qvAmrDeformationB64.yaml` records
     1.77 at N_f = 256 for the previous configuration. The text (ms 1793-1794, "grows by 11 %
     at N_f = 128") gives one number and no trend. A reader concludes that the effect is 11 %.
   - Correction: write "base meshes with 16 and 32 cells, N_f in (64, 128)" and remove
     "(48 at N_f = 256)" from the caption. Add one sentence: "The ratio increases from 1.01 at
     N_f = 64 to 1.11 at N_f = 128. With the previous configuration it was 1.77 at
     N_f = 256 (TR)." Put that number and its study into the TR. Alternatively, run
     `qvAmrDeformationB64` (TR 396: about two hours on the FE host).

2. **MAJOR. "Refinement ... does not change the error of an oscillating translation" has no
   uniform-mesh reference.**
   - ms 126-127 (abstract): "On adapted meshes, refinement and coarsening do not change the
     error of an oscillating translation". ms 1969-1970 (conclusions): "Refinement and
     coarsening leave the error of an oscillating translation unchanged". ms 1755-1757: "In the
     interior, refinement and coarsening are therefore exact for a quadratic psi, and the
     remaining error is the error of the departure point".
   - Problem: Table 7 compares coarsening on and off. It has no run on the uniform mesh of the
     finest cells (`qvAmrTranslation.yaml` has no uniform arm, and no qv study has one). So
     the data show "coarsening does not change the error", not "refinement does not change
     it". The second claim, that only the departure-point error remains, predicts second order
     at fixed Co. The observed orders are 1.89 at T/2 and 1.55 at T (computed from
     `amr_translation.csv`: 8.18e-5 to 2.20e-5, 3.27e-5 to 1.12e-5). The order 1.55 does not
     support "only the departure-point error remains".
   - Correction: either (a) run the uniform reference with the v3 method tokens at N = 64 and
     128 (the pattern is `amrDiagOscTranslationUniform3D.yaml`, a cheap kinematic run) and
     add a "uniform" row to Table 7; or (b) change the abstract and the conclusions to
     "coarsening does not change the error of an oscillating translation", and remove "the
     remaining error is the error of the departure point" from ms 1756-1757, or give the
     orders 1.9 and 1.5 next to it.

3. **MAJOR. The stationary droplet does not have "errors at the level of round-off". The
   pressure-jump error grows with the resolution, and neither document reports it.**
   - ms 1972-1973 (conclusions): "holds a stationary droplet at rest with errors at the level
     of round-off". ms 1878-1880: "Its curvature error, its volume error and its parasitic
     currents are at the level of round-off on every mesh". ms 129 (abstract): "the curvature
     error of a stationary droplet is about 10^-8".
   - Evidence (`droplets_stationary.csv`): E_dp = 5.13e-5, 6.34e-5, 7.22e-5 at
     N_f = 60, 80, 104. The table prints the order -0.62: the error grows. The pre-print prose
     and the TR do not mention E_dp of the stationary droplet. E_R = 9.3e-4 to 3.1e-4. The
     curvature error is 1.45e-8, 6.93e-8, 1.19e-8. That is not round-off: the static sphere
     gives 1e-11 (`static_both.csv`), and TR 226 calls 1e-7 "the exactness of the fit". The
     value is set by the foot-point tolerance (ms 1048-1053) and the written precision.
   - Correction: conclusions: "holds a stationary droplet at rest: the curvature error is
     below 1e-7, the parasitic currents below 1e-8 m/s, and the volume error below 1e-9. The
     pressure-jump error is 5e-5 to 7e-5 and grows with the resolution." Abstract: "below
     1e-7" instead of "about 10^-8". ms 1878-1880: replace "at the level of round-off" with
     "at the level of the tolerance of the foot-point iteration". Add one sentence on E_dp, or
     state that its cause is open (TR, open questions).

4. **MAJOR. The oscillating droplet has two more results that neither document states: the
   period moves away from Lamb's under refinement, and the volume error does not converge. The
   TR's first hypothesis has the wrong sign.**
   - ms 1882-1886 reports only the damping rate. TR 278: "The period deviates from Lamb's by
     -3.7 to -5.9 %". TR 282-284 (HYPOTHESIS): the per-cell curvature "weakens the restoring
     force of the mode n = 2".
   - Evidence (`droplets_oscillating.csv`): T_2/T_L - 1 = -0.0368, -0.0535, -0.0590 at
     N_f = 60, 80, 104. The error grows with the resolution, while the damping rate falls (44,
     27, 20 1/s). The volume error is 2.39e-3, 2.45e-3, 2.14e-3 (order 0.20 in the table). The
     stationary droplet has 1e-11. So the motion of the interface loses 0.2 % of the volume,
     independent of h.
   - The sign: a weaker restoring force lengthens the period. A stronger damping also
     lengthens it (omega_d^2 = omega^2 - lambda^2). The measured period is SHORTER than Lamb's
     (T_L = 8.23 ms, computed from ms 1861) and becomes shorter with refinement. So the data
     contradict the mechanism of TR 282-284 in its stated form.
   - Correction: ms, after "damped too strongly": "Its period is 3.7 to 5.9 % shorter than
     Lamb's, and the difference grows with the resolution. Its volume error, 0.2 %, does not
     converge." TR 4.2: state the trend and the volume error, and rewrite the hypothesis so
     that it explains a shorter period and a stronger damping together. The discriminating
     run (TR 389) stays valid.

5. **MAJOR. The translating droplet: "shape and volume converge with an order of about 1.4" is
   not supported. E_R measures its own bias, and the volume error stalls.**
   - ms 1886-1888: "The translating droplet keeps its shape and its volume, which converge
     with an order of about 1.4". TR 292-293: the same.
   - Evidence (`droplets_translating.csv`): E_v = 1.553e-4, 7.390e-5, 7.414e-5. The local
     orders are 2.58 and -0.01 (computed): the volume error stops falling between N_f = 80 and
     104. E_R = 9.48e-4, 5.48e-4, 4.36e-4, local orders 1.90 and 0.87. The least-squares slope
     1.4 hides both.
   - ms 1880-1882 states that E_R of a quadratic level-set function is the interpolation bias
     h^2/(8R^2). The translating E_R equals the stationary E_R within 1.5 % at N_f = 60 and 80
     (9.48e-4 against 9.34e-4; 5.48e-4 against 5.43e-4, `droplets_stationary.csv`). So by the
     pre-print's own argument, E_R of the translating droplet at N_f <= 80 is the bias and not
     the shape. Only at N_f = 104 is it larger (4.36e-4 against 3.07e-4).
   - The curvature error grows: order -0.57 in the table, not only "stays near 1e-3". The
     pre-registered read-out of the droplet ladder (order >= 1.5 for shape and curvature)
     FAILS for the translating droplet (`qvDropTransAmrN104.yaml`, RESULT). Neither document
     says so.
   - Correction: "The translating droplet keeps its volume within 1.6e-4. The volume error
     halves from N_f = 60 to 80 and does not fall from 80 to 104. E_R equals the bias of the
     stationary droplet up to N_f = 80. The curvature error grows from 1.0e-3 to 1.4e-3."
     In the TR, list the failed prediction among the deviations.

6. **MAJOR. The pre-print omits the cost of the adapted meshes. In the only same-machine
   comparison, the adapted mesh is slower than the uniform mesh.**
   - The pre-print gives only the cell fractions (ms 1755, 1889-1890; Tables 7 to 9). The
     introduction motivates adaptivity with the cells (ms 159-161). No sentence states a
     wall-clock time.
   - Evidence (`amr_deformation.csv`, wall_clock): adapted with coarsening 563 s against uniform
     115 s at N_f = 64 (4.9 times, with 85 % of the cells); 4608 s against 1961 s at
     N_f = 128 (2.3 times, with 37 % of the cells). At N_f = 64 coarsening almost doubles the
     time (563 s against 311 s) and saves 2 % of the cells (0.85 against 0.87). TR 110-111 and
     319-322: "2.2 to 2.9 times slower". `balance.csv`: load balancing gives a speed-up of 0.98
     to 1.06. The droplets have no valid comparison, because the uniform droplets ran on
     Lichtenberg (TR 377-379).
   - The droplet test is also weak as a test of the band. With n_b = 10 (ms 1213) and
     R/h = 10 to 17.3, the finest region covers the whole droplet interior and ten layers
     outside it, so the level edges never come near the interface in the stationary and
     oscillating cases. The 0.1 % agreement shows that far level edges do no harm. It does not
     show a saving.
   - Correction: add to Section 9.6: "On the same machine, the adapted mesh needed 2.3 to 4.9
     times the wall-clock time of the uniform mesh, because every step adapts the mesh and
     rebuilds the stencils (TR)." Add the cost to the limits in the conclusions (ms
     1979-1987).

7. **MAJOR (TR). The cost table of the TR has a number that no table file holds, and it
   contradicts the .csv.**
   - TR 325-339 (Table 8): "uniform & 128 & 1 & 1608". TR 110-111: "2.2 to 2.9 times
     slower ... with 37 to 44 % of its cells".
   - Evidence: `amr_deformation.csv` has wall_clock = 1961 s for the uniform N = 128
     (`qvDeformation`). The value 1608 is in no file under `data/tables/` and not in
     `STATUS.md`. The ratios 2.2 and 2.9 come from 1608 (3489/1608, 4608/1608). With the
     .csv value they are 1.8 and 2.3. The TR omits the rung N_f = 64 (4.9 times). The study
     list (TR 588) says that `qvDeformation` ran on Lichtenberg and on the FE host up to 128,
     so the two numbers probably come from two machines. The TR marks the cause ("because
     every step adapts the mesh ...", TR 320-322) as MEASURED, but no profile was taken.
   - Correction: generate the cost table with `make_sl_amr_v3_tables.py` from the .csv, with a
     machine column, both rungs, and the source of every wall-clock value. Mark the cause
     HYPOTHESIS, or measure the time per phase.

8. **MAJOR. The static ellipsoid: "second order" for the per-cell curvature and "exact" for the
   per-face curvature are both stronger than the data. The failed prediction is not stated.**
   - ms 1705-1707: "the linear interpolation between the foot points of the two cells of a face
     adds an error of second order". ms 1961-1962 (conclusions): "the curvature of the fit at
     the foot point on the interface recovers the curvature of a sphere exactly and of an
     ellipsoid with second order". ms 1707-1708: "The evaluation at the foot point of the face
     center ... is exact for the ellipsoid". TR 90-91 and 214-216: the same.
   - Evidence (`static_geometry.csv`, per cell, relative): L2 orders 3.67, 2.60, 1.56; L1
     orders 2.46, 2.29, 1.81 (computed). The finest L2 order is 1.56, and the trend falls.
     Table 6 prints the volume orders but no curvature orders, so the reader cannot see this.
     Per face (`static_both.csv`): 2.77e-8, 7.64e-9, 3.25e-9, 1.51e-9, orders 2.9, 1.8, 1.6.
     That is three orders above the sphere (1e-11) and h-dependent. ms 1052-1053 itself says
     "up to the tolerance of the iteration". `qvCurvatureEllipsoid.yaml` RESULT: the prediction
     (below 1e-6) FAILS for the per-cell row. Neither document says so.
   - The conclusions also give the wrong cause: the fit at the foot point is exact for the
     ellipsoid. The second-order part comes from the linear interpolation to the faces.
   - Correction: add the observed orders of E_kappa to `static_geometry.tex`. Write "the error
     falls with orders 3.7 to 1.6 (L2) and 2.5 to 1.8 (L1) on N = 32 to 128, not yet in the
     asymptotic range", or add N = 200. Write "exact up to the tolerance of the foot-point
     iteration (below 3e-8)" for the per-face evaluation. Conclusions: "the fit at the foot
     point gives the curvature of a quadric exactly; the linear interpolation to the faces adds
     an error that falls with an order of about two on the ellipsoid". Add the failed
     prediction to the TR deviations.

9. **MAJOR. The abstract and contribution (iv) give only the favourable coupled results. The
   stationary comparison is exact by construction.**
   - ms 227-230 (iv): "lowers the curvature error of a stationary droplet by four orders of
     magnitude against a signed distance, and the adapted mesh reproduces the errors of the
     uniform mesh of its finest cells." The abstract (ms 128-131) adds the over-damping, but
     not the non-converging translating curvature. The conclusions (ms 1976-1977) state both
     defects.
   - Problem: the initial psi of the stationary droplet is the quadratic sphere, which the fit
     reproduces exactly (ms 655-658), and the velocity stays near zero. So 1e-8 is the
     expected consistency result, not an accuracy gain on a general interface. The comparison
     on a moving interface gives a factor 16 (translating), and on the oscillating droplet the
     signed distance is better: damping 5.6 against 26.9 1/s, period -2.1 % against -5.3 %
     (`droplet_decision.csv`).
   - Correction: (iv): "... lowers the curvature error of a stationary droplet, whose
     quadratic level-set function the fit reproduces exactly, by four orders of magnitude, and
     of a translating droplet by a factor of 16; an oscillating droplet is damped more
     strongly than with a signed distance". Abstract: add "the curvature error of a
     translating droplet does not converge on the tested meshes".

10. **MAJOR. The signed-distance comparison changes more than one setting, and it compares two
    different norms.**
    - ms 1866-1874 and 1973-1974 attribute the factors to "the quadratic level-set function
      with the curvature at the foot point". TR Table 2 (lines 187-196).
    - Evidence: `dropDecStatAmrWall.yaml` against `qvDropStatN80Cell.yaml` also differ in
      `SL_RECONSTRUCTION` (`cubicLatticeWallTensor` against
      `cubicLatticeWallTensorKeptInflow`), in `FACE_CURVATURE_SOURCE` (`model` against
      `registered`), and in the commit (2026-12-12/14 against 4514efaf). For the translating
      droplet, psi has no prescribed inflow value (ms 1841-1842), so the two wall classes
      give different inflow data. TR 295-299 names exactly these inflow values as a candidate
      cause of the translating curvature floor. The header of `droplet_decision.tex` also
      says: E_kappa = kErrL2ForceFaces (face field over the force faces) for the quadratic
      runs, but kErrL2Band (cell field over the band cells) for the signed distance. The
      definition in ms eq. (26) is the face norm.
    - Correction: state both differences in the caption of TR Table 2 and in one sentence of
      ms 9.7. Better: re-run the three signed-distance arms on the same commit with
      `cubicLatticeWallTensorKeptInflow` and the face metric. TR 389 already plans a
      signed-distance run; make it this run.

11. **MINOR. Table captions miss the machine, the process count and the commit.**
    - ms 1896-1900 (Table 9): "two levels, 16 processes". `qvDropTransAmrN104.yaml` has
      `np: 32` (also `STATUS.md` 11.49 item 8). The adapted runs ran on the FE host (commit
      4514efaf) and the uniform runs on Lichtenberg (commit 60117359, TR 368). The ratio
      "adapted / uniform" thus compares two machines and two builds. Say so in the caption.
    - ms 1802-1805 (Table 8): uniform on Lichtenberg, adapted on the FE host (ms 1436-1438).
      Remove "(48 at N_f = 256)" (item 1).
    - ms 1761-1764 (Table 7): add "FE host".
    - ms 1713-1716 (Table 6): add "per-cell delivery (Section 6.2), one process".
    - ms 1559-1565 (Table 4): the three blocks come from three commits (header of
      `rotation_dt.tex`: 4435f37c, 4a946d2e, ad336930), and the third block uses the
      least-squares fit at the walls. Say "the third block: least-squares fit of the wall cell
      with the standard boundary data and the Gauss gradient".

12. **MINOR. A comparison arm with two settings, against the stated rule.**
    - ms 1431-1432: "A comparison arm changes one named setting of Table 2". ms 1549-1550:
      "With the standard boundary data and the Gauss gradient". The third arm of Table 4
      changes the wall fit and the velocity gradient, so the text cannot attribute its
      failure to the boundary data alone (ms 1551-1552 does).
    - Correction: write "Two comparison arms ... the third changes two settings", or add the
      arm "standard boundary data, velocity gradient of eq. (lsgrad)".

13. **MINOR. "Coarsening stays on ... because the droplets are not affected by it" has no run
    behind it.**
    - ms 1797-1798. No droplet ran without coarsening (TR study list 574-600).
    - Correction: "coarsening stays on in every run; with coarsening, the adapted droplets
      reproduce the uniform mesh within 0.1 % (Section 9.7)".

14. **MINOR. A number without a source.**
    - ms 940-941: "also with the kept values of a boundary without data, which grow by a factor
      of 1.15 to 1.29 per step only at Co = 1". Table 1 covers "exact inflow data" only
      (caption, ms 947), and `wall_symbol.csv` has no row for kept values. The TR does not
      contain 1.15 or 1.29.
    - Correction: add a row "tensor interpolant, kept values" to `wall_symbol.csv` and Table 1,
      or put the analysis and its script into the TR and cite it.

15. **MINOR. The Courant number of the droplets is not stated, and Section 5 misnames 0.0164.**
    - ms 940-942: "At the very small Courant number of a time step limited by the capillary
      constraint, a small growth per step remains". ms 1985-1986: "the droplets run at Courant
      numbers below the evaluated range".
    - Evidence (computed from ms 1378): dt = 7.05e-6 s at N_f = 80, so Co = 0.05 x 7.05e-6 /
      7.5e-5 = 0.0047 for the free stream of the translating droplet; 0.0041 to 0.0054 over
      N_f = 60 to 104. That is 3 to 4 times below 0.0164. The run has 2835 steps (TR 192).
    - Correction: Section 8: "Co is 0.004 to 0.005 in the translating droplet." Section 5:
      "At Co = 0.0164, the smallest Courant number of the analysis, ...".

16. **MINOR. The pointer "the provenance of every table" is not fulfilled.**
    - ms 1439-1440: "The technical report \citep{slamr_tr} gives the comparison runs, the
      controls and the provenance of every table."
    - The TR study list (574-600) has only the qv studies. It does not list
      `wallTensorRotationCellGradDt3D`, `wallTensorRotationDt3D`,
      `quadSphereRotationUniformDt3D` (Table 4), `exactShearWallN256` (Table 5) or
      `dropDec*AmrWall` (TR Table 2). The "97 %" of ms 1551 (32,256 of 33,280 wall cells,
      comment ms 1393) is not in the TR.
    - Correction: add these studies with machine, commit and state to the TR list, and the
      97 % with its source.

17. **MINOR (TR). Wrong table numbers of the pre-print.**
    - TR 235: "The pre-print gives the droplet ladders in its Table~7". The compiled pre-print
      has them in Table 9. TR 318: "Tables 5 and 6 of the pre-print". They are Tables 7 and 8
      (Table 5 is the shear and deformation ladder, Table 6 the static test).
    - Correction: refer by caption topic or fix the numbers after the last change of ms.

18. **MINOR (TR). The list of deviations is incomplete.**
    - TR 224-230 lists D2, D3 (E_R, damping) and D4.
    - Missing: D3 also fails on the period: -5.35 % against -2.13 %, 2.5 times
      (`qvDropStatN80Cell.yaml` RESULT; `droplet_decision.csv`). The static ellipsoid fails its
      prediction for the per-cell row (item 8). The droplet ladder fails its prediction for the
      translating droplet (item 5). TR 199-200, "it improves every error except E_R", is wrong
      for the translating droplet, where E_R improves too (5.48e-4 against 2.03e-3).
    - Correction: add the three failures, and write "except E_R of the stationary droplet".

19. **MINOR (TR). The factor 18 does not follow from the numbers given with it.**
    - TR 377-379: "differs between jobs of the same size by up to a factor of 18 (uniform
      droplets, 2667 to 18690 s for one run)". 18690/2667 = 7.0. The factor 18 is
      16569/912 (`droplets_stationary.csv` against `droplets_oscillating.csv`, uniform,
      N_f = 60): two different cases.
    - Correction: "from 912 s (oscillating) to 16569 s (stationary) at N_f = 60, a factor of
      18, for two cases of the same size and number of steps".

20. **MINOR. The kept inflow values: "equals" against "within 1 %".**
    - ms 1648-1649: "it equals the error with the exact values for N >= 64". TR 161-162:
      "within 1 %".
    - Evidence: `shearKeptInflow3D.yaml` RESULT, 5.48e-3 and 7.88e-4, against `qvShear`
      5.47e-3 and 7.88e-4 (`kinematic_ladders.csv`): within 0.2 %. The control quoted in the
      RESULT block is a third run (`paperShearUnitCube3D`).
    - Correction: write "within 0.2 %" in both documents.

21. **MINOR. Stale source comments in ms.**
    - ms 1390-1414 lists the sources of numbers that the prose no longer contains ("2.4e-9 h",
      "1e4 (two runs: 9.7e3, 1.5e4)", "deformation: orders 1.3 to 1.7", "2e-8, 1e-9; order
      1.9", "2.5e-3, 1.6e-3"). They are from versions 1 and 2. ms 1143-1144 is still valid.
    - Correction: replace the block by the sources of the version 3 numbers (97 %, 2.4 times,
      1.6 times, 3e-7, the TR).

---

## Checks that passed

All other numbers in the prose of Sections 9.1 to 9.7 agree with the .csv files: the
translation (below 1e-9, equal on 1 and 4 processes); the rotation (orders 2.00 in dt, 1.04 and
0.97 with the Gauss gradient, dt = 2 pi/(20.8 N), orders 2.0 and 2.1 in h); the shear flow
(orders 2.3, 2.1, 2.0 at T/2, 2.7 to 2.8 at T, 2.9 to 3.2 for the volume, the factor 48); the
deformation flow (1.9 at T/2, 1.7 at T, the factor 6); the static volume (second order);
Table 7 (8 to 28 % of the cells); Table 8 (within 0.1 %, 3.5 %, 11 %); the droplet setup (6.7
cells, one radius of travel, R/h = 10 to 17.3, dt one third of the Brackbill limit); the
decision factors (four orders, two orders, 16); the damping (four times 5 1/s); 88 % of the
cells; 3e-7 for load balancing. The TR factors 1.77, 4.8, "four to nine times" and the
kinetic-energy decay (about 27 and 6 1/s) agree with the data. All \citep{slamr_tr} pointers
except ms 1439-1440 (item 16) point to content that the TR has: the volume-fraction formulas
(TR appendix A), the guard 1.61/1.004 (TR 167-173), the kept values (TR 160-165), the decision
runs (TR Table 2), the signed-distance damping (TR 272-274), the load balancing (TR Table 7).

## Assessment

The kinematic part of the verification (Sections 9.1 to 9.4) is sound, and its numbers agree
with the table files. The problems are in Sections 9.5 to 9.7 and in the summary statements
built on them. The pre-print describes a rung that did not run (item 1) and claims an exactness
of refinement without a uniform reference (item 2). It calls a growing pressure-jump error
"round-off" (item 3). It omits two oscillating-droplet results that move away from the theory
(item 4). It reads a convergence order into a translating-droplet ladder whose shape metric is
its own bias and whose volume error stalls (item 5). It reports no cost, although the only
same-machine comparison shows the adapted mesh 2.3 to 4.9 times slower (items 6 and 7). It
claims second order and exactness on the static ellipsoid beyond what the orders show (item 8),
and the abstract and contribution (iv) give the favourable side of the coupled results only
(items 9 and 10). The TR is a useful companion, but it has one number without a source, wrong
table references, and an incomplete list of deviations. All MAJOR items except item 1 (the
optional N_f = 256 run) and item 2 (option a) are text corrections that need no new
simulation. Item 10 is best settled by the signed-distance run that the TR already plans.

**Verdict: yes after the MAJOR items.** The pre-print can go to the author for his first
revision when items 1 to 10 are corrected. The MINOR items can go in the same pass.
