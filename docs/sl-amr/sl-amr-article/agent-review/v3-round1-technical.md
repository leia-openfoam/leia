# Referee report, method part (Sections 1 to 8 and "Error measures"), version 3, round 1: technical

Manuscript: `docs/sl-amr/sl-amr-article/ms.tex`, read on 2026-12-15 (2101 lines). The file
changed while this review was written. The line numbers refer to that state: line 236 already
says "Co <= 0.3 in all runs, except the time-step study ... 0.36", and Section 7.1 already uses
n_g and n_t. Code: the tree `/home/tmaric/OpenFOAM/repos/leia-integration` at the commit
4514efaf. No simulation was run. Paths below are relative to the root of that tree.

Every item gives the line(s), a quote, the problem, the evidence and a correction. The items
are sorted by severity.

---

1. **MAJOR. The derivation of n_b contradicts Section 6.1. The band is one layer wider than its
   own argument needs.**
   Lines 1346-1348: "(a) A cell with 0 < alpha_c < 1 lies in the layers l <= 1. A cell that
   the interface cuts at a corner has no face with a sign change, but a point neighbor that has
   one."
   The problem: Section 6.1 computes a fractional volume fraction only in the narrow band
   N. That band holds the cells with a sign change across a face (lines 1016-1018). Lines
   1191-1192 say: "A cell that the interface cuts near a corner, without a change of sign
   across one of its faces, is not in N and keeps alpha_c in {0,1}". So every cell with
   0 < alpha_c < 1 is in N, and N is the seed (layer 0) of Section 7.1. The corner-cut cell
   of item (a) has alpha in {0,1} by the method's own rule. Item (a) therefore describes an
   exact volume fraction, not the one that the method computes.
   With the method's alpha, the count is: cut cells in l = 0, force faces reach l <= 1, the
   fits of these cells read l <= 2, and complete stencils need l <= 3. That gives
   2 + 1 + n_g + n_t, not 3 + 1 + n_g + n_t.
   Evidence:
   - `cases/default.parameter:721`: `NARROW_BAND signChange`.
   - `src/leiaLevelSet/narrowBand/signChangeNarrowBand.C:61,83`: `psi_c psi_k <= 0`.
   - The seed: `slInterfaceStencilRefinementBand.C:111-134`.
   - The hard-coded 3: `slInterfaceStencilRefinementBand.C:32`, `curvatureLayers_(3)`.
   - `computeCellFootPointEvaluatedFaceCurvature` (`stabilizedFootPointFaceCurvature.H:464-485`)
     takes as support cells the two cells of every face with `snGrad(alpha) != 0`.

   The extra layer is on the safe side, so no result changes. But Section 7.1 presents
   "follows from the stencils" as a contribution (abstract lines 122-123, item (v) line 226),
   so the argument must be correct.
   Correction, one of these two:
   - Derive (a) to (c) for the alpha that the method computes, and state n_b = 2 + 1 + n_g + n_t.
     Item (a) then reads "l = 0 (Section 6.1: a corner-cut cell keeps alpha in {0,1})".
   - Keep 3 and state why: "one layer of margin for a volume-fraction model that also cuts
     corner cells (e.g. pointSignChange)".

2. **MAJOR. The claim "the width follows from the stencils" is stronger than the evidence.**
   - Lines 122-123 (abstract): "a band of the finest cells whose width follows from the stencils
     of the surface-tension force".
   - Lines 226-227, item (v): the same claim.
   - Lines 1375-1382 against these: "The stencils do not fix this value ... We have no
     derivation of this count, and eq:band with n_g = 5 gives n_b = 10 layers."

   Half of n_b (n_g = 5 of 10) is an empirical value from one coupled run at one resolution.
   That run used an earlier configuration that is not the configuration of tab:method.
   `config/slAmr/amrTranslatingGuard5N104.yaml` (header and axes) used `CURVATURE_EXTENSION
   cellCentreInverse` (the parallel-surface correction), `SL_REFINEMENT_BAND interfaceStencil`
   (no wall zone) and the default profile. The current method uses `cellFootPointEvaluatedFace`,
   `interfaceStencilAndWalls` and `quadraticSphere` (`make_sl_amr_v3_configs.py:42,62,91`). The
   yaml also says that its prediction G1 "FAILS AS WRITTEN". The guard also hides a mechanism:
   cells that the run refines get values from the transfer, and these values reach the
   interface. That mechanism is not quantified.
   Correction:
   - In the abstract and in (v), write "whose width follows from the stencils of the
     surface-tension force plus an empirical guard of five layers".
   - In Section 7.1, state the configuration of the guard measurement: signed distance,
     parallel-surface curvature, band without wall zone.
   - State that the value is not re-measured for the configuration of tab:method, or re-measure
     it.

3. **MAJOR. The claim "the transfer and every operation across a change of the cell size are
   exact for a quadratic phi" does not hold for wall cells. The reset of the boundary unknowns
   at a mesh change is not described.**
   Lines 1312-1314: "every operation across a change of the cell size is exact for a
   quadratic phi". Lines 1444-1446: "Both relations in eq:transfer are therefore exact for a
   quadratic phi". Also lines 123-124 (abstract) and 227-229 (item (v)).
   The problem: the transfer stores g_c and H_c from `fit_->fitDerivatives`
   (`slQuadraticFitMeshTransfer.C:103-110`). `fit_` is the configured reconstruction
   `cubicLatticeWallTensorKeptInflow`, and that class does not override `fitDerivatives`
   (`cubicLatticeWallTensorReconstruction.H` declares none). A wall cell therefore transfers with
   the base least-squares fit. That fit reads the patch faces as data and drops the outflow
   faces (`slReconstruction.H:174-181`, `inflowOnly`). At an outflow wall it is rank-deficient
   and falls back to linear (eq:wall-dependence, `cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C:776-790`).
   At a kept-inflow (zero-gradient) wall it reads copies of the cell value. Neither is exact
   for a quadratic. The velocity transfer (`storeAverage`, same file, lines 178-243) uses the
   same fit.
   In addition, a wall cell that the mesh refines or merges does not keep its advected boundary
   values. `update()` sets them again from the boundary data (`cubicLatticeWallTensorReconstruction.H:36-42`,
   `.C:528-546`). For a kept-inflow patch that data is the linear extrapolation of
   `cubicLatticeWallTensorKeptInflowReconstruction.C:74-86`, not the kept value.
   With the wall zone, this happens to the whole zone at the step when the band first reaches
   a wall (lines 1389-1391).
   Correction:
   - Restrict the exactness statements to cells without a physical boundary face in their
     stencil.
   - Add one sentence to Section 7.3: at a change of the wall zone, the boundary unknowns are
     set again from the boundary data, and the transfer in a wall cell uses the least-squares fit.
   - Alternatively, implement `fitDerivatives` of the tensor interpolant at its center, which is
     exact for a quadratic, and keep the mapped boundary state where it is exact.

4. **MAJOR. The coupled solver clips the auxiliary density. The manuscript does not say so, and
   the clip breaks the consistency that it claims.**
   Lines 1533-1537: "an auxiliary equation for the density ... is solved with the same mass
   flux, so that the density in the time derivative and the mass flux in the convective term
   are consistent."
   The problem: METHOD_NS sets `MASS_FLUX_BOUND_RHO true` (`make_sl_amr_v3_configs.py:78`).
   After the solve, `rhoLENTEqn.H` clips rho to [rho2, rho1] cell by cell (lines 7-29 of
   that file). The repository records that the clip is necessary ("unbounded on its own") and
   that "that clip breaks the identity being enforced" (`cases/default.parameter:856-859`).
   Two further settings are not stated: the face density comes from the plane of the donor
   (upwind) cell (`MASS_FLUX_ALPHAF_SOURCE donorPlane`), and rho uses BDF2 (`RHO_DDT_SCHEME
   backward`).
   Correction:
   - State the clip and its effect: "where the solution leaves [rho^+, rho^-], rho is clipped,
     and the mass balance then holds only up to the clipped amount".
   - Report the clipped amount (`rhoClipL1`, which the solver computes) in the droplet runs.
   - Name the donor-plane face density and the BDF2 scheme for rho in Section 8 and in tab:method.

5. **MAJOR. The abstract and contribution (vi) quote results of a configuration that is not the
   one of tab:method.**
   Lines 127-133: "coarsening increases the error ... by up to a factor of 1.77 ... reproduce
   the errors of the uniform mesh within 0.1 % with 23 to 41 % of its cells, and load
   balancing leaves the results unchanged". Lines 230-232: item (vi).
   The problem: the configuration script gives the earlier deformation ratios as "before,
   interval 3 and the band without the wall zone: 1.02, 1.11, 1.77"
   (`workflow/scripts/make_sl_amr_v3_configs.py:314-315`). The droplet numbers come from the
   signed-distance runs with the parallel-surface correction. The runs of the current
   configuration (qvAmrDeformation*, qvDrop*) are still open: Sections 9.5 to 9.7 are \TBD.
   Correction: mark these sentences \TBD until the v3 tables exist, or say explicitly that they
   come from the earlier configuration.

6. **MAJOR. The curvature delivery is presented as decided, but the configuration marks it as
   provisional, and the argument for it has no evidence in the text.**
   - Lines 1217-1225: per-cell foot point, then linear interpolation to the faces, with the
     argument against the per-face alternative.
   - Lines 1528-1529 (second difference) and line 1620 (tab:method "curvature: foot point").
   - Line 1237: "tab:droplet-decision compares it with the foot point".

   The problem:
   - `make_sl_amr_v3_configs.py:91`:
     `CURVATURE = "cellFootPointEvaluatedFace"   # PROVISIONAL until the decision runs
     qvDrop*N80* (D4)`.
   - The table of those decision runs is empty (\TBD at line 2003).
   - The quantitative argument (face-to-face jump 4.9e-3/1.3e-3/3.2e-4 against
     0.137/0.072/0.035, `stabilizedFootPointFaceCurvature.H:418-428`) was measured on an
     exact-signed-distance circle in 2D. The text does not give it.
   - Line 1237 says the table compares the parallel-surface correction with the foot point.
     But the caption of tab:droplet-decision (lines 2008-2011) and the decision runs compare
     the per-cell and the per-face foot point (signed-distance runs only as the reference).

   Correction:
   - Keep Sections 6.2 and 8 and tab:method conditional until D4 is decided.
   - Give the measured face-to-face variation, with the case and the resolution, as the
     evidence for the per-cell variant.
   - Make line 1237 and the caption of tab:droplet-decision describe the same comparison.

7. **MAJOR. The stability statements in the introduction and the overview cover more than the
   evaluation, and the droplet runs lie outside the evaluated Courant range.**
   Lines 216-218, item (ii): "finds no amplified mode in the interior of a lattice of cubes for
   Courant numbers below one". Line 433 has the same claim.
   The problem: lines 679-681 state what was evaluated: two velocity directions (a mesh axis
   and the body diagonal) and 0.0164 <= Co <= 0.95.
   The droplet runs have a much smaller Courant number. dt = 0.010861 s (h/0.01 m)^{3/2}
   and U = 0.05 m/s give Co ~ 5.4e-3 at N_f = 60 and ~ 4.1e-3 at N_f = 104 (translating droplet).
   The stationary droplet has Co near zero. In tab:wall-symbol, the growth of the tensor rows
   increases as Co decreases (< 1e-14 for 0.1-0.75, 2.6e-4 at 0.0164). So the value below
   0.0164 is not known.
   Correction:
   - In (ii) and on line 433, write "for velocities along a mesh axis and along the body
     diagonal and 0.0164 <= Co <= 0.95".
   - Add an evaluation at the Courant number of the droplets (about 4e-3), or state that the
     droplet runs lie outside the evaluated range.

8. **MAJOR (wrong number). The comparison of the kept inflow values uses the wrong reference.**
   Lines 934-937: "the kept values give the shape error of the exact inflow values within
   1 % for N >= 64, and 2.3 times that error at N = 32".
   The problem: 2.32 is the ratio to the zero-gradient control `paperShearUnitCube3D`
   (`config/slAmr/shearKeptInflow3D.yaml`, RESULT: "ratios 2.32, 1.00, 1.01" against "control
   3.92e-2, ..."). It is not the ratio to the exact inflow values.
   The ratio to the exact inflow values (`exactShearWall3D.yaml`, quadratic, at T: 3.723e-2,
   5.474e-3, 7.876e-4) is 9.11e-2 / 3.723e-2 = 2.45 at N = 32. At N >= 64 it is 1.001 and
   1.000, so the "within 1 %" part is correct.
   Correction: write "2.4 times that error at N = 32", or name the zero-gradient control as the
   reference of 2.3.

9. **MINOR. The description of the foot-point search and of its fallback is incomplete. The
   fallback can act in the support cells.**
   Line 1211: "which a Newton iteration finds". Line 1220: "A cell in which the Newton iteration
   does not converge keeps kappa_c."
   The problem: the code (`cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C:1090-1183`)
   does three steps:
   - a Newton projection onto the zero set;
   - alternating tangent-plane and surface projections with a parabola correction (a
     Hartmann-type closest-point iteration, tolerance 1e-6 x stencil radius);
   - a trust-region test: it rejects a foot point with |d_Sigma| > stencil radius = sqrt(3) h
     (line 1177).

   The cell-center curvature kappa_c is first order (line 1209). The fallback therefore puts a
   first-order value into the face field. A support cell (a cell with a face across which alpha
   changes) can lie up to about 2h from the interface: an N cell is within h, and its face
   neighbor is h further. That is beyond sqrt(3) h, so the fallback can act. The code also
   finds a stationary point of the distance, not with certainty the closest point.
   Correction:
   - Describe the algorithm and the two fallback conditions: no convergence, or the foot point
     outside the trust region.
   - Report the fallback count that the solver writes ("with no converged foot -> cell-centre
     fallback") for the droplet runs.

10. **MINOR. The symbol kappa_{Sigma,c} has two meanings, and the condition for the
    parallel-surface correction is too narrow.**
    - Eq. (parallel-inverse) (line 1230) defines kappa_{Sigma,c} as the corrected value.
    - The caption of fig:curvature (lines 1288-1290) uses it for "the fit evaluated there", i.e.
      kappa_c(d_Sigma).
    - Line 1237: "The correction holds only if phi is a signed distance".

    The relation k/(1 + d k) holds whenever the level set through x_c is parallel to Sigma
    (phi = f(signed distance)). The quadratic sphere satisfies this, because its level sets are
    concentric spheres (line 1208).
    Correction:
    - Give the foot-point value its own symbol, e.g. kappa_c^Sigma := kappa_c(d_Sigma).
    - Write "holds only if the level sets of phi are parallel surfaces of Sigma, e.g. for a
      signed distance".

11. **MINOR. The wall-normal Courant limit is stated as enforced but is not. The wall stability
    table does not cover the inflow rule of the method.**
    Lines 925-926: "We therefore limit the wall-normal Courant number at an inflow wall to 1/2."
    Lines 944-949: "For 0.1 <= Co <= 0.75 ... we find no growth".
    The problem:
    - No code limits or checks this Courant number. `advanceBoundary` (`cubicLatticeWallTensorReconstruction.C:584-749`)
      and `evaluateRaw` (:569-581) extrapolate the interpolant without a test.
      `slCorrector::footRadiusGuard` warns only beyond sqrt(3) h.
    - For 0.5 < Co_n <= 0.75, tab:wall-symbol analyses a model that the implementation does not
      run (caption, lines 963-964).
    - Tab:method uses `cubicLatticeWallTensorKeptInflow`, but the table analyses exact inflow
      data only. The header of that class (lines 30-35) cites `wall_edges_corners.py --inflow
      kept`: no growth for Co <= 0.75 at an edge and a corner, and growth 1.15-1.29 per step at
      Co = 1. The manuscript does not report this.

    Correction:
    - Write "the method is valid only for a wall-normal Courant number of at most 1/2 at an
      inflow wall, which Co <= 0.36 satisfies". Or add a check.
    - Add the kept-inflow row to tab:wall-symbol.
    - Limit the stability sentence to Co_n <= 1/2.

12. **MINOR. The Courant number in the text is not the one that controls the runs.**
    Line 433 defines Co := ||v|| dt/h. The kinematic solver sets dt from OpenFOAM's Courant
    number, 0.5 sum_f |F_f| dt / |Omega_c| = (|v_1| + |v_2| + |v_3|) dt / h on a cube
    (`applications/solvers/leiaSemiLagrangeLevelSetFoam/leiaSemiLagrangeLevelSetFoam.C:80`).
    "CFL 0.3" in the configurations is therefore this sum. For the rotation it gives
    ||v|| dt/h = 0.21. For the coarsest step of the time-step study the sum is 0.50 and the
    norm is 0.36 (line 237).
    Correction: say in Section 4 or at tab:method that the time step uses OpenFOAM's Courant
    number, which bounds the Co of line 433 from above.

13. **MINOR. The curvature and the transport at a wall use different polynomials.**
    - Lines 118-119 (abstract): "The same polynomial provides the curvature".
    - Lines 207-208: "the compact quadratic polynomial that transports phi also differentiates it".
    - Lines 1212-1214: "If phi is quadratic in the stencil, the fit reproduces it".

    A tensor wall cell is transported with I_c (`evaluateRaw`, `cubicLatticeWallTensorReconstruction.C:569-581`).
    Its curvature comes from `curvatureAtFootPoint`, which uses `fitDerivatives` of the base
    least-squares fit P_c (`cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C:1468-1481`).
    At an outflow wall or a kept-inflow wall, P_c is not exact for a quadratic (see item 3).
    Correction: limit the claim to cells without a physical boundary face in the stencil, and
    say that the curvature at a wall is not exact. Alternatively, derive g and H at a wall from
    I_c.

14. **MINOR. tab:method does not give the complete configuration, and it refers forward to an
    equation.**
    Lines 1606-1625: the caption says "The configuration of the method in every test".
    These settings are not in the table:
    - the kept-inflow rule (`cubicLatticeWallTensorKeptInflow`);
    - the boundary faces as data at inflow and no-flow faces only, for the cells that keep the
      fit (`SL_STENCIL_BOUNDARY_FACES inflowOnly`);
    - the trace velocity reconstruct(phi) (`projectedFlux`);
    - the safety cap of line 683;
    - the foot-point tolerance and the trust region (item 9);
    - the coupled settings of METHOD_NS: three outer correctors with re-advection,
      `rhoLENT`, `donorPlane`, the density bound and upwind momentum convection.

    Line 1615 cites eq:quadratic-ellipsoid, which line 1842 defines in a later subsection.
    Line 1589: "meshes of cubes with the edge length h = 1/N" is not true for the droplets
    (6 mm box, h = 0.006 m / N_f).
    Correction: add the missing rows, or a second block for the coupled solver; define both
    level-set functions before the table; write "h = L/N with the domain edge L".

15. **MINOR. The pressure tolerance is described as absolute.**
    Line 1545: "the pressure is solved to an absolute tolerance of 10^{-9}".
    The problem: `tolerance 1e-09` in OpenFOAM applies to the residual normalized by
    sum(|A x - A xbar| + |b - A xbar|). It is not an absolute residual.
    `cases/stationaryDroplet3D/system/fvSolution.template:76-84`: GAMG, `relTol 0.01`, and
    `relTol 0` in `p_rghFinal`.
    Correction: "to a normalized residual of 10^{-9} (OpenFOAM's tolerance), with relTol 0 in
    the final corrector and 0.01 before it".

16. **MINOR. The wall zone does not always have one level.**
    Lines 1387-1388: "The zone has one level, and no wall cell has a cell of another level in
    its stencil."
    The problem:
    - The zone level is the largest target of the zone cells only
      (`slInterfaceStencilAndWallsRefinementBand.C:46-65`). The comment at lines 44-45 of that
      file says "or present level, so that the zone is not coarsened under a part that is
      still refined", but the code does not do this.
    - When the band leaves the walls, the 2:1 rule of blastAMR can block a merge in part of the
      zone. The zone then holds two levels for some steps.
    - Wall cells with a stencil of two sizes fall back to the least-squares fit (lines 927-928).
      `buildWall` logs their count.

    Correction: write "the zone has one target level", and report the logged count of the wall
    cells without the tensor interpolant in the adapted runs. Alternatively, implement what the
    comment says.

17. **MINOR. The count of the coarser layers differs from the code.**
    Lines 1368-1369: "the same count of layers of every coarser level surrounds the region of
    the next finer level".
    The problem: the code uses D[k] = D[k-1] + (n_b + 1) 2^k (`slInterfaceStencilRefinementBand.C:139-144`),
    i.e. n_b + 1 layers of each coarser level, before the near-side test (:213).
    Correction: state the count that the code uses, or change the code.

18. **MINOR. The restricted datum of an incomplete parent is not described.**
    Lines 1398-1411: "the mean of the eight children at the center x_p of their parent ...
    M_p = (h_l/4)^2 I".
    The code handles a parent with fewer present children (some refined again). It places the
    datum at the centroid of the present children and uses their own second moment
    (`cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C:426-469`).
    Correction: add one sentence. With two levels and 2:1 balance this case can occur at a
    level-2 edge.

19. **MINOR. The sentence on the mapping of the phase fields is garbled, and the density is not
    a phase value.**
    Lines 1458-1460: "so that the volume fraction and the density are 0 or 1 and a phase value
    in those cells, and their mapping is exact".
    With `rhoLENT`, rho is the solution of its own equation (item 4). It is not alpha rho^- +
    (1 - alpha) rho^+.
    Correction: "so that alpha is 0 or 1 in those cells and the density is that of one phase up
    to the error of the density equation; the mapping of alpha is exact".

20. **MINOR. Some symbols have two or more meanings.**
    - The letter l: the refinement level (h_l, line 1323); the Lagrange basis ell_i (line 892);
      the sorted vertex values ell_1..ell_4 (line 1029); the reference length ell = 0.01 m
      (line 1543); the layer l (line 1340).
    - k: the stencil index (eq:lsq); the principal curvatures k_i (line 1227).
    - g: the gravity g (bold), the fit gradient g_c and g_w.
    - L: the finest level L and the norms L_p.

    Correction: use separate symbols, e.g. L_ref for the reference length and phi_(i) for the
    sorted vertex values.

21. **MINOR. Some definitions in "Error measures" are not stated or not logical.**
    - Line 1655: "The level-set function is not a signed distance, so that the deviation of
      ||grad phi|| from one is not an error, and we report no maximum norm." The second clause
      does not follow from the first.
    - Lines 1631-1635: E_g and E_v share one label eq:Eg.
    - Lines 1637-1638: E_phi is an unweighted cell mean. On an adapted mesh, S = C (and possibly
      W) mixes cells of different sizes.

    Correction: give the reason for no L_inf on its own (it does not converge on unstructured
    meshes); give each quantity its own label; for S = C on adapted meshes, use volume weights
    or restrict S to the finest level.

---

## Overall assessment of the method part

The core of the method is correct as written: the anchored quadratic fit, the unit-cube
operator, the departure point, the tensor-product wall interpolant with its Lagrange basis, the
restricted row, the transfer formulas, the curvature of the fit, the parallel-surface inverse
and the tetrahedron fractions. I checked the equations by hand and checked the tetrahedron
formulas numerically.

The code matches the description in the departure point, the unit-cube fit, the kept-inflow
rule, the per-cell foot-point curvature with linear interpolation, the iterated coupling with
extrapolated velocity, the velocity transfer and the initial adaptation.

The weaknesses are mostly claims of generality:

- The band width is said to follow from the stencils. Its derivation contradicts the
  volume-fraction section (item 1), and half of the width is an empirical guard from an older
  configuration (item 2).
- "Every operation across a change of the cell size is exact for a quadratic" is not true in
  wall cells, and the reset of the boundary unknowns at a mesh change is not described (item 3).
- "Consistent mass flux" omits a density clip that breaks the consistency (item 4).
- The abstract and contribution (vi) quote numbers of a superseded configuration (item 5).
- The curvature delivery is presented as decided while the configuration marks it as
  provisional (item 6).

None of these invalidates the uniform-mesh, interior part of the method. But the AMR and wall
claims must be restricted to what the code does, or the code must be brought to the claims,
before the verification results are attached to them. The coupled part is described at the
right level of detail, except for the density bound and the donor-plane face density.
