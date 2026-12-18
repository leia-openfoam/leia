#!/usr/bin/env python3
"""Write every study config of the pre-print verification (version 3, 2026-12-15) from ONE
method definition.

    python3 workflow/scripts/make_sl_amr_v3_configs.py [--check]

The supervisor, 2026-12-15: "make sure we are everywhere using quadratic level set function
and our best curvature model. we need to have the same setup of the method for all
verification cases, and not method parameters adjusted for a study."

THE METHOD (one dictionary, METHOD_SL below, used by every study of the pre-print):
  * the quadratic level set (PROFILE quadraticSphere, or quadraticEllipsoid for the
    ellipsoids), never the signed distance;
  * the unit-cube fit with the tensor wall treatment, whose inflow rule keeps the boundary
    value where the case gives no datum (cubicLatticeWallTensorKeptInflow; on a patch that
    fixes the value it is the class cubicLatticeWallTensor), the boundary faces as data at
    inflow only, the foot taylorCellGradient, no limiter, no bound, no clipping, the phase
    indicator of Detrixhe and Aslam, CFL 0.3 (the global default of cases/default.parameter);
  * on an adapted mesh: blastAMRgraded, two levels, the band interfaceStencilAndWalls with
    5 guard layers, the quadratic-fit transfer, adaptation in every step, coarsening on,
    load balancing on (imbalance 0.2);
  * in the coupled solver: the curvature CURVATURE (set below after the decision runs
    qvDrop*, both arms written while it is open) delivered through the registered face field.

PROBLEM DATA (case, resolution, end time, velocity, boundary data of psi, the time step of a
time-step study) varies per study. A comparison arm (no coarsening, one level, a uniform
mesh, a second curvature model in the decision runs) changes exactly one named token and says
so in its study name. --check verifies that the method tokens of every written config equal
METHOD_SL (and METHOD_NS for the coupled solver) except the named arm tokens, and that the case
renders every method token of the config (NOT_READ_BY_SOLVER lists the documented exceptions);
it exits non-zero otherwise.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "config", "slAmr")

# The level-set method, shared by EVERY study.
METHOD_SL = {
    "ADVECTION": "semiLagrangian",
    "SL_SCHEME": "pointValue",
    "SL_RECONSTRUCTION": "cubicLatticeWallTensorKeptInflow",
    "SL_FOOT_INTEGRATOR": "taylorCellGradient",
    "SL_STENCIL": "point",
    "SL_STENCIL_BOUNDARY_FACES": "inflowOnly",
    "SL_LIMITER": "none",
    "SL_VALUE_BOUND": "none",
    "SL_CLIP": "false",
    "SL_SOURCE": "none",
    "SDPLS_SOURCE": "noSource",
    "SOURCE_SCHEME": "explicit",
    "PHASE_INDICATOR": "detrixheAslam",
}
# The kinematic solver only (the coupled solver has its own trace velocity and time step).
METHOD_KIN = {
    "SL_TRACE_VELOCITY": "projectedFlux",
    "FLUX_PROJECTION": "none",
    "CFL": "0.3",
}
METHOD_AMR = {
    "DYNAMIC_MESH": "blastAMRgraded",
    "SL_REFINEMENT_BAND": "interfaceStencilAndWalls",
    "SL_REFINEMENT_BAND_GUARD_LAYERS": "5",
    "SL_MESH_TRANSFER": "quadraticFit",
    "AMR_ADAPT_INTERVAL": "1",
    "AMR_UNREFINE": "true",
    "AMR_BALANCE": "yes",
    "AMR_ALLOWABLE_IMBALANCE": "0.2",
}
METHOD_STATIC = {"DYNAMIC_MESH": "staticMesh", "SL_MESH_TRANSFER": "none"}
# The coupled solver (the configuration of the droplet runs since 2026-12-12, dropDec*).
METHOD_NS = {
    "SURFACE_TENSION_FORCE": "reconstructedCurvature",
    "FACE_CURVATURE_SOURCE": "registered",
    "MASS_FLUX": "rhoLENT",
    "MASS_FLUX_ALPHAF_SOURCE": "donorPlane",
    "MASS_FLUX_ALPHAF_TIME_LEVEL": "new",
    "MASS_FLUX_BOUND_RHO": "true",
    "MASS_FLUX_PROJECT": "false",
    "MOMENTUM_DDT_SCHEME": "backward",
    "RHO_DDT_SCHEME": "backward",
    "MOMENTUM_DIV_SCHEME": "upwind",
    "N_OUTER_CORRECTORS": "3",
    "PSI_OUTER_CORRECTORS": "yes",
    "CAPILLARY_FORCE_CENTRING": "endStep",
    "CAPILLARY_DT_COEFF": "0.010861",
    "PSI_FILTER": "none",
    # Supervisor 2026-12-15: one face viscosity for every case (cases/default.parameter).
    "VISCOSITY_FACE_MODEL": "geo_lin",
}
# Method tokens that a solver does not read, so its cases need not render them (2026-12-15).
# Every other method token of a config MUST be rendered by the case: an unrendered token is
# silently replaced by a code default (the face viscosity of the 3D droplets until 2026-12-15).
NOT_READ_BY_SOLVER = {
    # the coupled solver has only the semi-Lagrangian transport
    "leiaSemiLagrangianLevelSetTwoPhaseFoam": {"ADVECTION"},
    # the static curvature gate transports nothing
    "leiaTestMeanCurvature": {"SL_FOOT_INTEGRATOR", "SL_SOURCE", "SL_TRACE_VELOCITY",
                              "FLUX_PROJECTION", "CFL"},
    "leiaSemiLagrangeLevelSetFoam": set(),
}
# The two foot-point curvature models of the decision runs; CURVATURE is the adopted one.
CURVATURE_ARMS = {"Cell": "cellFootPointEvaluatedFace", "Face": "footPointEvaluatedFace"}
CURVATURE = "cellFootPointEvaluatedFace"   # PROVISIONAL until the decision runs qvDrop*N80* (D4)

# Tokens that an arm may change (and then names in its study name).
ARM_TOKENS = {"AMR_UNREFINE", "AMR_MAX_LEVEL", "REFINE_LEVELS", "DYNAMIC_MESH",
              "SL_MESH_TRANSFER", "CURVATURE_EXTENSION", "FACE_CURVATURE_SOURCE", "PROFILE",
              "MOMENTUM_DIV_SCHEME", "N_OUTER_CORRECTORS", "PIMPLE_RESIDUAL_CONTROL_FILE",
              "OUTER_U_TOL", "OUTER_P_TOL", "CAPILLARY_DT_COEFF", "GEOMETRY_FIT"}


# RESULT blocks (MEASURED 2026-12-15), appended to the headers of the named studies.
RESULTS = {}
_DEC = """RESULT (MEASURED 2026-12-15, FE host, tree leia-amr-qv, 16 ranks; tables droplet_decision,
static_both of docs/sl-amr/sl-amr-article/data/tables):
  D1 FAIL for the arm Face: the three per-face runs DIVERGED (stationary step 1716 of 3544,
     oscillating 3004 of 3544, translating 2778 of 2835). The arm Cell completed all three.
  D2 NOT APPLICABLE as written: with the quadratic level set the curvature error at t = 0 is the
     exactness of the fit (1.3e-7), so the ratio T / t = 0 says nothing (deviation recorded in
     STATUS 11.49). Absolute error at T, translating, Cell 1.14e-3 against 1.04e-2 (signed
     distance, parallel-surface correction; both the face norm of the force).
  D3 Cell: stationary curvature 6.9e-8 (6.2e-4, face norm), parasitic currents 6.5e-9 (1.7e-6) m/s,
     pressure jump 6.3e-5 (5.3e-4), volume 1.9e-10 (6.2e-7); FAIL on E_R 5.43e-4 (3.07e-4,
     1.77 times): E_R is the linear interpolation of the zero crossings of a quadratic, the
     same value at t = 0. Oscillating: damping 26.9 1/s against 5.6 1/s (4.8 times) FAIL,
     period -5.4 % against -2.1 %.
  D4: neither arm passes; by the written rule the supervisor decides. The arm Cell is used in
     version 3 (the only one that completes), with the over-damping stated as a limitation."""
for _t in ("Stat", "Osc", "Trans"):
    for _a in ("Cell", "Face"):
        RESULTS[f"qvDrop{_t}N80{_a}"] = _DEC
_LAD = """RESULT (MEASURED 2026-12-15; adapted FE host, uniform Lichtenberg; tables droplets_*):
  adapted / uniform within 0.1 % in every metric above round-off at N = 60 and 80: PASS.
  Orders over the adapted ladder: stationary E_R 2.0 (measurement bias), curvature, volume and
  parasitic currents at round-off (no order); oscillating damping 44, 27, 20 1/s (Lamb 5 1/s);
  translating E_R 1.4, volume 1.4, curvature error 1.0e-3 to 1.4e-3, not converging: the
  prediction (order at least 1.5 for shape and curvature) FAILS for the translating droplet."""
for _t in ("Stat", "Osc", "Trans"):
    for _n in ("AmrN60", "AmrN104", "UniN60", "UniN80"):
        RESULTS[f"qvDrop{_t}{_n}"] = _LAD
    RESULTS[f"qvDrop{_t}AmrN60NoBalance"] = """RESULT (MEASURED 2026-12-15, FE host): largest relative change of the
metrics above 1e-7: stationary 2.0e-9, oscillating 1.8e-9, translating 2.5e-7: PASS. Wall clock
with / without balancing 917 / 928, 990 / 1049, 1765 / 1734 s."""
RESULTS["qvShear"] = """RESULT (MEASURED 2026-12-15): bit-identical to exactShearWall3D on N = 32, 64, 128 in every
column except one row of L_INF_E_PSI (6.2e-12 relative): PASS."""
RESULTS["qvDeformation"] = """RESULT (MEASURED 2026-12-15, Lichtenberg and FE): shape and volume errors equal to
paperDeformationUnitCube3D in every printed digit: PASS (within 10 %)."""
RESULTS["qvDeformationN256"] = RESULTS["qvDeformation"]
RESULTS["qvRotationDtIdentity"] = """RESULT (MEASURED 2026-12-15, Lichtenberg): E_L1 2.5908730266232e-4 against
2.5908730266214e-4 (FE, wallTensorRotationCellGradDt3D), E_ALL_L2 equal to 11 digits: PASS."""
for _n in ("72", "102", "144"):
    RESULTS[f"qvRotationN{_n}"] = """RESULT (MEASURED 2026-12-15, Lichtenberg): orders 2.00 (E_L1, E_L2 interface cells) and
2.09, 2.08 (wall cells): PASS."""
RESULTS["qvTranslationExactSerial"] = """RESULT (MEASURED 2026-12-15, FE host): E_ALL_L1 and E_ALL_L2 below 1e-9 h at N = 32 and 64,
serial and 4 ranks equal in every printed digit: PASS."""
RESULTS["qvTranslationExactNp4"] = RESULTS["qvTranslationExactSerial"]
RESULTS["qvAmrTranslation"] = """RESULT (MEASURED 2026-12-15, FE host): shape error at T 3.27e-5 (N_f 64), 1.12e-5 (128), the
same with and without coarsening: PASS."""
RESULTS["qvAmrTranslationNoCoarsening"] = RESULTS["qvAmrTranslation"]
RESULTS["qvAmrDeformationB16B32"] = """RESULT (MEASURED 2026-12-15, FE host): shape error at T / uniform 1.014 (N_f 64), 1.114 (128)
with coarsening, 1.001 and 1.000 without: PASS (bound 1.3). The rung N_f = 256
(qvAmrDeformationB64) did not run."""
RESULTS["qvAmrDeformationNoCoarseningB16B32"] = RESULTS["qvAmrDeformationB16B32"]
for _s in ("qvCurvatureSphere", "qvCurvatureEllipsoid"):
    RESULTS[_s] = """RESULT (MEASURED 2026-12-15, FE host): sphere relative curvature error below 1.3e-11 (both
deliveries); ellipsoid per face below 2.8e-8, per cell 3.3e-2 to 9.0e-4 (second order): the
prediction (below 1e-6) holds for the per-face row and FAILS for the per-cell row on the
ellipsoid. Volume fraction second order: PASS."""

RESULTS["qvDropOscN80SDCell"] = """RESULT (MEASURED 2026-12-15, FE host): damping rate 29.4 1/s (quadratic, per cell 26.9; signed
distance, parallel-surface 5.6), period -6.2 %. Within 1.5 times the quadratic arm: the CURVATURE
DELIVERY (per-cell foot point) causes the over-damping, the quadratic level set does not. PASS of
the prediction as written."""
_MATRIX = """RESULT (MEASURED 2026-12-15, FE host, 3544 steps each): damping rate (1/s) / period against Lamb /
volume error: quadratic + per-cell, upwind, 3 outer 26.9 / -5.35 % / 2.45e-3; limitedLinearV 1
25.9 / -4.97 % / 2.57e-3; linearUpwind 27.5 / -4.79 % / 2.50e-3; outer loop converged to 1e-7
(3470 steps converged in 4 to 10 iterations, 74 steps at the cap of 30) 26.9 / -5.35 % /
2.45e-3, the 3-iteration values in every printed digit; signed distance + parallel-surface,
upwind 5.6 / -2.13 %, limitedLinearV 1 4.0 / -2.25 %. O1, O3, O4 FALSIFIED as causes: neither the
convection scheme nor the outer loop moves the per-cell arm by more than 4 %. O2 MISSED its
prediction (4.0, 29 % below 5.6): upwind adds about 1.6 1/s on the signed-distance arm."""
for _a in ("CellLLV", "SDLLV", "CellConv", "CellLU"):
    RESULTS[f"qvDropOscN80{_a}"] = _MATRIX
_DTRES = """RESULT (MEASURED 2026-12-15, FE host, 7088 steps each): half time step: quadratic + per-cell 25.6 1/s
(full step 26.9), period -5.87 %, volume error 2.55e-3; signed distance + parallel-surface 4.4 1/s
(full step 5.6), period -2.28 %, volume error 3.41e-3. T1: the excess over Lamb changes 21.9 ->
20.6 1/s (-6 %), within 10 %: the over-damping is a SPATIAL error of the per-cell curvature
delivery, not an error of the time discretization. T2 MISSED its prediction (4.4, 21 % below 5.6).
DERIVED: both arms lose about 1.2 to 1.3 1/s with half the step, a time-discretization part common to
both, against a spatial excess of about 20 1/s that only the per-cell delivery has."""
for _a in ("CellDtHalf", "SDDtHalf"):
    RESULTS[f"qvDropOscN80{_a}"] = _DTRES
_HFS = """RESULT (MEASURED 2026-12-15, FE host, serial, row solverCellFootEvalFace, relative L2 at
N = 32, 50, 80, 128): signed-distance sphere, base 1.20e-1, 7.48e-2, 4.89e-2, 3.03e-2 (orders 1.06,
0.90, 1.02); cubicLatticeHessianFoot 1.99e-2, 8.45e-3, 3.57e-3, 1.36e-3 (orders 1.92, 1.83, 2.05),
22 times below the base at N = 128. Signed-distance ellipsoid, base 1.71e-1 ... 4.89e-2 (orders
0.73, 1.02, 0.95); corrected 9.54e-2, 3.36e-2, 1.18e-2, 5.11e-3 (orders 2.34, 2.22, 1.78), 9.6
times below. S1 PASS. Quadratic ellipsoid: the corrected row equals the base (qvCurvatureEllipsoid)
to 12 digits at every N. S2 PASS."""
for _a in ("qvCurvSDSphereBase", "qvCurvSDSphereHF", "qvCurvSDEllipsoidBase", "qvCurvSDEllipsoidHF",
           "qvCurvEllipsoidHF"):
    RESULTS[_a] = _HFS
_ENRES = """RESULT (MEASURED 2026-12-15, FE host, 3544 steps each). E1 PASS: every column of the earlier runs
equal (compare_metrics_csv --tol 0). E2: at t = 24.9 ms, viscous work / momentum loss (face form, in
which the pressure does no work) / kinetic-energy peaks over three periods: quadratic + per cell
9.1e-10 / 7.6e-10 J / fall 2.8 times; signed distance + parallel surface 1.02e-9 / 9.8e-10 J / fall
1.15 times; signed distance + per cell 1.09e-9 / 8.9e-10 J / fall 2.9 times. The damped arms lose
NOT more energy in the flow than the undamped arm: (b) is excluded, the excess loss is in the
capillary force, (a). The surface energy sum |grad alpha| V is too coarse for the budget of the
force (the total energy grows in the first 0.75 ms), so the size of (a) is the remainder. Side
result: the momentum loss is about as large as the viscous work in every arm."""
for _a in ("CellE", "SDE", "SDCellE"):
    RESULTS[f"qvDropOscN80{_a}"] = _ENRES
RESULTS["qvShearBfInclude"] = RESULTS["qvShearBfInflowOnly"] = """RESULT (MEASURED 2026-12-15, FE host): every
column of the metrics CSV equal (compare_metrics_csv --tol 0), although inflowOnly dropped 8836
boundary-face entries from 1024 cells. The wall-tensor reconstruction does not read those entries
(its wall cells use the tensor interpolant). The earlier studies on 3Dshear stand; 3Ddeformation and
ellipsoidDroplet3D use the same class (DERIVED: they stand too)."""
_HFCR = """RESULT (MEASURED 2026-12-15, FE host, partial: to 10 ms): the over-damping is gone, but the
drop GAINS energy: kinetic-energy peaks 3.62e-9 -> 3.72e-9 J (quadratic), the prolate extreme at 8 ms
is +1.33 a0; capillary work 6.6e-9 J at 10 ms (per cell 2.7e-9, signed distance + parallel surface
3.8e-9); the mean face curvature drifts to 2077 at 3.6 ms (per cell 2009) and its standard deviation
doubles. C1 and C2 FAIL as a fix (energy growth). The capillary work over a cycle depends on the
first-order Hessian term at the foot point, and the correction reverses its sign."""
RESULTS["qvDropOscN80CellHF"] = RESULTS["qvDropOscN80SDCellHF"] = _HFCR
for _t in ("Stat", "Osc", "Trans"):
    RESULTS[f"qvDrop{_t}N80SD"] = """RESULT (MEASURED 2026-12-15, FE host): the same values as dropDec*AmrWall (2026-12-12) in every
printed digit (face-norm curvature error: stationary 6.16e-4, translating 1.04e-2, nine times the
quadratic arm; oscillating damping 5.6 1/s)."""
RESULTS["qvDropOscN80QuadPS"] = """RESULT (MEASURED 2026-12-15, FE host, cde78528): damping rate 2.70 1/s (per cell 26.9, signed
distance + parallel surface 5.6, Lamb 5.0), period -2.1 % of Lamb, volume error 3.6e-3. Below 10 1/s: the
pre-registered read-out PASSES, so the evaluation of the fit away from its centre causes the over-damping.
The drop now damps LESS than Lamb (prolate peaks decay at 2.3 1/s, kinetic-energy peaks 3.42 -> 3.33e-9 J
in 20 ms). Capillary work per unit fall of a^2 (S = W_cap/(a0^2 - a^2)) in the first 2 ms: per cell
0.599, 0.591, 0.585 at 0.5, 1, 2 ms; signed distance 0.610, 0.613, 0.643; this arm 0.615, 0.617, 0.657,
and 0.701 at 3 ms. The per-cell force does 4 to 9 % less work for the same fall of the mode amplitude
(the over-damping); the parallel-surface force does 2 to 9 % more (the under-damping). The static
error of the parallel-surface map on the quadratic ellipsoid (qvCurvatureEllipsoid,
solverCellCentreInverse) is 3.6e-2 at N 80, order 0.9 (per cell 1.9e-3, order 1.6 to 2.6)."""
RESULTS["qvDropStatN80QuadPS"] = """RESULT (MEASURED 2026-12-15, FE host, 84191f10): curvature error kErrL2ForceFaces/kappa at T
4.9e-8 (per cell 6.9e-8), parasitic currents l2|U'| 7.6e-9 (per cell 6.5e-9), shape and volume errors
equal to the per-cell arm to three digits. P1 PASSES."""
RESULTS["qvDropTransN80QuadPS"] = """RESULT (MEASURED 2026-12-15, FE host, 84191f10): curvature error kErrL2ForceFaces/kappa at T
1.57e-3 against 1.14e-3 per cell (+38 %): P2 FAILS on the curvature. Shape error 5.76e-4 (per cell
5.48e-4, +5 %: within 10 %), volume error 2.8e-5 (per cell 7.4e-5, lower). Not in the read-out:
parasitic currents l2|U'| 1.54e-4 (per cell 1.23e-4, +25 %), pressure-jump error 2.6e-4 (per cell 8.4e-5,
3.1 times). Every step completes."""
RESULTS["qvDropOscAmrN60QuadPS"] = """RESULT (MEASURED 2026-12-15, FE host, b953fea0): damping rate 4.27 1/s (per cell 44.2), period
-1.3 % of Lamb, volume error 4.7e-3. Within 2.5 to 7.5 1/s: this rung PASSES. N_f = 80 (qvDropOscN80QuadPS,
uniform mesh) gives 2.70 1/s, inside the band by 0.2 1/s. The rate FALLS with refinement (4.27, 2.70)
where the per-cell rates fall towards Lamb from above (44.2, 26.9, 20.0)."""
RESULTS["qvDropOscAmrN104QuadPS"] = """RESULT (MEASURED 2026-12-15, FE host, b953fea0): damping rate 3.06 1/s (per cell 20.0), period
-2.5 % of Lamb, volume error 2.8e-3. This rung PASSES. The ladder 4.27, 2.70, 3.06 1/s (N_f = 60, 80
uniform, 104) is inside 2.5 to 7.5 on every rung, below Lamb's 5.0 on every rung, period within 3 %."""
RESULTS["qvDropOscN80CellFields"] = RESULTS["qvDropOscN80QuadPSFields"] = """RESULT (MEASURED 2026-12-15, FE host, d4cc92ad; analysis 4d1ad82e: osc_field_slices.py,
curvature_on_state.sh, static_capillary_power.py, axisym_reference_curvature.py; figures and the report
in docs/sl-amr/sl-amr-technical-report/data/figures/osc_fields_*).
  R1 PASSES: S = 0.59905, 0.59121, 0.58457 (per cell) and 0.61456, 0.61664, 0.65733 (parallel surface)
     at 0.5, 1, 2 ms, equal to the adapted runs in every printed digit.
  R2 PASSES: on the t = 0 state of this drop, G = diag(-2,1,1), the per-cell power is 0.13 % below the
     exact curvature (per face 2e-8, parallel surface +0.23 %). The force is right at t = 0.
  R3 as written is FALSIFIED: on the transported psi of the per-cell run, the per-cell and the per-face
     foot-point deliveries stay within 4.4 % of each other (-0.13, -0.47, -0.04, +2.1, +4.4 % of the
     reference power at 0, 0.5, 1, 2, 3 ms). The gap that grows is between the two FOOT-POINT
     deliveries and the CELL-CENTRE deliveries (parallel surface, stabilized foot face).
  Against a curvature that does not come from the fit (a Legendre series r(theta), l <= 8 and 12, fitted
  to the zero crossings of psi; exact surface-of-revolution curvature; its own error 1e-3 to 2e-3 at
  t = 0), the power error in units of the t = 0 power is: per cell -0.2, -0.4, -2.1, -6.9, -9.4 %;
  parallel surface +0.1, +1.9, +2.5, +2.2, +0.4 % at 0, 0.5, 1, 2, 3 ms. The foot-point deficit grows as
  the deficit of S grows; the parallel-surface error stays bounded. Force-weighted relative L2
  curvature error at 3 ms: foot point 2.4e-2, parallel surface 1.4e-2.
  Fields: the per-cell curvature alternates by +-100 1/m (5 %) between neighbouring cells on the
  oblique part of the interface from 0.5 ms on (rms scatter about a smooth fit 52 to 65 1/m against 32
  to 47 parallel surface); at the same place the velocities of the arms differ by 0.03 m/s (half the
  largest mode velocity) and the band vorticity per unit mode strength stays at 4.0 to 4.8 (parallel
  surface falls from 5.2 to 3.1). The interior flow is the linear mode in both arms (non-mode
  kinetic energy inside below 2e-3 of the mode)."""
for _t in ("Osc", "Stat", "Trans", "Transl", "Rot"):
    for _w in ("Before", "After"):
        RESULTS[f"qvGateTpl{_t}{_w}"] = """RESULT (MEASURED 2026-12-15, FE host, same binaries; Before on the templates of 4d1ad82e,
After on 50766fe1): every column of every metrics CSV is equal at tolerance 0 in all five cases (46, 46,
46, 55, 12 steps). PASS: the template change is inert and no study of the pre-print is re-run. Deviation
from the written read-out: the banners differ in two more lines than the case path and the PID, and only
in the label of the value: "viscosity face model geo_lin (default)" -> "geo_lin" (the three droplets) and
"slValueBound none (from clipToStencilBounds false)" -> "none" (translating droplet)."""
RESULTS["qvAmrTranslationUniform"] = """RESULT (MEASURED 2026-12-15, FE host): shape error at T/2 and T equal to the adapted runs
(with and without coarsening) in every printed digit at N = 64 and 128: PASS."""
_FCRES = """RESULT (MEASURED 2026-12-16, FE host, cc7e3dce, 16 ranks; foot_centred_screen_eval.py). All three runs
complete; 78 to 86 of about 6850 foot-point curvatures per update (1.1 to 1.3 %) come from the base fit, below
the 5 % limit, so the arms test the class. S2 FAILS: kErrL2ForceFaces/kappa at T 1.78e-1 (per cell 6.9e-8),
l2|U'| 1.05e-2 m/s (per cell 6.5e-9), pressure-jump error 2.4e-2 (6.3e-5), shape error 1.6e-2 (5.4e-4),
volume error 1.2e-3 (1.9e-10). Time history: the curvature error and l2|U'| grow together by a factor 10 per
250 steps (1.76 ms, rate 1.3e3 1/s, 1.0093 per step) from step 300 to step 1500 and saturate near 300 1/m and
1e-2 m/s after step 2000; the per-cell arm stays at 1e-9 m/s. The coupled loop with this delivery is UNSTABLE.
At the end state the error has no cell-to-cell pattern (39 % of the neighbour pairs opposite, correlation with
(-1)^(i+j+k) below 0.01) and no low spherical mode (correlations below 0.08); that state has saturated, so the
linear mode is not observed (no fields were written during the growth). S3 FAILS: kErrL2ForceFaces/kappa at T
1.70e-1 (per cell 1.14e-3), shape error 6.5e-2 (5.5e-4, 119 times), volume error 3.3e-3 (7.4e-5), l2|U'|
1.1e-2 m/s. S1 NOT READ: damping rate 11.5 1/s (between the support limit 10 and the falsification limit 20),
period -7.3 % (fails the 3 % of a delivery pass), and the run carries the same instability (l2|U| over the run
1.3e-2 against 3.7e-3 per cell), so the rate is not a measurement of the damping. Energy record up to 2 ms, where
the instability is still small: S = Wcap/(a0^2-a^2) 0.597, 0.599, 0.593 at 0.5, 1, 2 ms (per cell 0.599,
0.591, 0.585; parallel surface 0.615, 0.617, 0.657): no large part of the missing capillary power comes back."""
for _t in ("Osc", "Stat", "Trans"):
    RESULTS[f"qvDrop{_t}N80FootC"] = _FCRES
_FCWRES = """RESULT (MEASURED 2026-12-16, FE host, binaries cc7e3dce, 16 ranks; foot_centred_diag_post.sh,
face_curvature_pattern.py). W1 PASS: every column of the adapted arm equals the screen's first 1134 rows at
tolerance 0. W2: the uniform arm grows like the adapted arm; l2|U'| doubles every 0.5 ms from t = 1 ms on, rate
1.30e3 1/s (adapted) and 1.35e3 1/s (uniform) between 1.5 and 7.5 ms, within 4 %: the mesh adaptation is NOT the
cause. W3 (delivered face curvature kappaStableFootFace of the uniform arm, growing part e_f(t) - e_f(0.5 ms),
about 12 900 active faces): NOT cell-to-cell (opposite-sign tangential neighbours 0.01 at 1 ms rising to 0.40,
correlation with (-1)^(i+j+k) below 0.02); NOT a low mode (all correlations 0.23 or less; an l = 1 part grows to
-0.19 along z at 8 ms); at the LOCALIZED limit (largest 1 % of the faces carry 0.49 to 0.55 of sum e^2 from 2.5 to
6 ms). Located: 51 % of the active faces join one cell whose foot point lies in the cell itself and one whose foot
point lies in another cell (where the class fits another cell's 27 data); these faces carry 0.60 to 0.81 of sum
e^2 from 1.5 ms on, rms 2.1 to 2.5 times that of the faces whose two cells both use their own data (0.38 of the
faces, 0.11 to 0.25 of sum e^2). The written cell field kappa is the cell-centre curvature without extension
and does not show the delivered value (identical at every time)."""
for _a in ("Adapted", "Uniform"):
    RESULTS[f"qvDiagStatFootC{_a}"] = _FCWRES
_HTRES = """RESULT H0-H2 (MEASURED 2026-12-17, FE host, tree leia-amr-ht at 9042a03d, scripts hessian_trilinear_*).
H0 PASS: every column of every metrics CSV of qvGateHtInert{Osc,Trans} equals qvGateZsInert{Osc,Trans} at tolerance 0.
H1 PASS (row solverCellFootEvalFace, relative L1 / L2 at N = 32, 50, 80, 128): signed-distance sphere L2 7.03e-3,
2.93e-3, 1.14e-3, 4.73e-4 (orders 1.96, 2.00, 1.88), 64 times below the base and 2.9 times below HessianFoot
(1.36e-3) at N = 128; signed-distance ellipsoid L2 8.84e-2, 1.65e-2, 6.41e-3, 2.53e-3 (orders 3.76, 2.02, 1.98),
19 times below the base and 2.0 times below HessianFoot (5.11e-3); quadratic ellipsoid: E_L1 and E_L2 identical to
the base at every N, the force-weighted L2 differs by 1.1e-10 relative at N = 128 (round-off). The static test
calls update once, so the log has no counts there. H2 PASS: serial against 4 ranks, kErrL2ForceFaces 6.5e-10,
kappaMeanForceFaces 0, l2MagUPrime 8.2e-9, m2CosCoefficient 1.5e-10 relative at most (base control: 6.9e-10, 0,
1.9e-8, 0); 1936 of 2480 evaluations with convex weights, 544 (22 %) with an extrapolating direction, none from the
base fit, on both decompositions."""
for _a in ("qvCurvSDSphereHT", "qvCurvSDEllipsoidHT", "qvCurvEllipsoidHT", "qvGateHtInertOsc",
           "qvGateHtInertTrans", "qvGateHtSerialOsc", "qvGateHtNp4Osc"):
    RESULTS[_a] = _HTRES
_ZSGRES = """RESULT (MEASURED 2026-12-17, FE host, tree leia-amr-zs at 1bc93844, scripts zero_set_class_gate_*).
G0 PASS: every column of every metrics CSV of qvGateZsInert{Osc,Trans} equals qvGateTpl{Osc,Trans}After at
tolerance 0. G3 PASS: kErrL2ForceFaces and kappaMeanForceFaces identical, l2MagUPrime 5.7e-9 and m2CosCoefficient
1.4e-10 relative at most; 2496 of 2496 evaluations from the zero-set paraboloid on both decompositions; the twelve
columns that differ (mass residual, clip fraction, divergence near zero) differ as much in the base delivery's own
control (qvGateFcSerialBaseOsc against qvGateTplOscAfter). G1 FAILS AS WRITTEN on power: the class against the Python
arm +0.93/+0.94, +1.16/+0.94, +0.93/+0.61, +0.12/+0.00, -0.56/-0.98 % of the initial power at 0, 0.5, 1, 2, 3 ms
(0.32 and 0.42 %-points at 1 and 3 ms, threshold 0.3); the L2 about the mean agrees within 2 % at every state
(1.60e-3, 3.56e-3, 5.29e-3, 8.95e-3, 1.06e-2 against 1.61e-3, 3.51e-3, 5.29e-3, 9.00e-3, 1.05e-2). Face values
differ by 0.3 to 5.0 1/m rms (the origin and the block-edge triple, named in the header)."""
for _a in ("InertOsc", "InertTrans", "SerialOsc", "Np4Osc"):
    RESULTS[f"qvGateZs{_a}"] = _ZSGRES

COMMON_HEADER = """# ============================================================================
# PRE-PRINT VERIFICATION, version 3 (2026-12-15). WRITTEN BY
# workflow/scripts/make_sl_amr_v3_configs.py -- edit the script, not this file.
# Supervisor, 2026-12-15: the quadratic level set and the best curvature model everywhere,
# the same method setup for every verification case, no method parameter set per study.
# The method tokens below are METHOD_SL (+ METHOD_KIN, METHOD_AMR or METHOD_STATIC, or
# METHOD_NS) of the script; only problem data and the named arm tokens differ per study.
"""


def yaml_list(v):
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(f"'{x}'" for x in v) + "]"
    return f"['{v}']"


def write(name, case, solver, np_, mode, axes, header, keep="last", runtime=600,
          setfields="-alphaName alpha"):
    lines = [COMMON_HEADER.rstrip("\n")]
    if name in RESULTS:
        header = header.rstrip("\n") + "\n" + RESULTS[name]
    for h in header.strip("\n").splitlines():
        lines.append("# " + h if h else "#")
    lines.append("# " + "=" * 76)
    lines += [f"study_name: {name}", f"case: {case}", "mesh: hex", f"mode: {mode}",
              f"np: {np_}", f"solver: {solver}", "theme: sl-amr",
              f"solve_runtime: {runtime}", f'setfields_args: "{setfields}"',
              "axes_override:"]
    for k, v in axes.items():
        lines.append(f"  {k}: {yaml_list(v)}")
    lines += ["collapse_other_axes: true", "export_slides: false",
              f"keep_fields: {keep}", "studies_dir: studies/slAmr", ""]
    path = os.path.join(OUT, name + ".yaml")
    with open(path, "w") as fh:
        fh.write("\n".join(lines))
    return path, axes


def kin(extra_method, problem):
    axes = dict(METHOD_SL)
    axes.update(METHOD_KIN)
    axes.update(extra_method)
    axes.update(problem)
    return axes


def ns(curv, problem, adapted=True):
    axes = dict(METHOD_SL)
    axes.update(METHOD_NS)
    axes["CURVATURE_EXTENSION"] = curv
    if adapted:
        axes.update({k: v for k, v in METHOD_AMR.items()})
        axes["REFINE_LEVELS"] = "2"
    else:
        axes["DYNAMIC_MESH"] = "staticMesh"
    axes.update(problem)
    return axes


DROP_PROBLEM = {
    "stationaryDroplet3D": ("Stat", {"PROFILE": "quadraticSphere", "DOMAIN_LENGTH": "0.006",
                                     "END_TIME": "0.025", "WRITE_INTERVAL": "0.0025"}),
    "oscillatingDroplet3D": ("Osc", {"PROFILE": "quadraticEllipsoid", "DOMAIN_LENGTH": "0.006",
                                     "END_TIME": "0.025", "WRITE_INTERVAL": "0.0025"}),
    "translatingDroplet3D": ("Trans", {"PROFILE": "quadraticSphere", "DROPLET_OFFSET_X": "-1.5e-3",
                                       "DOMAIN_LENGTH": "0.006", "END_TIME": "0.02",
                                       "WRITE_INTERVAL": "0.002", "TRANSLATION_SPEED": "0.05"}),
}

DECISION_HEADER = """THE CURVATURE DECISION RUNS (supervisor 2026-12-15: "start the token change and the six runs").
Question: with the quadratic level set, which foot-point curvature model is the method's
curvature? Arms: Cell = cellFootPointEvaluatedFace (the fit curvature at the foot point of
each support cell, then interpolated to the faces), Face = footPointEvaluatedFace (per
face). Both deliver the face field kappaStableFootFace (FACE_CURVATURE_SOURCE registered).
Reference: the signed-distance runs dropDec*AmrWall (cellCentreInverse, same mesh, same
solver settings, 16 ranks, FE host, 2026-12-12/14).
PRE-REGISTERED READ-OUT (2026-12-15, before the run), every gated metric at T:
  D1  all six runs complete.
  D2  translating droplet: the curvature error at T is at most 3 times its t = 0 value in at
      least one arm (signed distance: 19.7 / 20.2 times). FALSIFIED above 10 times in both.
  D3  stationary and oscillating droplet: shape, volume, pressure-jump and curvature errors,
      the period and the damping within 1.5 times of the signed-distance runs.
  D4  the adopted model is the arm that passes D2 and D3 with the smaller translating
      curvature error at T; if neither passes D2, the arm with the smaller growth, and the
      supervisor decides."""


def main(check=False):
    written = []
    # ---------------------------------------------------------------- decision runs
    for case, (tag, prob) in DROP_PROBLEM.items():
        for arm, curv in CURVATURE_ARMS.items():
            p = dict(prob, N_CELLS="80")
            written.append(write(f"qvDrop{tag}N80{arm}", case,
                                 "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel",
                                 ns(curv, p), DECISION_HEADER,
                                 setfields="-alphaName alpha.water"))
    # ---------------------------------------------------------------- droplet ladders
    if CURVATURE is not None:
        for case, (tag, prob) in DROP_PROBLEM.items():
            for n, adapted in (("60", True), ("104", True), ("60", False), ("80", False)):
                mesh = "Amr" if adapted else "Uni"
                p = dict(prob, N_CELLS=n)
                np_ = 32 if (tag == "Trans" and n == "104" and adapted) else 16
                written.append(write(
                    f"qvDrop{tag}{mesh}N{n}", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                    np_, "parallel", ns(CURVATURE, p, adapted=adapted),
                    f"""The droplet ladder of the method (curvature {CURVATURE}, adopted by the decision runs
qvDrop*N80*). Rungs N = 60, 80, 104 on the adapted mesh (N = 80: qvDrop{tag}N80<arm>), the
uniform mesh at N = 60 and 80 (DYNAMIC_MESH staticMesh is the arm token).
PREDICTION: adapted / uniform within 1 % in every gated metric at N = 60 and 80; observed
order of the shape error and of the curvature error over the adapted ladder at least 1.5.""",
                    setfields="-alphaName alpha.water", runtime=900))
            p = dict(prob, N_CELLS="60")
            axes = ns(CURVATURE, p)
            axes["AMR_BALANCE"] = "no"
            written.append(write(
                f"qvDrop{tag}AmrN60NoBalance", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16,
                "parallel", axes,
                """Control arm of qvDrop*AmrN60: AMR_BALANCE no (no redistribution of the cells).
PREDICTION: every gated metric within 1e-4 relative of the balanced run; the balanced run is
not slower.""", setfields="-alphaName alpha.water", runtime=900))
    # ---------------------------------------------------------------- round-3 arms
    _R3 = """ROUND-3 ARMS (2026-12-15, after the referee report v3-round3-referee.md): the comparison arms on
the commit of the quadratic runs, scored with kErrL2ForceFaces. SD = signed distance with the
parallel-surface correction (the arm of version 2, only PROFILE and the curvature tokens differ
from the method); SDCell = signed distance with the per-cell foot-point curvature (the
discriminator of the over-damping of the oscillating droplet).
PREDICTION (oscillating): if the damping rate of SDCell is within 1.5 times the SD arm, the
level-set function causes the over-damping; if it is within 1.5 times the quadratic arm
(26.9 1/s), the curvature delivery does. FALSIFIED if it lies between both bounds."""
    for case, (tag, prob) in DROP_PROBLEM.items():
        p = dict(prob, N_CELLS="80", PROFILE="signedDistance")
        axes = ns("cellCentreInverse", p)
        axes["FACE_CURVATURE_SOURCE"] = "model"
        written.append(write(f"qvDrop{tag}N80SD", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", axes, _R3, setfields="-alphaName alpha.water"))
    p = dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80", PROFILE="signedDistance")
    written.append(write("qvDropOscN80SDCell", "oscillatingDroplet3D",
                         "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel",
                         ns("cellFootPointEvaluatedFace", p), _R3,
                         setfields="-alphaName alpha.water"))
    _OSC = """THE OVER-DAMPING MATRIX (supervisor 2026-12-15: "look into the convective schemes used, it
could be that Gauss upwind is causing overdamping"; "First time step may require many more
iterations to recover Young-Laplace pressure ... look into the residuals"). Oscillating droplet,
N_f = 80, the method except the named tokens. Known: quadratic + per-cell 26.9 1/s, signed distance
+ per-cell 29.4, signed distance + parallel-surface 5.6, Lamb 5.0; all with Gauss upwind and three
outer iterations. MEASURED before the run: the outer-iteration residual histories of the three arms
are equal (median remainder after iteration 3: Ux 5e-9, p_rgh 1e-7; step 1: Ux 1e-4, p_rgh 2e-5).
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  O1/O4 (quadratic + per-cell, limitedLinearV 1 / linearUpwind gradU): if upwind causes the
     over-damping, the damping rate falls below 10 1/s. FALSIFIED (upwind is not the cause) if it
     stays above 20 1/s.
  O2 (signed distance + parallel-surface, limitedLinearV 1): the control of O1; the scheme effect
     on a correct arm. PREDICTION: within 20 % of 5.6 1/s.
  O3 (quadratic + per-cell, upwind, outer loop converged to 1e-7 in U and p_rgh, at most 30
     iterations): if the unconverged outer loop causes it, below 10 1/s. FALSIFIED above 20 1/s."""
    pq = dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80")
    psd = dict(pq, PROFILE="signedDistance")
    for name, prob, curv, extra in (
            ("qvDropOscN80CellLLV", pq, "cellFootPointEvaluatedFace", {"MOMENTUM_DIV_SCHEME": "limitedLinearV 1"}),
            ("qvDropOscN80SDLLV", psd, "cellCentreInverse", {"MOMENTUM_DIV_SCHEME": "limitedLinearV 1",
                                                              "FACE_CURVATURE_SOURCE": "model"}),
            ("qvDropOscN80CellConv", pq, "cellFootPointEvaluatedFace",
             {"PIMPLE_RESIDUAL_CONTROL_FILE": "residualControl.on", "N_OUTER_CORRECTORS": "30",
              "OUTER_U_TOL": "1.0e-7", "OUTER_P_TOL": "1.0e-7"}),
            ("qvDropOscN80CellLU", pq, "cellFootPointEvaluatedFace", {"MOMENTUM_DIV_SCHEME": "linearUpwind gradU"})):
        axes = ns(curv, prob)
        axes.update(extra)
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", axes, _OSC, setfields="-alphaName alpha.water"))
    _DT = """THE TIME-STEP DISCRIMINATOR of the over-damping (2026-12-15, after the matrix
qvDropOscN80{CellLLV,SDLLV,CellConv,CellLU} excluded the convection scheme and the outer loop).
Oscillating droplet, N_f = 80, the method except CAPILLARY_DT_COEFF halved (0.010861 -> 0.0054305,
twice the steps). Known at the full time step: quadratic + per-cell 26.9 1/s, signed distance +
parallel-surface 5.6 1/s, Lamb 5.0. The excess damping rate of the per-cell arm is 21.9 1/s.
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  T1 (quadratic + per-cell): if the over-damping is an error of the time discretization (a lag or a
     lead of the force against the interface), the excess changes by at least 30 % (below 15.3 or
     above 28.5 1/s excess). If it is a spatial error of the curvature delivery at fixed h, the
     excess stays within 10 % (19.7 to 24.1 1/s excess, rate 24.7 to 29.1 1/s).
  T2 (signed distance + parallel-surface): the control. PREDICTION: within 10 % of 5.6 1/s."""
    for name, prob, curv, extra in (
            ("qvDropOscN80CellDtHalf", pq, "cellFootPointEvaluatedFace", {}),
            ("qvDropOscN80SDDtHalf", psd, "cellCentreInverse", {"FACE_CURVATURE_SOURCE": "model"})):
        axes = ns(curv, dict(prob, CAPILLARY_DT_COEFF="0.0054305"))
        axes.update(extra)
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", axes, _DT, setfields="-alphaName alpha.water"))
    _EN = """THE ENERGY RECORD of the over-damping (2026-12-15, supervisor: "implement the energy record and
rerun"). The arms qvDropOscN80{Cell,SD,SDCell} again, on the commit with the energy columns of the
droplet metrics (kineticEnergy, surfaceEnergy, capillaryPower{Face,Cell}, viscousDissipation and
their time integrals). Known: the over-damping is a spatial error of the per-cell delivery (not
the convection scheme, the outer loop or the time step).
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  E1: every column of the earlier run is equal (compare_metrics_csv --tol 0, timing skipped).
  E2: the energy lost over the first period, Delta E = E(0) - E(T_1), E = kineticEnergy +
     surfaceEnergy, splits into the viscous work and a remainder (numerical dissipation). The
     part of the DIFFERENCE between the per-cell arm and the parallel-surface arm that is at
     least 50 % of it names the mechanism: (a) the remainder, with the capillary work not equal to
     the release of surface energy: the force is not consistent with the surface energy; (b) the
     viscous work: the force puts energy into small-scale velocity that viscosity removes."""
    for name, prob, curv, extra in (
            ("qvDropOscN80CellE", pq, "cellFootPointEvaluatedFace", {}),
            ("qvDropOscN80SDE", psd, "cellCentreInverse", {"FACE_CURVATURE_SOURCE": "model"}),
            ("qvDropOscN80SDCellE", psd, "cellFootPointEvaluatedFace", {})):
        axes = ns(curv, prob)
        axes.update(extra)
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", axes, _EN, setfields="-alphaName alpha.water"))
    _QPS = """THE DELIVERY SCREEN for the quadratic level set (2026-12-15, supervisor: "investigate and fix this
for the quadratic level set function"). MEASURED before (qvDropOscN80{Cell,SD,SDCell}E): the loss is
in the capillary force; the viscous work and the momentum loss are equal in the arms. HYPOTHESIS: the
per-cell foot-point curvature uses the Hessian of the cell's fit at the foot point, up to 1.5 h
from the fit centre, with an error of order s D3psi (the third derivatives of psi) that the flow
creates in the transported psi and that depends on the history of the flow. The parallel-surface
delivery evaluates the fit at the cell centre. This arm: quadratic level set + the parallel-surface
delivery (cellCentreInverse, faceCurvatureSource model), no other change.
PRE-REGISTERED READ-OUT (2026-12-15, before the run): if the evaluation away from the fit centre
causes the over-damping, the damping rate is below 10 1/s (the signed-distance arm: 5.6). FALSIFIED
above 20 1/s. Between: open. The level sets of the quadratic ellipsoid are not parallel, so a
static curvature error of the parallel-surface map is expected and is NOT part of the read-out."""
    written.append(write("qvDropOscN80QuadPS", "oscillatingDroplet3D",
                         "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel",
                         dict(ns("cellCentreInverse", pq), FACE_CURVATURE_SOURCE="model"), _QPS,
                         setfields="-alphaName alpha.water"))
    _HFC = """COUPLED READ-OUT of the geometry fit cubicLatticeHessianFoot (2026-12-15), run after its static
gate (qvCurvSD*HF). Oscillating droplet, N_f = 80, the method with the per-cell foot-point delivery
and GEOMETRY_FIT cubicLatticeHessianFoot (the curvature at the foot point with the Hessian
corrected by grad H; the transport is unchanged). Known: per cell without the correction 26.9 1/s
(quadratic) and 29.4 (signed distance); parallel surface 5.6; Lamb 5.0.
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  C1 (quadratic): if the first-order error of the Hessian at the foot point causes the
     over-damping, the damping rate is below 10 1/s. FALSIFIED above 20 1/s.
  C2 (signed distance): the same thresholds.
  Both: every step completes; the period within 3 % of Lamb's."""
    for name, prob in (("qvDropOscN80CellHF", pq), ("qvDropOscN80SDCellHF", psd)):
        axes = ns("cellFootPointEvaluatedFace", prob)
        axes["GEOMETRY_FIT"] = "cubicLatticeHessianFoot"
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", axes, _HFC, setfields="-alphaName alpha.water"))
    _HFT = """COUPLED READ-OUT of cubicLatticeHessianFoot on the TRANSLATING droplet (2026-12-15). N_f = 80, the
method with the per-cell delivery and GEOMETRY_FIT cubicLatticeHessianFoot. Known (qvDropTransN80Cell):
face-norm curvature error kErrL2ForceFaces 1.14e-3 at T, not converging over N_f = 60, 80, 104.
PRE-REGISTERED READ-OUT (2026-12-15, before the run): if the first-order Hessian error at the foot
point sets the translating curvature error, kErrL2ForceFaces at T falls at least 2 times. FALSIFIED if it
falls by less than 20 %. Every step completes; shape and volume errors within 10 % of the base arm."""
    _pt = dict(DROP_PROBLEM["translatingDroplet3D"][1], N_CELLS="80")
    _ax = ns("cellFootPointEvaluatedFace", _pt)
    _ax["GEOMETRY_FIT"] = "cubicLatticeHessianFoot"
    written.append(write("qvDropTransN80CellHF", "translatingDroplet3D",
                         "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel", _ax, _HFT,
                         setfields="-alphaName alpha.water"))
    _QPS2 = """THE PARALLEL-SURFACE DELIVERY WITH THE QUADRATIC LEVEL SET on the stationary and the translating
droplet (2026-12-15). The screen qvDropOscN80QuadPS gave no over-damping (first cycle: oblate extreme
-0.952, KE peaks 3.416 and 3.422e-9 J). This decides whether the method changes its curvature
delivery for the quadratic level set. For the quadratic sphere the level sets are concentric spheres,
so the parallel-surface map is exact. Arms: quadratic level set + cellCentreInverse, faceCurvatureSource
model, N_f = 80. Known (per cell, qvDrop{Stat,Trans}N80Cell): stationary curvature error 6.9e-8,
parasitic currents 6.5e-9; translating curvature error 1.14e-3.
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  P1 stationary: curvature error kErrL2ForceFaces at T below 1e-6, parasitic currents below 1e-7.
  P2 translating: kErrL2ForceFaces at T at most 1.14e-3 (not worse than per cell); shape and volume
     errors within 10 % of the per-cell arm.
  Every step completes."""
    for case, (tag, prob) in DROP_PROBLEM.items():
        if tag == "Osc":
            continue
        _ax = dict(ns("cellCentreInverse", dict(prob, N_CELLS="80")), FACE_CURVATURE_SOURCE="model")
        written.append(write(f"qvDrop{tag}N80QuadPS", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", _ax, _QPS2, setfields="-alphaName alpha.water"))
    _QPS3 = """LADDER of the oscillating droplet with the quadratic level set and the parallel-surface delivery
(2026-12-15): rungs N_f = 60 and 104 on the adapted mesh, as qvDropOscAmrN{60,104} of the per-cell
delivery; N_f = 80 is qvDropOscN80QuadPS. Known (per cell): 44.2, 26.9, 20.0 1/s.
PRE-REGISTERED READ-OUT (2026-12-15, before the run): the damping rate is within 50 % of Lamb's 5.0
1/s on every rung (2.5 to 7.5 1/s); the period within 3 % of Lamb's on every rung."""
    for n in ("60", "104"):
        _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS=n),
                      adapted=True), FACE_CURVATURE_SOURCE="model")
        written.append(write(f"qvDropOscAmrN{n}QuadPS", "oscillatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel", _ax, _QPS3,
                             setfields="-alphaName alpha.water", runtime=900))
    _HIR = """HIGHER RESOLUTION of the oscillating droplet (2026-12-17, supervisor: "We should test also higher
resolutions, like 17 cells per diameter is very coarse for UFVM"; R/h = 17.3 is 35 cells per diameter, still
coarse). The method (per-cell foot point) on the adapted mesh at N_f = 136 (R/h = 22.7) and 176 (R/h = 29.3);
the parallel surface at N_f = 136 as the comparison arm. 16 ranks inside one NUMA node.
MEASURED before (per cell, adapted): damping 44.2, 26.9, 20.0 1/s at N_f = 60, 80, 104 (Lamb 5.0); the order of the
excess over Lamb falls from 2.0 to 1.45; a free-limit fit of the three rungs gives order 3.0 and a limit of 14.1 1/s.
The amplitude loss in the first half period is 22.5, 21.8, 20.4 % (Lamb 2 %), and the period error -3.7, -5.3, -5.9 %.
PRE-REGISTERED READ-OUT (2026-12-17, before the run), per cell:
  L1 damping rate. PREDICTED if it converges to Lamb at the last order (1.45): 15.2 and 12.0 1/s at N_f = 136 and
     176; at order 2: 13.8 and 10.2. PREDICTED if it converges to the wrong limit of the free fit: 16.7 and 15.3.
     Reading at N_f = 176: below 13 1/s supports convergence to Lamb; above 14.5 supports a limit above Lamb;
     between, undecided. The observed orders of the excess over Lamb over all five rungs are reported.
  L2 the first-half-period loss: FALSIFIED as a resolution-independent defect if it falls below 15 % at N_f = 176.
  L3 the period error and the volume error are reported per rung, with their observed orders.
  Parallel surface at N_f = 136 and 176 (176 added 2026-12-17, supervisor: "also run the parallel surface at
     N_f = 176"): reported next to the rungs 60, 80, 104 (4.27, 2.70, 3.06 1/s), with the observed order of its
     difference to Lamb over the five rungs. No threshold: it is the comparison arm.
CONTROL: qvDropOscAmrN60 is re-run in the same tree as these rungs and compared with the earlier run at
tolerance 0; a difference means the trees differ and the new rungs are compared with care."""
    for n in ("136", "176"):
        written.append(write(f"qvDropOscAmrN{n}", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel",
                             ns("cellFootPointEvaluatedFace",
                                dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS=n), adapted=True),
                             _HIR, setfields="-alphaName alpha.water", runtime=900 if n == "136" else 2400))
    for n in ("136", "176"):
        _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS=n),
                      adapted=True), FACE_CURVATURE_SOURCE="model")
        written.append(write(f"qvDropOscAmrN{n}QuadPS", "oscillatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel", _ax, _HIR,
                             setfields="-alphaName alpha.water", runtime=900 if n == "136" else 2400))
    _N224 = """SIXTH RUNG of the oscillating droplet, per cell, N_f = 224 (R/h = 37.3) (2026-12-17, supervisor: "do both, start
N_f = 224 and the linear-response derivation"). Same method and problem as qvDropOscAmrN{136,176}; 24 ranks inside one
NUMA node.
MEASURED before (per cell, adapted): damping 44.2, 26.9, 20.0, 17.6, 14.8 1/s at N_f = 60, 80, 104, 136, 176 (Lamb 5.0);
the observed orders of the excess over Lamb 2.02, 1.45, 0.64, 0.98; first-half-period loss 22.5, 21.8, 20.4, 18.2,
16.4 %; period error -3.7, -5.3, -5.9, -6.3, -5.8 %; volume error order 0.98 at the last pair. The falls 2.35 and
2.81 1/s of the three finest rungs do not converge, so no limit was extrapolated (STATUS 11.49 item 31).
PRE-REGISTERED READ-OUT (2026-12-17, before the run):
  L1 damping rate at N_f = 224 (h ratio 1.273 to 176). PREDICTED: 12.8 1/s if the excess keeps the last order 0.98;
     11.9 at order 1.45; 13.4 at order 0.64; about 14 if the decline saturates at a limit above Lamb.
     Reading: below 12.5 1/s supports convergence to Lamb at order 1 or more; above 13.8 (order below 0.5) supports a
     stalling decline and a limit above Lamb; between, undecided. The orders over all six rungs are reported.
  L2 first-half-period loss: PREDICTED 14.9 % at the last order 0.46 of (loss - 2 %); a value above 16.4 % falsifies the
     slow convergence of the loss.
  L3 the period error and the volume error with their observed orders."""
    written.append(write("qvDropOscAmrN224", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         24, "parallel",
                         ns("cellFootPointEvaluatedFace",
                            dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="224"), adapted=True),
                         _N224, setfields="-alphaName alpha.water", runtime=3600))
    _AMP = """AMPLITUDE DISCRIMINATOR of the over-damping (2026-12-17, STATUS 11.49 item 35; supervisor: "investigate this until
the morning ... and try to solve it"). Question: is the per-cell over-damping a LINEAR defect (an excess damping rate
that does not depend on the amplitude) or does it scale with the deformation amplitude (a coupling of the non-spherical
base state to the motion)? Same method, mesh and problem as qvDropOscN80Cell / qvDropOscN80QuadPS (N_f = 80, adapted);
only the initial semi-axes differ, at the same volume: a0 = 5 % (a = 1.05 mm, b = c = 0.9759001 mm) and a0 = 2.5 %
(a = 1.025 mm, b = c = 0.9877296 mm); the reference runs have a0 = 10 % (1.1 and 0.9534626 mm).
MEASURED before: at a0 = 10 % per cell 26.9 1/s (excess over Lamb 21.9 1/s), period -5.3 %; parallel surface 2.70 1/s,
period -2.1 %. The static linear response about the sphere (item 34, curvature_linear_response.py) finds the per-cell
delivery MORE accurate than the parallel surface on every linear field (smooth field: noise 1.4e-3 against 4.0e-2), so
a linear defect about the sphere does not explain the over-damping.
PRE-REGISTERED READ-OUT (2026-12-17, before the runs):
  A1 per cell, ratio rho = excess(a0)/excess(10 %) with excess = damping - 5.0 1/s. At a0 = 5 %: rho >= 0.75 means a
     linear mechanism (amplitude-independent); rho <= 0.6 means the excess scales with the amplitude (PREDICTED, from
     the item-34 result: rho about 0.5 at 5 % and 0.25 at 2.5 %); between, undecided. The 2.5 % arm decides the law.
  A2 period: if the period errors of both arms fall to about a quarter at 5 % (a frequency shift in a0^2), the L3
     hypothesis of item 31 (the period limit at 10 % is not Lamb's) is supported. The per-cell minus parallel-surface
     gap is reported.
  Caution: at a smaller amplitude the mode coefficient is smaller and its measurement noise relatively larger; the
  damping fit uses the whole 25 ms."""
    for tag, ax_, by_, np_ in (("HalfAmp", "1.05e-3", "0.9759001e-3", 16), ("QuarterAmp", "1.025e-3", "0.9877296e-3", 8)):
        pa = dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80", DROPLET_AXIS_X=ax_, DROPLET_AXIS_Y=by_,
                  DROPLET_AXIS_Z=by_)
        written.append(write(f"qvDropOscN80Cell{tag}", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             np_, "parallel", ns("cellFootPointEvaluatedFace", pa, adapted=True), _AMP,
                             setfields="-alphaName alpha.water", runtime=900))
        if tag == "HalfAmp":
            _ax = dict(ns("cellCentreInverse", pa, adapted=True), FACE_CURVATURE_SOURCE="model")
            written.append(write(f"qvDropOscN80QuadPS{tag}", "oscillatingDroplet3D",
                                 "leiaSemiLagrangianLevelSetTwoPhaseFoam", 8, "parallel", _ax, _AMP,
                                 setfields="-alphaName alpha.water", runtime=900))
    _FLD = """FIELD RUNS for the mechanism of the over-damping (2026-12-15, supervisor: "look at fields, do
slices"). Oscillating droplet, quadratic level set, UNIFORM mesh N = 80, to 3 ms, fields written every
0.25 ms and kept. Arms: the per-cell foot-point delivery (the method) and the parallel-surface delivery.
MEASURED before: (a) on the adapted mesh, S = W_cap/(a0^2 - a^2) per cell 0.599, 0.591, 0.585 at 0.5, 1,
2 ms, parallel surface 0.615, 0.617, 0.657; (b) static gate, post hoc on the qvCurvatureEllipsoid dumps
(workflow/scripts/static_capillary_power.py, triaxial ellipsoid, prescribed linear flow): the per-cell
delivery gives less capillary power than the exact curvature by 0.16 % (G = diag(-2,1,1)), 1.1 % and
0.29 % at N = 80, at second order; the per-face foot point is exact to 1e-8.
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  R1 the uniform arms reproduce the adapted S values within 1 % at 0.5, 1 and 2 ms; else these runs
     do not represent the over-damping and no field conclusion is drawn from them.
  R2 static gate on THIS droplet: leiaTestMeanCurvature on the t = 0 state, prescribed flow
     G = diag(-2,1,1): if the per-cell power deficit against the exact curvature is below 0.5 %, the
     2 to 9 % deficit of the run is built by the transport (HYPOTHESIS H-hist); if it is 1.8 % or more
     (the deficit at 0.5 ms), the force is already wrong at t = 0.
  R3 on the TRANSPORTED level set of the per-cell arm at 0.5, 1, 2 and 3 ms, the same prescribed-flow
     power of the per-cell delivery relative to the per-face foot point (same psi) grows with time as
     the deficit of S does; FALSIFIED for H-hist if it stays at its t = 0 value."""
    for name, curv, extra in (("qvDropOscN80CellFields", "cellFootPointEvaluatedFace", {}),
                              ("qvDropOscN80QuadPSFields", "cellCentreInverse",
                               {"FACE_CURVATURE_SOURCE": "model"})):
        _ax = dict(ns(curv, dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                 END_TIME="0.003", WRITE_INTERVAL="0.00025"), adapted=False), **extra)
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", _ax, _FLD, keep="all",
                             setfields="-alphaName alpha.water", runtime=900))
    _REC = """THE RECORDED-VELOCITY REPLAY (2026-12-18, STATUS 11.49 item 43; supervisor: "yes, build the recorded-velocity
replay"). Items 41 and 42 showed that neither the semi-Lagrangian step on the exact water-side flow nor the inviscid
drop flow makes the water-side drift of ln|grad psi| of the coupled run (item 40, P1). This run is the per-cell arm of
qvDropOscN80CellFields (the method: quadratic level set, per-cell foot-point curvature, uniform N = 80) to 25 ms,
psi written every 2.5 ms, 8 ranks, with the advection recorder ON (fvSolution levelSet.recordAdvection true, set by
workflow/scripts/run_recorded_oscillation.sh after the workflow renders the case; slAdvectionRecorder.H): every
advect call of the coupled step (three per step: psiOuterCorrectors yes, nOuter 3) with its (Unew, Uold, dt). The
replays (workflow/scripts/run_sl_replay.sh, application leiaReplaySLAdvection, no momentum equation) re-run the
transport alone. DERIVED from the code (2026-12-18): cubicLatticeWallTensor advances its wall unknowns
(wallTensorState1..7) in place on every advect call (advanceBoundary), and the coupled step restores psi but not
these states before the passes 2 and 3; so every coupled run with psiOuterCorrectors yes advances the wall points
three steps per step.
PRE-REGISTERED READ-OUT (2026-12-18, before the runs); P0 = the mean over the polar angle of ln|grad psi| per side,
extrapolated to the zero set (gradient_jump_test.py), change from t = 0, at 25 ms:
  G1 (gate) the replay `exact` (three calls per step, psi restored between passes) reproduces the coupled psi at every
     write time: the written psi (writePrecision of the case) is identical. FAIL = the replay is not exact; no other
     arm is read until explained.
  G2 the coupled run has the drift: |dP0_water| >= 0.005 at 25 ms (the parallel-surface arm of item 40 gave -0.025).
     If below, this arm does not carry the drift and the replays answer nothing about it (reported as such).
  R1 `final` (one call per step with the last pass's pair, the wall states advance once per step): PREDICTION, the walls
     are 27 cells from the interface and the flow there is weak, so dP0_water changes by less than 5 % against the
     coupled run; a change above 20 % means that the triple advance of the wall states reaches the interface.
  R2 `clean` (one call per step with the converged pair (u^{n+1}, u^n)): HYPOTHESIS H-lag (the drift comes from the
     coupled step's use of the velocity of the previous outer iterate) predicts |dP0_water| below half of the coupled
     value; HYPOTHESIS H-field (the recorded velocity field carries it) predicts within 20 % of the coupled value.
     Between the two: both contribute."""
    _ax = dict(ns("cellFootPointEvaluatedFace", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                                     END_TIME="0.025", WRITE_INTERVAL="0.0025"), adapted=False))
    written.append(write("qvDropOscN80CellRec", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         8, "parallel", _ax, _REC, keep="all", setfields="-alphaName alpha.water", runtime=900))
    _EXT = """INTERVENTION: the level set traced with a velocity that is constant along the interface normal (2026-12-17,
STATUS 11.49 item 36). MEASURED (gradient_jump_test.py on qvDropOscN80{Cell,QuadPS}Fields): the two phases strain the
band differently, and |grad psi| becomes discontinuous across the zero set; the P2 part of the jump of ln|grad psi|
is -0.055, -0.197, -0.335 at 1, 2, 3 ms in the per-cell arm, 0.6 times the potential-flow value 5 (m2(t) - m2(0))/R
(water side 0.9 times its value). Every delivery fits one quadric across the zero set (curvature_linear_response.py:
a smoothed jump gives the per-cell delivery 1.6 to 3.6 times the grid-scale curvature noise of the parallel surface).
Intervention: VELOCITY_EXTENSION closestPoint (Uext(x) = U(foot point of x), so n.grad(Uext) = 0 in the band) and
SL_TRACE_FLUX extension (the trace reconstructs the extended flux). The interface moves with U; the band is not
strained, so no jump can form. Uniform N = 80 to 3 ms as qvDropOscN80{Cell,QuadPS}Fields; the control is
qvDropOscN80CellFields re-run in the same tree.
PRE-REGISTERED READ-OUT (2026-12-17, before the runs):
  E1 the extension works: |J_P2| at 2 ms is below 0.2 times the control's (0.197).
  E2 per cell, S = W_cap/(a0^2 - a^2) (capillaryWorkFace): the deficit of the per-cell arm against the parallel surface
     without extension is 2.6, 4.2, 11.0 % at 0.5, 1, 2 ms. SUPPORTED (the jump causes the over-damping) if the per-cell
     arm with the extension has S within 3 % of the parallel-surface arm with the extension at 1 and 2 ms; FALSIFIED if
     the gap at 2 ms stays at 70 % of 11.0 % or more (7.7 %).
  E3 the cost is reported: volume error and the extension counters (closestPoint fallbacks) from the log.
  Caveat: closestPoint was decomposition-dependent on the 2D gate (negative log 2026-09-27); this is a mechanism test,
  not a candidate for the method. The third arm (...CellFieldsExtSU) uses the steadyUpwind extension (one implicit
  fvMatrix solve of sign(psi) n.grad(Uext) = 0, decomposition-consistent by construction) with the same read-out E1, E2
  (against ...QuadPSFieldsExt) and E3."""
    for name, curv, extra, vext in (("qvDropOscN80CellFieldsExt", "cellFootPointEvaluatedFace", {}, "closestPoint"),
                                    ("qvDropOscN80QuadPSFieldsExt", "cellCentreInverse",
                                     {"FACE_CURVATURE_SOURCE": "model"}, "closestPoint"),
                                    ("qvDropOscN80CellFieldsExtSU", "cellFootPointEvaluatedFace", {}, "steadyUpwind")):
        _ax = dict(ns(curv, dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                 END_TIME="0.003", WRITE_INTERVAL="0.00025"), adapted=False), **extra,
                   VELOCITY_EXTENSION=vext, SL_TRACE_FLUX="extension")
        written.append(write(name, "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", _ax, _EXT, keep="all",
                             setfields="-alphaName alpha.water", runtime=900))
    _SU = """SCREENS of the per-cell delivery with the level set traced by the steadyUpwind velocity extension (2026-12-17,
STATUS 11.49 item 37). Launched ONLY if the intervention arm qvDropOscN80CellFieldsExtSU supports E2 (item 36): the
per-cell work ratio S within 3 % of the parallel surface with the extension at 1 and 2 ms. Tokens: the method of
qvDrop{Osc,Stat,Trans}N80Cell plus VELOCITY_EXTENSION steadyUpwind and SL_TRACE_FLUX extension (adapted N_f = 80).
PRE-REGISTERED READ-OUT (2026-12-17, before the runs):
  oscillating: PASSES as a fix of the over-damping if the damping rate is at most 10 1/s (per cell without extension
    26.9, parallel surface 2.70, Lamb 5.0) and no kinetic-energy peak exceeds the one before it; FALSIFIED above 20 1/s.
    The period is compared with the parallel surface (-2.1 %) and Lamb; the volume error is reported against 2.45e-3.
  stationary: l2|U'| at T below 1e-5 m/s and l2|U'|(T)/l2|U'|(T/2) below 2 (per cell 6.5e-9, 2.01).
  translating: every step completes; kErrL2ForceFaces/kappa at T at most 1.5 times the per-cell 1.14e-3; shape and
    volume error within 1.5 times the per-cell arm (5.48e-4, 7.39e-5)."""
    for case in ("oscillatingDroplet3D", "stationaryDroplet3D", "translatingDroplet3D"):
        tag, prob = DROP_PROBLEM[case]
        _ax = dict(ns("cellFootPointEvaluatedFace", dict(prob, N_CELLS="80"), adapted=True),
                   VELOCITY_EXTENSION="steadyUpwind", SL_TRACE_FLUX="extension")
        written.append(write(f"qvDrop{tag}N80CellExtSU", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16 if case == "oscillatingDroplet3D" else 8, "parallel", _ax, _SU,
                             setfields="-alphaName alpha.water", runtime=900))
    _SDPS = """LADDER of the signed-distance level set with the parallel-surface delivery (2026-12-18, STATUS 11.49 item 38).
MEASURED before: at N_f = 80 (qvDropOscN80SD, the same tokens on the same mesh) 5.6 1/s, period -2.1 % (Lamb 5.0 1/s),
with half the time step 4.4 1/s; per cell on the same profile 29.4 1/s. The over-damping of the per-cell delivery is a
linear defect (item 35: excess 21.9, 27.1, 31.0 1/s at a0 = 10, 5, 2.5 %), and the transported level set develops a jump
of |grad psi| across the zero set that the parallel surface reads only at second order in the offset (items 34, 36).
The parallel surface is second order on the static signed-distance sphere and ellipsoid (METHOD 4.1).
PRE-REGISTERED READ-OUT (2026-12-18, before the runs), adapted N_f = 60, 104, 136 with N_f = 80 from qvDropOscN80SD:
  S1 the damping rate lies within 2.5 to 7.5 1/s on every rung (Lamb +-50 %); FALSIFIED as a converging delivery if
     |rate - 5.0| grows from N_f = 80 to 136 by more than 2 times.
  S2 the period error, the volume error and the first-half-period loss per rung, with observed orders, next to the
     quadratic level set with the parallel surface (4.27, 2.70, 3.06, 3.94 1/s at 60, 80, 104, 136)."""
    _SDH = _SDPS + """
ADDED 2026-12-18 (before the run): the same pair at a0 = 5 % (a = 1.05 mm, b = c = 0.9759001 mm), N_f = 80, 8 ranks.
MEASURED before: the quadratic level set with the parallel surface GAINS energy at a0 = 5 % (-2.05 1/s, kinetic-energy
peaks rising; 2.70 1/s at 10 %), the per-cell delivery over-damps more at 5 % (32.1 against 26.9 1/s).
  S3 PASSES if the damping rate lies within 2.5 to 7.5 1/s and no kinetic-energy peak exceeds the one before it;
     FALSIFIED (the pair is not robust at small amplitude) if the rate is below 2.5 1/s or the peaks rise."""
    _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                            PROFILE="signedDistance", DROPLET_AXIS_X="1.05e-3",
                                            DROPLET_AXIS_Y="0.9759001e-3", DROPLET_AXIS_Z="0.9759001e-3"),
                  adapted=True), FACE_CURVATURE_SOURCE="model")
    written.append(write("qvDropOscN80SDPSHalfAmp", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         8, "parallel", _ax, _SDH, setfields="-alphaName alpha.water", runtime=900))
    _SDQ = _SDPS + """
ADDED 2026-12-18 03:35 UTC (before the run): the same pair at a0 = 2.5 % (a = 1.025 mm, b = c = 0.9877296 mm), N_f = 80,
8 ranks. MEASURED before: the pair gives 5.6 1/s at a0 = 10 % and 1.58 1/s at 5 % (qvDropOscN80SDPSHalfAmp, S3 FAILED:
the rate is below 2.5 1/s, kinetic-energy peaks nearly flat). A rate that depends on the amplitude means an error whose
size does not scale with the amplitude. HYPOTHESIS (model A): rate(a0) = 5.0 + D - c/a0, an amplitude-free excess D plus
an energy input c/a0 from an error of fixed absolute size; fitted to the two points D = 4.62 1/s, c = 40.2 (1/s) %.
The same model fitted to the per-cell series predicted 37.5 1/s at 2.5 % and measured 31.0, so model A is weak.
  S4 model A predicts -6.5 1/s at a0 = 2.5 % (energy growth). SUPPORTED if the rate lies within -10 to -3 1/s;
     FALSIFIED if the rate is above 0 (no growth). Any rate below 2.5 1/s confirms the S3 verdict (not robust)."""
    _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                            PROFILE="signedDistance", DROPLET_AXIS_X="1.025e-3",
                                            DROPLET_AXIS_Y="0.9877296e-3", DROPLET_AXIS_Z="0.9877296e-3"),
                  adapted=True), FACE_CURVATURE_SOURCE="model")
    written.append(write("qvDropOscN80SDPSQuarterAmp", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         8, "parallel", _ax, _SDQ, setfields="-alphaName alpha.water", runtime=900))
    _SDH104 = _SDPS + """
ADDED 2026-12-18 03:50 UTC (before the run): the pair at a0 = 5 % on the N_f = 104 rung, 16 ranks. At N_f = 80 the
oscillation moves the axis by a0 R = 1.33, 0.67 and 0.33 h_f at a0 = 10, 5 and 2.5 % (h_f = 75 um, R/h = 13.3), so the
two small amplitudes move the interface by less than one cell, where an error of fixed size on the mesh can dominate.
MEASURED before: 4.93 1/s at a0 = 10 % on this rung; at N_f = 80, 5.6 (10 %) and 1.58 1/s (5 %), a gap of 4.0 1/s.
  S5 the gap |rate(5 %) - rate(10 %)| at N_f = 104. HYPOTHESIS (the amplitude dependence is a discretisation error that
     converges): the gap falls below 4.0 (104/80)^-2 = 2.4 1/s (second order) and in any case below 4.0 1/s.
     FALSIFIED (the amplitude dependence does not converge) if the gap is 4.0 1/s or more. Could pass for the wrong
     reason if the rate at 5 % rises through a larger over-damping; the check is the kinetic-energy record."""
    _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="104",
                                            PROFILE="signedDistance", DROPLET_AXIS_X="1.05e-3",
                                            DROPLET_AXIS_Y="0.9759001e-3", DROPLET_AXIS_Z="0.9759001e-3"),
                  adapted=True), FACE_CURVATURE_SOURCE="model")
    written.append(write("qvDropOscAmrN104SDPSHalfAmp", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         16, "parallel", _ax, _SDH104, setfields="-alphaName alpha.water", runtime=900))
    _SDQDT = _SDQ + """
ADDED 2026-12-18 05:00 UTC (before the run): the a0 = 2.5 % pair with CAPILLARY_DT_COEFF halved (0.010861 -> 0.0054305,
twice the steps), 8 ranks. MEASURED before: S4 at the full time step -1.53 1/s, kinetic-energy peaks rising 9 % (model
A predicted -6.5; neither supported nor falsified). At a0 = 10 % halving the time step moved the pair from 5.6 to
4.4 1/s (qvDropOscN80SDDtHalf): the temporal error adds damping there.
  S6 HYPOTHESIS (the temporal part is a damping that does not depend on the amplitude, the energy gain is spatial): the
     rate falls by 1.2 +- 0.6 1/s, to -2.7 +- 0.6 1/s, kinetic-energy peaks rising. FALSIFIED if the rate rises above
     -1.0 1/s (the energy gain shrinks with the time step, so it is at least in part temporal) or falls below -3.3."""
    _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                            PROFILE="signedDistance", DROPLET_AXIS_X="1.025e-3",
                                            DROPLET_AXIS_Y="0.9877296e-3", DROPLET_AXIS_Z="0.9877296e-3",
                                            CAPILLARY_DT_COEFF="0.0054305"),
                  adapted=True), FACE_CURVATURE_SOURCE="model")
    written.append(write("qvDropOscN80SDPSQuarterAmpDtHalf", "oscillatingDroplet3D",
                         "leiaSemiLagrangianLevelSetTwoPhaseFoam", 8, "parallel", _ax, _SDQDT,
                         setfields="-alphaName alpha.water", runtime=900))
    _QD = """THE QUADRATIC-DISTANCE PROFILE, a diagnostic (2026-12-18, STATUS 11.49 item 39). HYPOTHESIS: the parallel surface on
the quadratic-ellipsoid profile gains energy at small amplitude (item 35, A2) because that profile stores the initial
shape in |grad psi| along the interface (its level sets are not parallel), and the parallel surface misreads this at
first order in the offset; the signed distance has no such memory and is the only pair near Lamb (5.6 1/s at N_f = 80).
The profile psi0 = f(phi) = phi + phi^2/(2 R), phi the signed distance to the ellipsoid, R = (abc)^(1/3) = 1 mm, has
parallel level sets (the parallel surface is exact on it) and equals the quadratic sphere for a sphere. This config is
the reference arm: the signed distance with the parallel surface on the UNIFORM N = 80 mesh to 25 ms (the field runs
showed that the uniform mesh reproduces the adapted energy record, item 18 R1), 8 ranks. The second arm is the same case
with psi0 transformed by f after leiaSetFields, `workflow/scripts/run_quadratic_distance_profile.sh`.
PRE-REGISTERED READ-OUT (2026-12-18, before the runs):
  Q1 the reference arm reproduces qvDropOscN80SD (adapted, 5.6 1/s, period -2.1 %) within 0.5 1/s and 0.3 %.
  Q2 the quadratic-distance arm: damping within 2.5 to 7.5 1/s, kinetic-energy peaks not rising, period within 0.5 %
     of the reference arm. SUPPORTS the hypothesis; FALSIFIED if its rate is below 2.5 1/s (as the quadratic ellipsoid
     with the parallel surface, 2.70) or above 7.5 1/s."""
    _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS="80",
                                            PROFILE="signedDistance"), adapted=False),
               FACE_CURVATURE_SOURCE="model")
    written.append(write("qvDropOscN80SDPSUniform", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                         8, "parallel", _ax, _QD, setfields="-alphaName alpha.water", runtime=900))
    for n in ("60", "104", "136"):
        _ax = dict(ns("cellCentreInverse", dict(DROP_PROBLEM["oscillatingDroplet3D"][1], N_CELLS=n,
                                                PROFILE="signedDistance"), adapted=True),
                   FACE_CURVATURE_SOURCE="model")
        written.append(write(f"qvDropOscAmrN{n}SDPS", "oscillatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel", _ax, _SDPS,
                             setfields="-alphaName alpha.water", runtime=900))
    _KS = """THE KINEMATIC POTENTIAL-FLOW TEST of the drop oscillation (2026-12-18, STATUS 11.49 item 41; supervisor:
"yes, build the kinematic potential-flow test"). The coupled oscillating droplet leaves a change of ln|grad psi| on the
WATER side that does not return with the motion (item 40, P1: P0 -0.025 after 3.1 periods on the quadratic-distance
arm; the air side oscillates and ends at -0.002). Inside the drop the l = 2 potential flow is the linear strain
u = A(t)(2x, -y, -z). Case cases/oscillatingStrain3D prescribes it in the whole unit cube, A = A0 cos(pi t/tau),
A0 = 0.115296, tau = 1 (shape amplitude eps = 2 S0 = 0.0734 as |m2|/R of the 10 % droplet), sphere R = 1/6 at the
centre, uniform hex mesh, zeroGradient psi on the walls (2 R from the interface), END_TIME 6 = three periods 2 tau.
The time step is FIXED: 376, 576, 852 steps per tau at N = 60, 80, 104 (dt ~ h^1.5 as the capillary limit of the
coupled runs; 576 at N = 80 is the coupled step count per period); qvStrainOscN80Dt4 has 144. Both profiles:
quadraticSphere and signedDistance. Read-out: workflow/scripts/strain_gradient_drift.py (numerical minus the exact
psi of the same instant, the same measurement on both).
DERIVED before the run: the quadratic sphere stays a quadratic polynomial under the map F = diag(e^2S, e^-S, e^-S),
so the quadratic fit reproduces it; the Taylor foot is the second-order expansion of exp(-dt c G0) for the linear
velocity, its per-step error is O((dt A)^3) with a factor cos^3 that sums to zero over a whole period, and the sum of
the right-end samples of cos over a whole period is zero. So at t = 2, 4, 6 tau the quadratic arm returns to psi0 up
to O((dt A)^4) per step (about 1e-12).
PRE-REGISTERED READ-OUT (2026-12-18, before the runs):
  K1 exactness, quadraticSphere, every config, t = 2, 4, 6 tau: L2(psi - exact)/h over |d| < 4 h at most 1e-6, and
     |dP0 num - exact| at most 1e-5 on both sides. FAIL = a defect of the transport machinery (trace velocity, foot,
     fit, walls) on a field it must reproduce.
  K2 the coupled drift: HYPOTHESIS H-SL (the semi-Lagrangian step makes the water-side drift of the coupled run)
     predicts |dP0_in num - exact| >= 0.005 at 6 tau in the quadraticSphere arm at N = 80. FALSIFIED if below 0.0025
     (a tenth of the coupled drift); then the drift comes from the coupled velocity near the interface.
  K3 signedDistance (not reproduced by the fit): |dP0 num - exact| per side at 6 tau on N = 60, 80, 104 with the
     observed order. PASS if the order is at least 1.5 on the water side; FALSIFIED (a ratchet of the transport that
     does not converge) if it is below 0.5.
  K4 qvStrainOscN80Dt4 against qvStrainOscN80: a drift made per step falls about 4 times with 4 times fewer steps."""
    for n, steps, tag in (("60", 376, ""), ("80", 576, ""), ("104", 852, ""), ("80", 144, "Dt4")):
        written.append(write(
            f"qvStrainOscN{n}{tag}", "oscillatingStrain3D", "leiaSemiLagrangeLevelSetFoam", 8, "parallel",
            kin(METHOD_STATIC, {"N_CELLS": n, "END_TIME": "6", "BC": "zeroGradient", "END_REFERENCE": "none",
                                "PROFILE": ["quadraticSphere", "signedDistance"],
                                "OSC_STRAIN_DT": "%.13g" % (1.0/steps), "OSC_STRAIN_WRITE_STEPS": str(steps//2),
                                "PURGE_WRITE": "0", "REPORT_WRITE_ONLY": "true"}),
            _KS, keep="all", runtime=600))
    _KP = _KS + """
ADDED 2026-12-18 (item 42; supervisor: "build the piecewise potential-flow velocity class next"): the PIECEWISE potential
flow, OSC_STRAIN_MODEL dropOscillationPotential (new velocityModel class, libleiaCore): the same strain inside the
mean sphere r = R and the outer l = 2 potential B r^-3 P2, B = -2 A0 R^5/3, outside; the normal velocity is continuous
at r = R and the tangential velocity jumps by 5 A0 R sin(theta) cos(theta) (checked in Python: divergence 1e-12 on
both sides, normal continuity and jump to round-off). The interface crosses the mean sphere by eps R = 1.0 h at N = 80;
the water-side measurement band (1.5 to 4 h inside the interface) stays inside r = R, where the closed-form map of the
linear arm is still exact; the air side has no closed form (the script prints nan there).
PRE-REGISTERED READ-OUT of qvPotOsc* (2026-12-18, before the runs):
  P1 HYPOTHESIS H-jump (the outer flow and the tangential jump inside the stencils of the water band make the water-side
     drift of the coupled run, -0.025 after 3.1 periods): |dP0_in num - exact| >= 0.005 at 6 tau in the quadraticSphere
     arm at N = 80. FALSIFIED if below 0.0025: then the inviscid structure of the flow does not make the drift, and the
     coupled velocity (viscous layers, the one-field momentum and pressure) is the remaining candidate.
  P2 the observed order of the water-side drift over N = 60, 80, 104 (quadraticSphere and signedDistance): a
     discretisation effect of the jump falls with h (order >= 1); an order below 0.5 means an effect that refinement
     does not remove.
  P3 the air side (no closed form): dP0_out per rung, reported, not scored.
  P4 control qvStrainOscN60PF: the linear arm qvStrainOscN60 again, on the new tree with the new template (the added
     dictionary entries that linearFlow does not read, and the library with the new class): bit-identical to
     qvStrainOscN60 (compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME). FAIL voids the
     potential arms until explained."""
    for n, steps, tag, model in (("60", 376, "Pot", "dropOscillationPotential"),
                                 ("80", 576, "Pot", "dropOscillationPotential"),
                                 ("104", 852, "Pot", "dropOscillationPotential"),
                                 ("60", 376, "StrainPF", "linearFlow")):
        name = f"qv{tag}OscN{n}" if tag == "Pot" else "qvStrainOscN60PF"
        written.append(write(
            name, "oscillatingStrain3D", "leiaSemiLagrangeLevelSetFoam", 8, "parallel",
            kin(METHOD_STATIC, {"N_CELLS": n, "END_TIME": "6", "BC": "zeroGradient", "END_REFERENCE": "none",
                                "PROFILE": ["quadraticSphere", "signedDistance"],
                                "OSC_STRAIN_DT": "%.13g" % (1.0/steps), "OSC_STRAIN_WRITE_STEPS": str(steps//2),
                                "OSC_STRAIN_MODEL": model,
                                "PURGE_WRITE": "0", "REPORT_WRITE_ONLY": "true"}),
            _KP, keep="all", runtime=600))
    written.append(write(
        "qvAmrTranslationUniform", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
        kin(METHOD_STATIC, {"BC": "characteristicProfile", "N_CELLS": ["64", "128"], "END_TIME": "1.9",
                            "OSCILLATION": "on", "END_REFERENCE": "characteristic",
                            "PROFILE": "quadraticSphere", "PURGE_WRITE": "2",
                            "REPORT_WRITE_ONLY": "true"}),
        """The uniform reference of qvAmrTranslation (round-3 referee, item 5): the same flow on the
uniform mesh of the finest cells, N = 64 and 128. PREDICTION: the adapted shape error at T/2 and T
within 1 % of this run."""))
    # ---------------------------------------------------------------- kinematic
    written.append(write(
        "qvTranslationExactSerial", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 1, "serial",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "N_CELLS": ["32", "64"],
                            "END_TIME": "1.6", "OSCILLATION": "off",
                            "END_REFERENCE": "translate", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        """The sphere leaves through the outflow wall (exactness of the transport of a quadratic).
PREDICTION: E_L1 and E_L2 of psi below 1e-8 at N = 32 and 64 (CFL 0.5 before: 2.4e-10 to
8.5e-10); serial and 4 ranks equal to 1e-12."""))
    written.append(write(
        "qvTranslationExactNp4", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 4, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "N_CELLS": ["32", "64"],
                            "END_TIME": "1.6", "OSCILLATION": "off",
                            "END_REFERENCE": "translate", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        "The 4-rank twin of qvTranslationExactSerial (same prediction)."))
    # rotation: the step law of CFL 0.3 as a fixed step (dt = 2 pi / n, one revolution)
    for n, steps in ((72, 1500), (102, 2125), (144, 3000)):
        written.append(write(
            f"qvRotationN{n}", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
            kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                                "DELTA_T": repr(6.283185307179586 / steps), "N_CELLS": str(n),
                                "END_TIME": "6.283185307179586", "OSCILLATION": "off",
                                "END_REFERENCE": "none", "PROFILE": "quadraticSphere",
                                "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
            f"""Rigid rotation along the walls, one revolution, N = {n}, dt = 2 pi/{steps} (the CFL 0.3 of
the method as a fixed step; the earlier ladder ran at 0.5). PREDICTION: observed order of
E_L1 and E_L2 of psi over the ladder N = 72, 102, 144 at least 1.8 (before: 2.00)."""))
    # rotation: time-step study at N = 128 (the step is the axis of the study)
    written.append(write(
        "qvRotationDt", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                            "DELTA_T": ["0.003926990816987241", "0.001963495408493621",
                                        "0.0009817477042468104"],
                            "N_CELLS": "128", "END_TIME": "6.283185307179586",
                            "OSCILLATION": "off", "END_REFERENCE": "none",
                            "PROFILE": "quadraticSphere", "PURGE_WRITE": "2",
                            "REPORT_WRITE_ONLY": "false"}),
        """Time-step study at N = 128 (DELTA_T is the axis). PREDICTION: order in dt of E_L1 at least
1.8 (before: 2.0)."""))
    written.append(write(
        "qvRotationDtIdentity", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 48, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                            "DELTA_T": "0.003926990816987241", "N_CELLS": "128",
                            "END_TIME": "6.283185307179586", "OSCILLATION": "off",
                            "END_REFERENCE": "none", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        """Identity check of the time-step study: the coarsest step of wallTensorRotationCellGradDt3D
(cubicLatticeWallTensor, 48 ranks, 2026-11-30) with the class of the method. The rotation
fixes psi on every inflow face (rigidMotionProfile), where cubicLatticeWallTensorKeptInflow
runs the code of cubicLatticeWallTensor. PREDICTION: psiError.csv equal in every L1 and L2
column; then the pre-print takes the three steps of wallTensorRotationCellGradDt3D."""))
    for flow, case in (("Shear", "3Dshear"), ("Deformation", "3Ddeformation")):
        bc = {"BC": "characteristicProfile"} if flow == "Shear" else {}
        written.append(write(
            f"qv{flow}", case, "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
            kin(METHOD_STATIC, dict(bc, N_CELLS=["32", "64", "128"], END_TIME="3.0",
                                    PROFILE="quadraticSphere", END_REFERENCE="characteristic",
                                    SL_RESCALE_EVENTS="0", PURGE_WRITE="2",
                                    REPORT_WRITE_ONLY="true")),
            f"""The {flow.lower()} flow, reversed at T/2, uniform mesh. PREDICTION: {'bit-identical to exactShearWall3D (quadraticSphere arm): the shear case fixes psi on every inflow face, so the kept-inflow rule never acts' if flow == 'Shear' else 'shape and volume error at T within 10 % of paperDeformationUnitCube3D (the velocity vanishes on the walls, so the wall treatment changes the far field only)'}."""))
    written.append(write(
        "qvDeformationN256", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", 96, "parallel",
        kin(METHOD_STATIC, dict(N_CELLS="256", END_TIME="3.0", PROFILE="quadraticSphere",
                                END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0",
                                PURGE_WRITE="2", REPORT_WRITE_ONLY="true")),
        "The rung N = 256 of qvDeformation (same prediction).", runtime=900))
    # AMR translation with oscillating velocity
    amr = dict(METHOD_AMR, AMR_MAX_LEVEL="2")
    written.append(write(
        "qvAmrTranslation", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
        kin(amr, {"BC": "characteristicProfile", "N_CELLS": ["16", "32"], "END_TIME": "1.9",
                  "OSCILLATION": "on", "END_REFERENCE": "characteristic",
                  "PROFILE": "quadraticSphere", "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "true"}),
        """Refinement and coarsening without strain: the sphere translates back and forth, two
levels on base N = 16 and 32 (finest 64 and 128). PREDICTION: e_psi^max below 1e-4 and the
shape error at T below 1e-4 at both resolutions (before, cubicLatticeWallTensor with the same
band: 8.5e-6 / 3.3e-5 at 64, 2.3e-6 / 1.1e-5 at 128).""", keep="processors"))
    written.append(write(
        "qvAmrTranslationNoCoarsening", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 16,
        "parallel",
        kin(dict(amr, AMR_UNREFINE="false"),
            {"BC": "characteristicProfile", "N_CELLS": ["16", "32"], "END_TIME": "1.9",
             "OSCILLATION": "on", "END_REFERENCE": "characteristic",
             "PROFILE": "quadraticSphere", "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "true"}),
        "Control arm of qvAmrTranslation: AMR_UNREFINE false (no coarsening).", keep="processors"))
    # AMR deformation
    for base, np_ in ((["16", "32"], 16), (["64"], 48)):
        tag = "B" + "B".join(base)
        written.append(write(
            f"qvAmrDeformation{tag}", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", np_,
            "parallel",
            kin(amr, dict(N_CELLS=base, END_TIME="3.0", PROFILE="quadraticSphere",
                          END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0",
                          PURGE_WRITE="2", REPORT_WRITE_ONLY="true")),
            """The deformation flow on adapted meshes, two levels (finest = 4 x base). PREDICTION:
shape error at T within 1.3 times the uniform mesh of the same finest size (qvDeformation,
qvDeformationN256) at every rung (before, interval 3 and the band without the wall zone:
1.02, 1.11, 1.77).""", keep="processors", runtime=900))
    written.append(write(
        "qvAmrDeformationNoCoarseningB64", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", 48,
        "parallel",
        kin(dict(amr, AMR_UNREFINE="false"),
            dict(N_CELLS="64", END_TIME="3.0", PROFILE="quadraticSphere",
                 END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0", PURGE_WRITE="2",
                 REPORT_WRITE_ONLY="true")),
        """Control arm of qvAmrDeformationB64 (N_f = 256): AMR_UNREFINE false. PREDICTION: shape error at T
within 1 % of the uniform mesh qvDeformationN256 (as at N_f = 64 and 128).""", keep="processors",
        runtime=900))
    written.append(write(
        "qvAmrDeformationNoCoarseningB16B32", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", 16,
        "parallel",
        kin(dict(amr, AMR_UNREFINE="false"),
            dict(N_CELLS=["16", "32"], END_TIME="3.0", PROFILE="quadraticSphere",
                 END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0", PURGE_WRITE="2",
                 REPORT_WRITE_ONLY="true")),
        "Control arm of qvAmrDeformation: AMR_UNREFINE false (no coarsening).", keep="processors"))
    # static curvature and volume fraction
    for shape, case, prob in (
            ("Sphere", "3Ddeformation", {"PROFILE": "quadraticSphere"}),
            ("Ellipsoid", "ellipsoidDroplet3D", {"PROFILE": "quadraticEllipsoid",
                                                 "PSI_SURFACE": "signedDistanceEllipsoid"})):
        ax = dict(METHOD_SL)
        ax.update(prob)
        ax.update({"N_CELLS": ["32", "50", "80", "128"], "DIV": "linear", "PURGE_WRITE": "2"})
        written.append(write(
            f"qvCurvature{shape}", case, "leiaTestMeanCurvature", 1, "serial", ax,
            f"""Static {shape.lower()}: the curvature of the method (rows solverCellFootEvalFace and
solverFootEvalFace of leiaTestFaceCurvature.csv) and the volume fraction (leiaSetFields.csv).
PREDICTION: curvature L1 and L2 below 1e-6 relative at every N (a quadric is reproduced);
volume fraction second order."""))
    # static gate of the geometry fit cubicLatticeHessianFoot (2026-12-15)
    _HF = """STATIC GATE of the geometry fit cubicLatticeHessianFoot (2026-12-15): the curvature at the foot
point with the Hessian corrected by grad H (row solverCellFootEvalFace of leiaTestFaceCurvature.csv,
the per-cell delivery that the coupled method uses). Base = GEOMETRY_FIT none (the method).
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  S1 (signed distance, sphere and ellipsoid, T != 0): the base row converges at first order (L2
     order 0.7 to 1.3); with cubicLatticeHessianFoot the L2 order is at least 1.8 over the ladder
     and the L2 error at N = 128 is at least 5 times below the base. FALSIFIED if the order stays
     below 1.5.
  S2 (quadratic ellipsoid, T = 0 up to round-off): the row equals the base within 1e-10 relative."""
    for name, case, prob in (
            ("qvCurvSDSphereBase", "3Ddeformation", {"PROFILE": "signedDistance"}),
            ("qvCurvSDSphereHF", "3Ddeformation", {"PROFILE": "signedDistance",
                                                   "GEOMETRY_FIT": "cubicLatticeHessianFoot"}),
            ("qvCurvSDEllipsoidBase", "ellipsoidDroplet3D", {"PROFILE": "signedDistance",
                                                             "PSI_SURFACE": "signedDistanceEllipsoid"}),
            ("qvCurvSDEllipsoidHF", "ellipsoidDroplet3D", {"PROFILE": "signedDistance",
                                                           "PSI_SURFACE": "signedDistanceEllipsoid",
                                                           "GEOMETRY_FIT": "cubicLatticeHessianFoot"}),
            ("qvCurvEllipsoidHF", "ellipsoidDroplet3D", {"PROFILE": "quadraticEllipsoid",
                                                         "PSI_SURFACE": "signedDistanceEllipsoid",
                                                         "GEOMETRY_FIT": "cubicLatticeHessianFoot"})):
        ax = dict(METHOD_SL)
        ax.update(prob)
        ax.update({"N_CELLS": ["32", "50", "80", "128"], "DIV": "linear", "PURGE_WRITE": "2"})
        written.append(write(name, case, "leiaTestMeanCurvature", 1, "serial", ax, _HF))
    # A/B of the boundary-face token in the kinematic cases (2026-12-15): 3Dshear, 3Ddeformation and
    # ellipsoidDroplet3D did not render SL_STENCIL_BOUNDARY_FACES before today, so their studies ran
    # with the code default include, not with inflowOnly of METHOD_SL.
    _BF = """A/B OF THE BOUNDARY-FACE TOKEN (2026-12-15). Until today the 3Dshear template did not render
SL_STENCIL_BOUNDARY_FACES, so qvShear (and qvDeformation, qvCurvatureEllipsoid) ran with the code
default include, not with inflowOnly of the method. Both arms N = 32, 8 processes, identical except
the token. PRE-REGISTERED READ-OUT: if every column of the metrics CSV is equal (compare_metrics_csv
--tol 0), the earlier studies stand; otherwise they are void and are re-run with the token."""
    for name, bf in (("qvShearBfInclude", "include"), ("qvShearBfInflowOnly", "inflowOnly")):
        sh = [w for w in written if os.path.basename(w[0]) == "qvShear.yaml"][0][1]
        ax = dict(sh)
        ax.update({"N_CELLS": "32", "SL_STENCIL_BOUNDARY_FACES": bf})
        written.append(write(name, "3Dshear", "leiaSemiLagrangeLevelSetFoam", 8, "parallel", ax, _BF))
    # INERTNESS GATE of the template change of 2026-12-15 (supervisor: one face viscosity, geo_lin, for
    # every case; every method token rendered by every case). Each pair is the same config text under
    # two names: Before runs on the templates of 4d1ad82e, After on the new templates, same binaries.
    _TPL = """INERTNESS GATE of the template change of 2026-12-15. The 3D droplet templates now render
VISCOSITY_FACE_MODEL (geo_lin, the new repository default and the former code default), PHASE_INDICATOR,
SL_SCHEME, SL_LIMITER, SL_STENCIL; translatingDroplet3D also SL_CLIP, the value-bound and cone entries,
SL_QUAD_PIVOT_TOL and SL_WRITE_FIT_ORDER; 3Dtranslation and 3DsphereRotation render SL_STENCIL. Every
rendered value equals the code default that ran before. A short copy of the production config, 4 ranks.
PRE-REGISTERED READ-OUT (2026-12-15, before the run): Before (templates of 4d1ad82e) and After (new
templates) are equal in every column of every metrics CSV (compare_metrics_csv.py --tol 0, skipping the
wall-clock columns), and the solver banners differ only in the case path and the PID. FALSIFIED by any
difference: then every v3 study of that case is re-run with the new templates."""
    _src = {w[0]: w[1] for w in written}
    def _ax(name):
        return dict(_src[os.path.join(OUT, name + ".yaml")])
    gates = [
        ("Osc", "oscillatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam", "qvDropOscN80Cell",
         {"N_CELLS": "48", "END_TIME": "0.0007", "WRITE_INTERVAL": "0.0007"}, "-alphaName alpha.water"),
        ("Stat", "stationaryDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam", "qvDropStatN80Cell",
         {"N_CELLS": "48", "END_TIME": "0.0007", "WRITE_INTERVAL": "0.0007"}, "-alphaName alpha.water"),
        ("Trans", "translatingDroplet3D", "leiaSemiLagrangianLevelSetTwoPhaseFoam", "qvDropTransN80Cell",
         {"N_CELLS": "48", "END_TIME": "0.0007", "WRITE_INTERVAL": "0.0007"}, "-alphaName alpha.water"),
        ("Transl", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", "qvTranslationExactNp4",
         {"N_CELLS": "32", "END_TIME": "0.1"}, "-alphaName alpha"),
        ("Rot", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", "qvRotationN72",
         {"N_CELLS": "32", "END_TIME": "0.05"}, "-alphaName alpha"),
    ]
    for tag, case, solver, srcname, over, sf in gates:
        ax = _ax(srcname)
        ax.update(over)
        for when in ("Before", "After"):
            written.append(write(f"qvGateTpl{tag}{when}", case, solver, 4, "parallel", ax, _TPL,
                                 setfields=sf))
    # THE FOOT-CENTRED GEOMETRY FIT (2026-12-15, supervisor: "build option 1 and run the droplet
    # screens"). Gates first, then the screens; every read-out written before the run.
    _FCG = """GATES of the geometry fit cubicLatticeFootCentred (2026-12-15, commit 634f22b3, built on the FE host).
G0 INERTNESS of the rebuild (the class is new, the base class gained read-only accessors): the short
oscillating and translating configs of the template gate, unchanged, on the new binaries. PRE-REGISTERED:
every column of every metrics CSV equal to qvGateTpl{Osc,Trans}After at tolerance 0.
G3 DECOMPOSITION: the oscillating droplet with GEOMETRY_FIT cubicLatticeFootCentred, N_f = 48, 23 steps,
serial and 4 ranks. PRE-REGISTERED: kErrL2ForceFaces, kappaMeanForceFaces, l2MagUPrime and the m2 mode
coefficient agree to 1e-9 relative at every step, and the log reports foot-centred curvatures on every
rank (the fallback count below 1 % of the evaluations). G1/G2 (static, curvature_on_state.sh on the five
written states): the class equals the base per-cell delivery to 1e-6 relative at t = 0 (a quadric is
reproduced exactly) and the Python arm B2 to 1 1/m rms on the transported states."""
    for name, src, over, np_, mode in (
            ("qvGateFcInertOsc", "qvGateTplOscAfter", {}, 4, "parallel"),
            ("qvGateFcInertTrans", "qvGateTplTransAfter", {}, 4, "parallel"),
            ("qvGateFcSerialOsc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeFootCentred"}, 1, "serial"),
            ("qvGateFcNp4Osc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeFootCentred"}, 4, "parallel"),
            # G3 CONTROL (pre-registered 2026-12-15 after G3 failed: serial and 4 ranks differ by up to
            # 11 % in kErrL2ForceFaces with the new class): the BASE delivery serial, compared with
            # qvGateTplOscAfter (4 ranks). If it differs at the same level, the decomposition dependence
            # is not the new class's; if it agrees to 1e-9, the class is decomposition-dependent.
            ("qvGateFcSerialBaseOsc", "qvGateTplOscAfter", {}, 1, "serial")):
        ax = dict({w[0]: w[1] for w in written}[os.path.join(OUT, src + ".yaml")])
        ax.update(over)
        written.append(write(name, "oscillatingDroplet3D" if "Osc" in name else "translatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", np_, mode, ax, _FCG,
                             setfields="-alphaName alpha.water"))
    _FCS = """SCREENS of the geometry fit cubicLatticeFootCentred (2026-12-15), N_f = 80, the production
configuration of qvDrop{Osc,Stat,Trans}N80Cell plus GEOMETRY_FIT cubicLatticeFootCentred (the per-cell
delivery takes the curvature at the foot point from the fit centred there; nothing else changes).
MEASURED before (same states, Python arm B2): the foot-centred fit keeps most of the capillary power that
the per-cell delivery loses, and has its own error of +3.6 to +5.5 % of the initial power at 0.5 to 1 ms,
of the sign that under-damps. Known: per cell 26.9 1/s, parallel surface 2.7 1/s, Lamb 5.0 1/s.
PRE-REGISTERED READ-OUT (2026-12-15, before the run):
  S1 oscillating: if the evaluation away from the fit centre causes the over-damping, the damping rate is
     below 10 1/s; FALSIFIED above 20 1/s. As a delivery it passes within 2.5 to 7.5 1/s with the period
     within 3 % of Lamb's. Escalation on a pass: the ladder N_f = 60, 104.
  S2 stationary: curvature error kErrL2ForceFaces/kappa at T below 1e-6 and parasitic currents l2|U'|
     below 1e-7 (a quadratic sphere is reproduced exactly by every quadratic fit).
  S3 translating: every step completes; curvature error at T below 5e-3 (per cell 1.14e-3, parallel
     surface 1.57e-3: all three are small); shape and volume errors within 20 % of the per-cell arm.
  All: the log reports the fallback count to the base fit; above 5 % of the evaluations the arm does not
     test the class and is not read."""
    for case, (tag, prob) in DROP_PROBLEM.items():
        _a = ns("cellFootPointEvaluatedFace", dict(prob, N_CELLS="80"))
        _a["GEOMETRY_FIT"] = "cubicLatticeFootCentred"
        written.append(write(f"qvDrop{tag}N80FootC", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", _a, _FCS, setfields="-alphaName alpha.water"))
    _ZSG = """GATES of the geometry fit cubicLatticeZeroSetParaboloid (2026-12-17, supervisor: "yes, build the zero-set
paraboloid class and run the gates"; built on the FE host in a new tree). The curvature at the foot point from a
paraboloid fitted to the zero crossings of psi in the 5 x 5 x 5 lattice block (STATUS 11.49 item 28).
G0 INERTNESS of the rebuild (the class is new; cubicLatticeFootCentred's members became protected, access only):
the short oscillating and translating configs of the template gate on the new binaries. PRE-REGISTERED: every
column of every metrics CSV equal to qvGateTpl{Osc,Trans}After at tolerance 0.
G3 DECOMPOSITION: the oscillating droplet with the class, N_f = 48, serial against 4 ranks. PRE-REGISTERED (the
base delivery itself differs by up to 2.5e-8 between serial and 4 ranks, MEASURED 2026-12-15, qvGateFcSerialBaseOsc):
kErrL2ForceFaces, kappaMeanForceFaces, l2MagUPrime and the m2 mode coefficient agree to 1e-7 relative at every
step, and the log reports zero-set curvatures on every rank with the fallback below 1 % of the evaluations.
G1 (static, curvature_on_state.sh on the five written states of qvDropOscN80CellFields): the class agrees with the
Python arm pyZeroSetFit (zero_set_fit_test.py) within 0.3 %-points of power and 10 % of the L2 about the mean at
every state (the class starts from the closest point, Python from a Newton point along the gradient, and the
class takes the other triple at the block edge)."""
    for name, src, over, np_, mode in (
            ("qvGateZsInertOsc", "qvGateTplOscAfter", {}, 4, "parallel"),
            ("qvGateZsInertTrans", "qvGateTplTransAfter", {}, 4, "parallel"),
            ("qvGateZsSerialOsc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeZeroSetParaboloid"}, 1, "serial"),
            ("qvGateZsNp4Osc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeZeroSetParaboloid"}, 4, "parallel")):
        ax = dict({w[0]: w[1] for w in written}[os.path.join(OUT, src + ".yaml")])
        ax.update(over)
        written.append(write(name, "oscillatingDroplet3D" if "Osc" in name else "translatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", np_, mode, ax, _ZSG,
                             setfields="-alphaName alpha.water"))
    _ZSS = """SCREENS of the geometry fit cubicLatticeZeroSetParaboloid (2026-12-17), N_f = 80, the production
configuration of qvDrop{Osc,Stat,Trans}N80Cell plus GEOMETRY_FIT cubicLatticeZeroSetParaboloid (the per-cell
delivery takes the curvature at the foot point from a paraboloid fitted to the zero crossings of psi; nothing else
changes). MEASURED before (Python, the five transported states): power error within 1 % at every state, the
smallest L2 about the force-weighted mean after transport; second order on static quadrics with a large constant
and a uniform bias of 0.7 %. Known: per cell 26.9 1/s, parallel surface 2.7 1/s, Lamb 5.0 1/s; the foot-centred
fit made the coupled loop unstable (growth 1.3e3 1/s on the stationary droplet).
PRE-REGISTERED READ-OUT (2026-12-17, before the run):
  P1 oscillating: as a delivery it passes within 2.5 to 7.5 1/s with the period within 3 % of Lamb's; below 10 1/s
     supports "the over-damping comes from the structure away from the zero set"; FALSIFIED above 20 1/s.
     Escalation on a pass: the ladder N_f = 60, 104.
  P2 stationary: STABLE: l2|U'| at T below 1e-5 m/s and l2|U'|(T)/l2|U'|(T/2) below 2 (no exponential growth like
     the foot-centred fit); kErrL2ForceFaces/kappa at T below 1e-2 (the paraboloid is not exact for a sphere: the
     static error at t = 0 is 7.8e-3 with a uniform bias). The uniform bias shifts the pressure jump by about 0.7 %.
  P3 translating: every step completes; kErrL2ForceFaces/kappa at T below 2e-2; shape and volume errors within
     20 % of the per-cell arm.
  All: the log reports the fallback count; above 5 % of the evaluations the arm does not test the class."""
    for case, (tag, prob) in DROP_PROBLEM.items():
        _a = ns("cellFootPointEvaluatedFace", dict(prob, N_CELLS="80"))
        _a["GEOMETRY_FIT"] = "cubicLatticeZeroSetParaboloid"
        written.append(write(f"qvDrop{tag}N80ZsP", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16, "parallel", _a, _ZSS, setfields="-alphaName alpha.water"))
    _HT = """THE HESSIAN INTERPOLATED AT THE FOOT POINT: geometry fit cubicLatticeHessianTrilinear (2026-12-17,
supervisor: "Do the C++ implementation change and test that", on the SLLS curvature note "Interpolate the Hessian
at the interface" of the theory work). The curvature at the foot point x* of the per-cell delivery is evaluated
with H* = sum_a w_a H_a, the trilinear interpolation of the fitted centre Hessians of the eight lattice centres
around x*, and the gradient of the cell's own fit at x*. The weights reproduce linear functions, so
H* = H(x*) + O(h^2) for smooth data. Corners from the 27 lattice entries of the cell: where |s_j| >= h the weights
extrapolate (counted in the log). Nothing else changes. Related route (negative log 2026-12-15):
cubicLatticeHessianFoot adds grad(H).s with central differences and corrects the gradient; second order on the
static gates (signed-distance sphere 1.36e-3 at N = 128, 22 times below the base) and the oscillating droplet
GAINED energy (kinetic-energy peaks 3.62e-9 -> 3.72e-9 J, prolate extreme +1.33 a0 at 8 ms).
PRE-REGISTERED READ-OUT (2026-12-17, before any run):
  H0 inertness of the rebuild (a new class only): qvGateHtInert{Osc,Trans} equal to qvGateZsInert{Osc,Trans}
     (tree leia-amr-zs) in every column of every metrics CSV at tolerance 0.
  H1 static, row solverCellFootEvalFace of leiaTestMeanCurvature.csv, N = 32, 50, 80, 128:
     signed-distance sphere and ellipsoid: L2 order at least 1.8 between the two finest rungs and the L2 error
     at N = 128 at least 5 times below the base (1.20e-1 ... 3.03e-2 and 1.71e-1 ... 4.89e-2); FALSIFIED if
     the order stays below 1.5. Quadratic ellipsoid: the row equals the base within 1e-10 relative (every
     fitted Hessian is exact and equal). The log counts: the extrapolating evaluations are reported with the
     result; fallbacks below 1 % of the evaluations. SL_STENCIL_BOUNDARY_FACES include, as in the base and
     HessianFoot rows (this test has no flux for inflowOnly; the first launch stopped at the lookup of phi).
  H2 decomposition, oscillating droplet with the class, serial against 4 ranks (as G3 of the zero-set
     paraboloid): kErrL2ForceFaces, kappaMeanForceFaces, l2MagUPrime and m2CosCoefficient agree to 1e-7
     relative at every step.
  H3 screens at N_f = 80, the production configuration of qvDrop{Osc,Stat,Trans}N80Cell plus GEOMETRY_FIT:
     oscillating: PASSES as a fix if the damping rate is within 2.5 to 7.5 1/s, the period within 3 % of Lamb's,
       and no kinetic-energy peak exceeds the one before it; FALSIFIED as a fix above 20 1/s (no effect) or if
       the kinetic-energy peaks grow (the route of cubicLatticeHessianFoot). PREDICTION (H, before the run):
       the convex weights differ from the central differences only at second order, so the drop gains energy as
       with cubicLatticeHessianFoot; a pass would show that the extrapolating weights or the gradient
       correction of that class caused the gain.
     stationary: l2|U'| at T below 1e-5 m/s and l2|U'|(T)/l2|U'|(T/2) below 2; the quadratic sphere stays near a
       quadratic, so every metric within 10 % of qvDropStatN80Cell.
     translating: every step completes; kErrL2ForceFaces at T falls at least 2 times from 1.14e-3 (per cell) if
       the first-order Hessian error sets it, FALSIFIED below a 20 % fall; shape and volume within 10 % of the
       per-cell arm."""
    for name, case, prob in (
            ("qvCurvSDSphereHT", "3Ddeformation", {"PROFILE": "signedDistance"}),
            ("qvCurvSDEllipsoidHT", "ellipsoidDroplet3D", {"PROFILE": "signedDistance",
                                                           "PSI_SURFACE": "signedDistanceEllipsoid"}),
            ("qvCurvEllipsoidHT", "ellipsoidDroplet3D", {"PROFILE": "quadraticEllipsoid",
                                                         "PSI_SURFACE": "signedDistanceEllipsoid"})):
        ax = dict(METHOD_SL)
        ax.update(prob)
        ax["GEOMETRY_FIT"] = "cubicLatticeHessianTrilinear"
        # The static test has no flux, and inflowOnly reads phi: the base and HessianFoot rows
        # (qvCurvSD*{Base,HF}, 2026-12-15) ran with the code default include, before the template
        # rendered the token. include keeps the comparison to one variable.
        ax["SL_STENCIL_BOUNDARY_FACES"] = "include"
        ax.update({"N_CELLS": ["32", "50", "80", "128"], "DIV": "linear", "PURGE_WRITE": "2"})
        written.append(write(name, case, "leiaTestMeanCurvature", 1, "serial", ax, _HT))
    for name, src, over, np_, mode in (
            ("qvGateHtInertOsc", "qvGateTplOscAfter", {}, 4, "parallel"),
            ("qvGateHtInertTrans", "qvGateTplTransAfter", {}, 4, "parallel"),
            ("qvGateHtSerialOsc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeHessianTrilinear"}, 1, "serial"),
            ("qvGateHtNp4Osc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeHessianTrilinear"}, 4, "parallel")):
        ax = dict({w[0]: w[1] for w in written}[os.path.join(OUT, src + ".yaml")])
        ax.update(over)
        written.append(write(name, "oscillatingDroplet3D" if "Osc" in name else "translatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", np_, mode, ax, _HT,
                             setfields="-alphaName alpha.water"))
    for case, (tag, prob) in DROP_PROBLEM.items():
        _a = ns("cellFootPointEvaluatedFace", dict(prob, N_CELLS="80"))
        _a["GEOMETRY_FIT"] = "cubicLatticeHessianTrilinear"
        # stationary and translating on 8 ranks (two free 8-core sets of one NUMA node each); H2 bounds
        # the effect of the decomposition on the gated columns by 1e-8
        written.append(write(f"qvDrop{tag}N80HT", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16 if tag == "Osc" else 8, "parallel", _a, _HT,
                             setfields="-alphaName alpha.water"))
    _HC = """THE HESSIAN INTERPOLATED AT THE FOOT POINT WITH CONVEX WEIGHTS EVERYWHERE: geometry fit
cubicLatticeHessianConvex (2026-12-17, supervisor: "yes, build the convex variant now in a new tree"). The parent
cubicLatticeHessianTrilinear extrapolates where the foot point is at least h from the cell centre in one direction
(22 % of the evaluations in its screens; on a lattice sphere 30 % of the full or empty support cells and none of the
cut cells). This class interpolates on the cell k of the box of the foot point that is closest to c: every corner
is a lattice entry of k, so the weights are convex at every foot point. k is a stencil entry of c; if it is on
another rank, the query goes to its owner and the interpolated Hessian comes back (two exchanges per update, every
rank takes part). The result is cached per cell in update(); the gradient stays that of the cell's own fit.
PRE-REGISTERED READ-OUT (2026-12-17, before any run):
  C0 inertness: qvGateHcInert{Osc,Trans} equal to qvGateZsInert{Osc,Trans} in every column at tolerance 0.
  C1 static, as H1 of the parent: signed-distance sphere and ellipsoid L2 order at least 1.8 between the two finest
     rungs; PREDICTION (DERIVED: both interpolations are second-order consistent, the constants differ only in the
     cells that extrapolate in the parent) the L2 error at N = 128 within a factor 2 of the parent (4.73e-4 and
     2.53e-3). Quadratic ellipsoid equal to the base within 1e-10 relative in E_L1 and E_L2.
  C2 decomposition: serial against 4 ranks and against 8 ranks, kErrL2ForceFaces, kappaMeanForceFaces, l2MagUPrime
     and m2CosCoefficient agree to 1e-7 relative at every step; the log shows remote queries (> 0) on the parallel
     runs, else the exchange is not tested; the convex cache gives at least 99 % of the evaluations.
  C3 screens at N_f = 80, the thresholds of H3: oscillating passes as a fix within 2.5 to 7.5 1/s with the period
     within 3 % of Lamb's and no growing kinetic-energy peak, FALSIFIED as a fix above 20 1/s or with growing
     peaks. Read with the parent: if the parent gains energy and this class does not, the extrapolating weights
     caused the gain; if both gain, the interpolated Hessian itself does. Stationary and translating as H3."""
    for name, case, prob in (
            ("qvCurvSDSphereHC", "3Ddeformation", {"PROFILE": "signedDistance"}),
            ("qvCurvSDEllipsoidHC", "ellipsoidDroplet3D", {"PROFILE": "signedDistance",
                                                           "PSI_SURFACE": "signedDistanceEllipsoid"}),
            ("qvCurvEllipsoidHC", "ellipsoidDroplet3D", {"PROFILE": "quadraticEllipsoid",
                                                         "PSI_SURFACE": "signedDistanceEllipsoid"})):
        ax = dict(METHOD_SL)
        ax.update(prob)
        ax["GEOMETRY_FIT"] = "cubicLatticeHessianConvex"
        ax["SL_STENCIL_BOUNDARY_FACES"] = "include"   # as qvCurv*HT: the static test has no flux
        ax.update({"N_CELLS": ["32", "50", "80", "128"], "DIV": "linear", "PURGE_WRITE": "2"})
        written.append(write(name, case, "leiaTestMeanCurvature", 1, "serial", ax, _HC))
    for name, src, over, np_, mode in (
            ("qvGateHcInertOsc", "qvGateTplOscAfter", {}, 4, "parallel"),
            ("qvGateHcInertTrans", "qvGateTplTransAfter", {}, 4, "parallel"),
            ("qvGateHcSerialOsc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeHessianConvex"}, 1, "serial"),
            ("qvGateHcNp4Osc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeHessianConvex"}, 4, "parallel"),
            ("qvGateHcNp8Osc", "qvGateTplOscAfter", {"GEOMETRY_FIT": "cubicLatticeHessianConvex"}, 8, "parallel")):
        ax = dict({w[0]: w[1] for w in written}[os.path.join(OUT, src + ".yaml")])
        ax.update(over)
        written.append(write(name, "oscillatingDroplet3D" if "Osc" in name else "translatingDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", np_, mode, ax, _HC,
                             setfields="-alphaName alpha.water"))
    for case, (tag, prob) in DROP_PROBLEM.items():
        _a = ns("cellFootPointEvaluatedFace", dict(prob, N_CELLS="80"))
        _a["GEOMETRY_FIT"] = "cubicLatticeHessianConvex"
        written.append(write(f"qvDrop{tag}N80HC", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                             16 if tag == "Osc" else 8, "parallel", _a, _HC,
                             setfields="-alphaName alpha.water"))
    _FCW = """DIAGNOSTIC of the instability of cubicLatticeFootCentred (2026-12-16, supervisor: "yes, run the two
stationary diagnostic runs"). The configuration of qvDropStatN80FootC, END_TIME 8 ms (1134 steps), fields
written every 0.5 ms and kept. Arm Adapted: the production mesh adaptation, as in the screen. Arm Uniform:
the uniform mesh of the finest cells (N_f = 80), otherwise identical.
MEASURED before (screen, STATUS 11.49 item 23): curvature error and l2|U'| grow by 10 times per 250 steps
(1.76 ms) from step 300 to 1500, from 1e-9 m/s; at t = 8 ms (step 1134) the screen has l2|U'| near 1e-5 m/s,
still small, so the written states show the LINEAR mode. The saturated end state had no cell-to-cell pattern.
PRE-REGISTERED READ-OUT (2026-12-16, before the run):
  W1 Adapted reproduces the screen: every column of its CSV equal to the screen's first 1134 rows
     (compare_metrics_csv --tol 0, timing columns skipped). Else the field writes change the run and
     the arm is read only for its own history.
  W2 Uniform: if l2|U'| grows by more than 10 times between 3 and 8 ms at a rate within a factor 2 of the
     adapted arm, the mesh adaptation is NOT the cause. If it grows by less than 3 times over 3 to 8 ms,
     the adaptation is part of the mechanism.
  W3 Pattern of the curvature error e = kappa - 2000 1/m in the interface cells at the written times of
     the growth (curvature_error_pattern.py): CELL-TO-CELL if more than 70 % of the neighbour pairs have
     opposite signs or |corr with (-1)^(i+j+k)| > 0.5; LOW MODE if |corr| > 0.5 with a spherical mode of
     degree l <= 4; LOCALIZED if the largest 1 % of |e| carries more than half of sum e^2, and then the
     cells are located (refinement-level edge, fallback cells, position of the foot point in its cell).
     Otherwise the pattern is not classified by these tests, and the report says so.
  The read-out decides only the mechanism; neither arm can pass the method."""
    for _arm, _adapt in (("Adapted", True), ("Uniform", False)):
        _a = ns("cellFootPointEvaluatedFace",
                dict(DROP_PROBLEM["stationaryDroplet3D"][1], N_CELLS="80", END_TIME="0.008",
                     WRITE_INTERVAL="0.0005"), adapted=_adapt)
        _a["GEOMETRY_FIT"] = "cubicLatticeFootCentred"
        written.append(write(f"qvDiagStatFootC{_arm}", "stationaryDroplet3D",
                             "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel", _a, _FCW,
                             keep="all", setfields="-alphaName alpha.water", runtime=900))
    if check:
        bad = 0
        for path, axes in written:
            for k, v in METHOD_SL.items():
                if axes.get(k) != v and k not in ARM_TOKENS \
                        and os.path.basename(path) not in ("qvShearBfInclude.yaml",  # the A/B control
                                                           "qvCurvSDSphereHT.yaml", "qvCurvSDEllipsoidHT.yaml",
                                                           "qvCurvEllipsoidHT.yaml", "qvCurvSDSphereHC.yaml",
                                                           "qvCurvSDEllipsoidHC.yaml",
                                                           "qvCurvEllipsoidHC.yaml"):  # matched to the base rows
                    print(f"{os.path.basename(path)}: {k} = {axes.get(k)} != {v}")
                    bad += 1
        # the coupled solver: METHOD_NS as well
        for path, axes in written:
            if "TwoPhaseFoam" not in open(path).read():
                continue
            for k, v in METHOD_NS.items():
                if axes.get(k) != v and k not in ARM_TOKENS:
                    print(f"{os.path.basename(path)}: {k} = {axes.get(k)} != {v} (METHOD_NS)")
                    bad += 1
        # every method token must be rendered by the case (else a code default runs)
        import glob, re
        import yaml
        method = set(METHOD_SL) | set(METHOD_NS) | set(METHOD_KIN) | set(METHOD_AMR) | set(METHOD_STATIC)
        rendered = {}
        unrendered = 0
        for path, axes in written:
            y = yaml.safe_load(open(path))
            case, solver = y["case"], y["solver"]
            if case not in rendered:
                toks = set()
                for f in glob.glob(os.path.join(REPO, "cases", case, "**", "*"), recursive=True):
                    if os.path.isfile(f):
                        toks |= set(re.findall(r"@!([A-Z0-9_]+)!@", open(f, errors="ignore").read()))
                rendered[case] = toks
            miss = sorted((set(axes) & method) - rendered[case] - NOT_READ_BY_SOLVER.get(solver, set()))
            if miss:
                print(f"{os.path.basename(path)}: case {case} does not render {miss}")
                unrendered += 1
        print(f"{len(written)} configs, {bad} deviations from METHOD_SL/METHOD_NS, "
              f"{unrendered} configs with method tokens the case does not render")
        return 1 if (bad or unrendered) else 0
    for path, _ in written:
        print(os.path.relpath(path, REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main(check="--check" in sys.argv))
