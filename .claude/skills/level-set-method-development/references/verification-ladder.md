# The verification ladder, cases and read-outs

KB: `hubs/verification`, `concepts/method-gates`, `concepts/error-vector-and-read-out-instants`,
`concepts/richardson-ladders-and-orders`, `concepts/advection-regression-set`,
`concepts/seam-checks-and-decomposition-invariance`, `concepts/bit-identity-and-inertness-gates`.

## The ladder (escalate only on a pass)

| rung | cost | examples in leia | what it isolates |
|---|---|---|---|
| exact-solution unit gate | seconds | curvature of a sphere, the curvature stencil gate (`leiaTestCurvatureStencil`), the extension against u(Pi) or u(Y) (`leiaTestVelocityExtension`), the DAVOF plane gate | one operator against a closed form; the app exits non-zero on failure |
| static field gate | minutes | the static source gate at u = 0 (eight initial fields), the static extension test on q != 1 inputs (distance, scaled distance, r^2 - R^2) | estimator accuracy and its noise gain on a frozen interface |
| kinematic transport | min - hours | `2Dtranslation` (one way; O(1) displacement), `2Dvortex`, `3Dshear`, `3Ddeformation`, the marker test `markerTest2D` | transport order with NO force in the loop |
| well-balanced coupled | hours | droplets with prescribed exact curvature | force balance without the curvature estimator |
| coupled 2D | hours | `make gate GATE=methodGate2D CANDIDATES=<name>` (1D exact arm, 2D shear, stationary, translating, oscillating droplet at np 4) | the method in the two-phase solver |
| coupled 3D, polyhedral | core-hours | `methodGate3D` after a 2D pass; polyhedral rungs | 3D stencils, polyhedra |

Anything new passes the 4-rank gate before any larger study: decompose with >= 4 subdomains
(and include a rank without interface cells: a 16-rank AMR run deadlocked on 2026-12-01), run,
then CHECK the step count and the CSV, not the exit code; add a serial-vs-np 4 equivalence where
the study is parallel. Serial passes say nothing about collectives, halo exchange and coupled
patches.

## Read-out rules

- L1 and L2 only (never L_inf). Orders between consecutive rungs; at least three rungs; the first
  rung R/h >= 10; the same parity of N. 2D: cell count doubles per rung or h halves; 3D: h ratio >=
  1.3 per rung (Celik et al. 2008). Richardson with GCI for a quantity without an exact value.
- Reversed flows: gradient at T/2, shape at T, volume at both; prefer one-way flows for a gradient
  claim.
- Report per topological layer when the consumer reads layers (the curvature stencil).
- The whole vector: shape, volume, gradient, alpha bounds, spurious currents, pressure jump,
  curvature, rank count, wall clock.

## Cases built for the PDE / velocity-extension line

- `leiaTestVelocityExtension` (static): `testInput distance | scaledDistance | quadratic`; CSVs
  `leiaTestVelocityExtension{,Exact,Layers}.csv`; per-layer errors against u(Pi), u(Y) and the
  blend reference; read-outs `pde_a_static_analysis.py`, `pde_a6_analysis.py`.
- `markerTest2D` (transport): `gradedSphere` psi0 = g(z)(|z| - R), q0 = g from 0.70 to 1.30;
  `linearFlow` v = G (x - x0) + b (tokens MT_GXX ... MT_UY); function object `interfaceMarkers`
  (720 markers moved by RK4 with the analytic velocity; E_Q = q_h - q0, E_POS = psi_h/q0, and
  E_QRAW = q_h - |F^{-T} grad psi0| with the deformation gradient F for the run WITHOUT extension);
  read-outs `pde_b1_analysis.py` to `pde_b5_analysis.py`, figure
  `plot_b_marker_histories.py`. Without feedback the exact q on a marker is q0 (extension) or
  |F^{-T} grad psi0| (no extension).
- Planned (plan sections 6, 8, 10a): the oracle extension from the exact foot point; the plateau
  test of the band width (curvature at the interface layer must not change when the band grows);
  the source with feedback on markers (q' = q f(q) along markers, closed form for the logistic and
  rational laws); the AMR gates E-A1 to E-A4 (fixed 2:1 transition, mapping, dynamic, coupled).

## Pre-registration template (config header)

    # <LINE>, <STEP>: <question in one line> (<date>, STATUS <section>)
    # MEASURED so far: <the numbers that motivate the run>
    # DERIVED (before the run): <the discrete argument; what each arm can and cannot show>
    # Case/arms: <case, mesh, N ladder, CFL law, arms (one variable each), controls>
    # PRE-REGISTERED (<date>, before any run):
    #   X1 <metric> <threshold> over <rung pairs> at <instant>
    #   ...
    # FALSIFIED: <the result that kills the idea, and what follows>
    # HOW IT COULD PASS FOR THE WRONG REASON: <check>
