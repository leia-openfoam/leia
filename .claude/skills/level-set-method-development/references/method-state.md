# State of the method lines (2026-12-04)

Short form only. Every claim points to its source; the knowledge base (KB) note is the reference
and wins on any difference. MEASURED = a run produced it; DERIVED = written analysis;
HYPOTHESIS = not yet tested. Re-check the KB before relying on a line: this file ages.

## 1. Semi-Lagrangian level set (SLLS), production transport

KB: `hubs/advection`, `models/sl-reconstruction`, `concepts/sl-amplification-symbol`,
`concepts/polyhedral-fit-amplification`, `concepts/sl-ghost-cell-reconstruction`,
`concepts/sl-dynamic-amr`, `concepts/sl-wall-boundary-treatment`.

- Transport: departure point by a departure-centred AB2 foot; psi at the foot from a constant-free
  quadratic weighted least-squares VALUE fit on a compact cell stencil (normal equations; QR is
  bit-identical and fails identically); trace velocity from the reconstructed projected flux.
  Second order on hexahedra and polyhedra (MEASURED, METHOD.md 8).
- The reconstruct-and-evaluate operator amplifies: spectral radius 1.0044 on hexahedra, 1.0111 on
  cfMesh polyhedra; a quadratic-exact rule evaluated off the cell centre cannot have Lebesgue
  constant 1 (DERIVED). The acceptance criterion rho <= 1 is met nowhere (OPEN).
- The fit is ill-conditioned on cfMesh boundary-layer polyhedra (condition numbers to 1e12);
  invisible in gates whose velocity vanishes at the walls (MEASURED 2026-09-05).
- psi must never have a fixed value on a patch (exact outflow value grew 1.1 per step).
- At a 2:1 hexRef8 transition the original fit is destroyed; ghost values at the positions of the
  missing fine neighbours restore second order (refined box, shape order 1.97; STATUS 11.35,
  decomposition fix 11.38).
- Dynamic AMR (branch `feature/slls-amr`, blastAMR with load balancing; STATUS 11.44 to 11.48):
  unit-cube operator, quadratic mesh transfer (child = parent quadratic at its centre; merged =
  mean minus (h^2/8) tr H), refinement band family. Results: the adaptation is clean (refine-all
  equals uniform); a disturbance at the downstream band edge decays upstream only by
  (1 - c)/(1 + c) per cell (c = local Courant number); the error at T exceeds the uniform mesh
  (information lost by coarsening). The supervisor's band rule (2026-12-01): the interface stays in
  the uniform finest region; seed = sign-change cells; layers from the stencil of the curvature of
  the balanced force + fit + guard + travel; thicker band for a longer adaptation interval; class
  `interfaceStencil`. One adapted cell-step costs about 18 times a static one (OPEN: shared
  reconstruction object). Goal: coupled Navier-Stokes results with dynamic AMR by 2026-12-20.
- Without redistancing the gradient drifts in coupled runs (oscillating droplet, band gradient
  error grows exponentially after t = 0.05 s at N = 200). Redistancing lines are closed (PDE
  reinitialisation divergent; geometric redistancing static only).

## 2. Curvature and the surface tension force

KB: `hubs/surface-tension`, `concepts/cell-centre-inverse-curvature`, `concepts/curvature-from-the-fit`,
`concepts/balanced-force-csf-flux`, `concepts/well-balanced-exact-curvature-gate`.

- Production curvature `cellCentreInverse` (each cell's own fit scaled by the parallel-surface
  inverse; not extended from the interface layer). Balanced CSF on faces.
- The compact UFVM curvature div(grad psi/|grad psi|) reads the layers l <= 2 (cell) and l <= 3
  (face) around the sign-change layer; pointCellsLeastSquares one more. An O(h) error inside that
  depth makes the curvature error grow as 1/h; one layer outside it has no effect (MEASURED, exact
  stencil gate, STATUS 11.33). This is the source of every band width: no free parameter.
- The well-balanced gate with exact curvature gives zero velocity in all arms: it separates
  force-balance bugs from estimator error.

## 3. Eulerian level set (the PDE line of Bothe and Soga)

KB: `concepts/pde-level-set-verification`, `concepts/eulerian-fv-transport`,
`concepts/closest-point-extension`, `concepts/projection-blend-extension`; plan
`docs/plan-velocity-extension-verification.md`; STATUS 11.29 to 11.40.

Model: d_t psi + u_e . grad psi = psi f(|grad psi|), u_e(x) = u(Y(x)), Y = x - psi grad psi/|grad psi|^2
(the Newton point). Without feedback (f = 0), q = |grad psi| is constant along the characteristics
for any flow; with feedback, q obeys q' = q f(q) along them.

- Transport (material form ddt + div(phiExt, psi) - Sp(div phiExt, psi), linearUpwind, CN):
  second order under translation (step 0.1) and under pure strain against its own exact q
  (deformation gradient along markers, W2: orders 1.99/2.00). The transport is sound (MEASURED).
- Static extension against the exact reference (step A, STATUS 11.39): the Newton-point extension
  (`projectionBlend`, distance first, Taylor sample u + grad u.(Y - x)) is second order on layers
  0..3 for q from 0.3 to 1.25, independent of q; its error grows with the layer (layer 3 = 37 x
  layer 0). The nearest-point extension (`closestPoint`, newton step, layer band,
  extendThroughFade) is second order against u(Pi); 12 x more accurate in layer 3 on a signed
  distance; its face flux degrades at the face between layers 3 and 4 (fade). The distance step
  and the levelSet band of closestPoint assume a distance and fail at q != 1 (negative log).
  meshWave is first order.
- Transport with the extension, the marker test (step B, STATUS 11.40; case `markerTest2D`,
  `gradedSphere`, `linearFlow`, function object `interfaceMarkers`): translation passes; under
  pure strain both extensions show a growing noise in q on the markers. DEFECT 1: a band whose
  blend/fade is a fixed number of cells makes the error at T GROW under refinement; a wider band
  delays and reduces it. DEFECT 2: with the blend at a fixed physical width (instrument) the error
  converges, but at first order (orders 1.0 to 1.45). Ruled out (negative log): time scheme,
  limiter, flux form, rate proportional to band width, medial axis.
- Not built yet: the oracle arm of step B (extension from the exact foot point). The step-B runs
  computed Y from psi_h, so they contain the feedback loop of step C.

### The normal-strain budget of a truncated extension (DERIVED 2026-12-04, not yet tested)

Write u_e(x) = u(p) + w(d) [u(x) - u(p)], p the foot point, d the distance, w = 0 for d <= D1
(full extension) and w = 1 for d >= D2 (the flow velocity). For a smooth u,
(u(x) - u(p)).n ~ d a_n with a_n = n.grad(u).n, so the normal strain rate of u_e is

    d_n(u_e . n) ~ s(d) a_n,   s(d) = (d w(d))',

and along a characteristic q' = -q s(d) a_n. Because d w = 0 at D1 and = D2 at D2,

    integral_{D1}^{D2} s dd = D2,   mean of s over the blend = D2/(D2 - D1) > 1.

Consequences: (i) any band that returns exactly to u at a finite distance makes the normal strain
in the blend LARGER than that of the flow itself (a cosine blend from 4 h to 8 h peaks at
s ~ 2.9): q in the blend changes faster than with no extension at all; (ii) if the blend is a fixed
number of cells, the profile of q across it has a fixed shape in cell units, so its truncation
error does not vanish under refinement (consistent with DEFECT 1); (iii) s <= 1 everywhere is
possible only if the extension does NOT return exactly to u: the extremal choice is the algebraic
return w = 1 - c/d beyond the full band, which keeps s in [0, 1] and makes u_e - u = O(c |grad u|)
far away. HYPOTHESES to test with the marker test: a blend with s <= 1 + eps removes the growth
seen in DEFECT 1; a blend length derived from local geometry (the reach, about 1/|kappa|) instead
of cells removes the non-convergence; DEFECT 2 is the s > 1 amplification in the blend.

## 4. Source terms (gradient control, feedback)

KB: `hubs/gradient-control`, `concepts/source-discretisation-defects`,
`concepts/static-source-gate-eulerian`, `concepts/algebraic-rescaling-eulerian`,
`concepts/combined-source-note`, `concepts/sdpls-source-eulerian`.

- A centred q (= |grad psi|) in the source amplifies grid-scale extrema at the slope of the law,
  even at u = 0, for every law tested, in the SL and the Eulerian line (MEASURED 2026-10-13/29).
- A one-sided (upwind) q is stable, but its fixed point is first order: the zero set moves by a
  fraction of a cell (MEASURED). A stable, second-order q is OPEN.
- The algebraic rescaling of psi: once works; every step fails (MEASURED 2026-10-31).
- The SDPLS strain source R drains or diverges the coupled droplet (curvature seed); its material
  form Rdiv was withdrawn. The combined source fails the shape order of the 2D method gate.
- A source band of 3 cells is not enough for the strain term (1D stretch, q 0.53 against 1).
- At u = 0 a small source update can start below the solver tolerance and the solve does nothing:
  count iterations, `minIter 1` where a diagonal solve carries the signal.
- Step D of the plan (Eulerian source with the extension) waits for the cause of the step-B
  defect. The feedback moves characteristics away from the interface (velocity -Phi f'(q) n,
  manuscript eq. 3.2), which can make the band edge an outflow boundary (HYPOTHESIS).
