# Research plan: Lamb's decay rate for the oscillating droplet

Date: 2026-12-26. Branch: `feature/slls-amr`. Status: started 2026-12-26; the supervisor asked to proceed
after the seed runs, under the constraint of section 0. D1 and D2 are decided (section 6).
Numbers: `STATUS.md` 11.49, the item is given in brackets. Entry point for the code and the scripts:
`docs/sl-amr/handover-overdamping.md`. Marks: MEASURED, DERIVED, HYPOTHESIS.
Case: water in air, R = 1 mm, l = 2, 10 % amplitude, uniform N = 80 (R/h = 13.3), time step 7.05e-6 s.
"Extension" is `closestPointTrace`; "mean density" is `pressureFaceCoefficient meanDensity`.

## 0. The constraint on every remedy (supervisor, 2026-12-26)

"fix the decay rate, but keep our goal - KISS, quadratic reconstruction, quadratic initial data, high level of accuracy we have
now for stationary droplet, amr, everything we built, should stay, we need a non-invasive solution for the over-damping, without
modifying the method". The supervisor also asked to proceed with the plan after the seed runs.

1. These stay as they are: the quadratic reconstruction and its fit, the quadratic initial data, the semi-Lagrangian step, the
   volume fraction, the adaptive mesh and the load balancing. The CURVATURE MODEL may be corrected (supervisor, the same evening:
   "so fix the curvature model, don't change method fundamentaly").
2. The stationary droplet stays at its level of today (max|U| about 2e-8 m/s after 1000 steps, no growth). It is a gate of every
   candidate.
3. A candidate is ONE small run-time selectable option at an existing hook, inert by default. My reading of "non-invasive": the
   hooks that exist are the curvature evaluation and its delivery (`geometryFit`, `curvatureExtension`), the trace velocity
   (`velocityExtension`) and the face coefficient (`pressureFaceCoefficient`). A candidate that needs a new transport or a new
   state is outside the constraint. A curvature correction uses the same quadratic fit and stays exact on a quadric.
4. Between two candidates that pass, the simpler one wins. Each part of a pair must show by an arm without it that it is needed.
5. Consequence for the stages: Stage 3 (a new capillary force) and the DAVOF alternative of section 8 are outside the constraint.
   They are not started without a new decision of the supervisor. Arm B stays an instrument.

## 1. The question

Supervisor, 2026-12-26: the curvature is accurate and the parasitic currents of the stationary droplet are very
low. Why does the method miss the decay rate, when less accurate methods hit it?

### 1.1 The decay rate is a 1 % quantity (DERIVED)

The mode obeys a'' + 2 beta a' + omega^2 a = 0 with omega = 763 1/s and beta = 5.0 1/s. The damping force is
2 beta/omega = 1.3 % of the restoring force. Only the part of the force that is in phase with the VELOCITY changes the
rate. The part in phase with the displacement changes the period.

1. A spurious part in phase with the velocity of 1.3 % of the restoring force doubles the rate. For an error of 10 % in
   the rate that part must stay below 0.13 %.
2. A shift of the force by ONE time step changes the rate by omega^2 dt/2 = 2.05 1/s.
3. A large curvature error that depends on the shape only does no net work over a period. A small error that depends
   on the history of the flow does.

### 1.2 The two accurate tests do not test this quantity

1. The stationary droplet has a constant curvature and a level set that does not move. The quadratic level set is in the
   space of the fit, so the error is round-off. The test measures the balance of the force and the pressure. It does
   not measure the response of the force to a moving interface.
2. The static ellipsoid is also in the space of the fit (relative error 2.7e-4). The transported level set is not.
   MEASURED in the coupled run: the residual of the curvature about its smooth part is 0.070 to 0.100 in kappa R [68].
   The signal of the 10 % mode is 0.40 P2, with an rms of 0.18 over the sphere. The error is 40 to 55 % of the signal.

### 1.3 Which methods hit the rate (MEASURED)

Rate over Lamb's rate. Published benchmark (doi:10.48328/tudatalib-989, 5 % amplitude) at R/h = 10 and 20 [55]; our case
at R/h = 13.3 [46, 49, 50, 74].

| Method | R/h = 10 | R/h = 20 | our case, 13.3 |
|---|---|---|---|
| Basilisk (height function) | 1.31 | 0.98 | 0.86 (relayed) |
| interFlow, RDF | 2.9 | 1.67 | 4.1 |
| interFlow, paraboloid fit | 3.8 | 1.42 | - |
| interFlow, height function | - | - | 2.6 |
| interIsoFoam | 3.0 | -0.7 (grows) | - |
| interFoam | 13.7 | 5.1 | - |
| leia, per-cell curvature (baseline) | - | - | 5.4 |

Basilisk hits the rate. No OpenFOAM solver of this table does at R/h of 10 to 13. The question is what Basilisk's
discretization has.

### 1.4 Three properties decide, not the static accuracy

Rates in 1/s between zero crossings [50, 75]. The two-fluid reference is 5.4 (section 4, S0.3 checks it).

| Method | P1: the force depends on the interface only | P2: the flux that receives the force moves the interface | P3: the face inertia fits the face force | capillary + pressure | viscous | convective |
|---|---|---|---|---|---|---|
| theory | | | | 0 | 5.4 | 0 |
| Basilisk (relayed) | yes | yes | yes | near 0 | theory | near 0 |
| interFlow, height function | yes | yes | no | -2.0 | 12.0 | 3.4 |
| interFlow, RDF | yes | yes | no | +1.9 | 10.1 | 2.8 |
| leia, baseline | NO | NO | no | +10.7 | 11.9 | 4.7 |
| leia, extension + mean density, first half period | nearly | NO | yes (incomplete form) | -2.6 | 6.0 | 2.4 |

1. P1 and P2 go with a small capillary sink. P3 goes with a small excess of the viscous work. This is a correlation
   over six rows, not a proof. The plan tests each property by itself.
2. The level set breaks P1: psi has values in about six cell layers, but the force must depend on the zero set only. A
   change of psi that keeps the zero set (psi times a positive function g) is a GAUGE change. The strain of the flow
   changes g, the two-sided fit reads g, and the force gets a part that depends on the history.
3. The level set breaks P2: the semi-Lagrangian step moves psi with a point velocity. The capillary power is the sum of
   sigma kappa_f phi_f (alpha_N - alpha_P). No identity ties the two, so the surface energy that the transport releases is
   not the work that the flow receives.

### 1.5 The supervisor's view has support

MEASURED [75]: the extension with the mean density gives kinetic-energy peaks of 3.192 and 3.076 nJ. Lamb gives 3.181 and
3.053 nJ. The rate is 4.2 to 4.6 1/s and the volume error is 4.3e-4. The ingredients reach Lamb for two half periods. Two
cautions:

1. The run diverges at 23.6 ms. The curvature residual doubles about every 2.5 ms from the first state.
2. The rate contains a capillary source of 2.6 1/s and a convective sink of 2.4 1/s. The two cancel. A repaired capillary
   work alone gives about 8 1/s at this amplitude and resolution, because the upwind work stays (section 6, D1).

So the open problem is ONE slow growth, and then a budget in which each term is right.

## 2. What the growth is not (DERIVED)

A wrinkle of the zero set with a wavelength of 3.5 cells (l = 24) has a period of 0.194 ms (28 steps) and a viscous decay of
1127 1/s. The residual grows at 277 1/s without oscillation, in all layers along the normal by the same factor [75]. A free
capillary wave of the zero set does not behave so. HYPOTHESIS H-gauge: the growing pattern lives in the band values off
the zero set, where no physical force acts, and a small defect drives it in every step. Two drivers are possible:

- H-flux: the extended interface speed differs from the speed that the face flux gives (P2). The difference has a
  lattice pattern and it accumulates.
- H-read: the curvature fit reads the pattern of the band, the force answers, and the loop has a gain above one (P1).

## 3. Routes that this plan does not take

Closed in `negative-log.md`, with their conditions: time step, outer iterations, walls, box, viscosity model, transpose term
[13, 14, 50, 51, 60]; other fits of the same transported psi (side-scaled, wide, own-side, Hessian interpolation, element
quadrics, contour integral) [32 to 37, 53, 64 to 69]; the continuation of one side [67]; mixed bands [73, 74].

CORRECTION: on the evening of 2026-12-26 I proposed the exact curvature of the fitted ellipsoid as the decisive
intervention. That run exists [54]. It DIVERGED at 17.2 ms, because such a force does not restore a grid-scale wrinkle. Its
line re-opens it only as the l = 2 part added to a delivery that holds the grid scale. This plan does not repeat it.

## 4. The stages

A stage starts when the read-out of the stage before it names it. Each run is pre-registered in `STATUS.md` before it
starts. All filters are off. A 25 ms run is the first coupled gate of each new arm.

### Stage 0: existing data, no new run

| Step | Work | Read-out |
|---|---|---|
| S0.1 | Read-outs Q1 to Q3 of item 77 (the complete mean-density model) | as pre-registered |
| S0.2 | The flux mismatch on the stored states of EXThr16 and BASEhr (psi, phi, U every 20 steps): m_c = extended speed minus w_c of section 5 in each cut cell | H-flux SUPPORTED if the pattern of the time integral of m_c correlates with the position residual of the zero set at 0.5 or more; FALSIFIED below 0.2 |
| S0.3 | The reference: solve the initial-value problem of a viscous drop in a viscous gas (Prosperetti) numerically. The value 5.4 1/s is from memory and not checked | rate and kinetic-energy peaks over the first three periods, with the start from rest |
| S0.4 | Ask the Basilisk session for the time series and the budget of our case at 10 % and 5 % | a curve in our plot in place of the relayed number |
| S0.5 | `leiaKineticEnergyBudget` calls the family `pressureFaceCoefficient` | the residual of the budget below 1 1/s for a mean-density run |

### Stage 1: the closed loop about the sphere (the decisive diagnosis)

The over-damping is linear [35]: it does not fall at 5 % and 2.5 % amplitude. So the over-damping and the growth are both
properties of ONE operator, the time step linearized about the sphere. The sphere is an exact equilibrium of the solver
(2e-8 m/s), so a small seed gives a clean signal.

| Seed | psi at t = 0 | Exact answer |
|---|---|---|
| S0 | sphere | rest |
| SG, gauge | sphere times (1 + 1e-3 q), q a smooth pattern along the interface with a wavelength of 4 cells | rest: the zero set has not moved |
| SW, wrinkle | zero set displaced by 1e-3 h with the same q | oscillation, decay about 1000 1/s |
| S2, mode | l = 2 at 0.5 % amplitude | 763 1/s, 5.4 1/s |

Arms: the baseline and extension + mean density. 2000 steps (14 ms) each. S0 runs for the second arm only: seven runs.

Read-outs: the growth or decay rate of the curvature residual and of the kinetic energy; the gauge response G = peak kinetic
energy after SG over the peak after SW (exact: 0); for S2 the rate and the period.
Checks: the change of alpha by the SG seed must be below 1 % of the change by the SW seed, or SG is not a gauge seed. A
second amplitude (2e-3) for one seed must double the response.

| Result (extension arm) | Reading | Next |
|---|---|---|
| S0 or SG grows at 100 to 500 1/s | the growth is numerical and needs no mode flow | Stage 2 |
| SG gives G above 0.1, SW decays | H-read: the band drives the force | Stage 2, arm B first |
| SG stays at rest, SW does not decay | the speed of the zero set is wrong (H-flux) | Stage 2, arm A first |
| no seed grows | the growth needs the mode flow | S2 at 10 %, then S0.2 decides |

### Stage 2: remove the growth

**Arm A, the interface speed from the flux balance (property P2). My first choice.** Section 5 gives the derivation. A new
strategy `interfaceFluxBalance` of the family `traceSampler`, inert unless selected. The interface speed of a cut cell comes
from the wetted face fluxes, the same products alpha_f phi_f that build the mass flux.
Gates in this order:

1. Exact-solution gate: a plane at 20 orientations and offsets in a constant velocity (round-off), then a sphere in a linear
   and in a quadratic velocity at R/h = 10, 13.3, 20 (order at least 2). FAIL: the wet-centroid correction of section 5 is
   wrong or missing.
2. Replay on the recorded velocity: the kink stays below 0.05 of the plain size, the mode amplitude within 1 %.
3. Four ranks against one rank: equal within the solver tolerance.
4. Seeds S0, SG, SW: no growth.
5. Oscillating droplet, 25 ms. PASS: completed; the curvature residual at 20 ms at most 1.5 times its value at 5 ms;
   grid-scale capillary work within 1 1/s of zero. FALSIFIED: the residual still doubles in less than 5 ms.

**Arm B, the band tied to the zero set (property P1).** After each step the values outside the cut cells follow from the zero
set; the cut cells keep their transported values. This is a reinitialization of the band. CLAUDE.md forbids it as a fix.
It is a decision of the supervisor (D2). I would first use it as an instrument: if the growth disappears, H-read holds.

### Stage 3: the capillary work, if it is not zero after Stage 2

With the growth gone, the capillary source (smooth part -3.0 1/s, response 3.64 against 4 [75]) remains. The remedy by
construction is a force that is the derivative of a discrete surface energy: kappa_var,c = -(1/V_c) dA_h/d(alpha_c), with A_h
the area of the interface planes that also give alpha. With P2 the capillary work is then -sigma dA_h/dt, and its sum over a
period is zero. It is a sum over cells with a compact stencil, valid on polyhedra. The knowledge base names it as the target
since 2026-09 (`concepts/variational-capillary-force`); it was never built.
Risk, DERIVED from [65]: a curvature that is not constant on the sphere drives 0.05 m/s after one step. The discrete
equilibrium of A_h is not the exact sphere.
Order of work: (1) python replica on the sphere and on the stored states: spread of kappa_var on the sphere, symmetry of the
Jacobian, stiffness and gauge response against the chart of [69]; (2) the class only if the spread is below 0.1 % of kappa or
if the stationary droplet relaxes to rest; (3) the coupled gates of Stage 2.

### Stage 4: the translating droplet with the mean density

ONE setup must pass every case. MEASURED [76, 77]: with the mean density the curvature error on the force faces is 3 to 5 times
the default, also in the complete form at step 190. Q2 of item 77 gives the verdict.

1. The same pair on a uniform mesh. It separates the adaptive mesh from the method.
2. A map of the difference of phi per layer at step 20, from a short run that writes every step.
3. The same pair with the extension of Stage 2. The locator needs the local cell size first, because it holds one cell size
   for the mesh.

HYPOTHESIS: the projection cannot place its correction on the light faces any more, so it moves the fluxes of the cut cells,
and the transport carries that into psi. The extension reads the interface speed only and can remove this path.

### Stage 5: verification

1. Oscillating droplet at N = 60, 80, 104 with the time step of the capillary limit, at 10 %, 5 % and 2.5 % amplitude; the
   published case (R = 0.5 mm, 5 %, R/h = 10 and 20) next to Basilisk and interFlow.
2. Stationary and translating droplet; the static curvature; the advection regression set with the extension in the kinematic
   solver; 4 ranks against 1 rank.
3. Refined mesh, polyhedral mesh; then the 2D and the 3D method gates on Lichtenberg.
4. Derived settings: the band reach (6 layers today) and the trust distance (2 h) from the stencils that read the band.

## 5. The interface speed from the flux balance (DERIVED)

Let the plane of a cut cell have the area A_c and the normal n out of the liquid. Let alpha_f be the wetted fraction of a face
and phi_f the outward volume flux. The liquid part of the cell is a closed volume in a divergence-free flow:

    integral over the plane of u.n dA = - sum_f (flux through the wetted part of f)
    w_c = - (1/A_c) sum_f alpha_f phi_f                              (1)

1. The sum of w_c A_c over all cut cells is zero for a drop in a closed box, because each interior face enters twice with
   opposite signs. The interface speed conserves the volume.
2. The liquid flux is the one that carries the momentum, so the light and parasitic gas velocity does not enter. This gives the
   effect of the liquid-side sampler that I proposed before, without an extrapolation.
3. The solver has alpha_f and the exchange across processor faces already (`faceAreaFraction.H`, donor plane).
4. It holds for polyhedra, it is one sum per cell, and it has no parameter.

Two known errors, to be treated before the coupled run:

- Equation (1) takes the velocity as constant on a face. In a linear velocity field this gives an error of the order
  h |grad u| with a lattice pattern. Correction: the flux through the wetted part is alpha_f (phi_f + (x_wet - x_f).grad(u).S_f).
  The sums must still cancel per face, so one value per face is used.
- A small plane (A_c near zero) makes the quotient ill-conditioned. The speed at the interface point is the quotient of two sums
  over the point-neighbour cut cells, numerator and denominator with the same weights. The weights follow from the stencil.
  This is an interpolation along the interface, as the inverse-distance weights of isoAdvector are.

## 6. Decisions that belong to the supervisor

- **D1, the convection scheme.** Decided: Gauss upwind stays. MEASURED: it takes 2.4 to 4.7 1/s at 10 % and N = 80. DERIVED: this
  work is quadratic in the velocity times h, so its rate falls with the amplitude and with h. With upwind, the comparison with
  Lamb's linear theory is fair at small amplitude, or with refinement. Stage 5 measures it.
  DECIDED 2026-12-26 (supervisor): the comparison with Lamb at small amplitude and under refinement is accepted.
- **D2, arm B of Stage 2.** DECIDED 2026-12-26 (supervisor): "We should not do reinitialisation as a method, we can use it only
  as an investigative tool to learn what is going on." Arm B is an instrument and never a candidate.
- **D3, the order** of arm A and Stage 3.

## 7. Acceptance

One setup for all cases. For the oscillating droplet at N = 80, reference from S0.3:

| Quantity | Pass |
|---|---|
| 25 ms | completed; the curvature residual does not grow after 5 ms |
| Capillary + pressure work | within 1 1/s of zero in EACH half period |
| Viscous work | within 1 1/s of the reference |
| Convective work | reported; falls with amplitude and with h |
| Total rate | within 1 1/s of (reference + convective work); the error falls over three rungs |
| Period | within 1 % |
| Volume error | at most that of the baseline (2.5e-3) |
| Stationary, translating droplet | each metric at most 1.2 times the baseline |

A total rate near Lamb with terms that cancel is a FAIL.

## 8. Cost and stop rules

A 25 ms run takes about 1.5 h on 16 ranks (MEASURED, 40 steps per minute); three run side by side on the cores of this session.

| Stage | Compute time |
|---|---|
| 0 | minutes per read-out; S0.4 depends on the other session |
| 1 | about 2 h (seven runs of 2000 steps, three at a time) |
| 2, arm A | about 2.5 h (gates, seeds, one 25 ms run) |
| 3 | minutes for the replica; about 2.5 h if the class is built |
| 4 | about 2 h |
| 5 | FE host about one night for the uniform ladder; the method gates on Lichtenberg |

Stop and report: when a pre-registered read-out fails in a way that changes the order; when a step needs D1, D2 or D3; when arm
A and Stage 3 both fail. In the last case the level set with a two-sided band does not hold P1 and P2 in this coupling, and the
next proposal is the transport of alpha_f phi_f itself with the level set as the geometry (the DAVOF line of this repository).
