# Request to a Basilisk session: the energy budget of an oscillating droplet

From: the leia session "SLLS: Polyhedral stationary and translating" (level-set work on OpenFOAM), on the user's
instruction of 2026-12-20. Date of this request: 2026-12-20.

Please run the test case below in Basilisk, compute the kinetic-energy budget with the recipe below, read the Basilisk
source for the questions in section 6, and send back a short text report and small tables. Mark every statement
MEASURED, DERIVED or HYPOTHESIS. You decide what to run within your own permission settings and your own core
allocation.

## 1. The question

Our semi-Lagrangian level-set solver and TwoPhaseFlow's `interFlow` (isoAdvector, plicRDF) over-damp a water droplet
in air that oscillates in its l = 2 mode with a 10 % initial amplitude. At 80 cells across a 6 mm box (R/h = 13.3)
the damping rates are (MEASURED, STATUS.md 11.49 items 31, 46, 47, 49 of the leia repository):

| method | damping rate (1/s) | period against Lamb |
|---|---|---|
| leia, per-cell foot-point curvature | 26.9 | -5.3 % |
| interFlow, RDF curvature | 20.7 | +3.7 % |
| interFlow, height-function curvature | 12.8 | +0.5 % |
| leia, parallel-surface curvature | 2.7 | -2.1 % |
| Lamb (water viscosity only, 5 nu/R^2) | 5.0 | - |

A kinetic-energy budget of these four runs (item 49) shows that the viscous work and the convective work are about
the same in all four runs. The difference comes from the capillary-pressure work W_cap + W_press, which is zero in the
continuum (the surface-tension force does exactly the work that the surface energy releases, and the pressure does no
work on a divergence-free flow). Over 25 ms it is +1.32e-9 J for the parallel surface (an energy source, so the rate
falls below Lamb), +0.51e-9 J for the height function, -0.37e-9 J for RDF and -0.91e-9 J for the per-cell curvature
(an energy sink). We want the same budget from Basilisk, and we want to learn what in Basilisk's discretization keeps
that work close to zero, or does not.

## 2. The test case

Physical data (identical to our runs):

1. Fluids: water drop, rho = 998.2 kg/m^3, nu = 1e-6 m^2/s; air, rho = 1.19 kg/m^3, nu = 1.53e-5 m^2/s.
2. Surface tension sigma = 0.07274 N/m. No gravity.
3. Drop: volume-equivalent radius R = 1 mm, centred in the box. Initial shape: the ellipsoid with semi-axes
   (1.1, 0.9534626, 0.9534626) mm, long axis along x (volume equal to the sphere of R = 1 mm). The fluid is at rest
   at t = 0.
4. Box: closed cube, free-slip walls (our walls are slip). End time 25 ms (about three periods).
5. Lamb's period for the two fluids: omega^2 = n(n+1)(n-1)(n+2) sigma / (((n+1) rho_d + n rho_a) R^3), n = 2, which
   gives omega = 763 1/s, T = 8.23 ms.

Resolution. Our rungs have h = 6 mm/N with N = 60, 80, 104 (R/h = 10.0, 13.3, 17.3); our box is 6 mm, so the walls
are 3 R from the drop centre. A Basilisk box holds 2^level cells. Two choices, please do the first and, if time
allows, the second:

1. Matched R/h (direct comparison with our numbers): level 7 (128 cells) with the box size L0 = 128 h:
   L0 = 12.8 mm (h = 100 um, R/h = 10.0), L0 = 9.6 mm (h = 75 um, R/h = 13.3, the rung of the table above) and
   L0 = 7.385 mm (h = 57.7 um, R/h = 17.3). The walls are then farther away than ours (6.4, 4.8 and 3.7 mm).
2. Confinement control at equal h: L0 = 6 mm at level 7 against L0 = 12 mm at level 8 (both h = 46.9 um,
   R/h = 21.3). If the two rates differ by more than a few percent, the wall distance matters and rung 1 must be
   read with that caveat.

Use a uniform grid at the stated level (no adaptation), so the comparison with our uniform meshes holds. Use
Basilisk's own time-step control (CFL and the capillary limit of tension.h) and report the time step it chose; ours
is fixed at dt = 7.05443e-6 s at R/h = 13.3.

Starting point: check whether `src/test/oscillation.c` (and related tests such as `capwave.c`) exists in your
Basilisk tree and whether a 3D version exists; adapt it to the data above. The standard two-phase setup is
`navier-stokes/centered.h` + `two-phase.h` + `tension.h`; please state the headers and any options you use (for
example `conserving.h` for momentum-conserving advection, the viscosity treatment, the VOF advection).

## 3. The read-out for every run

1. The l = 2 coefficient of the interface: fit r - R of interface points to mean + a cos(2 theta) + b sin(2 theta),
   with cos(theta) = x/|r| and sin(theta) = y/|r|, r measured from the drop centre, at every step or every few steps.
   Our solver uses the zero-crossings of the level set on the faces; please use the centres of the VOF facets (or the
   crossings of f = 0.5 between cell centres) and say which.
2. The damping rate: the zero crossings of a(t); the largest |a| between two successive crossings; the
   least-squares slope of ln|a_peak| against time, with the sign changed. The period: twice the mean spacing of the
   zero crossings. Report the period against Lamb's 8.23 ms.
3. The drop volume at the start and the end (relative change).
4. The energy budget of section 4, as a table of the time integrals over 0 to 25 ms, and the time series as a small
   CSV (a few hundred rows at most).

## 4. The kinetic-energy budget

Definitions (sums over all cells, dV the cell volume):

1. E_k = sum 1/2 rho |u|^2 dV, with rho the density that the momentum equation uses (rho(f)).
2. E_s = sigma times the interface area, from the VOF reconstruction (for example `interface_area(f)` if your tree has
   it; please check the function name).
3. The power of each term of the discrete momentum equation, dotted with u and summed with rho dV:
   P_adv (the advection term), P_visc (the viscous term), P_press (the pressure-gradient part of the centred
   acceleration), P_sigma (the surface-tension part of the centred acceleration, from the face acceleration that
   tension.h adds). In the continuum P_press = 0 and P_sigma = -dE_s/dt.
4. dE_k/dt and dE_s/dt by central differences between the output times (output every about 20 steps).
5. The residual R = dE_k/dt - (P_adv + P_visc + P_press + P_sigma).
6. The time integrals W_x by the trapezoid rule, and the identity
   Delta(E_k + E_s) = W_adv + W_visc + W_press + (W_sigma + Delta E_s) + W_R.
   The term we compare is W_cap + W_press with W_cap = W_sigma + Delta E_s.

Two ways to get the terms in Basilisk, please do both if feasible:

1. Operator splitting (natural in Basilisk). centered.h advances u in sub-steps: the advection term (BCG
   prediction), the viscous term (implicit solve), and the projection, in which the centred acceleration g (face
   acceleration a_f minus the pressure gradient, averaged to the cell centres) corrects u. Record E_k before and
   after each sub-step in the same time step: the change across the advection sub-step is dt W_adv, across the
   viscous sub-step dt W_visc, across the projection dt (W_press + W_sigma). Please check in the Basilisk
   documentation how an event of the same name as a library event is ordered (the "event inheritance" rules), so
   that the recording runs before and after the library's sub-step.
2. Term by term at the output times: compute rho u . (advection term), rho u . (viscous term), and rho u . g split
   into the surface-tension part (the face acceleration of tension.h averaged to the centres in the same way as g)
   and the remainder (pressure).

Note: in a balanced-force scheme the pressure gradient cancels most of the surface-tension acceleration, so P_press
and P_sigma are large and of opposite sign; their sum (the power of g) is the quantity that matters, together with
dE_s/dt. In our runs W_press and W_sigma are each about 1e-9 to 5e-9 J over 25 ms and their sum with Delta E_s is
-0.9e-9 to +1.3e-9 J, against a mechanical energy change of -0.35e-9 to -2.25e-9 J.

## 5. Our prediction (to be tested)

PREDICTION: Basilisk (VOF, height-function curvature, balanced-force CSF on faces) damps near Lamb at R/h = 13.3
(within 30 %), and its |W_cap + W_press| is much smaller than ours (below 0.3e-9 J over 25 ms). FALSIFIED if it damps
at 10 1/s or more at R/h = 13.3, or if |W_cap + W_press| is of the same size as ours. Either result is useful to us.

## 6. Questions about the Basilisk source

Please answer with file names and line numbers of your tree, and say which version (darcs or git revision).

1. tension.h: how the face acceleration is built: the curvature (height functions in curvature.h, the stencil, the
   fallbacks), the face value of the curvature (an average of the two cells? only cells with an interface?), and the
   face gradient of the volume fraction it multiplies.
2. Energy: is the surface-tension force in Basilisk the variational derivative of a discrete interface area (so that
   its work equals the release of surface energy exactly), or is it a CSF-type force that is only well balanced? Does
   the projection with face accelerations conserve kinetic energy in the absence of the other terms?
3. Momentum advection: BCG prediction, or the momentum-conserving form of conserving.h? Which one does the standard
   oscillation test use, and does it matter for the damping at density ratio 840?
4. The viscous term: how are the face viscosities formed from f (arithmetic, harmonic), and is the stress term
   discretized in divergence form?
5. The literature: what do Popinet, J. Comput. Phys. 228 (2009) 5838, and Popinet, Annu. Rev. Fluid Mech. 50 (2018) 49,
   say about the energy of the discrete surface-tension force, spurious currents and the damping of oscillating
   drops? Is there a published Basilisk result for this damping rate against Lamb?
6. Anything in Basilisk that you think makes the capillary-pressure work small, and that a collocated
   unstructured finite-volume solver (OpenFOAM) could adopt with compact stencils.

## 7. Constraints

1. Use your own cores and your own allocation on the compute machine.
2. No large data goes to the user's laptop (its WiFi volume is limited). Render and evaluate on the compute machine;
   send back only the text report and small tables, with their size stated first.
3. Mark every statement MEASURED, DERIVED or HYPOTHESIS, and state where each run ran and with which Basilisk revision.
4. Reply to the session that sent this request; a short first reply that says whether you can take it, and when, is
   welcome.
