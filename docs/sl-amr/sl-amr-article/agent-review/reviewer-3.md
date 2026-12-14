# Referee report (Reviewer 3)

Manuscript: "A semi-Lagrangian unstructured finite-volume level-set method with a quadratic
least-squares fit and dynamic adaptive mesh refinement on cubic meshes"
(Marić, Fricke, Soga, Bothe), submitted to the Journal of Computational Physics.

Reviewer expertise: unstructured finite volume method in OpenFOAM, verification and validation
(mesh convergence, observed order, Richardson extrapolation, error norms), parallel computing
(domain decomposition, load balancing), reproducibility of computational research.

Page numbers refer to the 28-page PDF of the submission.

---

## 1. Summary of the submission

The authors propose a semi-Lagrangian (SL) transport of a cell-centred level-set function
$\phi$ for OpenFOAM's finite volume method. In each cell, a quadratic polynomial anchored at the
cell value is fitted by inverse-distance-squared weighted least squares to the 26 point neighbours;
on a uniform mesh of cubes the fit reduces to one fixed $9\times 26$ matrix (the "unit-cube
operator"). The new cell value is the polynomial of the arrival cell evaluated at a second-order
departure point (Eq. 10) that uses a least-squares velocity gradient (Eq. 11). No
reinitialisation, limiter or clipping is used. A numerical evaluation of the Fourier symbol
(Eq. 14) for two flow directions and sampled Courant numbers finds no amplification in the interior
for Co < 1 and amplification in wall cells whose departure point lies outside their data. For wall
cells, the authors transport the values of $\phi$ at boundary-face centres, boundary edges and
domain corners as additional unknowns and evaluate wall cells with a $3\times3\times3$
tensor-product Lagrange interpolant (Eqs. 16-17); a matrix-symbol evaluation (Table 1) finds no
growth for $0.1\le$ Co $\le 0.75$ and a small growth at Co = 0.0164.

The volume fraction follows from a least-squares plane per narrow-band cell and the
Detrixhe-Aslam tetrahedron formula (Eq. 19). The curvature is computed in closed form from the
gradient and Hessian of the same polynomial, either at a Newton foot point (exact for a quadratic
$\phi$) or with a parallel-surface correction for a signed distance (Eq. 21). The authors argue
that a quadratic $\phi$ (e.g. $\|\mathbf{x}-\mathbf{x}_0\|^2-R^2$) can therefore replace the signed
distance.

For dynamic AMR (blastAMR, 2:1 octree refinement of hexahedra, Scotch load balancing), the authors
define a band of the finest cells of $n_b = 3+1+g+t$ layers (Eq. 22) with an empirically chosen
guard $g=5$, a fit at level edges that uses children means with a second-moment correction (Eq. 23)
and ghost values from coarse polynomials, and a transfer of $\phi$ and of the velocity to new cells
that is exact for quadratics (Eq. 24). The coupling to a PIMPLE two-phase solver uses BDF2, upwind
momentum convection, balanced-force CSF and the consistent mass flux of Liu et al. (2023).

Verification (Section 9) comprises: exact translation of a quadratic sphere through an outflow
boundary (Table 2); rigid rotation with time-step and mesh refinement (Table 3); a shear flow and
the Enright deformation flow, reversed, with an exact reference by RK4 along characteristics at
$T/2$ and $T$ (Tables 4-6); a static sphere and ellipsoid for volume fraction and curvature
(Tables 7-8); an oscillating translation and the deformation flow on adapted meshes (Tables 9-10);
a stationary and an oscillating water droplet in air on uniform and adapted meshes (Tables 11-12);
and wall-clock times with and without load balancing (Table 13). The main claims are exactness for
quadratic $\phi$, second-order convergence in the shear flow, adapted-mesh results equal to those of
the uniform finest mesh (within 0.1 % for the droplets, with 23-41 % of the cells), and results
that do not depend on load balancing, with speed-ups of 1.12-2.94.

## 2. Overall assessment and recommendation

**Recommendation: major revision.**

The manuscript has several strengths. The method is built consistently around one property,
reproduction of quadratics, and the authors carry this property through the interior fit, the wall
interpolant, the level-edge fit and the mesh transfer. The code-verification tests that check this
property (Tables 2 and 3, and the wall-treatment rows of Table 9) are clean and well designed. The
authors use exact references at intermediate times of reversed flows (Eq. 32) rather than only the
endpoint, they report $L_1$/$L_2$ orders and avoid $L_\infty$ orders (with one exception, see
below), and they state several limitations openly (Section 10). The comparison of an adapted mesh
with the uniform mesh of its finest cells is the right way to separate AMR errors from
discretisation errors, and making Scotch run single-threaded for a reproducible partition is good
practice that should be more widely known.

In its present form, however, the evidence does not support several of the central claims at the
level that JCP requires:

1. The central claim of the paper is that the transporting polynomial also gives the curvature, so
   that a quadratic $\phi$ can replace the signed distance. It is demonstrated only for static
   interfaces that are exactly quadric (sphere, ellipsoid), where exactness follows by construction.
   The curvature of a transported $\phi$, which is no longer quadratic, is never measured. The
   coupled solver does not use the foot-point evaluation at all; it uses the parallel-surface
   correction, which the authors themselves state is designed for a signed distance.
2. The coupled droplet tests, which carry contributions (v) and (vi), do not run the method that
   the paper describes. They use a per-cell matrix fit with a fallback, the Gauss velocity gradient
   (which Table 3 shows to be first order at walls), the standard boundary data and no level-edge
   data. In addition, the adapted mesh refines most of the domain, and the band hardly moves. The
   test is therefore a weak test of *dynamic* AMR.
3. The performance and load-balancing results are single measurements. They have no repetitions,
   no description of the timing method, no per-rank load metrics, no cost breakdown and no
   comparison with the uniform mesh. The economic case for AMR (wall-clock time and memory against
   the uniform mesh) is not made.
4. The parallel implementation of a 26-point, point-neighbour stencil with boundary unknowns on
   edges and corners, ghost values and restricted data, across processor boundaries and after
   redistribution, is not described at all, although it is the hard part of an OpenFOAM
   implementation.
5. Reproducibility is incomplete. No archived release exists, and the results come from at least
   eleven different commits (one apparently from a modified working tree). Several numbers quoted
   in the text are in no table or figure.

Smaller methodological issues: the error measure $E_g$ is computed against a reconstructed, not an
exact, reference; orders are computed from non-monotone data; the accuracy of the RK4 reference
is not quantified; one $L_\infty$ order is given; and the paper has no result figure. These need
attention, but they can be repaired.

None of these problems is fatal. Most can be fixed with additional runs of moderate cost and with a
more complete description. I would be glad to see a revised version.

---

## 3. Major comments

### M1. The central claim (curvature from the transporting polynomial; a quadratic $\phi$ replaces the signed distance) is shown only in cases where it holds by construction.

*Location:* Introduction (italic main statement, p. 2-3; contribution (iv)); Section 6.2 (p. 11-12);
Section 8 ("Second", p. 15); Section 9.4 and Table 8 (p. 19-22); Conclusions (p. 25-26).

*Problem.* The foot-point curvature (i) is exact when $\phi$ is a quadratic polynomial in the
stencil, because the fit reproduces quadratics. Table 8 therefore confirms polynomial reproduction
for the sphere and the ellipsoid, which are quadrics. It does not test the claim that matters for
two-phase flow. Under transport by a non-uniform velocity, $\phi$ stops being quadratic (Section
9.3 states this). The gradient-error table (Table 6) shows that $\phi$ degrades in the deformation
flow ($E^{L_2}_{\nabla\phi}$ does not converge). The authors write (p. 20) that the accuracy for a
general interface "we have not tested here". In addition, the coupled solver (Section 8, "Second")
uses the parallel-surface correction (ii), which is exact only for a signed distance, and not the
foot-point evaluation. So the method that the paper promotes for the curvature is not the method
that the flow solver runs. The initial $\phi$ of the droplets (quadratic or signed distance) is not
stated.

*Why it matters.* The title, the abstract and the main statement all rest on the claim that the
same polynomial gives a usable curvature without a signed distance. For a JCP method paper, the
curvature accuracy of the *transported* level set is the quantity that decides whether the method
works in a flow solver.

*What the authors must do.*
- (a) Measure the curvature error of the transported $\phi$, both with the foot-point evaluation
  and with the parallel-surface correction, for the quadratic function and for the signed distance:
  at $T/2$ and at $T$ of the shear flow (where the exact interface is known from Eq. 32 and the
  exact curvature can be computed from the exact $\phi^e$), on at least three, preferably four,
  meshes, with observed orders.
- (b) Add a static test with a non-quadric interface (e.g. a perturbed sphere
  $r = R(1+\epsilon Y_\ell^m)$, or a torus) for both curvature variants, with
  $\phi$ = signed distance and $\phi$ = a smooth non-distance function.
- (c) State which $\phi$ and which curvature variant the droplets use, and explain why the coupled
  solver uses (ii) if the paper argues for (i). If (i) is not robust in the coupled solver, say so,
  and revise the main statement accordingly.
- (d) Report how often the fallback in (ii) ($|\text{denominator}|\le 1/2$) and failures of the
  Newton iteration in (i) occur in the transport and droplet tests.

### M2. The coupled droplet tests do not use the described method, and they test a nearly static adapted mesh.

*Location:* Section 9.7 (p. 23-25), Tables 11-12; contributions (v)-(vi); abstract.

*Problem.* (a) The droplet runs "fit every cell with its own matrix ... with a fallback to a
lower-order fit where the matrix of the normal equations is singular", use "the Gauss gradient of
the reconstructed velocity" in Eq. (10), and "the walls have the standard boundary data" (p. 23).
So none of the unit-cube operator (contribution i), the velocity gradient of Eq. (11), the wall
treatment (contribution iii) or the level-edge fit of Section 7.2 (contribution v) is used in the
only coupled tests.
(b) With $n_b=10$ fine layers plus 10 layers of each coarser level, $R/h_f$ = 10-17.3 and a
domain half-width of $3R$, the finest level covers the whole droplet and most of the surrounding
air. This is consistent with the reported cell fractions of 0.23-0.41. Table 13 shows zero
redistributions in the time loop for both droplets. The amplitude of the oscillating droplet is
$0.1R$ = 1-1.7 fine cells, well inside the band. Thus the adapted mesh is almost certainly static
after the initial adaptation, and the agreement to 4-5 digits mainly shows that the uniform and
adapted meshes are identical where the interface lives. That is a useful consistency check, but it
is not a verification of the refinement, coarsening and transfer of Sections 7.2-7.3 inside a
coupled solve.
(c) The translating droplet, the one coupled case with a moving band, appears only in the
timing table (Table 13), with no setup and no errors. The Introduction (p. 3) declares it future
work because its curvature error grows from the upstream side.

*Why it matters.* Contributions (v) and (vi) and the abstract claim that the adapted mesh
reproduces the uniform mesh "also with dynamic load balancing". The evidence covers a mesh that
does not change during the run, with a different fit, velocity gradient and wall treatment from
those of Sections 4-7.

*What the authors must do.*
- (a) Re-run the droplets with the method as described (unit-cube operator, level-edge data,
  Eq. 11, wall treatment where applicable), or explain precisely why this is not possible and
  remove the corresponding claims.
- (b) Report, for every adapted run, the number of cells refined and merged per mesh update over
  the time loop (a time history), the fraction of the domain at each level, and the closest
  distance (in fine cells) between a level edge and the interface.
- (c) Add a coupled case in which the band moves through coarse cells: e.g. a droplet in a larger
  domain (at least $16R$) with three levels, a translating droplet in a periodic domain (which
  avoids the inflow problem the authors mention), or a rising bubble. Report the same adapted /
  uniform ratios.
- (d) Either describe the translating droplet in Table 13 fully (setup and errors) or remove it.

### M3. Verification of the coupled solver: run length, convergence analysis and reference values.

*Location:* Section 9.7, Tables 11-12 (p. 24-25); Section 8 (p. 15-16).

*Problem.*
- (a) **Run length.** The runs end at $t=0.025$ s. With $t_\sigma=\sqrt{\rho^- R^3/\sigma}\approx
  3.7$ ms and $t_\mu = R^2/\nu^- \approx 1$ s, this is about 7 capillary times but only 2.5 % of the
  viscous time. The stationary droplet is therefore far from its numerical equilibrium, and the
  spurious currents at the final time are a transient value. The velocity norm is non-monotone in
  $N_f$ ($1.15\to1.72\to1.29\times10^{-6}$ m/s) and gives "order $-0.23$". No time history is shown.
- (b) **Orders from non-monotone data.** Table 11 gives "order 2.99" for $E_v$ with values
  $6.18, 6.24, 1.16\times10^{-7}$, and "order $-0.23$" for the velocity. An order computed from a
  non-monotone sequence has no meaning. The text does not say how a single order is computed from
  three meshes (least-squares fit? last pair?).
- (c) **Oscillating droplet.** The period deviation grows with refinement ($-1.36\%$,
  $-2.13\%$, $-2.55\%$), so the solution is not converging toward Lamb's value. The damping rate
  decreases through Lamb's value without a sign of convergence ($6.9\to5.6\to4.9$ s$^{-1}$). The
  authors dismiss the period deviation as amplitude and viscous effects (p. 25), but this is not
  shown. The run covers only about three periods ($T_L\approx 8.2$ ms), with an amplitude decay of
  about 12 %. The extraction of $T_2$ and $\lambda$ (fit window, number of zero crossings, fit
  model) is not described, and no uncertainty is given.
- (d) **Momentum convection.** The convective term uses first-order upwind (Section 8). This is
  irrelevant for the stationary droplet but not for the oscillating droplet. It may explain part of
  the trend in (c).
- (e) **Placement.** The droplet centre sits at a mesh vertex on every mesh ($N_f$ even, centred
  in the cube). This is the most symmetric placement. Curvature and spurious-current tests are
  normally repeated with random offsets of the centre and averaged (e.g. Popinet 2009).

*What the authors must do.*
- Run the stationary droplet to equilibrium (several viscous times, or at least until
  $\|\mathbf{v}\|$ has reached a plateau), and show time histories of $\|\mathbf{v}\|_{L_2}$,
  $\|\mathbf{v}\|_{L_\infty}$ (as a diagnostic, not for orders), $E_{\Delta p}$ and $E_R$ for all
  meshes, uniform and adapted.
- Establish whether the spurious currents are bounded by the pressure-solver tolerance (absolute
  $10^{-9}$) by repeating one mesh with a tolerance 100 times smaller.
- Compute orders only for monotone sequences. State the formula. For quantities without an exact
  value ($T_2$, $\lambda$), give a Richardson extrapolation with a grid convergence index (Celik et
  al., J. Fluids Eng. 130, 2008, 078001), or compare with a reference solution of the viscous
  initial-value problem (Prosperetti, J. Fluid Mech. 100, 1980) or with a converged
  high-resolution reference.
- Describe the extraction of $T_2$ and $\lambda$, and run the oscillating droplet for at least
  5-10 periods.
- Use a second-order convection scheme for momentum, or justify upwind and show its effect on
  Table 12.
- Add random centre offsets (e.g. 5-10 placements) for the stationary droplet and the static
  curvature tests, and report the mean and the spread.
- Add a time-step refinement at a fixed mesh for one coupled case, because the coupled time
  discretisation (extrapolated departure velocity, three fixed outer iterations) is not verified.

### M4. Performance and load-balancing results are not measured and reported to the standard required.

*Location:* Section 9.8 and Table 13 (p. 25); Section 9 introduction (p. 16); abstract;
contribution (vi).

*Problem.* Each wall-clock time is one measurement. The manuscript does not state:
- the timing method (OpenFOAM `ClockTime` or `ExecutionTime`, a job-level timer, whether
  start-up, initial adaptation, decomposition and I/O are included);
- whether the node was used exclusively (Lichtenberg nodes may be shared between jobs);
- the process placement and binding of 16 or 48 ranks on a 192-core, two-socket node (NUMA
  placement can change wall-clock times by large factors);
- the compiler, MPI library, OpenFOAM build options and container image.

There are no repetitions or spread, and no per-rank load metric (maximum/mean cells per rank over
time, with and without balancing). There is no cost breakdown (SL transport, fit and stencil
rebuild, mesh update, redistribution, pressure solve) and no cost of a redistribution. Most
importantly, there is no comparison of the wall-clock time and memory of the adapted mesh with the
uniform mesh that it reproduces. The paper gives cell fractions (0.10-0.58) but never the
time-to-solution, which is what a reader needs to judge the AMR. The "speed-up" of the stationary
and oscillating droplets (1.12, 1.19) comes from the single redistribution after the initial
adaptation. The baseline "without" is then a base-mesh decomposition that the refinement made
unbalanced, and a static decomposition of the adapted mesh would be the fair baseline. The claim
of efficiency of the unit-cube operator ("no matrix is assembled, stored or solved per cell") is
not supported by any timing, and the coupled runs do not use it (M2).

*What the authors must do.*
- Repeat every timing at least three times on an exclusive node, with fixed binding, and report
  the median and the min/max.
- State the timer and what it includes. Report the hardware and software stack completely
  (CPU, cores used, memory, compiler and flags, MPI, OpenFOAM build options, container).
- Add the per-rank imbalance (max/mean cells, and if possible max/mean time per step) over time.
- Add a cost breakdown per step, and the cost of a mesh update and of a redistribution.
- Add the wall-clock time and peak memory of the uniform mesh for every adapted case in
  Tables 10-12.
- Compare the static decomposition of the adapted initial mesh with dynamic balancing for the
  droplets.
- Measure the cost of the unit-cube operator against the per-cell least-squares fit.
- A strong-scaling series (e.g. 8-96 ranks) for one adapted case would greatly strengthen the
  parallel claims. At minimum, discuss how the extended stencil and the boundary unknowns scale.

### M5. The parallel and OpenFOAM implementation is not described.

*Location:* Sections 4, 5, 7 and 8; Algorithms 1-2.

*Problem.* OpenFOAM's processor halo is one face-neighbour layer. The method needs:
- the 26 point neighbours of every cell across processor boundaries (including neighbours that
  share only an edge or a point with the processor patch);
- boundary unknowns on boundary edges and domain corners that several ranks may touch, with a
  unique owner and a consistent update;
- ghost values evaluated from coarse polynomials on another rank;
- children means of refined parents across ranks;
- a rebuild of all these stencils after every mesh change and redistribution.

None of this is described: data structures, communication pattern, ownership rules,
communication volume per step, cost of the rebuild. Table 2 shows that the uniform-mesh
translation is identical on 1 and 4 ranks, which is good, but this is the only rank-count check of
the stencil machinery. The coupled solver and the AMR runs have no serial-versus-parallel check.
Load balancing changes the droplet results at $6\times10^{-6}$ relative (Table 13); the source
(reduction order, GAMG agglomeration) is not given.

*Why it matters.* For a JCP paper whose title names the unstructured FVM and whose results are
parallel, the parallel implementation is part of the method. A reader cannot reproduce or assess
it from the text.

*What the authors must do.*
- Add a subsection (or appendix) on the parallel implementation: how point-neighbour stencils are
  built (e.g. OpenFOAM's `extendedCentredCellToCellStencil`, or a `mapDistribute`), the ownership
  and update of boundary edge and corner unknowns, how ghost and restricted data cross ranks, and
  when stencils are rebuilt.
- Name the solver applications and libraries, and give the dictionary entries that select each
  option used in Section 9.
- Add a decomposition-independence check (1 vs 4 vs 16 ranks) for one adapted kinematic case and
  one coupled case, and explain the source of the $10^{-6}$ differences.

### M6. The coupling (Section 8) and the AMR algorithm are not described completely enough to reproduce.

*Location:* Section 7.3 (p. 14-15), Section 8 (p. 15-16), Algorithm 2.

*Problem.*
- (a) The consistent mass flux of Liu et al. (2023) is described in one sentence. How is $\rho_f$
  "computed from the new interface"? Which scheme solves the auxiliary density equation, and which
  density enters $\partial_t(\rho\mathbf{v})$ and the pressure equation?
- (b) The PIMPLE settings are incomplete: momentum predictor, number of pressure correctors,
  non-orthogonal correctors, solvers and tolerances of all fields, relative tolerances of the
  non-final correctors, and the interpolation of $\mu_f$ and $\rho_f$.
- (c) The order of operations within the outer loop is not given: which of $\phi$, $\alpha$,
  $\kappa$, $\rho$, $\mu$ are recomputed in each of the three outer iterations, and whether the
  outer loop is converged or fixed.
- (d) After a mesh change, the velocity is transferred with a quadratic fit and the fluxes are
  projected. It is not said what happens to the old-time fluxes and velocities that BDF2 and
  OpenFOAM's `ddtCorr` need, or to `p_rgh.oldTime`.
- (e) Algorithm 2 covers only the transport. No algorithm gives one complete coupled time step on
  an adapted mesh.
- (f) The departure-point velocity in the coupled solver is extrapolated in the first outer
  iteration. Its effect on the formal order of Eq. (10) is not discussed.
- (g) The "safety cap" (p. 7) and the lower-order "fallback" (p. 23) are active code paths. Their
  activity is "not counted". A method that claims to use no limiter or clipping must show that
  these paths never act in the reported runs.

*What the authors must do.* Add a complete algorithm of one coupled time step on an adapted mesh
(mesh update, transfer, flux projection, outer loop with every recomputed quantity, pressure
correction). Describe the mass-flux method by its equations. Give a table of all solver settings.
Report counters for the safety cap, the fit fallback, the curvature fallback and Newton failures
in every run.

### M7. Error measures and the reading of the transport tests.

*Location:* Eqs. (26)-(28) (p. 16); Sections 9.3 and 9.5; Tables 4-6 and 9.

*Problem.*
- (a) **$E_g$ is not a geometric error.** In the transport tests, $\alpha^e_c$ comes "from the exact
  $\phi^e$ on the same mesh" with the plane reconstruction of Section 6.1 (p. 16). Thus $E_g$
  compares two reconstructions, and the reference contains an $O(h^2)$ reconstruction error that
  depends on the level-set function. Table 7 shows that this error is about 50 % larger for the
  quadratic function than for the signed distance. The comparison "quadratic vs signed distance"
  in Tables 4-5 therefore compares errors against two *different* references. This weakens the
  conclusion that the quadratic function gives the smaller shape error in the shear flow.
- (b) **Accuracy of the reference.** The RK4 integration with step $\le 0.005$ in $s$ is not
  verified. A rough estimate with velocity gradients of $O(2\pi)$ gives position errors of order
  $10^{-6}$-$10^{-5}$. For the strongly stretched interface at $T/2$, this is not obviously
  negligible against $E_g(T/2)\approx 10^{-2}$ at $N=256$.
- (c) **$E_\phi$ is a count-mean** ($1/|S|$). On adapted meshes this is not volume-weighted. It
  also mixes the cell sizes of different levels if $S$ contains cells of several levels.
- (d) **One $L_\infty$ order.** Section 9.5 states that $e^{\max}_\phi$ "is not used for an
  order", and the next paragraph gives "order 1.9" from $e^{\max}_\phi$ on two meshes (p. 21).
- (e) **Range of the measure.** $E_g(T/2)$ in the deformation flow is $3.50$ and $1.32$ at
  $N = 32$ and $64$ (more than 100 % relative error). An order of 1.40 from these values is not in
  any asymptotic range and should not be reported as an order.
- (f) **Two meshes for an order.** All orders are between two consecutive meshes. For the signed
  distance in the shear flow, only three meshes exist. Its $T/2$ orders (1.21, 1.54) do not show
  an asymptotic range.

*What the authors must do.*
- Add a geometric shape error against the exact volume fractions of the exact interface (computed
  by high-order quadrature of $H(-\phi^e)$ per cell), at least for the shear flow at $T/2$. Keep
  $E_g$ as the "transport-only" measure, but name it so.
- Verify the RK4 reference by halving its step, and report the change of $E_g$.
- Use volume-weighted norms on adapted meshes.
- Remove the $L_\infty$ order.
- Do not give orders where the error exceeds O(1).
- Add $N=256$ for the signed distance in the shear flow, and $N=256$ at $T/2$ for the deformation
  flow (also needed for Table 10, see m27).

### M8. Stability analysis: the analysed model is not the implemented scheme, and the result is presented per step instead of per unit time.

*Location:* Section 4.2 (p. 7), Section 5 "Stability" (p. 9-10), Table 1, contribution (ii).

*Problem.*
- (a) The interior symbol (Eq. 14) is evaluated "for velocities along a mesh axis and along the
  body diagonal". The resolution of the $\boldsymbol\theta$ sampling is not given, and general
  directions are not covered. "A growth factor of one" is trivially attained at
  $\boldsymbol\theta=0$; the relevant statement is $\max_{\boldsymbol\theta\ne 0}|G|\le 1$ up to
  round-off, on a stated grid.
- (b) The caption of Table 1 states that, for the least-squares rows, "the analysis model lets the
  cells of the second layer also read the wall-face values, which the implementation does not
  do", and that for the tensor interpolant "the analysis gives the boundary datum also to a cell
  with a departure point outside the domain". Thus neither block analyses the implemented scheme
  exactly. The corner case uses 5 layers, the others 6. Only 12 modes per periodic direction are
  sampled.
- (c) The least-squares wall rows show amplification at all Courant numbers. Yet the deformation
  flow, all AMR kinematic tests without the wall treatment, and all droplets use exactly this
  configuration. The paper must explain why no growth appears there (presumably because the
  velocity vanishes at the walls). Otherwise the reader is left with a contradiction between
  Table 1 and Section 9.
- (d) A growth per *step* at Co = 0.0164 is not the relevant measure, because the number of steps
  per unit time scales as $1/(\text{Co}\,h)$. From Table 1, the growth per step times the number of
  layers is nearly constant ($2.6\times10^{-4}\cdot 6\approx1.3\times10^{-4}\cdot 12\approx
  1.6\times10^{-3}$). The amplification per domain-crossing time is then
  $\exp(\approx 1.6\times10^{-3}/\text{Co})\approx 1.1$ at Co = 0.0164, independent of $N$, but it
  grows without bound as Co $\to 0$. This is the relevant regime of capillary-limited time steps.

*What the authors must do.*
- Give the $\boldsymbol\theta$ resolution. Plot $\max_{\boldsymbol\theta}|G|$ against Co and the
  flow direction (a sweep over the polar and azimuthal angles is cheap).
- Analyse the implemented wall schemes, or quantify the difference.
- Explain the absence of growth in the runs that use the amplifying wall configuration.
- Express the wall growth per unit physical time, and state its limit as Co $\to 0$.
- In contribution (ii), replace "finds no amplified mode" with a precise statement of what was
  sampled.

### M9. Time-step behaviour of the SL scheme for non-quadratic $\phi$.

*Location:* Section 4.2 (p. 7); Section 9.2 (p. 17-18).

*Problem.* Classical SL schemes accumulate an interpolation error of $O(h^{p+1})$ per step, so that
the global error behaves like $h^{p+1}/\Delta t$ and grows when $\Delta t$ decreases at a fixed
mesh. With the capillary constraint $\Delta t\propto h^{3/2}$ used for the droplets, this would
reduce the order. Because the fit is anchored at the cell value, the authors' scheme may avoid this
(the fit error vanishes at zero displacement). This would be an important and attractive property,
but the paper neither states nor tests it. The only time-step refinement (Table 3) uses a quadratic
$\phi$, for which the fit is exact, so it cannot reveal the effect.

*What the authors must do.* Add a time-step refinement at a fixed mesh for a non-quadratic $\phi$
(e.g. the signed distance in the rotation, or the shear flow at $N=128$ with Co from 0.3 down to
0.01). Show whether the error stays bounded as Co $\to 0$, and explain the result with the
error structure of the anchored fit. Also state whether the time step in Sections 9.3-9.6 is fixed
or adapted to Co = 0.3 at every step.

### M10. The guard of the band is an empirical parameter, and the evidence for its value is not in the paper.

*Location:* Section 7.1 (p. 13), Eq. (22); abstract ("whose width follows from the stencils");
contribution (v); Conclusions.

*Problem.* The text states "The stencils fix $g = 1$" and, in the same paragraph, "The guard is the
one count that the stencils do not fix", and it uses $g=5$. The value rests on one coupled case
(translating droplet, $N_f=104$: 1.61 with $g=3$, 1.004 with $g=5$). This case is not described,
is declared out of scope elsewhere, and has no table. Thus half of the band width (5 of 10 layers)
is an empirical constant. The abstract's statement that the width follows from the stencils is
not accurate.

*What the authors must do.*
- Resolve the contradiction in the text.
- Add a sensitivity study of $g\in\{1,2,3,4,5,6\}$ on at least two cases (e.g. the deformation
  flow and a moving-band coupled case from M2c) and two resolutions, with the cost (cell count) of
  each $g$.
- Show that the required $g$ is a number of cells independent of $h$ (and not a physical length).
- Revise the abstract and contribution (v).

### M11. Reproducibility: no archived release, many code versions, numbers without a table.

*Location:* Section 9 introduction (p. 16); Data availability (p. 27); generated-table comments
in the source.

*Problem.*
- The repository is cited without a release tag, commit or DOI. The blastAMR fork is cited by a
  branch name of a personal repository. The Apptainer image is not identified.
- The provenance comments of the generated tables (in the LaTeX source) list at least eleven
  different commits (57e2fdc3, fe9f40dd, 4435f37c, 4a946d2e, ad336930, 3cc24a2a, 6bc78cb5,
  6ceb05a5, f0632131, 926525b4, 92d8b077-d). The suffix "-d" suggests a binary built from a modified
  working tree. The AMR tables (9-13) carry no provenance at all. Results from many versions of a
  code under development can be combined only if the intermediate changes are shown not to affect
  them.
- Several quantitative statements appear in no table or figure: 2.8e-2 / 2.1e-1 and $10^4$
  (p. 19), 32,256 of 33,280 cells (p. 17), 1.61 / 1.004 (p. 13), 87 %, 29 %, 1.77 to 1.55 and
  4-4.5 % (p. 22-23).
- The configuration files are said to be "written with the expected outcome before the run". This
  pre-registration is commendable, but the predictions are not reported, so the reader cannot
  compare prediction and outcome.

*What the authors must do.*
- Tag one release. Re-run all tables with it, or show by bit-identity runs that the intermediate
  commits do not change the reported numbers.
- Archive the code, the blastAMR fork, the container recipe or image, the configurations, the raw
  metric files and the table scripts with a DOI (e.g. Zenodo), and cite it.
- Put every quoted number into a table (an appendix or supplementary material is fine) with its
  configuration.
- Consider a supplementary table of pre-registered predictions and outcomes.
- State the exact OpenFOAM build (v2606 options, precision, label size).

### M12. Positioning, scope and presentation.

*Location:* Title; Introduction (p. 1-3); whole manuscript.

*Problem.*
- (a) **Title and scope.** The title says "unstructured finite-volume" and "on cubic meshes". All
  tests use uniform cubes or octree cubes, and the unit-cube operator and the wall treatment are
  restricted to cubes. The unstructured capability (polyhedral volume fraction, per-cell fit) is
  never tested. The title and the abstract should describe what is shown: a method for cubic and
  octree meshes in an unstructured FVM code.
- (b) **Literature.** The bibliography (27 entries) omits relevant work:
  - curvature from least-squares quadric or paraboloid fits (e.g. Renardy & Renardy 2002 PROST;
    Jibben et al. 2019; Owkes & Desjardins), and the parallel-surface correction of level-set
    curvature in prior work (e.g. Lervåg, Müller & Munkejord 2013);
  - semi-Lagrangian schemes on unstructured meshes beyond Bøckmann & Vartdal;
  - level-set and VoF AMR in OpenFOAM and in Basilisk (beyond Popinet 2009);
  - published error values for the Enright deformation test and for the stationary droplet.

  The paper reports no comparison with any published number. A table that compares the shape
  and volume errors of the deformation test, and the spurious currents of the stationary droplet
  at matched Laplace number and resolution, with published results is expected.
- (c) **No result figures.** All 5 figures are schematics. The reader never sees an interface,
  an adapted mesh, a convergence plot or a time history. At least the following are needed:
  - convergence plots for Tables 4-8;
  - interface snapshots at $T/2$ and $T$ for the deformation flow (quadratic vs signed distance,
    uniform vs adapted);
  - a cut through an adapted mesh with the levels, the band and the wall zone;
  - time histories for the droplets;
  - per-rank load with and without balancing.
- (d) **Notation.** Several symbols carry more than one meaning:
  - $\ell$: refinement level, sorted tetrahedron values $\ell_i$, Lagrange basis
    $\ell_{-1/2}$, and the length scale in $\Delta t = c(h/\ell)^{3/2}$;
  - $t$: time and the "travel" count;
  - $g$: guard, gravity $\mathbf{g}$, fit gradient $\mathbf{g}_c$ and $g_w$;
  - $k$: neighbour index, steps between mesh updates and principal curvature $k_i$;
  - $\mathcal{O}$: observed order and Landau symbol;
  - $C$: set of all cells and the constant $c$;
  - $S$: cell set, $\mathbf{S}_f$ and $\mathcal{S}_c$;
  - $L$: finest level and $L_p$.

  Please revise.
- (e) **Length and repetition.** The scope and limitations are restated in the Introduction, in
  Sections 5, 9.4 and 9.6, and in the Conclusions. The main statement on p. 2-3 is a single
  sentence of about 70 words. Section 3 repeats the Introduction and Sections 4-7. The paper would
  be clearer and shorter if these repetitions were removed and the space used for the missing
  figures and implementation details.

---

## 4. Minor comments

1. **Abstract.** "coarsening does not change the error of an oscillating translation" holds only
   with the wall treatment. With the standard boundary data, coarsening increases $e^{\max}_\phi$ by
   a factor of 17-36 (Table 9). Please add the qualifier.
2. **Abstract, Conclusions.** "within 0.1 %": Table 11 has a ratio of 0.9993 for $E_v$, which is
   within 0.1 %, but this is a ratio of a quantity that does not converge. See M3.
3. **p. 2-3, contribution (iv).** "exact up to the precision of the output": an exactness test
   should evaluate the error in the solver in double precision, not from fields written with 12
   significant digits (p. 17). Please give the in-memory error (expected $\sim 10^{-14}$).
4. **Eq. (10).** State the index convention of $(\nabla\mathbf{v})$ (OpenFOAM:
   $(\nabla\mathbf{v})_{ij}=\partial_i v_j$), so that $\mathbf{v}\cdot\nabla\mathbf{v}$ is
   unambiguous.
5. **p. 6, after Eq. (11).** "which the Gauss gradient of the reconstructed velocity is not": with
   exact boundary values, the Gauss gradient is exact for a linear field on uniform hexahedra.
   Please state that the difference comes from the boundary values of the velocity at the walls.
6. **p. 6, Section 4.** "holds to leading order in $\Delta t$ for Courant numbers below one":
   Co uses the Euclidean norm, but the containment condition is in the maximum norm, and the
   second-order term of Eq. (10) can move $\mathbf{x}_d$. Please give a precise sufficient
   condition.
7. **p. 7, Exactness.** "the error of $P^n_c$ at $\mathbf{x}_d$ is of third order in $h$ per step":
   at a fixed Courant number it is also proportional to the displacement, because the fit is
   anchored. Please state this (see M9).
8. **p. 7, safety cap.** See M6(g). Report how often it is active.
9. **p. 9, Section 5.** "the implementation is limited to a wall-normal Courant number of 1/2 at an
   inflow wall": state what the code does if this is exceeded (abort, reduce $\Delta t$, fallback).
10. **p. 9, Section 5.** For edge and corner points with a departure point outside the domain, "the
    least-squares quadratic through its eight neighbours among the nodes of one plane": please say
    which plane, and whether this choice affects exactness.
11. **p. 10, Table 1.** Move the paragraph-length qualifications of the caption into the text
    (M8b). Explain "exact inflow data" for the "zero-gradient copies" row.
12. **p. 10-11, Section 6.1.** Cells cut at a corner without a face sign change keep
    $\alpha\in\{0,1\}$. Quantify the volume this misses on the static sphere, and its effect on
    $E_v$ and on the force.
13. **p. 11, Section 6.2 (i).** Give the Newton iteration: initial guess, tolerance, maximum number
    of iterations, behaviour if the zero set of $P_c$ does not exist in the cell neighbourhood or
    the closest point is not unique.
14. **p. 11, after Eq. (20).** "For a sphere ... it is $2/(R+d)$": state that this holds for a
    signed distance (it is stated, but the sentence is easy to misread as general).
15. **p. 12, Eq. (21).** "the classical differential geometry" deserves a reference (e.g. Goldman
    2005 for $K$ from $\phi$; the parallel-surface relation in a differential-geometry text).
16. **p. 13, Section 7.1.** "the test uses the distance of the near side of the cell": $\phi$ is not
    a distance, and the band is defined by layers. Please say which distance is meant and how
    layers are counted on coarser levels.
17. **p. 13, Section 7.1.** The wall zone of $2h_0$ is measured with the base size. Explain how it
    interacts with the band when the band reaches a wall, and what it costs then.
18. **p. 14, Eq. (23).** State that $\mathbf{M}_p=(h_\ell/4)^2\mathbf{I}$ makes the term equal to
    $(h_{\ell+1}^2/8)\,\mathrm{tr}\,\mathbf{H}_c$, consistent with Eq. (24). A reader checks this
    and it is correct, but one sentence saves the check.
19. **p. 14, Section 7.2.** If a level-edge cell's own matrix (Eq. 12 with data of Eq. 23) is
    singular, what happens?
20. **p. 14, last sentence of Section 7.3.** "so that the volume fraction and the density are 0 or
    1 and a phase value in those cells" is garbled. Please rewrite.
21. **p. 15, Initial adaptation.** The time-index manipulation and the blastAMR fork are
    implementation details. Explain why the upstream blastAMR updates the mesh more than once per
    time index and whether the fork will be merged upstream. Otherwise the result depends on an
    unpublished branch.
22. **p. 15, Section 8.** Name the OpenFOAM application(s) used for the kinematic and the coupled
    runs.
23. **p. 16, Section 8.** "about one third of the capillary time-step limit": give the formula used
    (with $\rho$ = mean density, the limit is $\approx 3.3\times10^{-5}$ s at $h=10^{-4}$ m, and
    $\Delta t = 1.09\times10^{-5}$ s). State the resulting Courant numbers of the droplets.
24. **p. 16, Section 9.** "Co = 0.3" in Sections 9.3-9.6: fixed $\Delta t$ from $\max|\mathbf{v}_0|$,
    or adaptive with the factor $\cos(\pi t/T)$? Section 9.6 mentions a diagnostic "with a fixed
    time step", which suggests that the other runs adapt $\Delta t$.
25. **p. 17, Section 9.2.** The second block of Table 3 (tensor interpolant with the Gauss
    gradient) changes the error in the *interface* cells (order 1.78 then 0.72). In a rigid
    rotation, the characteristics are circles about the axis, and wall cells and interface cells lie
    on different circles. How does a wall-cell velocity gradient reach the interface cells? Please
    explain. This also matters for the reading of the third block.
26. **p. 17, Section 9.2.** The third block changes two things at once (boundary data and velocity
    gradient). An arm with standard boundary data and Eq. (11) is needed to attribute the failure.
    The Conclusions (p. 26) attribute it to the boundary data. Also, "wall cells whose outflow faces
    are dropped" is unclear.
27. **p. 22-24, Table 10.** "nan" and "–" are printed. Add the uniform $N_f=256$ run at $T/2$. It is
    the most important comparison of the table.
28. **p. 22, Table 8.** The two blocks have no row label (sphere / ellipsoid), only the caption. The
    quadratic-ellipsoid error decreases from $1.5\times10^{-7}$ to $8\times10^{-9}$ (orders
    about 1.8-2.8). This is not round-off, contrary to the reading of p. 20. Explain the source
    (Newton tolerance? accuracy of the exact closest point on the ellipsoid?).
29. **p. 20-21, Section 9.5.** Section 9.5 uses $\phi=\|\mathbf{x}-\mathbf{x}_0\|^2-R^2$, while
    Eq. (29) divides by $2R$. The absolute $e^{\max}_\phi$ depends on this scale. Use one
    definition.
30. **p. 23, Table 9.** Add the uniform mesh of the finest cells as a reference row, as in Table 10.
    Otherwise "coarsening does not change the result" is shown, but "the adapted mesh equals the
    uniform mesh" is not.
31. **p. 22-23, Section 9.6.** The diagnostic runs (exact $\phi$ in coarse cells, the sign guard)
    are not in any table and have no configuration name. See M11.
32. **p. 23, Section 9.7.** $E_R$ is computed from zero crossings "along the lines between the
    centres of neighbouring cells": with linear interpolation along these lines? This is a
    second-order measure. Say so.
33. **p. 24.** "the damping rate approaches $5\nu^-/R^2$": Lamb's rate is for a drop in vacuum.
    With air ($\mu^+/\mu^-\approx 0.018$) the correction is small, but the authors should either use
    the two-fluid result or quantify the difference.
34. **p. 25, Table 13.** The caption lists "gradient errors" for the droplets. Which gradient error
    is computed for a droplet? Explain "largest change = 0": bit-identical fields, or identical
    printed metrics?
35. **p. 25, Section 9.8.** The 20 % imbalance threshold is not justified. A short sensitivity
    (10 %, 20 %, 50 %) on the translating droplet would show its effect on time.
36. **p. 16, Error measures.** $E_g$ is called a "shape (L1) error" in the macro comments but
    defined as a volume-normalised $L_1$ error of $\alpha$. Name it consistently in text and tables
    ("shape error" vs "$E_g$").
37. **Tables 4 and 5** repeat the $E_g(T)$ columns. Merge them, or remove the duplication.
38. **Table 3.** The top and bottom tabulars have different widths and different units ($E_\phi$
    in units of $h$ vs $hE_\phi$). Consider two tables.
39. **Table 11.** Explain "(cells)" in the column header "$N_f$ (cells)". It mixes the number of
    cells per edge and the cell fraction in parentheses.
40. **p. 1, affiliations.** No e-mail address is given for M. Fricke. This is an editorial matter.
41. **Data availability and AI statement.** The statement that an AI system was used "to run the
    verification studies" goes beyond writing assistance. This is for the editor to judge. Given it,
    the archived provenance requested in M11 is all the more important.
42. **Language.** The prose consists of very short declarative sentences, and some read unnaturally
    ("The droplets test the coupled method", "The zone costs nothing while the band is away from
    all walls"). Some claims are repeated nearly verbatim in the abstract, the Introduction and the
    Conclusions. A careful edit for flow would help the reader.
