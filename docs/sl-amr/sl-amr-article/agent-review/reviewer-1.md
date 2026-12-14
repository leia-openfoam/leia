# Referee report (Reviewer 1)

**Manuscript:** "A semi-Lagrangian unstructured finite-volume level-set method with a quadratic
least-squares fit and dynamic adaptive mesh refinement on cubic meshes"

**Journal:** Journal of Computational Physics

**Expertise of the referee:** numerical analysis of semi-Lagrangian and level-set methods
(consistency, Fourier and matrix stability analysis, least-squares reconstruction, order of
accuracy, boundary treatment).

---

## 1. Summary of the submission

The authors propose a level-set transport for cell-centred values on meshes of cubes. Each
cell fits a quadratic polynomial, anchored at its own value, to its 26 point neighbours by
weighted least squares (weights 1/|d|^2). On a uniform lattice the fit is one fixed 9 x 26
matrix (the "unit-cube operator"). The new value of a cell is the polynomial of the arrival
cell evaluated at a second-order departure point (Taylor expansion of the characteristic
with a backward difference for the time derivative of the velocity). The same gradient and
Hessian give the curvature, either by evaluation at the foot point on the zero set of the
polynomial (method (i)), or by a parallel-surface correction of the curvature of the level
set through the cell centre (method (ii)). No reinitialization is used.

At the domain boundary, the authors observe that a wall cell has data at only two
wall-normal positions, so that the fit is rank-deficient and extrapolates. They add the
values of the level-set function at boundary-face centres, boundary edges and domain
corners as transported unknowns, and evaluate a wall cell with a 27-point tensor-product
quadratic Lagrange interpolant on the nodes {-1/2, 0, 1} in the wall-normal direction.

For dynamic AMR (blastAMR, 2:1 octree-type refinement of hexahedra), the finest cells form
a band of n_b = 3 + 1 + g + t layers around the sign-change cells. The authors derive the
count 3 + 1 from the stencils of the face force and the fit, set the guard to g = 5 from a
measurement, and add t for the travel between mesh updates. At a level edge, the fit uses
the mean of the children with a second-moment correction, and ghost values from coarse
polynomials. The transfer to new cells is exact for quadratics.

The verification contains: (a) a translation of a quadratic sphere through an outflow
boundary (exact to output precision), (b) a rigid rotation of a quadratic sphere in a box
(second order in the time step), (c) a reversed 3D shear flow and the 3D deformation flow
on uniform meshes up to N = 256, (d) static curvature and volume-fraction tests on a sphere
and an ellipsoid, (e) a translation and the deformation flow on adapted meshes, with and
without coarsening, (f) a stationary and an oscillating droplet coupled with a PIMPLE
two-phase solver on uniform and adapted meshes (N_f = 60, 80, 104), and (g) a load-balancing
test.

The main claims are: the compact quadratic fit transports and differentiates the level-set
function; a quadratic level-set function can replace the signed distance; the interior
update has no amplified Fourier mode for Co < 1; the wall treatment removes the boundary
amplification; the band width follows from the stencils; the adapted mesh reproduces the
uniform mesh of its finest cells in the coupled droplet tests within 0.1 %.

## 2. Overall assessment and recommendation

**Recommendation: major revision.**

The manuscript has real strengths. The wall treatment with transported boundary unknowns
is a clear and useful idea, and Table 3 shows its effect cleanly: the standard boundary
data do not converge in the time step, and the tensor interpolant with the least-squares
velocity gradient gives order 2.00. The exactness tests are well designed as unit tests.
The authors state many limitations openly (the guard has no derivation, coarsening damages
the deformation flow, the stability statements are numerical). The configuration files and
the generated tables support reproducibility.

However, several central claims go beyond the evidence, and in some places the evidence
does not test the method that the paper describes:

1. The central statement, that "a quadratic level-set function can replace the signed
   distance", is shown only for interfaces that are quadrics and for flows that keep a
   quadratic function quadratic (translation, rotation). For a general interface it is
   not tested (the authors say so in Section 9.4). In addition, the coupled solver uses the
   parallel-surface correction (ii), which is exact only for level sets that are parallel
   surfaces. By my estimate (Major comment 1), (ii) applied to a quadratic ellipsoid, or to
   any transported function that is not a distance, has a first-order curvature error.
2. The coupled droplet runs do not use the method of Sections 4, 5 and 7: they use per-cell
   fits without the level-edge data, the Gauss velocity gradient that Table 3 shows to be
   first order at walls, and the standard boundary data that Table 1 shows to amplify. The
   type of level-set function in the droplets is not stated. The droplets also do not move
   relative to a band that covers most of the drop, so that they are a weak test of the AMR.
3. The stability statements rest on a numerical evaluation for two flow directions and a
   finite set of wavenumbers. The interior case admits an analytic treatment that the
   authors do not attempt. The wall analysis uses an analysis model that differs from the
   implementation, and it uses the spectral radius of a non-normal matrix as the stability
   criterion, which is not sufficient.
4. The shape and volume errors in the transport tests are measured against the discrete
   volume fractions of the exact function on the same mesh, not against the exact geometry.
   The volume-fraction model omits cells that the interface cuts at a corner, which can
   give a first-order contribution that this error measure hides by construction.
5. Without reinitialization, the gradient of the level-set function degenerates in the
   deformation flow (the relative L2 gradient error stays near 0.65 from N = 32 to 256),
   but the paper does not monitor the bounds on |grad phi| that Section 2 requires.

None of these points makes the work unpublishable, but each requires new analysis or new
runs, and several statements in the abstract and in the list of contributions must be
weakened. I give the details below.

## 3. Major comments

### M1. The curvature model of the coupled solver is not consistent with a level-set function that is not a signed distance

*Location:* Section 6.2, Eqs. (20)-(21); Section 8 ("Second, the face curvature ...");
Section 9.4, Table 8; abstract; contribution (iv); Conclusions.

*Problem.* The paper's main statement is that the quadratic polynomial that transports
phi also differentiates it, "so that a quadratic level-set function can replace the signed
distance". Section 6.2 gives two curvature evaluations. Method (i), evaluation at the foot
point, is exact for a quadratic phi. Method (ii), the parallel-surface correction, is exact
only if the level sets of phi near the interface are parallel surfaces, i.e. if phi is a
signed distance (or a function of the distance, such as the quadratic sphere, whose level
sets are concentric spheres). Section 8 states that the coupled solver uses (ii).

For a quadratic ellipsoid, the level sets are scaled copies of the ellipsoid, not parallel
surfaces. A short calculation at the end of the longest semi-axis a (principal curvatures
k_i = a/b_i^2 of the interface, cell centre at the normal offset delta) gives

    k_i^(ii) = k_i / (1 + delta/a - delta k_i)  =>  relative error ~ delta (k_i - 1/a),

which is first order in delta = O(h) and vanishes only for a sphere. For the ellipsoid of
Section 9.4 (a = 0.21, b = 0.15, c = 0.107) and delta ~ h/2 at N = 128, this estimate gives
a relative error of the principal curvatures of about 2 % and 5 %. The same mechanism
applies to every transported phi, quadratic or distance at t = 0, as soon as |grad phi|
varies along the interface: the curvature of the level set phi = c differs from that of
the parallel surface at the same normal distance by a term proportional to c times the
surface Laplacian of 1/|grad phi|, which the correction (ii) does not remove.

Table 8 does not show this, because it pairs (i) with the quadratic function and (ii) with
the signed distance. The combination that the coupled solver actually uses for a deformed
droplet, (ii) applied to a function that is not a distance, is never tested.

*Why it matters.* If my estimate is correct, the coupled method has a first-order curvature
on any non-spherical or deformed interface without reinitialization, and the main idea of
the paper does not reach the two-phase solver. It also leaves unexplained the curvature
error E_kappa,b ~ 1e-3 of the stationary droplet (Table 11): for a quadratic sphere, (ii)
is exact, and the balanced-force discretization then keeps the drop at rest to round-off.
This suggests that the droplets were initialized with the signed distance (see M2).

*What the authors must do.*

1. Add the two missing combinations to Table 8: (ii) for the quadratic ellipsoid and (i)
   for the signed distance of the ellipsoid. Confirm or refute the first-order estimate
   above.
2. Add a static curvature test for an interface that is not a quadric (for example a
   torus, or a sphere with a smooth surface perturbation), with phi a smooth non-distance
   function and with phi the signed distance, at four or more resolutions, for both (i)
   and (ii).
3. Add a curvature test after transport: for example, compute E_kappa with (i) and (ii)
   from the transported phi of the shear flow at T/2 and at T, against the exact
   curvature from Eq. (32). This is the quantity that enters the coupled solver.
4. Either use (i) in the coupled solver, or restrict the claim to signed distances and
   explain how the distance property is maintained without reinitialization.
5. Rewrite the abstract, contribution (iv) and the conclusions. What is shown is that the
   fit is exact for quadratic phi, that affine flows keep a quadratic phi quadratic, and
   that for quadric interfaces the curvature of a quadratic phi is exact. The general
   statement "can replace the signed distance" is not shown.

### M2. The coupled verification does not test the method described in Sections 4, 5 and 7, and it is a weak test of the AMR

*Location:* Section 9.7, second paragraph; Tables 11-13; abstract; contribution (vi);
Section 7.1 (guard measured on a translating droplet).

*Problem.* Section 9.7 states that the droplet runs (a) fit every cell with its own matrix
and fall back to a lower-order fit where the normal-equation matrix is singular, (b) use
neither the restricted rows nor the ghost values of Section 7.2 at level edges, (c) use the
Gauss gradient of the velocity in the departure point, which Table 3 shows to reduce the
wall error to first order in the time step, and (d) use the standard boundary data, for
which Table 1 reports growth factors above one. The paper does not state whether the
droplets use the quadratic function or the signed distance, nor which curvature model
((i) or (ii)) Table 11 reports.

In addition, the two droplets are not a demanding test of the adapted mesh. The band holds
n_b = 10 finest layers on each side of the interface. At R/h = 10 to 17.3 this band covers
the whole drop interior and a shell of about 10h outside it. The stationary drop does not
move, and the oscillating drop moves by about 0.1 R, i.e. 1 to 1.7 cells. No interface
point approaches a level edge. Agreement with the uniform mesh to four digits is therefore
expected, and it does not show that the band rule is sufficient for a moving interface.
The case that does stress the band, the translating droplet, is used to set g = 5
(Section 7.1) and appears in Table 13, but its errors against the uniform mesh are not
reported, and the introduction calls it future work.

*Why it matters.* Contribution (vi) and the abstract claim that the coupled method on
adapted meshes reproduces the uniform mesh. The evidence supports this only for a
configuration that differs from the proposed method, and only for droplets whose interface
stays deep inside the band.

*What the authors must do.*

1. State which level-set function and which curvature model the droplets use.
2. Repeat the droplet runs with the method as described (unit-cube operator, level-edge
   data of Section 7.2, velocity gradient of Eq. (11), wall treatment of Section 5), or
   explain why the described method cannot run in the coupled solver and remove the
   claim that the described method is verified in the coupled setting.
3. Add a coupled test in which the interface moves over many cells relative to the band:
   for example, a droplet translated in a periodic domain (no inflow boundary is needed),
   or a rising bubble, with the errors on the adapted and the uniform mesh at three or
   more resolutions.
4. Report the time histories of the spurious currents (an L2 norm and, for comparison with
   Popinet (2009) and Francois et al. (2006), the maximum norm, used for comparison and not
   for an order) over several viscous times. At t = 0.025 s the run has reached only about
   0.025 viscous times (R^2/nu^- = 1 s), so the final value does not show the equilibrium.
   A comparison with a standard Laplace-number setup (e.g. La = 12000 as in Popinet 2009)
   would let the reader place the method.
5. The convective momentum flux uses the upwind scheme (Section 8), which is first order in
   space. Justify this choice, and quantify its effect on the oscillation period and the
   damping rate (see M9).

### M3. The interior stability and accuracy statements: the analysis is incomplete, an analytic result is within reach, and the claims are stronger than the evidence

*Location:* Section 4.2 ("Exactness", "Stability"); contribution (ii); Section 3; abstract;
Conclusions.

*Problem.*

1. The symbol (14) was evaluated for velocities along a mesh axis and along the body
   diagonal only, for a finite set of Courant numbers, and the resolution of the
   wavenumber sampling is not given. Contribution (ii) and the conclusions state "no
   amplified mode ... for Courant numbers below one" without this restriction. Diagonal
   directions in a plane, e.g. (1,1,0)/sqrt(2), and general directions are not tested.
   For unsplit Lax-Wendroff-type schemes in several dimensions, the stable range depends on
   the direction and the treatment of the mixed derivatives, so the two directions are not
   representative.
2. An analytic treatment is available. For a uniform velocity, Eqs. (8)-(10) reduce to
   phi^{n+1} = phi_c - dt v.g_c + (dt^2/2) v.H_c v, i.e. a Lax-Wendroff scheme with
   least-squares derivatives. The symmetric stencil and weights make the normal-equation
   matrix block-diagonal by parity (odd monomials decouple from even ones, mixed terms
   decouple from squares). For a velocity along x and a mode that varies only along x, I
   obtain G = 1 - i Co sin(theta_1) - Co^2 (1 - cos(theta_1)), the 1D Lax-Wendroff symbol,
   with |G|^2 = 1 - 4 Co^2 (1 - Co^2) sin^4(theta_1/2). For transverse modes the gradient
   symbol is i sin(theta_1) C(theta_2, theta_3) with a weighted mean C of the transverse
   cosines, and the Hessian symbol couples the three square monomials through a 3 x 3
   Gram matrix. The authors should derive the symbol in this form and prove or disprove
   |G| <= 1 for the full Brillouin zone and all directions with |xi_d|_inf < 1. If a proof
   is not possible, a dense scan over the unit sphere of directions and the full
   Brillouin zone must be reported, with the sampling and the tolerance.
3. "The evaluation finds a growth factor of one." Since G(0) = 1 for every consistent
   scheme, max |G| >= 1 always. The relevant statements are whether |G| <= 1 + tol, with
   which tol, and whether |G(theta)| < 1 for theta != 0 (dissipativity in the sense of
   Kreiss). Dissipativity matters, because the step from the frozen-coefficient (uniform
   velocity) analysis to variable velocity relies on it (Kreiss; Strang; Lax-Nirenberg).
   The paper does not mention this gap.
4. The method gives up the main property of semi-Lagrangian schemes, the absence of a
   Courant restriction: x_d must stay in the cube of the stencil centres, so Co < 1 (in the
   max norm of the displacement). The authors should say clearly that the scheme is an
   explicit Eulerian scheme of Lax-Wendroff type in this respect, and relate it to the
   literature on Lax-Wendroff and Taylor-type schemes with reconstructed derivatives.
5. Accuracy at small Courant numbers is not discussed. Classical semi-Lagrangian error
   bounds contain a term h^{p+1}/dt (Falcone and Ferretti, SIAM J. Numer. Anal. 35 (1998)),
   which grows as dt -> 0 at fixed h. The coupled runs use dt ~ h^{3/2}, i.e. Co ~ h^{1/2}
   -> 0. Because the fit is anchored at phi_c, the interpolation error vanishes linearly as
   x_d -> x_c, and I expect the per-step error to be O(h^2 |x_d - x_c|), so that the global
   error stays O(h^2) independent of Co. This is a useful property, but it must be derived
   and stated, not left as "we expect second-order convergence at a fixed Courant number".
6. The "wide safety cap" (mid-range of the stencil values plus or minus ten times their
   range) is a nonlinear limiter. Its activity "is not counted in this work". The text
   then states that the runs use no clipping. A count of the cap activations in every run
   reported in the paper is required; otherwise the reader cannot know whether the results
   are those of the linear scheme that the analysis covers.

*What the authors must do:* derive the symbol in closed form as far as possible, extend
the numerical scan to all directions and the full Brillouin zone with stated tolerances,
state dissipativity, state the small-Co error estimate, report the safety-cap activity, and
restrict contribution (ii) and the abstract to what is shown.

### M4. The wall stability analysis: model and implementation differ, the spectral criterion is insufficient, and no test has the interface at a wall

*Location:* Section 5 ("The updates", "Stability"), Table 1 and its caption; Section 9.2;
introduction (contact-line motivation).

*Problem.*

1. The caption of Table 1 states that in the first three rows the analysis model lets the
   second cell layer read the wall-face values, "which the implementation does not do", and
   that with the tensor interpolant the analysis gives the boundary datum to a cell whose
   departure point lies outside the domain, whereas the implementation limits the
   wall-normal Courant number to 1/2 at an inflow wall (Section 5). Thus neither the
   negative result for the least-squares fit nor the positive result for the tensor
   interpolant is a result about the implemented scheme. The analysis must be redone for
   the implemented update.
2. With boundary unknowns, the one-step operator is a non-normal matrix. Its spectral
   radius being at most one does not bound the norm of its powers; transient (algebraic or
   large) growth is possible, and for boundary problems the relevant theory is the
   normal-mode (GKS) analysis or a bound on ||G^n||. For a finite slab, the eigenvalues
   also do not converge to the half-space behaviour in a simple way. Please report
   max_n ||G^n||_2 up to the number of steps used in the runs (or pseudospectra), or a GKS
   analysis for a half-space.
3. The sampling is coarse: eight flow directions, 12 wavenumbers per periodic direction,
   five Courant numbers. Please state the directions and the wavenumbers, and refine.
4. The residual growth at small Courant numbers needs a scaling analysis. Table 1 shows a
   growth of 2.6e-4 per step at Co = 0.0164 (6 layers), decreasing roughly like 1/layers,
   while there is no growth for Co >= 0.1. The relevant quantity is the growth per unit
   time, (|G| - 1)/dt. If |G| - 1 ~ C h / L at fixed small Co, the growth rate is
   ~ C U / (L Co), which grows as Co -> 0. With the capillary time step dt ~ h^{3/2}, Co
   decreases with h, and the growth rate could increase under refinement. Please give
   |G| - 1 as a function of Co (down to the Courant numbers of the droplet runs, which
   appear to be well below 0.0164) and of the number of layers, and state the growth per
   unit time.
5. No test places the interface at a wall. In the rotation test the sphere stays at a
   distance of at least 0.1 from every wall (centre at radius 0.25 from the axis, R = 0.15,
   half-width 0.5), so the test checks the transport of the far-field values of phi in the
   wall cells, not of the interface. In the shear flow, please state whether the zero level
   set crosses z = 0 or z = 1. The only test in which the interface crosses a boundary is the
   translation of a quadratic phi, which is exact by construction. The introduction
   motivates the wall treatment by an interface that touches a wall; a convergence test
   with a non-quadratic phi whose zero level set crosses an inflow or outflow boundary, or
   meets a wall at an angle with a tangential flow, is needed to support this motivation.

### M5. The band width is not derived from the stencils: the guard g = 5 is a tuned parameter

*Location:* abstract ("a band of the finest cells whose width follows from the stencils of
the surface tension force"); contribution (v); Section 7.1, Eq. (22); Conclusions.

*Problem.* Section 7.1 derives 3 + 1 layers and states "the stencils fix g = 1", then uses
g = 5 because one translating-droplet case at one resolution (N_f = 104) gave an error
ratio of 1.61 with g = 3 and 1.004 with g = 5. Half of the band (5 of 10 layers) is
therefore a measured value. The abstract and contribution (v) state the opposite. There is
also a structural reason why no finite g can follow from the stencil alone: the domain of
dependence of the explicit update grows by one layer per step, so an error that enters at
a level edge reaches the interface eventually. What limits it is the decay of the update
coefficients of the non-upwind neighbours, which are O(Co), and the time that a cell
spends inside the band. A derivation should therefore involve Co and the number of steps
between level changes.

*What the authors must do.*

1. Correct the abstract and contribution (v).
2. Report a sweep g = 1, ..., 6 for the translating droplet and for the kinematic
   translation and deformation tests, at three resolutions and at two Courant numbers
   (including a small capillary-type Co), with the uniform mesh as reference.
3. Either derive a bound for the error that reaches layer 3 from a level edge at distance
   4 + g as a function of Co and the residence time, or state clearly that g is a
   calibrated constant and test it on cases that were not used for its calibration.

### M6. The error measures hide part of the geometric error, and the volume error is first order in two tests without discussion

*Location:* Eqs. (26)-(28) and the text after them; Section 6.1 (narrow band); Tables 4,
5, 7, 9, 12.

*Problem.*

1. In the transport tests, alpha^e and V^e are the volume fractions and the volume
   computed by the same algorithm from the exact phi^e on the same mesh. E_g and E_v thus
   measure the transport error only. This is a legitimate choice, but the abstract and the
   conclusions speak of "the shape error", and readers will compare with the literature,
   where E_g is usually measured against the exact volume fractions. Both measures should
   be reported.
2. Section 6.1 states that a cell that the interface cuts near a corner, without a sign
   change across one of its faces, keeps alpha in {0, 1}. For an interface whose normal is
   close to a body diagonal, such cells occur in an O(1) fraction of the columns of
   interface cells, and each misses a volume up to about 0.02 h^3 (a corner tetrahedron cut
   at most at the distance (sqrt(3)/2 - 1/sqrt(3)) h from the corner). The sum over O(h^-2)
   such cells is O(h) in absolute volume per unit area, i.e. a first-order contribution to
   the L1 shape error against the exact geometry. In E_v, cells on the two sides of the
   interface can cancel; in E_g with the discrete reference, the same cells are missed in
   the reference and the error cancels exactly. Neither measure in the paper can detect
   this defect. Please quantify it with E_g against exact volume fractions for the static
   sphere and ellipsoid (Section 9.4) at the four resolutions, or show that the missed
   volume is of higher order.
3. The volume error is first order in two tests: the deformation flow (orders 0.85 and
   0.98 for the quadratic function, Table 5) and the oscillating droplet (Table 12, orders
   of about 1.0 and 0.8 from my reading of 4.34e-3, 3.23e-3, 2.59e-3). Since the method is
   not conservative, volume conservation is a central property for a two-phase solver, and
   these results need a discussion of the mechanism and of the consequences.
4. Table 9: the volume error of the signed distance on N_f = 128 without coarsening is
   3.15e-8, three orders of magnitude below the run with coarsening (1.10e-5) and below
   N_f = 64 (3.46e-5). This looks like a sign change of the volume error at the final time.
   Please report the signed volume error and its time history, and do not use the final
   absolute value for comparisons when it passes through zero.

### M7. Transport without reinitialization: the gradient of phi degenerates, and the required bounds are not monitored

*Location:* Section 2 (last two paragraphs); Section 9.3, Table 6; Section 6.2 (fallback
of the correction); Section 9.7 (fallback to lower-order fits).

*Problem.* Section 2 states that the method needs |grad phi| bounded from above and away
from zero in a band of a few cells. The paper never measures these bounds. The evidence
that it reports points to degeneration: in the deformation flow, the relative L2 error of
the fitted gradient stays at 0.66, 0.75, 0.76 and 0.64 from N = 32 to 256 (Table 6), i.e.
it does not converge; in the shear flow with zero-gradient inflow data, max |grad phi|
reaches about 1e4 at N = 128 and the run fails at N = 256. The signed distance also
converges with orders of only 1.2 and 1.5 at T/2 in the shear flow (Table 4), against a
predicted order of two, and the paper gives no mechanism (the kink of the distance at the
sphere centre is one candidate).

*What the authors must do.*

1. Report, for every transport test and for the droplets, the time histories of min and
   max |g_c| over the interface cells (and over the band of Section 7.1).
2. Explain the non-convergence of E_grad^{L2} in the deformation flow: where are the cells
   with the largest error, and do they lie in the under-resolved tail of the sheet?
3. Explain the reduced order of the signed distance in the shear flow, ideally with a test
   that removes the candidate cause (for example, a distance function that is smoothed or
   bounded away from the centre).
4. Report the number of cells in which a fallback acts: the curvature cells that keep
   kappa_c because the denominator of Eq. (21) is not above one half, the foot-point Newton
   iterations that do not converge, the lower-order fallback of the per-cell fits in the
   droplets, and the safety cap (M3.6). Without these counts, the reader cannot judge
   whether the quoted orders belong to the scheme as analysed.

### M8. AMR verification: incomplete references, too few resolutions, and no cost comparison

*Location:* Sections 9.5, 9.6, 9.8; Tables 9, 10, 13; Section 4.1 (efficiency of the
unit-cube operator).

*Problem.*

1. Table 9 compares runs with and without coarsening but contains no uniform-mesh row, so
   the claim that the adapted mesh equals the uniform mesh is not shown for this test.
2. The translation test uses two finest resolutions only. The "order 1.9" of the largest
   error is computed from two meshes and from a maximum norm, although the text two
   paragraphs earlier states that e_phi^max "is not used for an order".
3. Table 10 prints "nan" ratios and "--" for the uniform run at N_f = 256 and T/2. The
   uniform N_f = 256 reference at T/2 is needed, because T/2 is the instant at which the
   reversal does not cancel the error.
4. Coarsening increases the error at T by a factor that grows with resolution (1.017,
   1.111, 1.771). The paper states this honestly, but the abstract presents coarsening in a
   positive light for the translation and only mentions the deformation result in the
   second half of a sentence. Since every other AMR run uses coarsening, the paper should
   state that the adapted method with coarsening is not shown to converge at the rate of
   the uniform mesh under strain.
5. The paper motivates AMR by cost, but reports no wall-clock comparison between the
   adapted and the uniform mesh at equal finest resolution. Table 13 compares only runs
   with and without load balancing. Similarly, the efficiency argument for the unit-cube
   operator (no per-cell matrix) is not measured, and the droplets do not use it. Please
   report the wall-clock time per step and in total for uniform and adapted meshes, and the
   cost split (fit, transport, band, mesh change, flow solver).

### M9. The oscillating droplet: the deviation from the reference grows under refinement

*Location:* Section 9.7, Table 12, last paragraph of Section 9.7.

*Problem.* The relative period deviation is -1.36 %, -2.13 %, -2.55 % for N_f = 60, 80,
104: it grows with resolution. The damping rate 6.9, 5.6, 4.9 s^-1 passes below Lamb's
value of 5 s^-1 at the finest mesh and keeps decreasing. The authors attribute the period
deviation to finite amplitude and viscosity and conclude that it "is not an error of the
method". This conclusion is not supported: a numerical solution that moves away from the
reference under refinement must be compared with a reference that contains the neglected
effects. The viscous correction to the frequency of a drop in a gas is small at this
Ohnesorge number (lambda = 5 s^-1 against omega = 764 rad/s), and the second-order
amplitude correction for a 10 % deformation (Tsamopoulos and Brown, J. Fluid Mech. 127
(1983)) should be estimated explicitly. The first-order upwind convection of momentum
(M2.5) and the 3R distance to the no-slip walls are other candidates. The period is
measured from about three oscillations; the sampling interval of the deformation signal
also limits the precision.

*What the authors must do:* give the expected period with the amplitude and viscous
corrections (e.g. Prosperetti, J. Fluid Mech. 100 (1980) for the viscous initial-value
problem), state the sampling, extend the ladder by one finer resolution or give a
Richardson extrapolation of T_2 and lambda, and test the effect of the convection scheme
and of the box size. Alternatively, compare with a well-resolved reference solution from
an established code.

### M10. Positioning in the literature and quantitative comparison

*Location:* Introduction; Sections 4, 6.2, 9.3, 9.7; reference list.

*Problem.* The reference list has 27 entries, and the paper contains no quantitative
comparison with any published result, although its tests are standard benchmarks: the 3D
deformation flow (LeVeque, SIAM J. Numer. Anal. 33 (1996); Enright et al. 2002), the 3D
shear flow (Liovic et al., Comput. Fluids 35 (2006)), the stationary droplet (Popinet 2009;
Abadie, Aubin and Legendre, J. Comput. Phys. 297 (2015)) and the oscillating droplet. The
fairness of the comparison with the literature therefore cannot be judged. Several closely
related lines of work are not cited:

- curvature evaluated at the projection of a point on the interface, which is method (i):
  du Chene, Min and Gibou, J. Sci. Comput. 35 (2008); Coquerelle and Glockner, J. Comput.
  Phys. 305 (2016); Lervag, Muller and Munkejord, Comput. Fluids 84 (2013);
- level-set methods on adaptive and unstructured flow meshes: Losasso, Gibou and Fedkiw
  (2004); Herrmann, J. Comput. Phys. 227 (2008) (refined level-set grid with a balanced
  force on unstructured flow meshes);
- semi-Lagrangian error analysis: Falcone and Ferretti (1998) (see M3.5);
- reconstruction with moment constraints, which is what Eq. (23) is: Ollivier-Gooch and
  Van Altena, J. Comput. Phys. 181 (2002);
- stability of boundary closures: Gustafsson, Kreiss and Sundstrom, Math. Comp. 26 (1972);
  non-normal transient growth: Trefethen and Embree (2005);
- the curvature formulas for implicit surfaces, Eq. (20) and K_c in Eq. (21): Goldman,
  Comput. Aided Geom. Des. 22 (2005).

The authors' own review of unstructured geometric VoF methods (Maric, Kothe and Bothe,
J. Comput. Phys. 420 (2020)) is in refs.bib but not cited; it compiles shape errors for
exactly the shear and deformation tests used here and would allow a direct comparison.

*What the authors must do:* compare E_g, E_v and the order for the shear and deformation
tests with published level-set and VoF results at matched resolution, compare the
stationary droplet with a standard Laplace-number configuration, cite the related work
above, and discuss in which respects the proposed scheme differs from a Lax-Wendroff-type
scheme with least-squares derivatives (M3.4).

## 4. Minor comments

1. *Title.* The method requires cubic cells (Sections 4.1 and 5, Conclusions). "Unstructured
   finite-volume" in the title suggests general meshes. Please make the restriction visible
   earlier in the title, or state it in the first sentence of the abstract.
2. *Abstract.* "the shape error in a shear flow that crosses the boundary" is ambiguous:
   the flow crosses the boundary, but it is not stated whether the interface does (M4.5).
3. *Section 4, first paragraph and Fig. 2(c).* The condition that x_d stays in the cube of
   the stencil centres is a condition on the max norm of the displacement, while Co is
   defined with the Euclidean norm. For a diagonal velocity the two differ by up to
   sqrt(3). Please define the condition precisely, and state what the implementation does
   if the acceleration term moves x_d outside the cube.
4. *Eq. (10).* State how a_c is computed in the first step, where v^{n-1} (coupled solver)
   or v^n at t = 0 may not be available, and the order of the departure point in the
   coupled solver with the extrapolated velocity v^{n+1,*}.
5. *Section 4.2, "Exactness".* "The error of P_c^n at x_d is of third order in h per step":
   please write the estimate with its dependence on |x_d - x_c| (M3.5).
6. *Section 5, "The updates".* "the least-squares quadratic through its eight neighbors
   among the nodes of one plane" for edge and corner points: which plane, and why is this
   choice unique at a corner?
7. *Section 5.* "the implementation is limited to a wall-normal Courant number of 1/2 at an
   inflow wall": is this a time-step restriction or a clamp of x_d? If a clamp, it changes
   the scheme and should be counted.
8. *Table 1 caption.* "with exact inflow data" conflicts with rows that use zero-gradient
   copies; please list the eight directions and the 12 wavenumbers.
9. *Section 6.1.* The plane fit is unweighted and not anchored at phi_c, so the zero of the
   plane is offset by O(h^2 tr(H)) from that of the quadratic fit. Why is the quadratic
   polynomial, which the method has anyway, not used for the volume fraction? A
   volume fraction and a curvature from two different reconstructions are not consistent;
   please comment.
10. *Section 6.2.* Give the Newton iteration for the foot point (initial guess, tolerance,
    maximum iterations, failure handling). For a cell far from the interface, the zero set
    of P_c may not exist near x_c.
11. *Section 6.2, last paragraph.* In (ii) the face curvature interpolates the curvatures at
    two different foot points. Please state the consequence for the balanced-force property
    (a uniform curvature is reproduced, but a varying one is averaged over two points).
12. *Section 7.1.* "the test uses the distance of the near side of the cell": which
    distance, and how are the layers l, defined topologically on the finest level, counted
    on cells of a coarser level? The algorithm is not reproducible from the text.
13. *Section 7.2.* "the error of a ghost value is of third order in h": it is of third
    order in the coarse size h_{l-1}; please write the level.
14. *Section 7.3.* The velocity transfer treats cell averages as point values in the fit.
    The exactness argument holds on a uniform level; state what happens when the fit of
    the parent spans a level edge. State how the old time level of the BDF2 scheme is
    transferred (the text says "the levels of the velocity", but not the fluxes of the old
    level).
15. *Section 8.* State the Courant numbers that occur in the droplet runs. With
    dt = c (h/l)^{3/2} they appear to be far below 0.0164 (see M4.4).
16. *Section 8.* "l = 0.01 m" in the time-step law, while the domain edge is 6 mm: please
    explain the choice and confirm the factor "about one third of the capillary limit".
17. *Eq. (27).* E_phi averages over cells by count, not by volume. On adapted meshes this is
    not an L_p norm; please use volume weights or restrict its use to uniform meshes.
18. *Section 9, error measures.* State how kappa^e at the closest point of the ellipsoid is
    computed, and with which tolerance.
19. *Section 9.4, Table 8.* The ellipsoid error of the quadratic function falls
    systematically from 1.49e-7 to 8.17e-9, i.e. it is not round-off. Please identify the
    source (Newton tolerance, tolerance of the reference closest point, face interpolation).
    The text gives "2e-8, 1.5e-9 of the mean exact curvature" for N = 128; please make the
    numbers match the table and state which norm.
20. *Section 9.5.* The function phi = |x - x_0|^2 - R^2 differs from Eq. (29) by the factor
    2R. Please use one definition.
21. *Section 9.7.* E_kappa,b is a cell-based measure, the static tests use the face-based
    E_kappa of Eq. (27). Please report the same measure in both, so that the coupled
    curvature can be compared with the static one.
22. *Section 9.8.* Explain the relative change of 5.8e-6 for the stationary droplet, which
    has no redistribution in the time loop: does the result depend on the decomposition
    (e.g. through the agglomeration of the GAMG solver)?
23. *Section 9.3.* Eq. (30) is the shear flow of Liovic et al. (2006), and Eq. (31) the
    deformation flow of LeVeque (1996); please cite the original sources.
24. *Section 9.3.* The RK4 reference uses a step of at most 0.005 in s. Please state the
    estimated error of the reference against the smallest reported error (about 1e-4).
25. *Introduction.* "An Eulerian transport scheme of order higher than two needs cells
    beyond the face neighbors": the proposed scheme is itself of order two and uses point
    neighbours; please make clear what is being compared.
26. *Data availability.* The commits of the binaries are stated only in configuration
    files and in LaTeX comments. Please give the commit hashes in the paper, and archive
    the code, the blastAMR fork branch, the configuration files and the raw data of the
    tables with a persistent identifier (e.g. Zenodo DOI). A git branch of a personal fork
    is not a permanent record.
27. *Style.* The list of contributions (i)-(vi) partly restates method choices (e.g. "the
    transport solves no reinitialization equation" in (i)) as contributions; please
    separate what is new from what is a design choice.
