# Referee report (Reviewer 2)

**Manuscript:** "A semi-Lagrangian unstructured finite-volume level-set method with a quadratic
least-squares fit and dynamic adaptive mesh refinement on cubic meshes"

**Journal:** Journal of Computational Physics

**Recommendation:** Major revision

Locations refer to the compiled PDF (28 pages): section, equation and table numbers as printed.
Section 9.1 starts on page 17; Tables 2 to 13 are on pages 17 to 25.

---

## 1. Summary of the submission

The authors propose a semi-Lagrangian (SL) transport of a level-set function phi for a
cell-centred finite-volume discretisation in OpenFOAM. Each cell fits a quadratic polynomial,
anchored at its own value, to the values of its 26 point neighbours by weighted least squares
(Eq. 12). On a lattice of cubes this fit is one precomputed 9 x 26 matrix (the "unit-cube
operator", Eq. 13). The new value of a cell is the polynomial of the arrival cell evaluated at a
second-order departure point (Eq. 10). The gradient and the Hessian of the same polynomial give
the curvature, either evaluated at a Newton foot point on the zero set of the polynomial
(Eq. 20) or by a parallel-surface correction that assumes a signed distance (Eq. 21). The
authors argue that a quadratic level-set function (for example |x - x0|^2 - R^2) can replace the
signed distance, so that no reinitialisation is needed.

At domain boundaries, the values of phi on the boundary faces, edges and corners become extra
unknowns, which are advected along their own characteristics, and a wall cell uses a
tensor-product quadratic Lagrange interpolant on 27 nodes (Eq. 16). A numerical Fourier (matrix
symbol) evaluation finds no amplification in the interior for Co < 1 and no amplification at
walls with the interpolant for 0.1 <= Co <= 0.75 (Table 1).

For dynamic AMR (blastAMR, 2:1 graded octree refinement of hexahedra, Scotch load balancing),
the authors keep a band of n_b = 3 + 1 + g + t layers of the finest cells around the sign-change
cells (Eq. 22), with an empirical guard g = 5, a level-edge fit that uses restricted child means
with a second-moment correction (Eq. 23), ghost values from coarse polynomials, and transfer
operators for phi and the velocity that are exact for quadratics (Eq. 24). The coupling with the
PIMPLE solver uses a balanced-force CSF face flux (Eq. 25), the mass-flux method of Liu et al.,
BDF2 in time and upwind momentum convection.

The verification (Section 9) contains: exact translation of a quadratic sphere through an
outflow boundary (Table 2); rigid rotation, second order in dt (Table 3); the reversed 3D shear
and deformation flows (Tables 4 to 6); static volume fraction and curvature of a sphere and an
ellipsoid (Tables 7 and 8); an oscillating translation and the deformation flow on adapted
meshes (Tables 9 and 10); stationary and oscillating droplets (water/air, R = 1 mm, three
resolutions with R/h = 10 to 17.3) on uniform and adapted meshes (Tables 11 and 12); and load
balancing (Table 13). The central coupled claim is that the adapted mesh reproduces the errors of
the uniform mesh of its finest cells within 0.1 % with 23 to 41 % of its cells.

## 2. Overall assessment

The manuscript is careful in many places. The kinematic part (Sections 4, 5, 9.1 to 9.3) is
well constructed: the tests are matched to the property they isolate, the exact solution of the
reversed flows is computed at every time (Eq. 32), observed orders are given next to every
error, and many limitations are stated openly (the guard without derivation, the coarsening
excess, the restriction to cubes, the numerical rather than proven stability). The wall
treatment with advected boundary unknowns is, to my knowledge, a useful and original element,
and the rotation test (Table 3) demonstrates its effect convincingly.

However, the paper is submitted as a method for **two-phase flow with surface tension on
adaptive meshes**, and for that purpose the evidence is weak in four respects.

1. The coupled runs do not use the method that the paper presents and verifies. The droplets use
   the per-cell fit instead of the unit-cube operator, no level-edge data (Section 7.2), the
   Gauss velocity gradient (which Table 3 shows to be first order at walls), the standard
   boundary data instead of the wall treatment, and the parallel-surface curvature, not the
   foot-point curvature that is claimed to be exact for a quadratic phi. It is not stated which
   level-set function (quadratic or signed distance) the droplets use.
2. The curvature claim ("a quadratic level-set function can replace the signed distance") rests
   on two interfaces that are quadrics, for which the fit is exact by construction. No test
   measures the curvature of a non-quadric interface or of a phi that the transport has deformed,
   and no long-time test without reinitialisation is given.
3. The coupled tests are the weakest benchmarks of the field (static and small-amplitude
   oscillating drops over 0.025 s, i.e. about three oscillation periods and 2.5 % of the viscous
   time R^2/nu). The spurious currents do not converge, the oscillation period moves away from
   the reference with refinement, and the shape error is probably dominated by the error of the
   measurement itself. No translating drop, rising bubble or capillary wave is shown, and no
   result is compared with another method.
4. The AMR is not exercised dynamically in the coupled tests: the band of 10 finest layers covers
   the whole droplet at these resolutions, and the stationary and oscillating drops do not move
   the band. The near-identity of adapted and uniform results (ratios 0.9993 to 1.0001) is
   therefore expected and says little about the AMR design. Where the band does move under
   strain (deformation flow, Table 10), coarsening reduces the observed order of convergence and
   creates false zero crossings.

The paper is a solid basis, but in its present form the results support a claim on kinematic
transport on cubic and octree meshes, not on a surface-tension-driven two-phase method with
dynamic AMR. I recommend **major revision**. The revision must either bring the coupled
verification up to the standard of the field (comments 1 to 7, 11) or narrow the title, the
abstract and the claims to what is shown.

## 3. Major comments

### M1. The coupled solver uses a different method from the one presented and verified

*Location:* Section 8, Section 9.7 (p. 23), Tables 11 and 12; contributions (i), (iii),
(iv), (v) in Section 1.

Section 9.7 states that the droplet runs (a) fit every cell with its own matrix (Eq. 12) "with a
fallback to a lower-order fit where the matrix of the normal equations is singular", (b) fit
across level edges "without the data of Section 7.2", (c) use "the Gauss gradient of the
reconstructed velocity in Eq. (10)", and (d) use "the standard boundary data" at the walls.
Section 8 states that the face curvature interpolates kappa_{Sigma,c} of the parallel-surface
correction (Eq. 21). Hence none of the elements that distinguish the method (unit-cube operator,
wall treatment, level-edge fit with restricted rows, the velocity gradient of Eq. 11, the
foot-point curvature that is exact for a quadratic phi) is part of the coupled verification.
Table 3 even shows that the Gauss gradient makes the wall-cell error first order in dt.

*Why it matters:* The abstract and contribution (vi) present the droplets as a verification of
"the method". A reader will assume that the configuration of Sections 4 to 7 was run coupled.

*Requested:* (1) Run the coupled cases with the configuration of Sections 4 to 7, or explain for
each element why it cannot be used in the coupled solver and what fails when it is. (2) State
explicitly, in a table, which configuration each test of Section 9 uses (fit, level-edge
treatment, velocity gradient, wall data, curvature model, level-set function). (3) Report how
often the lower-order fallback of (a) is active (number of cells and steps), because a fallback
at a level edge changes the polynomial that the band analysis of Section 7.1 assumes.

### M2. The curvature claims rest on quadric interfaces only

*Location:* Abstract; Section 1, contribution (iv); Section 6.2; Section 9.4, Table 8;
Section 10, first paragraph.

For a sphere and an ellipsoid, phi = |x - x0|^2 - R^2 and phi = sum (x_i - x_{0,i})^2/a_i^2 - 1
are exactly quadratic. The fit reproduces them by construction, so the foot-point curvature is
exact up to round-off and the Newton tolerance. Table 8 therefore verifies the implementation,
not the accuracy of the curvature. The conclusions nevertheless contrast "a relative error below
1e-7 on every tested mesh" with "the curvature of the signed distance converges with second
order", which compares an exact-by-construction case with a genuine approximation. The text on
p. 20 admits that "for a general interface ... the error of the fit sets the accuracy, which we
have not tested here".

Further, a quadratic level-set function exists only for an initial interface that is a quadric.
For any other initial geometry (several drops, a perturbed sphere, a wave, a jet) the authors do
not say which phi they would use, and after one step of any non-rigid flow phi is no longer a
quadric. The tests of Tables 4 to 6 show that the quadratic phi gives the smaller error in the
shear flow and the larger error in the deformation flow, and that the L2 gradient error of the
quadratic phi in the deformation flow does not converge (Table 6: 0.66, 0.75, 0.76, 0.64).

*Why it matters:* The curvature is the central quantity for surface tension and spurious
currents. The paper's main idea (Section 1, emphasised statement) is that the transported
quadratic polynomial delivers the curvature without a signed distance. That idea is not tested
outside the case where it is trivially true.

*Requested:* (1) A static curvature convergence test on a non-quadric interface, e.g. a
perturbed sphere r = R(1 + epsilon Y_l^m) or a torus, with both the foot-point evaluation and
the parallel-surface correction, for both a signed distance and a smooth non-distance phi
(e.g. a quadratic multiplied by a smooth positive function). (2) The curvature error of the
*transported* field: evaluate E_kappa on phi after the shear flow at T/2 and T (exact solution
known from Eq. 32) and report its order. (3) State in the abstract and the conclusions that the
"quadratic level-set function" is an option for quadric initial data and not a general
replacement of the signed distance, unless (1) and (2) show otherwise.

### M3. Which level-set function and which curvature do the droplets use, and why is the exact curvature not visible in the spurious currents?

*Location:* Section 8 (second item of the five differences), Section 9.7, Table 11.

The paper does not say whether the droplets start from the quadratic phi or from the signed
distance. The curvature error E_{kappa,b} in Table 11 (1.10e-3, 6.30e-4, 3.94e-4 at
R/h = 10, 13.3, 17.3) has the magnitude of the signed-distance errors of Table 8 scaled to these
R/h (Table 8 gives 4.65e-3 at R/h = 4.8, which scales to about 1.1e-3 at R/h = 10 with second
order). If the droplets use the quadratic sphere, the curvature should be exact at t = 0 and the
spurious currents of a balanced-force scheme should start at the level of the linear-solver
tolerance; if they use the signed distance, the coupled runs do not test the quadratic phi at
all.

*Why it matters:* An exact curvature for a quadric would be a strong demonstration (comparable
to the machine-precision static droplet of height-function methods, Popinet 2009, J. Comput.
Phys. 228). Its absence from the coupled results, and the choice of the parallel-surface
correction in the solver, suggest that the foot-point curvature did not work in the coupled
setting. That must be reported.

*Requested:* (1) State the initial phi of each droplet. (2) Run the stationary droplet with both
phi and both curvature models (foot point and parallel surface), and report the vector of
Table 11 for each. (3) If the foot-point curvature is unsuitable in the coupled solver, say why
(for example the face interpolation of two different foot-point values, Section 6.2).
(4) Add a well-balanced control run with the prescribed exact curvature 2/R, which separates
the force-balance error of the discretisation from the curvature error.

### M4. The stationary droplet test is too short and its error measures are not adequate

*Location:* Section 9.7, p. 23-24, Table 11.

(a) **Horizon.** With rho^- = 998.2 kg/m^3, mu^- = 9.982e-4 Pa s, sigma = 0.07274 N/m and
R = 1 mm, the Laplace number based on D = 2R is La = sigma rho D / mu^2 = 1.5e5, the capillary
time sqrt(rho R^3/sigma) is 3.7 ms and the viscous time R^2/nu is 1 s. The run ends at
t = 0.025 s, i.e. about 7 capillary times and 2.5 % of the viscous time. The stationary-droplet
benchmark (Popinet 2009; Abadie, Aubin and Legendre 2015, J. Comput. Phys. 297) asks whether the
spurious currents decay to the equilibrium on the viscous time scale or persist or grow. That
question is not answered.

(b) **Spurious currents do not converge.** ||v||_L2 = 1.15e-6, 1.72e-6, 1.29e-6 m/s (order
-0.23). With a curvature error that converges with order 1.9 and a balanced-force discretisation,
a decrease is expected. The paper only states that the values are small relative to sigma/mu.
The authors must report time histories of max|v| and ||v||_L2 (in the capillary number
Ca = mu |v| / sigma, against t / t_sigma), the maximum norm as is usual in this benchmark, and
explain the lack of convergence.

(c) **The shape error E_R probably measures the measurement.** E_R is the RMS of (r - R)/R over
the zero crossings of phi on the lines between neighbouring cell centres. If the crossing is found
by linear interpolation (the paper does not say), the interpolation of a quadratic phi along a
line of length h has a position error of order s(1 - s) h^2 / (2R), which gives an RMS relative
error of about 0.09 (h/R)^2, i.e. about 9e-4 at R/h = 10 (somewhat less for a signed distance).
This is the magnitude of E_R in Table 11 (5.5e-4), and its order 2.14 is the order of the
interpolation. *Requested:* define how the crossing is computed, report E_R at t = 0 and the
change E_R(t) - E_R(0), or compute the crossings from the fitted polynomial.

(d) **Pressure jump.** Report the jump also from the pressure at the centre against the far
field, and the maximum norm of the pressure error, as in the cited benchmarks; the means over
alpha > 0.99 and alpha < 0.01 hide the near-interface pressure oscillations.

### M5. The oscillating droplet lacks a valid reference, and its period moves away from the reference with refinement

*Location:* Section 9.7, p. 24-25, Table 12.

The period deviation from Lamb is -1.36 %, -2.13 % and -2.55 % for N_f = 60, 80, 104: it
**grows** with resolution. The authors dismiss it ("not an error of the method") because Lamb's
period is inviscid and linear. Neither argument explains a resolution trend. The viscous
correction to the frequency is of order (lambda/omega)^2 ~ 4e-5 here (Oh ~ 4e-3), and the
amplitude correction (Tsamopoulos and Brown, J. Fluid Mech. 127, 1983) is independent of h.
The confinement by no-slip walls at 3R from the centre, the non-P2 content of the initial
spheroid, and the measurement of the period from zero crossings over only about three periods
(T_L = 8.2 ms, run 25 ms) are further uncontrolled contributions.

The damping rate (6.9, 5.6, 4.9 1/s against 5 1/s) is fitted to an amplitude that decays by only
about 12 % over the run (exp(-5 x 0.025) = 0.88); its uncertainty is not given. The volume error
(4.3e-3, 3.2e-3, 2.6e-3) converges with an observed order of about 0.9 and is four orders of
magnitude larger than for the stationary drop; this level-set volume loss is not discussed.

*Requested:* (1) Compare with a reference that includes viscosity and the initial-value
problem (Prosperetti, J. Fluid Mech. 100, 1980), with a smaller amplitude (e.g. 2-5 %), a larger
domain, and over more periods; or compare with a converged reference solution of an established
code (e.g. Basilisk) for the same set-up. (2) Show the time history of the deformation and the
fit that gives T_2 and lambda, with uncertainties. (3) Report the order of the period error, the
damping error and the volume error, and discuss the first-order volume loss.

### M6. The coupled AMR tests do not exercise dynamic adaptation; the translating drop is run but not reported

*Location:* Section 9.7, Tables 11-13; Section 7.1 (guard g = 5); Section 1 (scope paragraph).

(a) With n_b = 10 layers (Eq. 22 with g = 5, t = 1), the band at N_f = 60 (h = 0.1 mm) extends
1 mm = R on each side of the interface, so that the whole droplet and a shell of thickness R around
it are at the finest level at every tested resolution. The stationary drop does not move the band,
and the oscillating drop moves the interface by at most 0.1 mm, i.e. 1 to 1.7 h. Table 13 shows
no redistribution during the time loop for both. The coupled runs are therefore close to a
static refinement, the level edges are far from any dynamics, and the velocity transfer,
pressure mapping and projection after a mesh change (Section 7.3, Section 8, fifth item) are
barely exercised. Ratios of 0.9993 to 1.0001 are then expected.

(b) Table 13 lists a **translating droplet** (N_f = 60 and 104), and Section 7.1 bases the choice
g = 5 on the shape error of "a droplet that translates on an adapted mesh with 104 finest cells"
(1.61 for g = 3, 1.004 for g = 5). The results of this case are not reported, while Section 1
declares a translating drop "future work" because of an inflow-boundary problem. The one
coupled case in which the band moves is thus used to tune a parameter and is then excluded from
the verification.

(c) A translating drop does not need an inflow boundary: the Galilean-invariance test in a
periodic box (Popinet 2009, Section 5) or a drop at rest in a uniformly moving frame is the
standard way to test the advection of a drop with surface tension. With periodic boundaries the
wall treatment is not needed at all.

*Requested:* (1) Report the translating drop, preferably in a periodic box, with the full error
vector (shape, volume, spurious currents relative to the mean velocity, pressure jump,
curvature), on uniform and adapted meshes, with g = 1 to 5. (2) Report, for every coupled
adaptive run, the number of mesh updates that changed cells, the number of refined and coarsened
cells, and the change of kinetic energy and of the divergence at each mesh change. (3) Add a case
where the interface moves over many cells and through level edges (the translating drop, a
rising bubble, or a large-amplitude oscillation).

### M7. The band of the finest cells: the guard is a tuned parameter, and the band is wide

*Location:* Section 7.1, Eq. 22.

Items (a) to (d) derive l <= 4 from the stencils, and the text states that "the stencils fix
g = 1". All runs then use g = 5, justified by one unreported coupled run (M6 b). This is a free
parameter in mesh units, chosen on one case. The need for g = 5 also contradicts Section 7.2,
which constructs a level-edge fit and a transfer that are exact for quadratics precisely so that
the edge does not spoil the solution. If four extra guard layers are needed, the level-edge
treatment introduces an error that the authors have not identified. A wide band also limits the
gain of AMR: 20 layers of finest cells across the interface (plus the graded coarser layers) is
much more than octree solvers with height-function curvature use, and the cell fractions of
23-41 % are modest for a 3D problem.

*Requested:* (1) A study of g in {1, ..., 5} on at least two cases (the translating drop and the
deformation flow) and two resolutions, with the error vector. (2) A diagnosis of what propagates
from the level edge into the band (the transfer, the ghost values, the restricted rows, or the
departure point at the edge), in the spirit of the diagnostic of Section 9.6. (3) Report wall
clock and memory of the adapted runs against the uniform runs (only the load-balancing speed-up is
given now), and the scaling of the number of fine cells with N_f.

### M8. Coarsening reduces the convergence order under strain and creates false interfaces

*Location:* Section 9.6, Table 10; Section 9.5, Table 9; Abstract; Section 10.

(a) In the deformation flow at T, the error with two levels and coarsening falls from 6.46e-2
(N_f = 128) to 3.10e-2 (N_f = 256), an observed order of 1.06, against 1.73 for the uniform mesh.
The excess over the uniform mesh grows with resolution (1.017, 1.111, 1.771). The adaptive
method therefore does not converge at the rate of the uniform method under strain. This should
be stated as such, with the order, and not only as a ratio.

(b) Coarse cells "in a valley of phi" can cross zero (p. 23). This is the creation of a spurious
interface in the far field. In a coupled run such a crossing creates a spurious inclusion with a
volume fraction, a curvature and a surface tension force. The paper should show that it does not
happen in the coupled runs (count the false crossings), or prevent it.

(c) The refinement criterion is purely topological (layers from the sign change). An a
posteriori indicator, for example the residual of the quadratic fit or the size of the cubic
remainder (comparable to the wavelet criterion of Gerris/Basilisk), would detect exactly the
fine-scale content that coarsening destroys. The authors should discuss or test it.

(d) The abstract states that "coarsening does not change the error of an oscillating
translation". Table 9 shows that this holds for the quadratic phi with the wall treatment only:
for the signed distance at N_f = 128, coarsening raises the volume error from 3.15e-8 to 1.10e-5
(factor 350), and with the unit-cube fit and the standard boundary data it raises e_phi^max by 36
and 17. The abstract and the conclusions must state the conditions.

### M9. Stability in the regime of the coupled runs (small Courant numbers, walls) is not established

*Location:* Section 4.2 (Eq. 15), Section 5 (stability paragraph), Table 1.

(a) The coupled runs use a capillary time step dt = c (h/l)^{3/2}. At N_f = 104 this is
dt = 4.8e-6 s, about 5250 steps, and the Courant number tends to zero with refinement
(Co ~ |v| h^{1/2}). Table 1 gives, at Co = 0.0164, a growth of 1.2e-3 to 4.7e-3 **per step** for
the least-squares fit with the standard boundary data, which is the configuration of the droplet
runs (Section 9.7). Over 5250 steps this is a factor e^6 to e^25. The tensor interpolant still
gives 2.6e-4 per step (a factor of about 4 over 5250 steps). The droplets do not show this,
probably because the no-slip walls have zero velocity, but any wall-bounded or open flow at a
capillary time step would. *Requested:* give the growth per unit time (or per cell width
travelled) as Co -> 0, for the interior and the wall configurations, and state the consequence
for capillary-limited runs.

(b) With boundaries, the matrix symbol is non-normal, and the largest eigenvalue modulus does not
bound transient growth. A norm-based or pseudo-spectral statement, or at least the measured
growth of a random perturbation over many steps in a bounded domain, is needed.

(c) The caption of Table 1 states that the analysis model differs from the implementation in the
first three rows (cells of the second layer read wall-face values) and in the tensor rows (the
analysis gives the boundary datum to a cell with a departure point outside the domain, while the
implementation limits the wall-normal Courant number to 1/2). The analysis should model the
implementation.

(d) The safety cap ("mid-range plus or minus ten times the range", Section 4.2) is said to be
inactive for smooth fields, but its activity is "not counted". Since the paper claims "no clipping",
the number of activations must be reported for every test, including the coupled runs and the
deformation flow at T/2 where the sheet is under-resolved.

### M10. "No reinitialisation" is not tested over long times or under sustained strain

*Location:* Abstract; Section 1; Section 9.3; Section 10.

All kinematic tests with strain are time-reversed (T = 3) and the coupled runs last three
oscillation periods. Without reinitialisation, |grad phi| at the interface is set by the
accumulated strain; for a non-reversing flow it grows or decays without bound, and the curvature
(Eq. 20, with |grad P|^3 in the denominator) and the volume fraction (plane fit) degrade. The
paper itself shows |grad phi| of order 1e4 in the shear flow with zero-gradient inflow
(p. 19), and the L2 gradient error of the deformation flow does not converge (Table 6).

*Requested:* a non-reversed test over a long time (e.g. the single vortex or the 3D shear run
forward to several times T, or a drop in a steady shear flow for many relaxation times), with the
history of min and max |grad phi| in the band, the curvature error and the volume error. The
claim that no reinitialisation is needed should be restricted to what such a test shows.

### M11. Missing benchmarks, comparisons and efficiency data

*Location:* Section 9 as a whole; Section 1 (literature).

The verification has no comparison with any other method or code. For a JCP paper on
surface-tension-driven flow with AMR, I would expect at least:

1. **Comparison** of the kinematic errors with published results on the same tests (e.g. the
   volume loss of the 3D deformation test of Enright et al. 2002, the second-order tree method of
   Min and Gibou 2007, the gradient-augmented method of Bockmann and Vartdal 2014), and of the
   droplet results with interFoam/isoAdvector in OpenFOAM and with Basilisk on the same set-up.
2. **Dynamic benchmarks:** a rising bubble (Hysing et al., Int. J. Numer. Meth. Fluids 60, 2009,
   in 2D or its 3D extension), a translating drop at the water/air density ratio with large
   relative velocity (the test that exposes mass-momentum inconsistency and that Liu et al. 2023
   use), and a capillary wave against Prosperetti's solution. Gravity is part of the model
   (Eq. 2) but is never tested.
3. **Density ratio:** only 840 is tested, and only in nearly static flows. Show at least one case
   with large momentum transfer across the interface.
4. **Efficiency:** cost per step of the SL transport, of the fit, of the band computation and of
   the mesh update, and accuracy against wall-clock time for adapted and uniform meshes.
5. **Literature:** the review omits closely related work: Herrmann (J. Comput. Phys. 227, 2008),
   a balanced-force refined level-set grid method for unstructured flow-solver grids; Losasso,
   Gibou and Fedkiw (2004) and Losasso et al. (Comput. Fluids, 2006), SL level sets on octrees;
   Mirzadeh et al. (J. Comput. Phys., 2016), parallel SL level sets on adaptive tree grids with
   load balancing; Abadie et al. (2015) on spurious currents; Liovic et al. (Comput. Fluids, 2006)
   for the 3D shear flow of Eq. 30; and LeVeque (SIAM J. Numer. Anal. 33, 1996) for the
   deformation flow of Eq. 31.

### M12. Scope and novelty: "unstructured" is not demonstrated

*Location:* Title; Abstract; Section 1, contributions (i) and (ii); Section 10.

All meshes are cubes or octree refinements of cubes. The unit-cube operator is a precomputed
least-squares stencil on a regular lattice, i.e. a finite-difference stencil, which is a standard
observation and not by itself a contribution. The wall treatment requires cubes. In this setting
the method competes with tree-based Cartesian SL level-set methods (Strain 1999, Min and Gibou
2007, Mirzadeh et al. 2016) rather than with unstructured methods. The per-cell fit of Eq. 12
exists and is used in the droplet runs, so a test on non-cubic cells is within reach.

*Requested:* either add at least one test on a non-uniform or perturbed hexahedral mesh, or a
polyhedral mesh, with the per-cell fit, or change the title and the abstract to reflect the
cubic/octree scope ("in an unstructured finite-volume framework, on meshes of cubes"). State
precisely what is new relative to Strain (1999), Min and Gibou (2007) and Bockmann and Vartdal
(2014).

### M13. Coupling details that limit the accuracy are neither justified nor verified

*Location:* Section 8, Section 7.3.

(a) Momentum convection uses the first-order **upwind** scheme. This limits the coupled scheme to
first order in any flow with significant convection and contradicts the second-order claims of
the transport. Justify (e.g. consistency with the mass flux of Liu et al.) and quantify its effect,
or use a second-order bounded scheme.

(b) The face density of the mass flux ("computed from the new interface") is not defined by an
equation. At a density ratio of 840, this definition decides the robustness. Give the formula,
and state how the old levels of rho and rho*v needed by BDF2 are transferred at a mesh change.

(c) After a mesh change, the pressure is mapped with first order and the fluxes are projected
(Section 7.3). The effect of this projection on the velocity near the band and on the kinetic
energy should be measured (see M6 (2)).

(d) Each of the three outer iterations repeats the SL step from phi^n with the current flux.
Report whether phi^{n+1} and the face fluxes are converged after three iterations.

## 4. Minor comments

1. **Table 10 (p. 24):** the ratio column at N_f = 256 prints "nan". Replace by "--" and explain.
2. **Section 6.1, volume-fraction bias.** The unweighted least-squares plane over the cell and its
   six face neighbours has the intercept equal to the mean of the seven values, i.e.
   phi_c + h^2 tr(H)/7 for a quadratic phi. For the quadratic sphere (tr H = 3/R, |grad phi| = 1 at
   the interface) the zero plane is shifted by 3h^2/(7R); for the signed distance (tr H = 2/R) by
   2h^2/(7R). The predicted ratio 3/2 matches the ratio of the volume errors in Table 7 (2.47e-3 /
   1.64e-3 = 1.51 at N = 128; 1.50 at N = 32). If this is the cause, anchoring the plane at phi_c
   with the gradient g_c of the quadratic fit, or integrating the quadratic, removes the larger
   error constant of the quadratic phi. Please check.
3. **Section 6.1 vs Section 7.1 (a).** By Section 6.1 a cell cut at a corner without a face sign
   change is not in N and gets alpha in {0, 1}. Item (a) of Section 7.1 discusses such cells as
   cells with 0 < alpha < 1. Make the two statements consistent, and report how many cut cells
   receive alpha in {0, 1} and the resulting volume and force error.
4. **Normalisation of phi.** Eq. 29 uses (|x - x0|^2 - R^2)/(2R), Section 9.5 uses
   |x - x0|^2 - R^2 without the factor. e_phi^max in Table 9 is absolute, so the two are not
   comparable with Table 2. Use one normalisation, or report errors in units of distance.
5. **Error measures.** E_kappa is face-based in Table 8 and E_{kappa,b} is cell-based in Table 11.
   Use the same definition. Note also that E_g (Eq. 26) uses alpha^e from the exact phi on the same
   mesh, so the reference differs between the quadratic phi and the signed distance; the comparison
   of the two functions in Tables 4 and 5 therefore uses different references. State this, and
   give E_g against the exact geometric volume fractions as well.
6. **E_g > 1** at T/2 in the deformation flow (Table 4: 3.50, 1.32). Explain that the normalisation
   by the volume allows values above one when the sheet is unresolved.
7. **Section 9.1:** the "exactness to 12 digits" is measured from written fields. Compute the error
   in the solver in double precision, so that the test does not depend on the write precision.
8. **Section 6.2:** give the tolerance and the iteration limit of the Newton foot-point search, the
   number of failures, and the number of cells that keep kappa_c because the denominator of Eq. 21
   is below 1/2. The ellipsoid errors of 1e-7 to 1e-8 (Table 8) are not round-off and are
   presumably the Newton tolerance.
9. **Table 8, signed distance:** the observed orders decrease (2.15, 2.03, 1.90 for the sphere). A
   static test at N = 256 is cheap and should be added to decide between second order and a lower
   asymptotic order.
10. **Section 9.2 (p. 17):** "32,256 of the 33,280 wall cells whose outflow faces are dropped fall
    back to a linear fit" is hard to follow. Explain what "dropped" means and why it causes the
    fallback.
11. **Abstract:** "the shape error in a shear flow that crosses the boundary" suggests that the
    interface crosses the boundary. In Eq. 30 only the flow crosses z = 0 and z = 1; the interface
    stays inside. Reword.
12. **Abstract:** "load balancing leaves the results unchanged" should read "changes the errors
    by at most 6e-6 relative" (Table 13). Explain why the droplets change at all, although they are
    not redistributed in the time loop (different initial partition and agglomeration of the
    linear solver?).
13. **Section 4:** the departure point stays in the stencil hull "to leading order in dt for
    Co < 1". State what the implementation does when it leaves the hull (near Co = 1 or with a large
    acceleration term).
14. **Section 7.1, wall zone:** "every cell of the zone takes the highest target level of any cell
    of the zone". If the zone is the whole layer along all walls, one contact of the band with a
    wall refines all walls to the finest level. Clarify whether the zone is local, and give its
    cost; the introduction names contact lines as a motivation.
15. **Section 7.1:** item (a) to (d) give l <= 4, and Eq. 22 writes 3 + 1. Write the count in the
    same way in both places.
16. **Section 9.7:** give the Courant number, the number of time steps, the non-dimensional numbers
    (La or Oh, density and viscosity ratios) and the end time in units of the capillary and the
    viscous time. State the formula of the damping rate, (n - 1)(2n + 1) nu / R^2 for n = 2.
17. **Section 9.7, oscillating drop:** define the "deformation" whose zero crossings give T_2.
18. **No result figures.** The paper has no figure of a result. Add interface shapes of the
    deformation flow at T/2 and T (uniform and adapted, with and without coarsening), mesh slices
    showing the band and the levels, and time histories for the droplets (spurious currents,
    deformation amplitude, volume).
19. **Section 1, difficulties:** "An Eulerian transport scheme of order higher than two needs
    cells beyond the face neighbors" also applies to the proposed scheme, which uses the 26 point
    neighbours. Make the argument precise (compact point-neighbour stencil vs. wider face stencils).
20. **Notation:** "N in (32, 64)" uses tuple brackets for a set; use braces. "Cubic meshes" can be
    read as third-order meshes; "meshes of cubes" (used in the text) is clearer in the title too.
21. **Section 9.3:** orders above two at T (2.7 to 3.1) are a cancellation effect of the reversal,
    as the authors say. Consider not reporting orders at T for the reversed flows, or marking them,
    and base the order claims on T/2 only.
22. **Section 9.5, Table 9:** explain why coarsening lowers the volume error of the signed distance
    at N_f = 64 (2.00e-5 vs 3.46e-5) and raises it by a factor of 350 at N_f = 128.
23. **Section 9.6:** the sign-keeping guard is described and rejected in one sentence. Either give
    its definition and data in a table, or remove it.
24. **Declaration of generative AI:** the declaration states that an AI tool was used "to run the
    verification studies". This is for the editor to assess against the journal policy; for the
    referees it would help to know which steps of the verification were checked independently by
    the authors.
25. **Data availability:** the AMR relies on a fork of blastAMR on a feature branch. Give a commit
    hash or an archived version (e.g. Zenodo DOI) of both repositories at the state of the paper.
