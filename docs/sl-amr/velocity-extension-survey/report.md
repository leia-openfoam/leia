# Velocity extension: literature survey, analysis of the present method, proposal

Date: 2026-12-29. Code read: worktree `leia-integration` (branch `feature/slls-amr`, 5b6fc601). No solver was run.
Marks: MEASURED (runs of the project, with the STATUS.md item of section 11.49), CHECKED (small numerical check of this survey, laptop, scripts in `checks/`), DERIVED, HYPOTHESIS, LITERATURE (key of `refs.bib`).
Reading status of a reference: [F] full text or the relevant section read, [A] abstract or search summary only, [S] record verified, content known from other papers only.

---

## 1. Summary

**Recommendation.** Keep the gradient lines, the conjugate speed and the common fit. Change where the fit is built.

**Candidate A, first: the "nodal" common fit** (a new class of the family `traceSampler`).
Today the quadratic fit along the interface is built at the interface point of EVERY cell: about 150000 fits, three times per time step (droplet, N = 80).
The force needs it at about 6900 support cells only. Candidate A builds one quadratic polynomial per support cell, stores its six coefficients, and evaluates the stored polynomials at all other interface points with the weights of the modified Shepard method.

- The operator at the support cells stays the same in every bit. So the balance of power between the force and the velocity stays.
- CHECKED: the kernel takes 0.17 to 0.18 of the present time (150000 points, 6744 support points, one thread).
- CHECKED: in the project's own linear analysis of the loop the largest growth is 10 1/s against 12 1/s of the present fit (R/h = 13.3), 9 against 11 (R/h = 10), and 18 against 16 with the centre shifted by 0.25 h. No mode is above 100 1/s. The l = 2 frequency is 763.7 against 762.6 rad/s (Lamb 762.5).
- DERIVED: 9 to 13 % less wall clock for the oscillating droplet N = 80, counted after the faster fit of item 148.
- No parameter: the blend radius follows from the size of the cells (section 5.1).

**Candidate B, second: marched interface points for the far cells** (a new class of the family `traceLocator`).
The lines of the cells that the force reads stay as they are. A far cell follows its line only until all cells around the end of the line are nearer to the interface (about 2 cells instead of 16). It takes the interface point from these cells with a quadratic fit and puts it back on psi = 0.

- CHECKED: with the quadratic fit the point error is 1.4e-3 h (rms, ellipsoid, exact lines as reference). With a linear fit it is 3e-2 to 5e-2 h and of first order. The linear form is rejected.
- Unlike the moved points of item 149 it keeps nothing from one time step to the next, it has no bend tolerance, and it also saves in the steps after a change of the mesh.
- HYPOTHESIS: 4 to 8 % less wall clock for the oscillating droplet. Item 149 warns: it removed most line steps there and gained 3 to 6 %.

**Not recommended:** any extension from a linear system (elliptic, biharmonic, implicit upwind), the plain velocity outside a band, source terms instead of the extension, and nearest-point values with a linear blend. Section 4 gives the reasons.

**First test of A** (no solver, seconds to minutes): the class must give the present values at the support cells at tolerance 0, and rms(v_A - v_present) must stay below 1 % of rms(v) on a recorded state of the oscillating droplet N = 80. Then droplet at rest N = 60 and oscillating droplet N = 60, 80 with the limits of item 146.

**What would change my mind.** On A: a wall-clock gain below 5 %, or a change of the decay rate above 0.02 1/s. On B: the class of item 149 gains more than 5 % on the droplet and the bubble in the running clock test; then B is not needed.

---

## 2. What the method needs (from the code)

### 2.1 The present steps
Trace `movingClosestPointTrace`, locator `gradientLineStiffExact`, sampler `forceConjugate`, projection `normalSpeed`, curvature trace `tangentialFit`.

1. `gradientLineLocator::locate` starts a line in every cell of the mesh, not only in a band. The line follows grad(psi) through the quadratic of each cell that it crosses and ends on psi = 0.
2. The support cells of the force are the cells with N_c = sum_f w_cf (alpha_N - alpha_P) S_f not zero. Their data value is the velocity at the interface point p_c, corrected so that N_c . v_c = b_c = sum_f w_cf (alpha_N - alpha_P) phi_f.
3. `tangentialInterfaceFit` fits a quadratic polynomial in two tangential coordinates, reach 3 h, and takes its value at the target point. The targets are the interface points of ALL cells with a point.
4. `tangentialFitCurvatureTrace` applies the same operator to the curvature. Its targets are the support cells ONLY.
5. The extended velocity of a cell is u = (v . n) n with v and n at its interface point.
6. The fit is built three times per time step: old slot, and the new slot in each of the two outer iterations. The search of the lines runs once per step (item 92).

### 2.2 Which cell needs what (DERIVED)

| cells | number, droplet N = 80 | who reads the velocity | need |
|---|---|---|---|
| support cells | 6900 | the zero set, and through it the force | the SAME operator as the curvature, to round-off |
| cells within 3 layers of point neighbours (line up to 4 sqrt(3) h) | about 33500 | the quadratic fits of psi that give the curvature | second order, smooth, one value per interface point |
| all other cells with a line | about 116500 | the transport of psi | grad(psi) . grad(u) = 0 to small error, no jump, no band edge |

- The first row follows from item 117: with the fit on the velocity side only, the growth is 2908 to 4671 1/s; with the same operator on both sides it is 13 1/s (MEASURED, linear analysis).
- The second row follows from the stencils: the force reads psi in 3 layers; the foot point reads the gradient of the extended velocity over the face neighbours.
- The third row follows from items 71, 82 and 92: a band edge disturbs psi inward, and the disturbance travels with the path of the interface. So the far cells need an extension, but not the exact line.

So two parts of the present cost buy nothing that the force needs: a new least-squares system at each of 150000 points, and the full line of each far cell.

### 2.3 Where the time goes (MEASURED, items 147 to 150, 16 ranks)

| case | fit along the interface | steps along the lines | waiting in the search | search in total |
|---|---|---|---|---|
| oscillating, N = 80 | 26.1 % | 10.9 % | 7.3 % | 19.7 % |
| at rest, N = 80 | 32.0 % | 13.3 % | 8.7 % | 23.4 % |
| translating, N = 80 | 22.4 % | 13.9 % | 15.0 % | 30.3 % |
| bubble A, N = 64 | 22.0 % | 16.8 % | 18.0 % | 35.9 % |

- Item 148 (same bits, faster fit) saves 11.7 % for the oscillating droplet N = 80. DERIVED: the fit then takes (26.1 - 11.7)/88.3 = 16 %, the steps 12 %, the waiting 8 %. The two clocks ran on different cores, so these shares are not exact.
- Item 149 (moved points, limit 0.01): all accuracy limits hold; gain 2.9 % (N = 60) and 5.8 % (N = 80) on the oscillating droplet, -2.6 % on the bubble N = 32. The rest of the clock test is open.
- Item 150 (balanced lines): at most 5, 7 and 10 %.
- Consistency check: the kernel of the survey needs 0.48 s for 150000 fits. Three builds on 16 ranks give 0.09 s of about 0.44 s per step, 20 %. This agrees with the 16 % above.

---

## 3. Survey

### 3.1 Comparison

n: number of cells with an extended value. L: mean length of a line in cells. "Distance": does the scheme need a signed distance.

| family | equation | order in practice | cost | parallel | distance | mesh | fits our limits |
|---|---|---|---|---|---|---|---|
| pseudo-time PDE | F_t + S(psi) n.grad F = 0 | 1 to 2 near the interface | n x iterations, iterations ~ band width | halo per iteration | no, n is enough | any | no: iterations, band, first-order upwind on polyhedra |
| fast marching | grad F . grad psi = 0, sorted | 1 | n log n | difficult, serial order | no (order of abs(psi)) | Cartesian, triangles | the ORDER is useful (B) |
| fast sweeping, static PDE | same | 1, 2 | n x few sweeps | sweeps by domain | no | Cartesian | the sweeps need an index order |
| polynomial extrapolation | cascade for F_nn, F_n, F | 2, 3 | 3 to 6 PDEs | halo | no | Cartesian, octree | wrong target: u must be constant along the line |
| closest point | F(x) = F(cp(x)) | 2 to 4 | n x (Newton + interpolation) | remote evaluation | for robustness, yes | any | is the present class; ridge and non-distance are its weak points |
| elliptic, implicit | linear system | 2 | linear solve per step | good | no | FEM, DG, FV | no: cost, no constant value along n |
| source term | psi_t + u.grad psi = psi A | order of the scheme | about zero | local | keeps it | any | no on the semi-Lagrangian line (negative log) |
| tree, coarse set + interpolation | exact on few points, interpolate | 1 to 2 | n_few log n | tree or halo | no | octree | the idea of A and of B |
| conjugate transfer | velocity operator = transpose of force operator | - | - | - | - | - | is in the method (item 117), must stay |

### 3.2 Families

**PDE extension.** Zhao et al. [S Zhao_1996] and Peng et al. [S Peng_1999] solve F_t + S(psi) n.grad F = 0 to steady state in a band. The cost is the number of cells times the number of pseudo-time steps. In the project: `pseudoTime`, `steadyUpwind`, `steadyUpwindLinear`. The implicit first-order form took about 110 s CPU per step in a coupled run, and its order alone is below one (MEASURED).

**Theory.** Bothe and Soga [F: introduction, BotheSoga_2024] prove that with the velocity of the closest point the solution stays the signed distance in a tubular neighbourhood. This holds only where the closest point is unique. Bothe, Fricke and Soga [A Bothe_2024] prove the same for a source term. Both say that the far field, beyond a ridge, has no theory. The project's gradient line replaces the closest point for a psi that is no distance (item 96); this gives zero change of abs(grad psi) for every psi.

**Fast marching and sweeping.** Adalsteinsson and Sethian [S Adalsteinsson_1999] solve grad F . grad psi = 0 in the order of growing abs(psi). Chopp [A Chopp_2009] gives a more accurate start and extension. McCaslin et al. [S McCaslin_2014] and Aslam, Luo and Zhao [A Aslam_2014] do polynomial extrapolation with marching and sweeping. Lee [F: introduction, Lee_2026] needs data on the first layer only. Triangles: [S Kimmel_1998]. Hybrid parallel sweeping: [S Detrixhe_2016]. Sethian's review [F] reports a factor of about ten of a narrow band against all cells on 160 x 160 cells. That gain is bought with a band edge, which items 71 to 95 exclude for us.

**Extrapolation of higher order.** Aslam [S Aslam_2004] and Bochkov and Gibou [F Bochkov_2020] extend with one or two derivatives. Bochkov and Gibou extend Cartesian derivatives instead of normal ones, get second and third order also at kinks, and use about 15 pseudo-time iterations in a band of a few cells. For the transport of psi the wanted field is constant along the line, so the higher derivatives are not needed.

**Closest point.** Ruuth and Merriman [S Ruuth_2008]; Coquerelle and Glockner [F Coquerelle_2016] search with Newton steps and a condition that the normal is parallel to the line. Their point error is of second order with the simple search and of fourth order with that condition. The search costs less than 3 % of their solver (2D, structured, signed distance). They warn that far points and a psi that is no distance can lead to a wrong point. This is the reason why our lines are followed cell by cell. They evaluate the curvature a second time at the closest points, which makes the noise near the interface smaller; our common fit has that role. Schreter-Fleischhacker et al. [F: appendix C, Schreter_2024] do the same in parallel finite elements: find the rank, find the cell, interpolate, for each point and iteration. In their bubble case without evaporation they see no visible difference in shape against the plain velocity. Parallel solvers for surface PDEs with closest points: [A May_2020, May_2022].

**Elliptic extension.** Utz and Kummer [A Utz_2017] solve an anisotropic diffusion problem in DG. Moroney et al. [F: tests, Moroney_2017] solve a biharmonic problem: second order near the interface, but 12 s (direct) to 131 s (iterative) on 1024^2 cells, condition number up to 9e11, and the result is not constant along the normal. Lehrenfeld and Olshanskii [F: method, Lehrenfeld_2019] extend inside the implicit solve with a ghost penalty in a strip of width proportional to u dt; this extends the field of a bulk PDE, not a velocity of a level set.

**Two stages.** Smuda and Kummer [F: section 4.2, Smuda_2021] use the accurate elliptic extension on the cut cells only, and a cheap cell-by-cell marching outside, sorted by the mean of abs(psi). This is the closest published form of our split: accurate where the interface reads, marched where only psi reads. Their marching needs a signed distance and is of low order. Candidate B needs no distance and transports the point, not the value.

**Tree, coarse set and interpolation.** Strain [F: section 2, Strain_2000b] evaluates the nearest-point extension only at the corners and centres of a distance tree, and interpolates linearly in between. The cost is O(N log N), the result is continuous also at the ridge, and its largest value is not above that on the interface. Mirzadeh et al. [F: sections 3 and 4, Mirzadeh_2016] interpolate at remote points on octrees: a parallel efficiency of 49 to 71 % at the largest rank count, lowest at CFL = 100, of their semi-Lagrangian step. They name uneven interpolation work as one cause. Hlawatsch et al. [F: accuracy, Hlawatsch_2011] build long lines from short ones: log(L) instead of L steps, an error of second order in the cell size with linear interpolation, growing almost linearly with the length of the line.

**Scattered data on a surface.** The present fit is a moving least-squares fit [S Lancaster_1981]: a new system at each evaluation point. Franke's tests [S Franke_1982] and Renka's method [A Renka_1988] use one quadratic "nodal function" per data point and blend them with local inverse-distance weights. Renka's abstract calls the preparation efficient for large sets. This is candidate A on the interface.

**Source terms.** Ovsyannikov, Sabel'nikov and Gorokhovski [F Ovsyannikov_2012; S Sabelnikov_2014] and Fricke et al. [F: method and results, Fricke_2022] replace the extension by a source term. The exact form still needs the velocity at the closest point. The local form is right to first order in the distance only. Fricke et al. switch it off away from the interface, and report a lower order of the curvature in one test. In the project source terms are negative on the semi-Lagrangian line.

**Velocity of one phase.** Sussman [S Sussman_2003], Sussman et al. [S Sussman_2007] and phase-change codes extend the velocity of the liquid with zero divergence. This needs one more pressure-type solve. It answers a jump of the velocity, which we do not have.

**Conjugate transfer.** In the immersed boundary method the velocity interpolation is the transpose of the force spreading, and the work balance follows [S Peskin_2002]. Bao et al. [A Bao_2017] keep the pair with a divergence-free velocity, at the cost of more Poisson solves. Bale et al. [A Bale_2021] form both operators with moving least squares. Valle, Trias and Castro [F Valle_2020] show for a conservative level set that the convective operator determines the interpolation of the curvature (their equations 45 and 47). Item 117 is the same statement for our method. Consequence: a cheaper extension must not touch the operator at the support cells of one side alone.

**Curvature delivery.** Herrmann [S Herrmann_2008] evaluates the curvature at the interface point also with unstructured flow solvers.

**GPU and parallel search.** Auer et al. (found in a search summary, not verified, not in `refs.bib`) use closest points on GPUs. No paper with the share of a velocity extension in the wall clock of a two-phase solver on polyhedral meshes was found.

---

## 4. Rejected routes

| route | reason |
|---|---|
| plain velocity beyond a band | items 71, 82, 92, 95: the edge disturbs psi, a fixed width is not universal |
| linear system (elliptic, biharmonic, implicit upwind) | cost [F Moroney_2017]; MEASURED cost of `steadyUpwind`; first order or not constant along n |
| source term | negative log for the semi-Lagrangian line |
| nearest support value without polynomial | jumps along the interface; the data have no smooth variation in one cell |
| marched VALUE of the velocity | the point has an equation to correct it (psi = 0), the value has none; errors add with the number of hops |
| linear reconstruction in B | CHECKED: first order, 3e-2 to 5e-2 h |
| one velocity fit per cell on its own quadratic | negative log 2026-12-19, 2026-12-25 |

---

## 5. Candidates

### 5.1 Candidate A: nodal common fit (rank 1)

**Equations.** For each support cell j with point p_j: the present fit with origin p_j, same frame, reach and weights, gives the polynomial
P_j(y) = sum_k c_jk b_k(y), b = (1, s, t, s^2, s t, t^2), c_j = sum_i C_jki v_i.
For a cell c with interface point p:
- c is a support cell: v = P_c(p_c) = c_c0. This is the present value.
- else: v(p) = sum_j W_j P_j(p) / sum_j W_j, W_j = (1/d_j - 1/r_b)^2 for d_j = abs(p - p_j) < r_b, otherwise 0.
- no node within r_b: the polynomial of the nearest node.

The weights are those of the modified Shepard method. They give P_j(p_j) at a node, so the field is continuous between support cells and other cells, and v depends on the interface point only.

**The radius is derived.** Every interface point lies in a cut cell, and every cut cell is a support cell. The point is at most one circumradius r_c from the centre, and the interface point of that centre is about as far again. So r_b = 2 max(r_c) over the support cells, which is sqrt(3) h for cubes. CHECKED: the real largest distance to a node is 0.6 h, so there are always nodes, 28 on average.

**What is reused.** `support`, the correction of the speed, the box search, the frame and the Cholesky factorisation. `tangentialInterfaceFit` gets one more output: the rows of all six coefficients. The locator, projection, trace, curvature trace, force and solver do not change. New class for example `forceConjugateNodal`, selected by a word.

**Parallel form.** The data points are on every rank today. Each rank builds the polynomials of an equal block of the list, then the coefficients are gathered (18 values and a frame per node, 1.3 MB for 6900 nodes). So the fits are balanced and need no mesh. As today, the gathered list limits the scaling at very large interfaces.

**Cost (DERIVED from CHECKED).** The kernel ratio is 0.17 to 0.18 (`checks/kernelA.cpp`; present 0.48 s, new 0.087 s, half of it the nodal fits). The fit takes 16 % after item 148, so the gain is 0.82 x 16 = 13 % less the gather, estimated at 1 to 2 %, and the uneven blend work. Prediction: 9 to 13 % for the oscillating droplet N = 80. If item 148 cuts the fit by the same factor in the other cases, their upper bounds are about 17 % (at rest), 11 % (translating) and 11 % (bubble).

**Accuracy (CHECKED, `checks/checkA.py`, sphere, smooth function of size 1, rms):**

| R/h | present fit, error | nodal, error | nodal against present | noise gain, present and nodal |
|---|---|---|---|---|
| 6.67 | 3.0e-3 | 4.1e-3 | 1.9e-3 | 0.31, 0.30 |
| 10 | 6.5e-4 | 9.9e-4 | 5.6e-4 | 0.30, 0.29 |
| 13.3 | 2.2e-4 | 3.8e-4 | 2.4e-4 | 0.31, 0.30 |
| 20 | 4.9e-5 | 9.8e-5 | 6.8e-5 | 0.31, 0.30 |
| 26.7 | 1.7e-5 | 4.0e-5 | 2.8e-5 | 0.30, 0.29 |

The nodal form is of third order (observed 3.1 to 3.5) against 3.6 to 3.8 of the present fit. Its error is 1.4 to 2.3 times larger, at a level of 1e-4 to 1e-3. This is above the second order of the transport.

**Rest and conjugacy (CHECKED, `checks/linear_growth_nodal.py`, a copy of the analysis of item 117 with the new sampler; same force side). Largest growth in 1/s:**

| state | present | nodal | nearest polynomial without blend |
|---|---|---|---|
| R/h = 13.33, all four sectors | 12 | 10 | 11 |
| R/h = 10, all four sectors | 11 | 9 | 11 |
| R/h = 13.33, centre shifted by 0.25 h, sectors 000 and 011 | 16 | 18 | - |

The analysis has no viscosity. The differences of 2 1/s have both signs. MEASURED in item 146: the present method with 12 to 16 1/s in this analysis is at rest at 1e-11 m/s.

**Difficult places.**
- Critical points and ridges of psi: no change, the locator decides the point.
- Two sheets closer than r_b: the blend can mix them, as the present fit does over 3 h. The switch `sheet same` applies in the same way.
- Walls: a one-sided set of nodes; the present fall-back to degree 1 and 0 stays per node.
- Mesh level edges: the support cells are on the finest level; far coarse cells only evaluate polynomials.
- Polyhedral meshes: only points and N_c enter. The radius uses the real cells.
- MPI: the order of the gathered data depends on the ranks, as today (limit 1e-9).

**What it could break.** The velocity of the cells next to the support cells changes by about 1e-4 to 1e-3 relative. This enters the quadratic fits of psi. The linear analysis contains this path (all cells within 5.2 h) and shows no growth. It does not contain large deformation, viscosity or viscous damping, so the decay rate must be measured.

**Negative log.** No line against it. Item 117 rejects different operators on the two sides; A keeps the operator at the support cells.

**Tests, with limits (stop at the first failure).**
1. Unit gate: the values at the support cells equal at tolerance 0; a constant and a quadratic function on a plane to round-off; order at least 2.5 on the sphere, R/h = 10, 13.3, 20.
2. Recorded state of the oscillating droplet N = 80: rms difference of the extended speed below 1 % of its rms. PREDICTION: below 0.1 % for smooth data; more if the state has disturbances of cell size.
3. Ranks 1, 4, 8: metrics within 1e-9.
4. At rest N = 60: L2 velocity at most 1e-10 m/s at 0.1 s, no growth from 50 to 100 ms.
5. Oscillating N = 60, 80, both amplitudes: decay rate within 0.02 1/s, L2 velocity within 1 %, volume within 2 %. PREDICTION: decay rate within 0.005 1/s.
6. Translating N = 80 and bubble A, N = 32, 48, 64: limits of item 146.
7. Clock against `fi*` on the same cores. PREDICTION 9 to 13 % for N = 80. FALSIFIED as a speed-up below 5 %.

### 5.2 Candidate B: marched interface points for far cells (rank 2)

**Equation.** The interface point is constant along a gradient line: grad(psi) . grad(p) = 0, p = x on psi = 0.

1. Cells whose line is not longer than 4 sqrt(3) cells: the present line, bit for bit. This rule is in the code of item 149.
2. Far cell c: follow the exact line from x_c until its end y lies in a cell k for which every cell j of the stencil of k has abs(psi_j) < abs(psi_c) and the sign of psi_c.
3. p* = value at y of the quadratic least-squares fit to p_j over the stencil of k. The operator is the one that gives grad(psi) and the Hessian; it is applied to the three components of p.
4. Newton steps in the quadratic of the cell that holds p* put it back on psi = 0 and give the normal.
5. Guard: if the points p_j of the stencil are further apart than their cells allow, more than 2 sqrt(3) h, or one of them has no point, the cell follows its full line. The guard selects the more expensive exact path, so its constant changes the cost and not the order. A counter reports it.

The order by abs(psi) has no cycle, because every donor is strictly nearer. So the result does not depend on the partition beyond round-off.

**Accuracy (CHECKED, `checks/checkB.py`, psi quadratic and not a distance, exact lines as reference; rms point error in cells, far cells):**

| case | b/h | linear | quadratic |
|---|---|---|---|
| ellipse 2:1 | 5, 10, 20, 40 | 4.2e-2, 5.0e-2, 5.1e-2, 4.9e-2 | 1.4e-3, 1.4e-3, 1.2e-3, 6.3e-4 |
| ellipsoid 1.3:1:0.8 | 5.3, 7.8, 11.7 | 2.3e-2, 2.6e-2, 2.7e-2 | 1.4e-3, 1.4e-3, 1.4e-3 |

The quadratic form is accurate, but its order in length is 1.0 on the coarse meshes and rises to 1.9 only on the finest 2D mesh. A second-order claim in 3D is NOT shown. For comparison: the moved points of item 149 passed all coupled gates with an rms drift up to 6.2e-3 h, and failed the 2D shear with drifts of whole cells. The test functions are smooth and quadratic; a real psi after a long shear is harder.

**Cost (DERIVED).** A far line shrinks from about 20 cells to 2.1 to 2.4 cells (CHECKED). With 33500 near cells of about 3.5 cells length and 116500 far cells: 3.6e5 instead of 2.4e6 cell lengths, a factor of 0.15. The quadratic fits of three more fields cost at most 2.4 % (three times the 0.8 % of the fits of psi). Of the 12 % for the steps about 10 % go away; net 8 % plus an unknown part of the waiting. The measurement of item 149 is the better guide, so the prediction is 4 to 8 % for the oscillating droplet and more for the translating droplet and the bubble. The number of exchange rounds does not fall much: CHECKED, 18 to 46 dependent layers in 3D on uniform meshes. Inside one rank they need no exchange.

**Difficult places.** Critical points: the stencil condition fails near them, so the cell follows its line. Ridges: the points of the stencil diverge, the guard acts. Cells without a point (up to 290000 in the bubble): the state "no point" must not be copied without a line, because item 149 showed that a cell can get a point later. Level edges: the fit of the transport already works there. Walls: one-sided fit, or the line. Polyhedra: point-neighbour stencils; the condition number test of the present fit decides about the line.

**Negative log.** Near to the line of 2026-11-14 (`cpFill footPointTaylor`: Jacobi propagation of the foot point; no better than the other fill, and dependent on the partition). The new reasons: B is ordered by abs(psi), so no Jacobi state remains; it uses a quadratic fit and a correction on psi = 0; its purpose is cost. This reason must be written next to that line before a build.

**First tests.** (1) `leiaTestGradientLine`, ellipsoid: rms point error of the far cells below 6e-3 h on three meshes, no growth with refinement. (2) 2D shear against `tieShear2D`, three meshes: shape 2 %, volume 2 %, gradient at T/2 5 % (limits of item 149). This is the test that can falsify B. (3) Ranks 1, 4, 8. (4) Then the coupled gates and the clock; below 5 % gain on the droplet and the bubble N = 64 it is given up.

### 5.3 Candidate C: balance the work (rank 3)
Item 150: at most 5, 7, 10 % for the lines. A balances its fits without extra work, because they need no mesh data. After B the uneven part of the lines is small, so C and B compete for the same time. If B is not built, C is the next step.

### 5.4 Candidate D: long lines from short ones (rank 4)
Each cell stores the end of its first segment; the ends are composed log2(L) times [F Hlawatsch_2011]. About 5 rounds instead of 27 steps. The composition interpolates points, with the error of the linear form unless a quadratic fit is used, and each round reads far cells of other ranks. It has no advantage over B on 16 ranks. It is a possible form for GPUs.

### 5.5 Order and joint gain
A, then the decision on B or C with the final clock of item 149. A and B are independent: A changes the sampler, B the locator. DERIVED joint gain for the oscillating droplet N = 80 after item 148: 13 to 21 %. A changes nothing for the search, so for the bubble B or C matters as much as A.

---

## 6. Open points and what could not be verified

1. The 1 to 2 % for the gather of the coefficients is an estimate, not a measurement.
2. The linear analysis is a copy of the project's script with a new sampler. It uses the exact sphere, not a deformed droplet, and no viscosity.
3. The kernel ratio is from one laptop thread with points in box order. The ratio on 16 ranks can differ, because each rank fills its own box lists.
4. The gain of B on a real, deformed psi and its guard counts are not known.
5. Order 2 of B in 3D is not shown on the meshes of the check.
6. Full texts that were not opened: Zhao 1996, Peng 1999, Adalsteinsson and Sethian 1999, Chopp 2009, Aslam 2004, Aslam et al. 2014, McCaslin 2014, Sabelnikov 2014, Utz and Kummer 2017, Ruuth and Merriman 2008, Herrmann 2008, Sussman 2003 and 2007, Renka 1988, Franke 1982, Peskin 2002, Janodet 2022 (conference abstract read), Henri 2022, Tsai 2002. Statements about them come from abstracts or from papers that cite them. Page, volume and DOI of every entry in `refs.bib` come from doi.org, Crossref or arXiv; two exceptions: `Renka_1988` (search record) and `Ovsyannikov_2012` (the paper itself, no DOI).
7. No published timing of a velocity extension inside a polyhedral two-phase solver was found. The speed-up numbers rest on the project's profiles.
8. The clock of item 149 for the translating droplet and the bubble was not in STATUS.md when this report was written.

## 7. Files
- `refs.bib`: 55 references. Not every entry is cited here; the rest are further sources of the survey (trees, sweeping, markers, streamlines).
- `checks/checkA.py`, `checks/kernelA.cpp`: accuracy and cost of A. `checks/linear_growth_nodal.py`, `checks/growth_all.log`: growth (the first sector 000 at R/h = 13.33 ran separately: present 6, nodal 7, nearest 5 1/s).
- `checks/checkB.py`: point error and step count of B.
