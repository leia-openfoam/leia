# Semi-Lagrangian level set for two-phase flow — current best configuration

**THIS FILE IS THE RECORD OF THE BEST CONFIGURATION.** It says what the current best
configuration is, why each choice was made, and which gate measured it. Any gate that
changes a setting updates this file IN THE SAME COMMIT, and every entry names the config
that decided it and the number it was decided on. A setting nobody can trace to a
measurement is folklore, and this file exists to keep it out. Every decision of section 8.1 also has a note in `docs/knowledge-base/decisions/` (the measurement that decided it, what it does not cover, its retractions) and a line in `docs/knowledge-base/decision-log.md` (since 2026-09-28).

**Its EXECUTABLE form is the `.parameter` layering, not a separate file.** A document
drifts from the code; the token files cannot, because the workflow renders every case
from them. Three layers, later overriding earlier:

1. `cases/default.parameter` — the global default, flat (`SL_FIT normalEquations;`).
   A token no case and no study varies takes its value from here.
2. `cases/<case>.parameter` — the per-case default, inside a `values { ... }` block
   (`SL_RECONSTRUCTION ( uncachedQuadraticWeightedLeastSquares );`). This layer exists
   because some settings are genuinely case-dependent, and it must be used rather than
   silently picking one global winner — see `CURVATURE_EXTENSION` in Sec. 8.1.
3. `axes_override` in `config/<study>.yaml` — the per-study sweep.

So changing the best configuration means editing a `.parameter` file, and every study
that does not override that axis inherits the change. That also makes it TESTABLE: the
change must be gated exactly like any other, because it moves every inheriting study.

**A `config/best.yaml` base file does NOT work and must not be added.** Snakemake merges
multiple `--configfile` arguments SHALLOWLY, so a study's `axes_override` replaces the
base's entirely instead of merging into it. MEASURED 2026-09-09: with a base setting
`SL_FIT` and a study setting only `N_CELLS`, the rendered case silently lost `SL_FIT`.
A base config would drop axes without warning, which is worse than having none.

Discussion note, 2026-07-31, kept current. Describes the configuration that currently
gives the best measured result, the equations it actually solves, and what is still open.
Numbers are measured, not estimated; the provenance of each is given.

Solver `leiaSemiLagrangianLevelSetTwoPhaseFoam`, library `libleiaLevelSet` (CORRECTED 2026-09-28: now libleiaCore plus eight method libraries, see CLAUDE.md 'Execution environment'),
OpenFOAM-v2606 (v2512 until 2026-09-28). Collocated cell-centred finite volume, arbitrary polyhedra.

---

## 0. The one method of the pre-print (since 2026-12-29)

One set of settings runs every case of the pre-print: kinematic flows, the droplet at rest, the translating droplet, the
oscillating droplet and the rising bubble. The supervisor decided it: "we don't change algorithms or settings between
cases". The executable form is `config/candidates/OM1.yaml` and the studies `config/slAmr/om*.yaml`, which
`workflow/scripts/make_one_method_configs.py` writes. The sections below describe the operators; where a row of section 8.1
gives another value, this table is the value of the one method.

| token | value | layer | what decided it (STATUS 11.49) |
|---|---|---|---|
| `VE_TRACE_LOCATOR` | `gradientLineStiffExact` | **default** | items 139, 145, 146: errors of `gradientLine`, bubble $N$ = 64 in 1131 s against 6305 s; the same result on 1, 4 and 8 ranks to 1e-12 |
| `VE_TRACE_GROUP` | `machine` | **default** | item 150: the ranks of one machine share the lines through shared memory; every byte of the metrics is kept; oscillating droplet, translating droplet, bubble 9.2, 15.1, 21.0 % less wall clock on 16 ranks. A setting of the work, not of the method |
| `SL_REFINEMENT_BAND` | `interfaceStencilAndWallsTravel`, 5 guard layers | **default** | item 142: translating droplet 21, 27, 32 % less wall clock at $N_f$ = 60, 80, 104, mean velocity error within 0.6 %; deformation errors within 0.05 % |
| `VELOCITY_EXTENSION` | `movingClosestPointTrace` | study | items 121, 135 |
| `VE_TRACE_SAMPLER`, `CURVATURE_TRACE` | `forceConjugate`, `tangentialFit` | study | the force and the interface velocity use one fit; item 141 measures the arm without it |
| `CURVATURE_EXTENSION`, `GEOMETRY_FIT` | `cellFootPointEvaluatedFace`, `cubicLatticeHessianConvex` | study | items 78 to 87 |
| `SL_RECONSTRUCTION`, `SL_FOOT_INTEGRATOR` | `cubicLatticeWallTensorInteriorStart`, `taylorCellGradient` | study | item 135 |
| `SL_MESH_TRANSFER` | `quadraticFitInteriorExtended` | study | item 121 |
| `PRESSURE_FACE_COEFFICIENT`, `ADDED_MASS_MOMENTUM` | `meanDensity`, `true` | study, default | items 78 to 87 |
| `MOMENTUM_DIV_SCHEME`, `MOMENTUM_DDT_SCHEME` | `upwind`, `backward` with the flux correction | default | supervisor 2026-12-29. `linearUpwind` lowers the damping of the droplet and stays an outlook (items 134 to 140) |
| `TIME_STEP_RULE`, `N_OUTER_CORRECTORS` | `smallestLimit`, `2` | study | items 98, 115 |
| `P_RGH_TOLERANCE` (`U_TOLERANCE`) | `1e-09` (`1e-08`) | default, written out in the studies `config/slAmr/p2*.yaml` (`make_one_configuration_configs.py`) | the present values. DECISION of the supervisor, 2026-12-31: "we should only show for statoinary droplet what happens with maximal velocity as we change linear solver tolerance, we should not use 1e-13 tolerance for the pressure in real world applications, because we may get complex two phase flows where it will not be realistic and it will cost us." The study: STATUS 11.51 (the velocity at rest is the residual of the pressure solve, proportional to the tolerance down to 1e-11, floor about 1e-13 m/s (largest) at 1e-12 to 1e-13, no cost at rest), 11.49 item 209 (1e-13 in moving flows: translating droplet L2 error velocity -1.7 and -3.7 %, bubble unchanged, 9 and 28 % more run time), item 213 (no growth over 1 s). A tighter tolerance is a row of the tolerance study of the droplet at rest, not a setting of the method |

The confirmation runs of item 146 hold every limit (droplet at rest, oscillating, translating) except one digit of the bubble: sphericity 0.48 against 0.47 %. The supervisor accepted this (2026-12-29): the new search stays.
The two new defaults act only where a case selects a closest-point trace, or a dynamic mesh with `blastAMRgraded`. Every
study that inherited the old values pins them.

---

## 1. Continuous problem

One-field incompressible two-phase flow, phase indicator $\alpha\in[0,1]$:

$$\nabla\cdot\mathbf u = 0,\qquad
\frac{\partial(\rho\mathbf u)}{\partial t} + \nabla\cdot(\rho\,\mathbf u\mathbf u)
= -\nabla p_{\mathrm d} - (\mathbf g\cdot\mathbf x)\nabla\rho
+ \nabla\cdot\!\left[\mu(\nabla\mathbf u + \nabla\mathbf u^{\mathsf T})\right] + \mathbf f_\sigma$$

$$\rho = \alpha\rho_1 + (1-\alpha)\rho_2,\qquad \mu = \alpha\mu_1 + (1-\alpha)\mu_2,
\qquad \mathbf f_\sigma = \sigma\kappa\,\nabla\alpha$$

Interface transport is the vanishing material derivative of the level set,

$$\frac{\mathrm D\psi}{\mathrm Dt} = \frac{\partial\psi}{\partial t} + \mathbf u\cdot\nabla\psi = 0 .$$

No reinitialisation is performed at any point. $\psi$ is initialised as a signed
distance and is **not** maintained as one.

---

## 2. Semi-Lagrangian transport

Because $\psi$ is constant along characteristics, the update is an assignment:

$$\boxed{\;\psi^{n+1}(\mathbf x_c) = \psi^{n}(\mathbf x_d)\;}$$

evaluated at every cell centre. No flux, no divergence, no linear system.

### 2.1 Departure foot — explicit in the current and previous velocity

The coupled solver advances the interface **before** its momentum solve, so only
$\mathbf u^{n}$ and $\mathbf u^{n-1}$ are available. The backward trace is
therefore expanded about the **departure** time, which is second order from those
two levels alone:

$$\boxed{\;\mathbf x_d = \mathbf x_c
- \frac{\Delta t}{2}\left(3\mathbf u^{n} - \mathbf u^{n-1}\right)
+ \frac{\Delta t^{2}}{2}\left(\mathbf u^{n}\cdot\nabla\right)\mathbf u^{n}\;}$$

The linear displacement uses the time-centred velocity
$\tfrac12(3\mathbf u^n-\mathbf u^{n-1}) = \mathbf u^{n+1/2}+O(\Delta t^2)$,
obtained by Adams–Bashforth extrapolation. Relative to the arrival-time form,
**only the temporal-derivative term changes sign**; the convective term keeps its
plus sign under both centrings.

Implemented at the call site: the kernel is handed
$\mathbf u^{\ast} = \mathbf u^{n} + (\Delta t/\Delta t_0)(\mathbf u^{n}-\mathbf u^{n-1})$
in the slot it documents as $\mathbf u^{n+1}$, with $\mathbf u^{n}$ as the old
level, and reduces algebraically to the boxed expression. The $\Delta t/\Delta t_0$
ratio keeps the difference quotient correct under a varying step.

*Why it matters:* feeding $(\mathbf u^n,\mathbf u^{n-1})$ into the arrival-time
form leaves a $+\Delta t^{2}\partial_t\mathbf u$ foot error and first-order-in-time
transport. Invisible in every steady or uniform test ($\partial_t\mathbf u=0$ makes
the two forms identical), but 2–4% of the per-step displacement early in an
oscillating droplet and 35–47% by $t=0.02$.

### 2.2 Reconstruction at the foot — quadratic weighted least squares

Per-cell fit over the arrival cell's neighbour stencil $\mathcal S_c$, with
$\mathbf d_i = \mathbf x_i - \mathbf x_c$ and the **constant-free** quadratic basis
($m=5$ in 2D, $9$ in 3D):

$$\mathbf b(\mathbf d) = \bigl(d_a,\ \tfrac12 d_a^{2},\ d_a d_b\bigr)_{a<b},
\qquad R_c(\mathbf x_c+\mathbf d) = \psi_c + \mathbf a\cdot\mathbf b(\mathbf d)$$

$$\mathbf a = \arg\min_{\mathbf a}\sum_{i\in\mathcal S_c} w_i^{2}
\bigl(R_c(\mathbf x_i)-\psi_i\bigr)^{2},\qquad w_i = 1/|\mathbf d_i|$$

solved as the SPD normal system $M\mathbf a = \mathbf r$,
$M = A^{\mathsf T}W^{2}A$, $\mathbf r = A^{\mathsf T}W^{2}\Delta\boldsymbol\psi$,
by in-place Cholesky. Dropping the constant makes $R_c(\mathbf x_c)=\psi_c$ exactly.

The coefficient vector splits as $\mathbf a = (\mathbf g,\mathbf h^{\mathrm d},\mathbf h^{\mathrm o})$
with $\mathbf g = \nabla R_c(\mathbf x_c)$ and, because of the $\tfrac12$ on the
diagonal terms, $\mathbf H = \nabla\nabla R_c$ read directly off the fit.

Two properties are load-bearing and both are measured: the fit must interpolate
stencil **values** (gradient-injecting Taylor variants amplify grid-scale error and
diverge), and the degree must be $\ge 2$ (a linear value fit drives
$\||\nabla\psi|-1\|$ to $10^{21}$).

Stencil: cell–point–cell on hexahedra (6 face neighbours are too few for the
9-term 3D fit), cell–face–cell on polyhedra, where face valence already
over-determines it.

---

## 3. Phase indicator

The indicator is recovered **geometrically**, without assuming $|\nabla\psi|=1$.
A local signed-distance plane is fitted over the cell and its neighbours,

$$(\mathbf n_c,d_c) = \arg\min_{\mathbf n,d}\!\!\sum_{k\in\{c\}\cup N_c}\!\!
\bigl(\psi_k - (\mathbf n\cdot\mathbf x_k + d)\bigr)^{2},
\qquad \phi(\mathbf x) = \mathbf n\cdot\mathbf x + d,\ \ |\mathbf n|=1$$

then $\Omega_c$ is fanned into tetrahedra and each tet's $\{\phi<0\}$ fraction is
filled by the closed form of Detrixhe & Aslam, giving
$\alpha_c = \sum_t f_t V_t/\sum_t V_t$. Second order, tolerance-free.

---

## 4. Curvature — cell-centred symbolic fit with the parallel-curve correction

**This is the part that changed most recently, and it is where the current gain comes from.**

### 4.1 Symbolic curvature from the same fit

No re-differentiation of any field; $\mathbf g$ and $\mathbf H$ come from the fit
coefficients:

$$\kappa_d = \nabla\cdot\!\left(\frac{\nabla\psi}{|\nabla\psi|}\right)
= \frac{\operatorname{tr}(\mathbf H)\,|\mathbf g|^{2}
- \mathbf g^{\mathsf T}\mathbf H\,\mathbf g}{|\mathbf g|^{3}}$$

evaluated **at the cell centre**. There is no normal extension: the foot-point
Newton projection is off (`curvatureExtension none`), having been measured to
amplify band curvature 40–85× on a drifted $\psi$.

CORRECTED 2026-09-27: the paragraph above describes the state of 2026-07-31. Since c935883
(2026-09-01) the global default is `curvatureExtension cellCentreInverse`
(`cases/default.parameter`). Each cell applies the parallel-surface inverse of Sec. 4.2 in
place. The offset is `signedOffset`, the stable quadratic root along the normal ray, and in
3D the inverse includes the Gaussian curvature $K$ (Sec. 4.3). The reconstruction's
`offsetCorrection` defaults to `none`, and no droplet template sets it. The foot-point Newton
projection stays off.

MEASURED 2026-09-29: the first scoring of the SHIPPED delivery on varying curvature. The rows
`solverCellCentreInverse` (K-aware) and `solverCellCentreInverseNoK` of `leiaTestMeanCurvature`
call the solver's `applyCellCentreInverseCurvature` and the arithmetic face interpolation of
`reconstructedCurvature.C`. Before this date the static gates scored the cell-centre inverse
only as a remainder term. Active-face $L_2$ error of $\kappa_f$ [1/m], laptop, v2512:

| gate | $N$ | cell-centre inverse (K-aware) | the same without $K$ | per-face inverse |
|---|---|---|---|---|
| 2:1 ellipse, signed distance (`faceCurvatureEllipse2D`) | 64 / 128 / 256 / 512 | 11.2 / 3.28 / 0.831 / 0.208; orders 1.77, 1.98, 2.00 | identical ($K = 0$ in 2D) | 14.2 / 4.32 / 1.12 / 0.279; orders 1.71, 1.95, 2.00 |
| ellipsoid, signed distance (`faceCurvatureEllipsoid3D`) | 32 / 50 / 80 / 128 | 0.698 / 0.166 / 0.0571 / 0.0231; orders 3.22, 2.27, 1.93; fit over 50–128: 2.10 | 1.82 / 1.30 / 0.825 / 0.508; fit 1.00 | 0.643 / 0.193 / 0.0689 / 0.0286; fit 2.03 |
| ellipsoid, implicit $\psi$ (same study) | 32 / 50 / 80 / 128 | 1.08 / 0.727 / 0.475 / 0.309; fit 0.91 | 1.84 / 1.48 / 1.10 / 0.685 | 1.19 / 0.728 / 0.468 / 0.308 |

On both signed-distance gates the cell-centre inverse is second order, and from $N$ = 128 (2D)
and $N$ = 50 (3D) its error is 14 to 26 % below the per-face inverse. In 3D the Gaussian term
carries the order: without it the error is first order. On the implicit $\psi$ every delivery
is first order, because that foliation is not parallel (Sec. 4.2). The pre-registered read-out
(`config/faceCurvatureEllipse2D.yaml`, `config/faceCurvatureEllipsoid3D.yaml`): the orders
PASS on both gates, and the K-on/K-off control is identical in 2D. The gain criterion depends
on its form. In the linear regime $G h^2$ is 0.618 / 0.651 / 0.673 / 0.647 at $N$ = 64 … 512.
The criterion as the curvature plan applied it (STATUS.md section 7, PCS 12: the finest rung and
the fitted order; the per-face inverse "passes" with 0.647 and 1.98) is MET, with the same
numbers as the per-face inverse (0.647 at $N$ = 512). The stricter per-rung form of the
pre-registration FAILS at $N$ = 128 (0.6514) and 256 (0.673). The per-face inverse fails it at
$N$ = 256 (0.673; at $N$ = 128 it has 0.6499, below the limit by 1e-4), and so does the arithmetic
delivery (0.670 at $N$ = 256). Only the first-order cell-mean (0.416)
and symmetric face-mean (0.467) deliveries stay below 0.65 at every rung. So among the
second-order deliveries the gain does not separate on the ellipse. Tables: `face_curvature_ladder_ellipse.csv`,
`face_curvature_ladder_ellipsoid3d_*.csv`, `face_curvature_orders_ellipsoid3d_foliation.csv`,
`curvature_gain_ellipse.csv` (method-comparison data).

### 4.2 The offset (parallel-curve) correction

$\kappa_d$ is the curvature of the level contour *through the cell centre*, not of
the interface. For parallel curves at signed normal offset $d$,
$\kappa_d = \kappa/(1+d\kappa)$, so

$$\boxed{\;\kappa = \frac{\kappa_d}{1 - d\,\kappa_d},
\qquad d = \frac{\psi_c}{|\mathbf g|}\;}$$

guarded: fall back to $\kappa_d$ when $|1-d\kappa_d|\le\tfrac12$, i.e. once the
cell centre passes half the local radius of curvature.

$d = \psi_c/|\mathbf g|$, **not** $d=\psi_c$: it is the first-order distance to the
fit's zero contour and needs no $|\nabla\psi|=1$ assumption, which matters because
the band $|\nabla\psi|$ was measured spreading over $0.84$–$1.37$ under transport.
$|\mathbf g|$ is already computed one line above for $\kappa_d$, so the correction
is one divide.

**Why it dominates.** The force band is about three cells thick, so the uncorrected
band norm carries $\overline{|d|}\,\kappa \approx \tfrac34 h/R$ — a *first-order*
error. Predicting that from the band thickness alone, with no free parameters,
reproduces the measured clean-circle band $L_1$ error at every resolution:

| $N$ | cells/$R$ | predicted | measured |
|---|---|---|---|
| 64 | 6.4 | 11.66% | 11.48% |
| 128 | 12.8 | 6.02% | 6.03% |
| 256 | 25.6 | 3.01% | 2.98% |
| 512 | 51.2 | 0.88% | 0.89% |

and it explains why the full estimator and its Laplacian simplification
$\operatorname{tr}(\mathbf H)$ agree to 0.1%: the dominant term depends on *where*
curvature is evaluated, not on which formula is used.

Corrected, on a clean signed-distance circle (`leiaTestMeanCurvature`, band $L_1$
relative to $\kappa=1000$):

| $N$ | cells/$R$ | uncorrected | $d=\psi_c$ | $d=\psi_c/|\mathbf g|$ |
|---|---|---|---|---|
| 32 | 3.2 | 27.56% | 2.31% | 2.11% |
| 64 | 6.4 | 11.48% | 0.457% | **0.477%** |
| 128 | 12.8 | 6.03% | 0.110% | **0.111%** |
| 256 | 25.6 | 2.98% | 0.0275% | 0.0276% |
| 512 | 51.2 | 0.890% | 0.00703% | 0.00703% |

Ratios 4.15, 4.00, 3.91 per mesh halving: **second order**. The previously reported
$O(h^{1.2})$ rate was the offset error masking the fit's own Hessian accuracy, so
the explanation in the article — that $O(h)$ curvature is intrinsic to
differentiating a quadratic value fit twice — is not what the data shows.

The two forms coincide on a clean signed distance, as they must where
$|\nabla\psi|=1$; they separate only once $\psi$ drifts.

### 4.3 Dimensional caveat (open)

The boxed correction is the **2D** parallel-curve inverse. In 3D, with
$\kappa=\kappa_1+\kappa_2$ and Gaussian curvature $K=\kappa_1\kappa_2$, the exact
parallel-surface relation is

$$\kappa_d = \frac{\kappa + 2dK}{1 + d\kappa + d^{2}K}$$

which reduces to $\kappa = \kappa_d/(1-\tfrac12 d\kappa_d)$ under local sphericity.
$K$ is also available from the same fit, so the exact inversion is reachable, but
**only the 2D form is implemented and only 2D cases have been run.**

CORRECTED 2026-09-27: the exact inversion is implemented and is the default
(`CURVATURE_INVERSE_GAUSSIAN yes`):
$\kappa^\Gamma = (\kappa - 2Kd)/(1 - d\kappa + Kd^2)$, with $K = 0$ identically in 2D.
On the 3D sphere it converges at $h^{1.95}$, against $h^{1.02}$ without $K$, and with $K$ off
the coupled 3D arms diverge (STATUS.md, the 3D sphere gate). Its second order is measured on
constant curvature only (`cellCentreInverseCurvature.H`, CAVEAT).

CORRECTED 2026-09-29: the sphere orders $h^{1.95}$ and $h^{1.02}$ belong to the PER-FACE
inverse (`quadraticCellCentre` with the foot point, and the `scalarInverse2D` control), not to
the cell-centre inverse. The cell-centre inverse with $K$ is now measured on varying curvature:
$h^{2.10}$ on the signed-distance ellipsoid, $h^{1.00}$ without $K$ (Sec. 4.1).

---

## 5. Surface tension delivery — balanced force

The force is kept as an **integrated oriented scalar face flux**, never a cell
vector:

$$G_{\sigma,f} = \sigma\,\kappa_f\,\mathrm{snGrad}(\alpha)\,|\mathbf S_f|$$

with arithmetic cell→face interpolation of $\kappa$. It enters the pressure
equation on exactly the faces where the pressure gradient acts,

$$\nabla\cdot\bigl(r_{\!A f}\nabla p_{\mathrm d}\bigr)
= \nabla\cdot\bigl(\phi_{HbyA} + r_{\!A f}\,G_{\sigma,f}\bigr),
\qquad
\mathbf U = \frac{\mathbf H}{A} + r_{\!A}\,
\mathrm{reconstruct}\!\left(G_{\sigma,f} - \frac{\phi_{p,f}}{r_{\!A f}}\right)$$

so a spatially **constant** $\kappa$ is a discrete gradient that the pressure
absorbs exactly, leaving zero spurious velocity. Verified: exact constant
curvature on a frozen circle gives $\max|\mathbf U| \sim 3\times10^{-11}$ m/s.

What remains is governed entirely by the **tangential variation** of the delivered
curvature, because

$$\nabla\times\mathbf f_\sigma = \sigma\,\nabla\kappa\times\mathbf n
= \sigma\,\nabla_{\!t}\kappa\times\mathbf n$$

and $\nabla\times\nabla p\equiv 0$, so no pressure field can balance it. The
surviving part is divergence-free and appears as a vortex at the interface.
Discretely: around a closed loop of cells a pressure gradient's face values
telescope to zero, and a tangentially varying capillary force's do not.

---

## 6. Mass–momentum consistency (rhoLENT)

An auxiliary conservative density equation is solved on **every** outer iteration
with the *same* face flux that appears in the momentum convection,

$$\frac{\rho_c^{n+1}-\rho_c^{n}}{\Delta t}
+ \frac{1}{V_c}\sum_f \rho_f^{n+1}F_f^{o} = 0,
\qquad \rho_f = \alpha_f\rho_1 + (1-\alpha_f)\rho_2$$

with $\alpha_f$ from the same reconstructed plane, and after the outer loop
$\rho \leftarrow \alpha\rho_1+(1-\alpha)\rho_2$ so that $\rho^{\text{old}}$ at the
next step is geometrically consistent.

CORRECTED 2026-09-27 (this sentence said "the auxiliary $\rho$ is never clipped"): since
2026-09-02 the auxiliary density IS clipped to $[\rho_2,\rho_1]$ right after its solve
(`MASS_FLUX_BOUND_RHO true`). With matched BDF2 the homogeneous part of the density update
can extrapolate and undershoot. RETRACTED 2026-09-27 as evidence: the only measurement of
that, `config/rhoDdtGate2D` ($\rho$ to $-72.28$ without the bound, $\mathrm{clipL1} =
7.4\times10^{-4}$ with it), ran on the closed-box translating case and is VOID (STATUS.md
section 0). No valid measurement of the bound exists after the inlet/outlet fix 440107f. With
rhoLENT the bound is ACTIVE, not inert: the comment in `cases/default.parameter` assumed
`geometricFaceDensity`, and `MASS_FLUX` became `rhoLENT` the same day (82ca995). The clip
breaks the identity that rhoLENT enforces, so it is measured, never silent (`rhoClipL1`,
`rhoClipFraction` in the droplet CSV).
Measured relative mass residual $\sim10^{-13}$, including right up to every crash —
mass transport is not implicated in any failure observed so far.

CORRECTED 2026-09-27: before 28d13f0 the face density on a processor face came from each
rank's OWN cell, whatever the flux direction, so the two sides of a seam used different
$\rho_f$ and mass was not conserved across the seam where the interface crossed it. The
per-rank residual above did not see it: each rank's auxiliary density balances its own
flux. np 4 against serial on the translating droplet ($N = 100$): $10^{-5}$ to
$5\times10^{-4}$ relative in the velocity metrics by $t = 0.033$ s before the fix,
$10^{-8}$ to $10^{-10}$ through step 5000 after it. Every result on more than one rank
before that commit carries this error; serial results do not (bit-identical by
construction and by test). The late translating instability is not this defect: serial
diverges at $t = 0.0775$ s, np 4 at $0.0868$ s with the fix and $0.0904$ s without it.

CORRECTED 2026-09-27 (this paragraph said the interface is advanced once per step and then
held fixed): since 2026-08-28 the interface is re-advected from $\psi^n$ on EVERY outer
corrector with the current velocity iterate (`PSI_OUTER_CORRECTORS yes`; two outer iterations since 2026-12-27, before three outer
correctors); `cases/default.parameter` records the measurement.

---

## 7. Diagnostics

Pressure jump over the **pure phases**, not either side of $\alpha=\tfrac12$:

$$\Delta p = \langle p\rangle_{\alpha>1-\varepsilon} - \langle p\rangle_{\alpha<\varepsilon},
\qquad \varepsilon = 10^{-2}$$

Partitioning at $\tfrac12$ puts the whole transition into the drop average and
biases the jump low by ~3%; with exact constant curvature and
$\max|\mathbf U|\sim3\times10^{-11}$ m/s the old probe read $70.4456$ Pa ($-3.15\%$)
while the true discrete jump is $72.7394$ Pa ($-0.00\%$). The old metric was also
non-monotone in solver quality, so any previously reported Laplace-jump convergence
over a mesh ladder (e.g. 4.2% → 1.5%) is that artefact, not a solver result.

Also recorded per step: $\max|\mathbf U|$, band $\|\kappa-\kappa_{\text{exact}}\|$,
band $\min/\max|\nabla\psi|$, phase volume, zero-set radial error, mode-2 amplitude,
rhoLENT residual.

---

## 8. Current measured status

**Transport (prescribed velocity, settled).** Geometric shape error converges at
2nd–3rd order to CFL 1, at the *same* rate on hexahedra and cfMesh polyhedra:
2.84 / 2.38 (2D vortex, CFL ½ / 1; CORRECTED 2026-12-31, 2.97 / 2.59 were from before
the fix of the coupled patches of the velocity gradient), 2.95 / 3.28 (3D shear, hex / poly),
1.36 / 1.46 (3D deformation, filament-limited). $20\times$ more accurate than the
best Eulerian line at half the wall clock at $512^2$, $T=8$.

**Curvature (clean circle).** 0.477% at 6.4 cells per radius, second order.

**Stationary droplet, uniform hex, water/air, $R=1$ mm.**

CORRECTED 2026-09-28: this describes 2026-07-31; the current state is in section 8.1 and in docs/knowledge-base/hubs/

| $N$ | cells/$R$ | settled $\max|\mathbf U|$ | trend | $\Delta p$ error | band $\min|\nabla\psi|$ |
|---|---|---|---|---|---|
| 64 | 6.4 | $4.71\times10^{-6}$ m/s | decaying | exact | 0.989 |
| 128 | 12.8 | $2.90\times10^{-4}$ m/s | decaying | exact | 0.9935 |

$N=64$ corresponds to $\mathrm{Ca}=\mu|\mathbf U|/\sigma\approx6.5\times10^{-8}$,
about $380\times$ below the best published translating-drop figure
($\mathrm{Ca}\approx2.4\times10^{-5}$).

---

### 8.1 Settled decisions, with the gate that decided each (kept current)

Every row is executable: the value is what the named `.parameter` layer holds, so a study
that does not override the axis runs it. "gate" is the config whose measurement decided it.

| token | value | layer | gate that decided it | the number |
|---|---|---|---|---|
| `MOMENTUM_DDT_SCHEME` | `backward` | default | BDF2-vs-Euler matched windows | gain moved +11.1/+2.9/-3.0 % (sign-flipping = noise); volume and shape within 1.2 %. BDF2 costs nothing and is formally right |
| `RHO_DDT_SCHEME` | `backward` | default | as above | the basis is the matching argument (both ddt terms at the same order). CORRECTED 2026-09-27: the backward/Euler pairing table that `cases/default.parameter` cites ran on the closed-box translating case and is VOID (STATUS.md section 0) |
| `SL_RECONSTRUCTION` | `uncachedQuadraticWeightedLeastSquares` | per-case | transport ladders | 2nd–3rd order shape error to CFL 1 on hex AND cfMesh poly (Sec. 8). CORRECTED 2026-09-29: the hex CFL axis came from the REVERSED `kinematicTranslation2D` (void). One-way, $N$ = 32–128: `E_GEOM_ALPHA_REL` orders 2.86, 2.30 at CFL 0.25 and 2.90, 2.16 at CFL 0.5; at CFL 1 they are irregular, 0.88 and 3.49 (STATUS 11.19) |
| `SL_CORRECTION` | `direct` | default | — | `deferredCorrection` is a research path; no study selects it |
| `SL_TRACE_VELOCITY` | `projectedFlux` | default | `stationaryDropletFootEval*` (CORRECTED 2026-09-28: the evidence is STATUS 2026-08-31 'ANSWERED: projectedFlux win is the RECONSTRUCT OPERATOR' and cases/default.parameter; the gate named here did not decide it) | the win is the RECONSTRUCT OPERATOR, not solenoidality (STATUS 2026-08-31) |
| `SL_FOOT_INTEGRATOR` | `taylor` | default | — | — |
| `FLUX_PROJECTION` | `helmholtz` on polyhedral meshes, `none` on hex | per-case: `cases/<case>_poly.parameter` of 3Dshear, 3Ddeformation, 3Drotation, 3Dtranslation (default `none`) | `config/gates/fluxProjectionGate3DshearPoly{,Clip}.yaml` (STATUS 11.25), author instruction 2026-10-01 | the prescribed face flux U(x_f) & S_f has max\|div\| = 2.3 to 4.0 1/s on cfMesh polyhedra at every rung (round-off on hex); projected, <= 2.8e-09 1/s. Published polyhedral 3D shear, 105k to 4.8M cells: shape error at T within +-1.1 % (orders 2.97 / 2.93 -> 2.98 / 2.89), volume at T/2 and band gradient unchanged, volume at T -2.4 to -78 % (a residual that changes sign across rungs). No rescue of `SL_CLIP false` on polyhedra. Not measured: 3Ddeformation poly |
| `SL_FIT` | `normalEquations` | default | `benchVortexSLimprovedPerturbed` (2D, hexahedral and 10 % perturbed mesh: `householderQR` gives the same error to the last digit). NONE valid on polyhedra | RETRACTED 2026-12-31: "`householderQR` blows up IDENTICALLY" (`popinet3D_La12000_poly_dump4_qr`). That run did not select QR: no template of `popinetTranslating3D` has ever rendered `SL_FIT`, so both runs used the normal equations, and the mesh of the study is void (tilted wall faces, 2026-09-05). OPEN: QR on polyhedra. The value of the setting does not change |
| `SL_CLIP` | `false` | default | `popinet3D_poly_sigma0_clipGate` (G4) | **the clip is NOT in the best configuration.** With the extremum exemption it fails at step 506 against the unclipped control's 527; without it, it removes the polyhedral failure but costs +30.4 % volume error on the 2D hex translating droplet |
| `SL_CLIP_REGION` | `all` | default | `popinet2D_clipRegionGate` | the band exclusion removes ZERO firings on hex and fires zero cells on the poly stationary rung: no measured benefit anywhere |
| `SL_CLIP_KEEP_EXTREMA` | `false` | default | G4 | see `SL_CLIP`; 59.2 % of the cells the bound must act on are themselves stencil extrema |
| `SL_VALUE_BOUND` | `fromClipSwitch` | default | `popinet2D_coneBoundGate` (B1/B7a) | **no bound is in the best configuration.** The sentinel follows `SL_CLIP`, so it resolves to `none`. Inertness: 8 arms of `popinet2D_clipRegionGate` byte-identical over 1563 steps at np = 4 |
| `SL_CONE_L_MODE` | `unity` | default | advection ladder + `popinet2D_coneBoundLadderN128` | read only by `lipschitzCone`, which is FALSIFIED (8.3). `unity` degrades pure transport even where grad u = 0: 14x at $N$ = 64 on the one-way translation, with no convergence over $N$ = 32–256 (8.3.4, 8.3.7; the 2.3-3.6x quoted here before 2026-09-29 came from a REVERSED translation and is void), and 9-19x in strained flow; `stencil` loses the phase entirely on 3D shear (E_VOL_REL = 1.0000) |
| `SL_CONE_L` | `1` | default | — | the eikonal value. Any other value is a tuned coefficient and the solver warns |
| `SL_CONE_INADMISSIBLE` | `cellOnly` | default | B7a | 0.58 % of cell-steps had an EMPTY cone interval, and the recovery path then decides the answer: volume error −67.8 % with `cellOnly` against −5.3 % with `none` on the same mesh. It is not a detail |
| `PSI_FILTER` | `none` | default | filter-off scoring rule | a filter is a research instrument; production must be stable without it |
| `VOLUME_CORRECTION` | `noVolumeCorrection` | default | — | — |
| `MASS_FLUX` | `rhoLENT` | default | `rhoLENTStationary2D` | neutral to better on the stationary droplet: residual +1.0 / −22 / +0.1 %, volume error −3.3 / +9.6 / +0.2 % and shape error +1.6 / −36 / +0.3 % at $N$ = 32 / 64 / 128 (CORRECTED 2026-12-31: "volume and shape equal to three digits" contradicted the table in the config header). CORRECTED 2026-09-27: the translating rationale in `cases/default.parameter` is closed-box VOID, and dec002f falsified mass–momentum consistency as the dominant term of the late translating instability (nine orders of magnitude in the mass residual moved the velocity excess by less than 2x) |
| `PHASE_INDICATOR` | `detrixheAslam` | default | — | — |
| `SURFACE_TENSION_FORCE` | `reconstructedCurvature` | per-case | balanced-force gates | — |
| `FACE_CURVATURE_SOURCE` | `model` | per-case | — | — |
| `CURVATURE_EXTENSION` | `cellCentreInverse` (global default since c935883); **case-dependent where a measurement says so** | default; study config | stationary: the 2D shared ladders; translating, oscillating: NONE valid | CORRECTED 2026-09-27 (the row cited `translatingLadder2D` for `none` on the translating droplet; that evidence is most likely closed-box VOID). **Stationary 2D:** `cellCentreInverse` lowers the unabsorbed capillary residual 4.60 / 3.81 / 1.55 / 1.49x at $N$ = 32 / 64 / 128 / 256. **Translating 2D: undecided.** The only none-vs-cCI comparison (`bestConfigTranslating2D`) is closed-box VOID; the `translatingLadder2D` completions at $N$ = 128 and 181 have no record of a run after the fix 440107f, and the same tokens diverged after it; `translatingRepaired2D` (`none`, $N$ = 128, post-fix) diverged in all 8 arms at $t$ = 0.063–0.075 s at ratio 838.8; the `methodGate2D` baseline (`cellCentreInverse`) diverged at $t$ = 0.077–0.094 s of 0.1 s. `methodGate2D` runs `cellCentreInverse` with END_TIME 0.05 s, before both onsets. **Oscillating 2D:** `cellCentreInverse` completed $N$ = 128 in `oscillatingLadder2Dshared` where `none` failed at $t$ = 0.0982 s, but `none` had the lower volume error at $N$ = 32 and 64, the study used an algebraic psi, and cCI was not scored on the ellipse gate before 2026-09-29. **Static ellipse and ellipsoid (2026-09-29, the first scoring of the shipped delivery):** second order on the signed-distance ellipse (1.98, 2.00 over $N$ = 128–512) and ellipsoid (2.10 over $N$ = 50–128; 1.00 without $K$), 14–26 % below the per-face inverse; $G h^2$ 0.647 at $N$ = 512, equal to the per-face inverse, so the criterion as the curvature plan applied it is met; the stricter per-rung form fails at $N$ = 256 for every second-order delivery, and for cCI also at $N$ = 128 (0.651) (Sec. 4.1). **Popinet:** `none` is the setting of the reproduction (each config's `axes_override`, density ratio 1), not a measured preference. No `cases/<case>.parameter` sets this token |
| `MASS_FLUX_BOUND_RHO` | `true` | default | NONE valid | CORRECTED 2026-09-27: the row cited `rhoDdtGate2D` ($\rho$ to $-72.28$ without the bound), which ran on the closed-box translating case and is VOID. No valid 2D measurement after the fix 440107f. MEASURED 2026-12-27 in 3D (STATUS 11.49 item 84, run kcRho): the translating droplet without the bound DIVERGED at step 98. The bound is active with rhoLENT; it is measured (`rhoClipL1`, `rhoClipFraction`) and must be gated before it is called settled (Sec. 6) |
| `ADDED_MASS_MOMENTUM` | `true` | default, every two-phase template | supervisor decision 2026-12-27; STATUS 11.49 items 85, 87 | the density bound adds mass with zero velocity, a false force $-r\mathbf{U}$ in every moving interface cell; the fvOption `addedMassMomentum` adds $r\mathbf{U}^n$. Measured in 3D only (oscillating and translating droplet, $N$ = 80); the 2D gate is open |
| `GEOMETRY_FIT`, `VELOCITY_EXTENSION`, `VE_TRACE_*`, `PRESSURE_FACE_COEFFICIENT` | CANDIDATE `FS1` (`config/candidates/FS1.yaml`): `cubicLatticeHessianConvex`, `closestPointTrace` with `interfaceCellQuadric`, `fluxBalance`, `fullVector`, and `meanDensity` | the 3D droplet studies of the pre-print (`config/slAmr/ppv4*.yaml`); NOT the global default | STATUS 11.49 items 78 to 87 | uniform $N$ = 80: decay rate of the oscillating droplet 4.5 (5 %) and 5.5 1/s (10 %) against 26.6 before and 5.0 of Lamb. In 2D with the default reach of the foot-point search 5 to 15 % of the curvatures come from the fallback fit (item 89, S3); with `SL_FOOT_POINT_REACH forceSupport` no cell of the droplet at rest falls back (item 135) |
| `MASS_FLUX_ALPHAF_SOURCE` | `donorPlane` | default | author's instruction 2026-09-01 | "only Gauss upwind worked in rhoLENT" |
| `PSI_OUTER_CORRECTORS` | `yes` | default | 2026-08-28 decision, `cases/default.parameter` | psi re-advected on every outer corrector (Sec. 6) |
| `N_OUTER_CORRECTORS` | `3` in the droplet cases and the 2D bubble, `2` else and with `FS1` | the case files; the studies of `FS1` | supervisor decision 2026-12-27; STATUS 11.49 items 98, 100, 112 | two equal three at both measured steps; the volume error of one does not fall under refinement. Before: 3 |
| `TIME_STEP_RULE` | `smallestLimit` with `FS1`; `none` else | the studies of `FS1` | supervisor decision 2026-12-27; STATUS 11.49 item 115 | the pre-processor `leiaSetTimeStep`: the smaller of the capillary limit and $0.5\,h/u$; overrides `CAPILLARY_DT_COEFF`. The largest expected face velocity of a flow from rest is problem data (`TIME_STEP_REFERENCE_SPEED`) |
| `CAPILLARY_DT_COEFF` | 0.2323 of `capillaryWaveLimit`; `capillaryWaveLimit` with `FS1` and in `risingBubble3D` | the droplet and bubble cases; the studies of `FS1` | supervisor decision 2026-12-27; STATUS 11.49 items 98, 112 | $\Delta t=\sqrt{\rho_m h^3/(\pi\sigma)}$, the limit of Basilisk, computed from the fluids. Measured with the setup `FS1` in 3D on hexahedra: no growth, decay rate +0.82, +0.39, +0.14 1/s at $N$ = 60, 80, 104. With the default models nine of nine runs in 2D and both runs in 3D diverged at this step, so the droplet cases keep the step from before (supervisor, 2026-12-27) |
| `MOMENTUM_DIV_SCHEME` | `upwind` | default | 3D stationary droplet, BDF2, $R/h=12.7$ and 15.8 | inert there: the velocity agrees with `linearUpwind` to four significant figures (`cases/default.parameter`); removes the extrapolation with the discontinuous gradient of U across the interface |
| `VISCOSITY_FACE_MODEL` | `geo_lin` | default, rendered by every two-phase template | supervisor decision 2026-12-15: one face viscosity for every case, the value of every 3D droplet study of the pre-print | the 2D viscosity-contrast ladder at $\mu_1/\mu_2=1000$ ranked `alg_lin` best (record kept in `cases/default.parameter`); every 2D study before 2026-12-15 ran `alg_lin`; inertness of the template change: gate `config/slAmr/qvGateTpl*` |
| `CAPILLARY_FORCE_CENTRING` | `endStep` | default | linear analysis | `midpoint` is spectrally identical for the linear capillary oscillator; it costs a second interface pipeline per step |
| `CURVATURE_INVERSE_GAUSSIAN` | `yes` | default | 3D sphere gate; `faceCurvatureEllipsoid3D` | K-aware inverse $h^{1.95}$, against $h^{1.02}$ without K (CORRECTED 2026-09-29: these sphere orders are the PER-FACE inverse's). The cell-centre inverse on the signed-distance ellipsoid: $h^{2.10}$ with K, $h^{1.00}$ without (Sec. 4.1, 4.3) |
| mesh family | **hexahedral** | — | `sl_fit_amplification.csv` | Λ_max 1.0527 blockMesh / 1.0549 cartesianMesh / 1.0566 snappy+layers / 1.0538 snapped round channel / 1.0265 and 1.0222 at 2:1 refinement transitions, against **1.2608** on pMesh. cfMesh's own HEX mesher on the SAME meshDict and surface is clean, so the defect is polyhedral cells, not cfMesh and not boundary layers |
| `SL_REFINEMENT_BAND_GUARD_LAYERS` | `5` (dynamic AMR, band `interfaceStencil`: 3 + 1 + 5 + travel finest layers around the cells with a sign change of psi across a face; 3 from 2026-12-01 to 2026-12-03) | default | `config/slAmr/amrTranslatingGuard5N104.yaml` (supervisor 2026-12-03); before: `config/slAmr/stencilBandTranslationT063D.yaml`, `config/slAmr/stencilBandDeformationGuardB32.yaml` | translating droplet 3D, N = 104: adapted / uniform shape 1.004 and curvature 1.002 with 5, 1.61 and 1.60 with 3 (21.5 % against 16 % of the cells). Before: translation, finest 1/64: volume error +6.7 / +1.2 / -0.3 % against the uniform mesh with 1 / 3 / 5 guard layers; deformation, finest 1/128: 1.465 / 1.260 / 1.111 times the uniform shape error at T. One resolution each: OPEN, the ladder |

### 8.2 The transport operator amplifies on EVERY mesh (2026-09-09)

Sec. 9 item 3 asked for "amplification factor ≤ 1 for the λ ≈ 2h mode" as the acceptance
criterion. That number is now measured directly, by
`applications/test/leiaTestTransportSpectrum` (frozen velocity, clip off, so the transport
stage is exactly linear) driven by `workflow/scripts/transport_spectrum_probe.sh`.

| mesh | cells | h [m] | Co | ρ(B) | ρ−1 | ln ρ/Δt [1/s] | Λ_max | × over 1563 steps |
|---|---|---|---|---|---|---|---|---|
| blockMesh hex, n = 32 | 65 536 | 7.81e-05 | 0.0164 | 1.00439 | 4.39e-03 | 236.9 | 1.0527 | 9.4e2 |
| blockMesh hex, n = 48 | 221 184 | 5.21e-05 | 0.0164 | 1.00441 | 4.41e-03 | 356.6 | — | 9.7e2 |
| **blockMesh hex, n = 64 (production)** | 524 288 | 3.91e-05 | 0.0164 | **1.00441** | 4.41e-03 | 476.4 | 1.0527 | 9.7e2 |
| **snappyHexMesh round channel (production)** | 263 168 | 3.79e-05 | 0.0169 | **1.00600** | 6.00e-03 | 648.0 | 1.0538 | 1.2e4 |
| pMesh, maxCellSize 9.75e-05 | 95 969 | 7.74e-05 | 0.0166 | 1.01108 | 1.11e-02 | 595.9 | 1.2086 | 3.0e7 |
| pMesh, maxCellSize 6.50e-05 | 312 975 | 5.16e-05 | 0.0164 | 1.01133 | 1.13e-02 | 922.2 | — | 4.4e7 |
| **pMesh, maxCellSize 4.875e-05 (production)** | 674 493 | 3.87e-05 | 0.0165 | **1.01028** | 1.03e-02 | 1107.0 | 1.2608 | 8.7e6 |

Courant matched to 3 %, 2000 power iterations, increment converged to 0 in every arm. The
production arms are cluster job 54510951 (32 ranks, 7 min 58 s, all four COMPLETED); the
`Λ_max` column is `sl_fit_amplification.csv` on the SAME meshes.

**Λ IS NOT A RELIABLE PROXY FOR ρ, and the production arms are what show it.** Two
disagreements, both measured:

* Across resolutions of ONE mesher the two move in OPPOSITE directions. Refining pMesh from
  95 969 to 674 493 cells raises Λ_max from 1.2086 to 1.2608 (+4.3 %) while ρ−1 FALLS from
  1.11e-02 to 1.03e-02 (−7 %).
* Λ UNDER-REPORTS snapping. The snapped, layered round channel has Λ_max 1.0538 against
  plain blockMesh's 1.0527 — a 0.10 % difference, i.e. indistinguishable — yet its ρ−1 is
  **36 % larger** (6.00e-03 against 4.41e-03).

So Λ keeps its use as a one-mesh-pass SCREEN that separates mesh FAMILIES at comparable
resolution (hex ~1.05 against pMesh ~1.26), and it must not be used to rank resolutions of
one mesher, nor to score a snapped mesh against an aligned one. Only ρ decides.

Two controls, both on the pMesh at 95 969 cells:

| control | ρ(B) | against |
|---|---|---|
| trace velocity `projectedFlux` (PRODUCTION) instead of `cellCentred` | 1.0110805 | 1.0110805 — identical to 8 digits |
| `checkerboard` seed instead of `random` | 1.0109002 | 1.0110805 — 0.02 % |

The seed control is the one that matters for the power iteration: a converged dominant
mode must not depend on what excited it, and it does not.

The trace control is identical for a reason worth stating, because it BOUNDS what this
probe can see. The velocity is a frozen UNIFORM stream, and for a uniform field
`fvc::reconstruct(fvc::flux(U))` returns `U` exactly (`max|Utrace|` = `max|U|` = 0.069282032
to eight digits). So `projectedFlux` and `cellCentred` CANNOT differ here, on hexahedra or
polyhedra. The projectedFlux advantage that STATUS records lives in the reconstruct operator
acting on a SOLVED flux carrying a pressure correction, which a frozen prescribed velocity
does not have. The probe therefore measures the transport operator's own spectrum and says
nothing about the trace-velocity choice; it is run with `projectedFlux` because that is
production, not because it changes this number.

Three things follow, and they change how Sec. 9 item 3 must be read.

1. **ρ > 1 on hexahedra too.** Hexahedral meshes are not stable in the ρ ≤ 1 sense; they
   carry a 2.5× smaller exponent. The difference between a run that completes and one that
   fails is the exponent times the horizon: over 1563 steps, exp(1563 × 0.00439) ≈ 9.6e2 on
   hex takes an O(h²) initial error of ~1e-8 to ~1e-5 (invisible), while exp(1563 × 0.011)
   ≈ 3e7 takes it to ~0.3 on pMesh — the observed failure scale.
2. **ρ−1 is INVARIANT under refinement at fixed Courant.** On hexahedra it is 4.39e-03,
   4.41e-03, 4.41e-03 across a 2× range of h and an 8× range of cell count (65 536 to
   524 288) — flat to 0.5 %. But Δt ∝ h, so the growth rate per unit PHYSICAL TIME scales
   as 1/h:
   measured ratios 1.505 and 1.548 against the exact 1.5. Refining does not make each step
   worse; it buys more steps per second. That is the mechanism behind the recorded 3D wide
   ladder destabilising at R/h = 15.8 while R/h 10.0 and 12.7 are stable.
3. **Λ is a ranking proxy, not a verdict.** Λ > 1 does not imply growth: the anchored
   quadratic at x_i − Ch on a uniform 1D grid IS Lax–Wendroff, with Λ = 1 + C − C² > 1 and
   |G|² = 1 − 4C²(1−C²)sin⁴(θ/2) ≤ 1. The ordering of ρ−1 does track Λ−1 (2.5× against
   4.0×), so Λ remains a cheap one-mesh-pass screen — but only ρ decides.

**WHAT THIS MEANS FOR THE MESH CHOICE, and it qualifies Sec. 8.1's hexahedral row.** At
production resolution the ordering is hex 4.41e-03 < snapped channel 6.00e-03 < pMesh
1.03e-02, so a hexahedral family is 2.3× better than pMesh in the exponent and amplifies
9.0e3 times less over a 1563-step horizon (9.7e2 against 8.7e6) — which is the difference
between a run that completes and one that fails. But SNAPPING COSTS 36 %: a body-fitted
hexahedral mesh of a geometry that does not align with it is measurably worse than an
aligned box, and Λ does not see that penalty at all. A microfluidic demonstration should
therefore measure ρ on its OWN mesh before a horizon is chosen; the probe is one mesh pass
plus 2000 cheap iterations.

---

### 8.3 The distance-cone bound is FALSIFIED as a transport bound (2026-09-10)

**RETRACTION, same day.** An earlier version of this section reported the cone bound as
"improves the interface and worsens the amplifier", on the strength of ONE coupled case at
ONE resolution. The advection ladder and the resolution ladder below both falsify it. The
one case where it looked good, Popinet's translating droplet, has a nearly UNIFORM velocity,
and that is the only regime in which its Lipschitz constant L = 1 is defensible. I was wrong
to frame a single near-uniform case as a general gain; the measurements are in 8.3.1 to
8.3.4 and the bound is not a candidate for production.

#### 8.3.1 What it is, and the exact-field gate it passes

`slValueBound lipschitzCone` implements Rank 5 of the external review of 2026-09-09. A
signed distance function is L-Lipschitz, so the exact departure value lies in every
interval `psi_j +- L|x_d - x_j|` and therefore in their intersection over the stencil:

    l_c = max_j ( psi_j - L|x_d - x_j| ),   u_c = min_j ( psi_j + L|x_d - x_j| )

Unlike the quasi-monotone clip it ADMITS a medial-axis extremum, which is what falsified
that clip. Code: `src/leiaLevelSet/semiLagrangian/lipschitzConeValueBound.C`, with the
bound itself in `slReconstruction::stencilConeRange`.

**Exact-field unit gate (`leiaTestSLReconstruction`, section (d)), unit square N = 64.**
The review's verified 1D case reproduces exactly: `psi(x) = |x-0.25|-2` sampled at
`x = -1, 0, 1` gives the cone interval `[-2, -1.5]`, which admits the true value `-2`,
while the sample range `[-1.75, -0.75]` forces an error of `0.25`. On exact plane and
sphere distance fields: **0** empty intervals, the truth inside the interval to 1.1e-16,
and **ZERO** cells where clipping increased the pointwise error. At **96 apex cells** where
the true departure value lies outside the stencil range, the monotone clip errs by 0.0157
-- ONE CELL WIDTH -- and the cone bound errs by **0**. The same numbers hold on the SI
Popinet mesh (monotone 3.93e-05 = one cell width, cone 0).

#### 8.3.2 Coupled 2D hexahedral at N = 64: every interface metric improves

**`popinet2D_coneBoundGate`, 12 arms, 1563 steps, np = 4.**
Relative change of the final-step metric against `valueBound none`:

| bound | L mode | recovery | volume err | shape err | centroid err | l2 |u'| | mean |u'| | grad-psi L2 err |
|---|---|---|---|---|---|---|---|---|
| `stencilBounds` | — | — | **+30.4 %** | +4.9 % | +12.5 % | +3.3 % | +8.9 % | −4.3 % |
| `lipschitzCone` | unity | cellOnly | **−67.8 %** | −44.6 % | −25.4 % | −9.2 % | −40.5 % | −75.1 % |
| `lipschitzCone` | unity | none | −5.3 % | −54.8 % | −43.4 % | −38.9 % | −59.0 % | −81.0 % |
| `lipschitzCone` | stencil | cellOnly | −54.2 % | −53.3 % | −38.0 % | −3.6 % | −44.6 % | −81.4 % |

Two controls validate the matrix. The four `none` arms are byte-identical to each other, so
the cone tokens do not leak into a path that does not read them. And `stencilBounds`
reproduces the recorded cost of the falsified clip to the digit: **+30.4 %** volume and
+4.9 % shape, against the +30 % and +5 % on record.

**EVERY interface metric IMPROVES**, by 25 to 68 %, and the mechanism is visible:
`gradPsiL2ErrorBand` falls 75 to 81 %, `minGradPsiBand` rises 7 % toward 1 and
`maxGradPsiBand` falls 6 to 8 % toward 1. The bound holds the level set much closer to a
signed distance function, which is what a Lipschitz bound is for.

#### 8.3.3 The amplifier gets worse

**`leiaTestTransportSpectrum -mode growth`.** `leiaTestTransportSpectrum -mode growth` measures the
NONLINEAR map, as the review requires ("For the proposed nonlinear schemes, test the
mapping itself rather than reusing a frozen linear-weight argument"): two frozen-velocity
trajectories, one from the exact distance field and one perturbed, and the growth of their
difference. Per-step growth − 1, same mesh, checkerboard perturbation:

| bound | amp 0.1 h | amp 1 h | amp 10 h |
|---|---|---|---|
| `none` | 1.456e-04 | 1.456e-04 | 1.456e-04 |
| `stencilBounds` | 1.247e-04 | 4.56e-05 | **−5.16e-05** |
| `lipschitzCone` unity cellOnly | 3.48e-04 | 2.92e-04 | 2.24e-04 |
| `lipschitzCone` unity none | 5.72e-04 | 1.24e-04 | 1.43e-04 |
| `lipschitzCone` stencil cellOnly | 1.82e-04 | 1.12e-05 | **−1.00e-04** |

The instrument is validated twice. With `none` the growth is 1.0001456 against the power
iteration's rho = 1.0001403 on the same mesh -- agreement to 3.6 % of (rho − 1) -- and it
is IDENTICAL at all three amplitudes, as a linear operator must be.

**The coefficient-free arm is the worst one.** `lipschitzCone` with L = 1 amplifies a
grid-scale perturbation 1.5 to 2.4 times MORE than no bound, at every amplitude. The
falsified monotone clip, by contrast, DAMPS it, and damps harder as the amplitude grows --
which is what a maximum principle does and what the cone bound deliberately gives up in
order to admit an extremum. Only the `stencil` L mode damps, and only at amplitudes at or
above h; at 0.1 h it is still worse than no bound.

**READ THE TWO RESULTS TOGETHER, they are not in conflict.** Decomposed as
`max|U|(T) = u_0(h) exp(G(h))`, the cone bound attacks `u_0` -- the error one step commits,
through a much better distance field and therefore a better curvature -- and slightly
WORSENS `G`, the amplifier. On the 2D hexahedral coupled case `u_0` dominates, so every
interface metric improves. Nothing here shows the bound helps where `G` is what fails,
which is the polyhedral case it was built for.

#### 8.3.4 THE ADVECTION LADDER FALSIFIES IT: kinematics before dynamics

**CORRECTED 2026-09-29: the 2Dtranslation row below is RE-MEASURED.** Until 2026-09-29
`cases/2Dtranslation` was a REVERSED flow: the velocity model's default multiplied U by
cos(pi t/T), so the circle came back to its start at T, and the metrics compared T with the
initial fields (STATUS 11.19). The earlier row (none 3.41e-04, cone unity 3.6x worse, cone
stencil 2.3x worse) is void. The row now carries the one-way case (oscillation off, the exact
end reference psiEnd/alphaEnd, psi zeroGradient on all four patches), on one shared N = 64
mesh (digest fd13ce29ac8e), np 4, laptop, `value_bound_advection_2Dtranslation.csv`.

**THE NUMBERS IN THIS SUBSECTION COME FROM ONE RESOLUTION PER CASE, which the rule
"Touch advection, run a mesh convergence study -- before stating anything" now
forbids. The converged replacements are in 8.3.7, and they do not all agree with the
ratios quoted here: the vortex degradation is far WORSE than one rung showed (8.6x at
N = 32 growing to 190x at N = 256), and on uniform translation the bound is actually
BETTER than no bound at the coarsest rung. The falsification stands; these particular
ratios do not.** (RETRACTED 2026-09-29: "better at the coarsest rung" was read from the
reversed translation; one-way, the cone bound is 2.5x worse at N = 32, 8.3.7.)

Pure advection, `leiaSemiLagrangeLevelSetFoam`, no force in the loop, so this isolates
TRANSPORT. Every arm of a case runs on the IDENTICAL mesh -- the mesh is built once and
copied, because cfMesh is not bit-reproducible and a per-arm rebuild would make a cross-arm
comparison measure the mesher instead of the bound. Mesh digests are recorded and equal
within each case. Relative geometric error `E_GEOM_ALPHA_REL` at the last COMMON step:

| case | flow | cells | `none` | cone unity | cone stencil | `stencilBounds` |
|---|---|---|---|---|---|---|
| 2Dtranslation hex (one-way, 2026-09-29) | uniform, grad u = 0 | 4 096 | **7.21e-03** | 1.02e-01 (14.1x worse) | 6.82e-02 (9.5x worse) | 7.21e-03 (equal) |
| 2Dvortex hex | strained | 4 096 | **6.28e-03** | 1.18e-01 (19x worse) | 4.02e-01 (64x worse) | 6.99e-03 (1.1x worse) |
| 3Dshear hex | strained | 32 768 | 7.87e-02 | 7.16e-01 (9x worse) | **1.0000 (the phase is GONE)** | **7.26e-02 (best)** |
| 3Dshear poly | strained | 49 911 | **DIVERGED, step 198** | 1.74 | 1.54 | 1.85 |

Three findings, in order of weight.

**1. The bound degrades pure transport EVERYWHERE, including where L = 1 is valid.** On
uniform translation, the one flow in which grad u = 0 makes L = 1 exactly defensible, the
cone bound is 9.5 (stencil) to 14.1 (unity) times WORSE than no bound at N = 64, and it does
not converge (8.3.7). That alone disqualifies it as a transport bound: it is not inert in its
own valid regime. (Before 2026-09-29 this read "2.3 to 3.6 times", from the reversed flow.)
The cone arm also depends on the psi boundary value 0.1 away from the interface: at N = 64 it
gives 3.03e-02 with the exact value on the outflow patch and 1.02e-01 with zeroGradient (serial
probe, 2026-09-29). The mechanism is not measured.

**2. In strained flow it is catastrophic, and the review predicted exactly this.** 19x worse
on the vortex, 9x worse on 3D shear, and with the `stencil` L mode the phase is lost
COMPLETELY (`E_VOL_ALPHA_REL` = 1.0000). The mechanism is the review's own bound,

    L(t) <= L(0) exp( int_0^t ||grad u(s)||_inf ds ) ,

which this implementation deliberately does NOT carry. In a strained flow the level set's
true Lipschitz constant grows exponentially, so clamping to L = 1 fights the physics and
destroys the field. Popinet's translating droplet is nearly uniform, which is why it is the
single case where the bound looked good.

**3. It does prevent the polyhedral divergence -- and so does the clip it replaces, more
cheaply.** The unbounded polyhedral arm dies with a floating-point exception at step 198
(the geometric error is already 39.3 at step 186, so it was blowing up, not tripping over a
boundary). Every bound prevents that. But at the common step no bound is ACCURATE there --
all three sit at 1.5 to 1.9 relative geometric error on this coarse polyhedral mesh -- and
`stencilBounds` gives the best volume error of the three (4.4e-03 against the cone's 1.0e-01
and 3.2e-01). **The falsified monotone clip beats the cone bound on every advection gate.**

#### 8.3.7 The CONVERGED advection ladders, 2D (2026-09-10)

**RETRACTED AND CORRECTED 2026-09-26: the orders in this section were first published 3/2
times too high.** `workflow/scripts/advection_convergence_table.py` computed
h_eff = nCells^(-1/3) for every case. A 2D case has N^2 cells, so that gave h_eff = N^(-2/3)
instead of 1/N, and every order was 3/2 of the true value. The tables below now carry the
orders against h = 1/N (the old h_eff column, 9.92e-02 at N = 32, was the wrong spacing). The
conclusions do not change: the unbounded translation still saturates at N = 256, and the cone
bound is still worse on the vortex by a factor that grows under refinement. (RETRACTED
2026-09-29: the translation saturation was measured on the REVERSED flow; the one-way ladder
below converges.) The curated
`advConv2D*_convergence.csv` tables are regenerated on Lichtenberg with the corrected script.

Four rungs per case, N = 32/64/128/256, matched horizon, CFL fixed, h = 1/N from the
CELL COUNT. `E_GEOM_ALPHA_REL`, with the observed order between consecutive rungs:

**Uniform translation, grad u = 0 -- the regime where L = 1 is exactly valid.** RE-MEASURED
2026-09-29 on the ONE-WAY case (oscillation off, the exact end reference, psi zeroGradient on
all four patches; laptop, np 8, v2512, commit d48d4bd7). The table of 2026-09-10 in this place
came from the reversed flow and is void, and with it two statements: "the unbounded scheme
saturates at N = 256" and "the bound is better at the coarsest rung". The one-way ladder shows
neither.

| N | h | `none` | order | `lipschitzCone` | order | ratio |
|---|---|---|---|---|---|---|
| 32 | 3.125e-02 | 5.364e-02 | — | 1.323e-01 | — | 2.5x worse |
| 64 | 1.563e-02 | 7.210e-03 | 2.90 | 1.019e-01 | 0.38 | 14.1x worse |
| 128 | 7.813e-03 | 1.609e-03 | 2.16 | 9.664e-02 | 0.08 | 60.1x worse |
| 256 | 3.906e-03 | 4.442e-04 | 1.86 | 7.535e-02 | 0.36 | **169.6x worse** |

The unbounded scheme converges at second order. The volume error `E_VOL_ALPHA_REL` of `none`
is 2.156e-02 / 4.557e-03 / 5.798e-04 / 2.359e-05 (orders 2.24, 2.97, 4.62); the cone's is
7.74e-02 / 8.89e-02 / 9.15e-02 / 7.32e-02, which does not converge. `stencilBounds` tracks
`none` within 4 % at every rung (`E_GEOM_ALPHA_REL` 5.59e-02 / 7.21e-03 / 1.61e-03 /
4.47e-04). The one-way errors are larger than the reversed ones because nothing cancels at T.

**Reversed vortex, strained.**

| N | `none` | order | `lipschitzCone` | order | ratio |
|---|---|---|---|---|---|
| 32 | 4.266e-02 | — | 3.662e-01 | — | 8.6x |
| 64 | 6.278e-03 | 2.76 | 1.184e-01 | 1.63 | 18.9x |
| 128 | 6.670e-04 | 3.23 | 5.115e-02 | 1.21 | 76.7x |
| 256 | 1.564e-04 | 2.09 | 2.967e-02 | 0.79 | **189.7x** |

**The disadvantage GROWS with refinement, 8.6x to 190x, and the order is roughly
halved** (2.09 against 0.79 at the finest pair). The volume error behaves the same way:
3.95e-05 against 1.302e-02 at N = 256, a factor 330, with order 2.50 against 0.61. This
is a converged falsification, and it is much stronger than the single rung suggested.

`stencilBounds` tracks `none` to within a few percent on both 2D cases at every rung,
which is what a bound that rarely fires on hexahedra should do. `E_BOUND_ALPHA` is
exactly 0 for every arm at every rung, so alpha stays bounded throughout.

Data: `docs/method-comparison/method-comparison-article/data/tables/advConv2D*_convergence.csv`,
from `config/advConv2Dtranslation.yaml` and `config/advConv2Dvortex.yaml`, read with
`workflow/scripts/advection_convergence_table.py`.

**The 3D hex and polyhedral rungs are RUNNING** (27 jobs, 48 ranks each) and are not
reported here. Nothing is stated from them until they land.

#### 8.3.8 The advection REGRESSION passes: the refactor did not change transport

HEAD against the pre-change commit `83db548`, built into a separate prefix, run on an
IDENTICAL mesh and an IDENTICAL `0/` so the only difference is the advection solver
binary. Hex 2D translation, hex 2D vortex, hex 3D shear and polyhedral 3D shear are
bit-identical in EVERY physical column at EVERY step, at tolerance 0. The polyhedral
rung diverges at step 198 in both. `slValueBound` did not change advection.

CORRECTED 2026-09-29: the hex 2D translation rung of this comparison ran the REVERSED flow, so
its part of the evidence is void; the vortex and the two 3D rungs carry the result. The preserved
baseline of the hex 2D translation rung is now `studies/advConv2Dtranslation` of 2026-09-29
(one-way, the table in 8.3.7).

That comparison first reported DIFFERS on all four, from a `cmp` of the whole metrics
CSV: `ELAPSED_CPU_TIME` and `ELAPSED_CLOCK_TIME` are wall-clock and always differ. Use
`workflow/scripts/compare_metrics_csv.py --tol 0 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME`.

#### 8.3.5 THE RESOLUTION LADDER FALSIFIES THE COUPLED GAIN AS AN ASYMPTOTIC RESULT

Coupled 2D hex, matched horizon, matched dt law (`dt = coeff h^1.5 / L^1.5`), one variable.
`popinet2D_coneBoundGate` (N = 64) and `popinet2D_coneBoundLadderN128` (N = 128), 4420 steps
at the fine rung.

| metric | arm | N = 64 | N = 128 | observed order | vs `none` at N = 128 |
|---|---|---|---|---|---|
| volume | `none` | 1.212e-03 | 5.014e-04 | 1.27 | — |
| | cone unity | 1.148e-03 | 8.310e-05 | 3.79 | −83.4 % |
| | cone stencil | 5.553e-04 | 2.116e-04 | 1.39 | −57.8 % |
| shape | `none` | 2.038e-06 | 5.231e-07 | **1.96** | — |
| | cone unity | 9.203e-07 | 3.733e-07 | **1.30** | −28.6 % |
| | cone stencil | 9.523e-07 | 1.867e-07 | 2.35 | −64.3 % |
| centroid | `none` | 2.095e-06 | 2.349e-07 | **3.16** | — |
| | cone unity | 1.186e-06 | 5.155e-07 | **1.20** | **+119.4 %** |
| | cone stencil | 1.299e-06 | 2.458e-07 | 2.40 | +4.6 % |
| l2 \|u'\| | `none` | 2.042e-04 | 1.727e-04 | 0.24 | — |
| | cone unity | 1.247e-04 | 1.225e-04 | **0.03** | −29.1 % |
| grad-psi L2 | `none` | 3.753e-02 | 1.747e-02 | 1.10 | — |
| | cone unity | 7.119e-03 | 7.066e-03 | **0.01** | −59.6 % |
| | cone stencil | 6.994e-03 | 3.636e-03 | 0.94 | −79.2 % |

**The `unity` arm's order collapses to ZERO on the two metrics its gain was built on.** The
eikonal error is 7.119e-03 at N = 64 and 7.066e-03 at N = 128 -- a 0.8 % change across a 2x
refinement. That is not a converging error, it is a FLOOR: the bound pins the eikonal error
at about 7e-03 whatever the resolution. The unbounded run converges at order 1.10 from
3.75e-02, so it reaches that floor at about N = 256 and is BETTER beyond it. The same holds
for the spurious current (order 0.03 against 0.24).

**And one metric already reverses.** The centroid error with `unity` is 119 % WORSE than no
bound at N = 128, with the order cut from 3.16 to 1.20. Under refinement the coupled gain
does not merely shrink; it changes sign.

Both pre-registered falsifiers of `config/popinet2D_coneBoundLadderN128.yaml` therefore fire:
the advantage shrinks toward zero under refinement, AND the bound lowers the observed order.
The third rung at N = 256 would only locate a crossover that two rungs already establish
from a 0.8 % change across a 2x refinement, so it was not run.

#### 8.3.6 What survives

The `slValueBound` family survives, and it is the point of the exercise: `none`,
`stencilBounds` and `lipschitzCone` are now one study axis, gated byte-inert, and the family
is where the review's Rank 1 (monotone transporting base plus filtered correction) goes next.
The `-mode growth` instrument survives, self-validated against the power iteration, and any
nonlinear candidate needs it.

The distance-cone bound itself does NOT survive as a transport bound. It is exact at a
distance cusp -- gate B3 is unambiguous, and that result stands -- but exactness at the apex
does not buy transport accuracy, and outside a near-uniform velocity field its premise is
false. `SL_VALUE_BOUND` stays at the sentinel that resolves to `none`.

The one route that is not closed is the review's own flow-map L, `L(t) <= L(0) exp(int
||grad u||_inf dt)`, which is what the strained-flow failures point at. It needs a
`||grad u||_inf` collective per step and a constant carried across restarts, and on this
evidence it would be repairing a bound that is already 2 to 4 times worse than nothing in
the regime where it is exactly valid. That is a poor bet, and it should not be taken before
Rank 1 is tried.


## 9. Open

CORRECTED 2026-09-28: this describes 2026-07-31; the current state is in section 8.1 and in docs/knowledge-base/hubs/

1. **Anti-convergence.** $N=64\to128$ makes the settled current $62\times$ worse.
   The offset correction flipped the $N=128$ trend from growing to decaying and
   improved both resolutions, but did **not** restore convergence under refinement.
2. **$|\nabla\psi|$ drift.** Reinitialisation-free transport does not maintain the
   distance property; band $|\nabla\psi|$ spreads to $0.84$–$1.37$ under transport.
   Through the offset term, a *tangentially varying* $|\nabla\psi|$ produces a
   tangentially varying effective offset and hence tangentially varying $\kappa$ —
   the quantity that drives flow. Across a 10-run matrix, band $\min|\nabla\psi|$
   ordered every outcome and its collapse *preceded* the current growth by ~8 ms.
   Candidate that is **not** redistancing: transport the distance and rescale by the
   normal strain, $d^{n+1} = d^{n}(\mathbf x_d)\,(1+\varepsilon_{nn}\Delta t)$ with
   $\varepsilon_{nn} = \mathbf n\cdot\mathbf D\cdot\mathbf n$, which never rewrites
   the band from geometry and so cannot rebuild distance to advection noise.
3. **Grid-scale corrugation of the transported zero set.** MEASURED as of 2026-09-09,
   Sec. 8.2: the amplification factor this item asks for is ρ(B) = 1.0044 on hexahedra and
   1.0111 on pMesh, so it is ABOVE ONE ON EVERY MESH TESTED and the acceptance criterion
   is not met anywhere. Original text: in an essentially exact
   rigid translation the $\psi=0$ contour develops RMS deviation $0.475h$
   (max $0.985h$) by $t=0.05$, growing exponentially at a rate fixed per unit
   *time* ($\approx0.28$ per cell of displacement), only weakly dependent on CFL
   over $0.007$–$0.5$. This is an amplification property of the reconstruct-and-evaluate
   operator; the acceptance criterion for any fix is amplification factor $\le1$ for
   the $\lambda\approx2h$ mode, not "make the mode small".
4. **No non-oscillatory guarantee, and it cannot be bought with a clip.** MEASURED
   2026-09-09 (G4): `clipToStencilBounds` removes the polyhedral failure but costs +30.4 %
   volume error on the 2D hex translating droplet, because a quasi-monotone bound cannot
   represent the level set's own extrema (the distance-cone apex, the far box corner);
   exempting those extrema restores the interface metrics to +1.03 % but returns the
   failure at step 506. And there is an IMPOSSIBILITY result: applying a nonnegative,
   partition-of-unity, quadratic-exact rule to p(x) = |x − x_d|² forces
   0 = Σ_j a_j |x_j − x_d|² with every term positive. So quadratic exactness and Λ = 1 are
   mutually exclusive at an off-node point, and negative weights are unavoidable.
   `clipToStencilBounds` is off; the quadratic
   value fit has no maximum principle, and hard limiters collapse the convergence
   order (Barth–Jespersen $3.0\to0.1$, Venkatakrishnan $3.0\to0.9$). This is also
   the precondition that makes Eikonal redistancing unsafe here: a redistancer
   rebuilds distance to whatever zero set it is handed, including advection noise.
5. **Moving cases not yet rerun** with the offset correction. Translating and
   oscillating droplets currently fail; those results predate the correction.
6. **3D offset correction** not implemented (§4.3).
7. **Skew meshes.** With exact constant curvature on 10%-perturbed meshes a
   refinement-growing residual remains ($\approx3.5\times10^{-5}$ at $N=64$,
   $7.7\times10^{-5}$ at $N=128$) that is insensitive to the force form, geometry,
   corrector count, $r_{\!Af}$, momentum predictor, solver and tolerance. The one
   operator common to every case and never removed is the `fvc::reconstruct` in the
   velocity correction.

---

## 10. Reproducing the best configuration

`fvSolution`, `levelSet` sub-dictionary:

CORRECTED 2026-09-27: the dictionary below is the state of 2026-07-31. Four entries are no
longer the best configuration: the droplet templates do not set `offsetCorrection` (the
parallel-surface inverse is `curvatureExtension cellCentreInverse`, Sec. 4.1); the
curvature extension is `cellCentreInverse` for the stationary droplet and undecided for the
translating one (Sec. 8.1); the rhoLENT face density comes from the donor plane
(`MASS_FLUX_ALPHAF_SOURCE donorPlane`), not from central interpolation, with
`boundRho true`; and psi is re-advected on every outer corrector (Sec. 6). The executable
form is `cases/default.parameter` plus the gate's `twoPhaseCoupling` block
(`config/gates/methodGate2D.yaml`).

```
semiLagrangian
{
    reconstruction      uncachedQuadraticWeightedLeastSquares;
    correction          direct;
    offsetCorrection    psiOverGradPsi;   // parallel-curve correction, Sec. 4.2
    trajectoryVelocity  input;
}
surfaceTensionForce { type reconstructedCurvature; faceInterpolation arithmetic;
                      faceCurvatureSource model; forceWeight alpha; }
curvatureExtension  { type none; }        // no foot-point projection
massFlux            { type rhoLENT; faceInterpolation central; }
redistancer         { type noRedistancing; }
```

Capillary step $\Delta t \lesssim \tfrac14\Delta t_\sigma$ with
$\Delta t_\sigma = \sqrt{(\rho_1+\rho_2)h^{3}/(2\pi\sigma)}$, `adjustTimeStep no`.
