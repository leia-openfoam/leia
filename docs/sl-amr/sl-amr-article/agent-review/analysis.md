# Analysis of the three agent reviews of pre-print version 2 (2026-12-14)

Manuscript: `ms.tex` at commit f7eed8b0. Reviews: `reviewer-1.md` (numerical analysis),
`reviewer-2.md` (interfaces, curvature, AMR), `reviewer-3.md` (verification, OpenFOAM,
reproducibility). The three agents had no context beyond the manuscript. All three recommend
MAJOR REVISION. This file sorts their comments, checks them against the data, and proposes the
revision. The supervisor decides the scope (section 5).

## 1. What all three reviewers say

| # | Point | R1 | R2 | R3 | Check against the data |
|---|---|---|---|---|---|
| A | The coupled droplets do not run the described method (per-cell fit, Gauss velocity gradient, standard wall data, no level-edge data). | M2 | M1 | M2 | TRUE for the tables of version 2. PARTLY CLOSED on 2026-12-14: the `dropDec*` runs (N = 80) with the unit-cube fit, Eq. 11 and the wall tensor give the same gated errors to five digits (STATUS 11.47 U18). N = 60 and 104 are missing. |
| B | The curvature claim is shown only for quadrics, where the fit is exact by construction. The curvature of a transported ψ is never measured. | M1 | M2 | M1 | TRUE. |
| C | The paper does not say which ψ and which curvature the droplets use. | M1, M2 | M3 | M1 | TRUE. Checked: signed distance, parallel-surface correction (ii) (`cellCentreInverse`), no velocity extension. |
| D | The adapted mesh hardly changes in the coupled runs (band of 10 layers covers the droplet, 0 redistributions). | M2 | M6 | M2 | TRUE. The stationary droplet does not change its mesh after the initial adaptation. |
| E | The guard g = 5 is a calibrated constant, and its evidence (translating droplet) is not in the paper. The abstract says the width "follows from the stencils". | M5 | M7 | M10 | TRUE. The abstract and contribution (v) overstate. |
| F | Coarsening lowers the order under strain (deformation, order 1.06 against 1.73 at T) and creates false zeros. | M8 | M8 | M7 | TRUE, and the paper states the ratio but not the order. |
| G | Stability: two flow directions, θ sampling not given, model differs from the implementation at walls, spectral radius of a non-normal matrix, growth per step instead of per unit time as Co → 0. | M3, M4 | M9 | M8 | TRUE. The capillary time step gives Co far below 0.0164 in the droplets. |
| H | Oscillating droplet: the period moves away from Lamb under refinement. Three periods only, 10 % amplitude, no fit description. | M9 | M5 | M3 | TRUE. Our "not an error of the method" sentence is not supported. |
| I | Stationary droplet: 0.025 s = 2.5 % of the viscous time; spurious currents do not converge; no time history. | M2.4 | M4 | M3 | TRUE. |
| J | No comparison with published numbers or other codes; missing literature. | M10 | M11 | M12b | TRUE. |
| K | "Unstructured" is not demonstrated; title should say meshes of cubes / octree. | m1 | M12 | M12a | TRUE. |
| L | Safety cap, fit fallback, curvature fallback and Newton failures are not counted. | M3.6, M7.4 | M9d | M6g | TRUE (partly logged: the curvature log line counts the inverted and skipped cells). |
| M | Error measures: E_g is against the discrete reference, not the exact geometry; corner cells may miss volume at first order; count-mean E_φ on adapted meshes; one L_inf order; orders from non-monotone data; "nan" in Table 10. | M6 | m2-m6 | M7 | TRUE. The L_inf order (1.9 from e_φ^max) breaks our own rule. |
| N | Performance: one measurement per timing, no method, no adapted-against-uniform wall clock, no parallel implementation description. | M8.5 | M7.3 | M4, M5 | TRUE. |
| O | Reproducibility: no release tag or DOI, blastAMR on a personal branch (not even pushed), many commits. | m26 | m25 | M11 | TRUE. The blastAMR branch is local only. |

## 2. Where a reviewer is wrong or goes too far

1. R2 M7 reads g = 5 as proof that the level-edge data of Section 7.2 leave an error. The g = 5
   measurement used the per-cell fit WITHOUT those data (`uncachedQuadraticWeightedLeastSquares`).
   With the described fit, a smaller g may be enough. This is a test, not a defect of Section 7.2.
2. R2 M9a extrapolates the wall growth of Table 1 to the droplets (e^6 to e^25). The droplet
   walls are no-slip, so the departure points of the wall cells stay at the cell centres. The
   text must say this; the estimate does not apply to these runs.
3. R3 M11 reads the suffix "-d" of a commit as a modified working tree. It is the name of the
   build tree (`leia-amr-d`). The text must say what the suffix means.
4. R1 M3.4 calls the scheme "Lax-Wendroff type with least-squares derivatives". For a uniform
   velocity that is correct, and the paper should say it. It is not a weakness; it is the
   frame for an analytic symbol.
5. Requests that change the scope of the paper (rising bubble, Basilisk and interFoam
   comparisons, polyhedral meshes, strong scaling, long non-reversed runs, a viscous-time
   stationary droplet) are valid for a complete two-phase paper. They are not needed if the
   claims are narrowed (section 5).

## 3. A new finding from the reviews: the curvature of the translating droplet

R1 M1 estimates that the parallel-surface correction (ii) has a first-order error when ψ is not
a signed distance. The droplets use (ii) with a signed distance and NO velocity extension, so the
fluid velocity transports ψ and ψ stops being a distance where the flow strains it.

MEASURED 2026-12-14 (FE host, `dropDec*UniInt`, N = 80, droplet CSV):

| t (s) | curvature error (1/m) | band L2 of (abs(grad ψ) - 1) | min / max abs(grad ψ) |
|---|---|---|---|
| translating 0 | 1.79 | 1.2e-3 | 0.998 / 1.000 |
| translating 0.008 | 3.86 | 6.3e-3 | 0.965 / 1.037 |
| translating 0.012 | 6.18 | 8.2e-3 | 0.961 / 1.040 |
| translating 0.016 | 20.1 | 8.8e-3 | 0.956 / 1.033 |
| translating 0.020 | 35.2 | 1.4e-2 | 0.944 / 1.045 |
| stationary 0.020 | 1.26 | 1.2e-3 | 0.998 / 1.000 |

HYPOTHESIS: the growth of the curvature error of the translating droplet (STATUS 11.47 U16) is
the error of (ii) on a ψ that the transport has moved away from a distance. The inflow-datum
hypothesis is falsified (P3, same day). The table supports the new hypothesis but does not
prove it: the curvature error jumps between 0.012 and 0.016 s while the gradient deviation
changes little. Cheapest discriminator: the same N = 80 run with the foot-point curvature (i),
and one with a velocity extension (ψ then stays a distance); prediction: the growth falls below
3 times its t = 0 value in at least one of the two.

## 4. Proposed revision, in three tiers

### Tier 1: text only (about one day, no runs)

1. Title and abstract: "on meshes of cubes" / octree refinement. State in the abstract that the
   droplets use the signed distance with (ii), and qualify the oscillating-translation sentence
   (wall treatment only).
2. Contribution (v) and Section 7.1: the guard is a calibrated constant (g = 5), measured on the
   translating droplet with the per-cell fit; the stencils give 3 + 1 + 1 + t. Give the
   measurement as a table row.
3. A table of the configuration of every test (fit, level-edge data, velocity gradient, wall
   data, ψ, curvature model, Courant number).
4. One algorithm of a complete coupled time step on an adapted mesh; a table of all solver
   settings; the mass flux of Liu et al. by its equations; the transfer of the old levels.
5. A subsection on the parallel implementation (point-neighbour stencil across processor
   patches, ownership of boundary edge and corner unknowns, ghost and restricted data, rebuild
   after a mesh change and a redistribution).
6. Measures: rename E_g as the transport error, remove the L_inf order, no order from non-monotone
   data or errors above one, fix "nan", state the formula of the least-squares order, say why the
   droplet walls cannot grow (no-slip), state the Courant numbers of the droplets.
7. Oscillating droplet: delete "not an error of the method"; report the period and the damping as
   measured, with the extraction method, and say that the reference does not include amplitude
   and wall effects.
8. Coarsening: give the order (1.06 against 1.73 at T) in the text.
9. Literature, each entry verified by its DOI: LeVeque 1996, Liovic et al. 2006, Enright et al.
   2002 (already in refs.bib), du Chene-Min-Gibou 2008, Lervåg-Müller-Munkejord 2013, Herrmann
   2008, Losasso-Gibou-Fedkiw 2004, Mirzadeh et al. 2016, Falcone-Ferretti 1998,
   Ollivier-Gooch-Van Altena 2002, Gustafsson-Kreiss-Sundström 1972, Goldman 2005, Abadie et al.
   2015, Prosperetti 1980, Tsamopoulos-Brown 1983; cite Marić et al. 2020 (in refs.bib, not cited).
10. Notation: separate ℓ, t, g, k, C, S, L (R3 M12d).
11. Reproducibility: a release tag of leia and a Zenodo DOI (supervisor action), push the blastAMR
    branch `fix/update-once-per-time-index` (supervisor approval), the container image digest.

### Tier 2: cheap runs and analysis (two to three days, FE host and local sympy)

| Run or analysis | Answers | Cost |
|---|---|---|
| a. Droplet ladder N = 60 and 104 with the described method (unit-cube fit, Eq. 11, wall tensor) | A | 4 runs, about 6 h at 16 ranks |
| b. Static curvature: (ii) on the quadratic ellipsoid, (i) on the signed distance, and a non-quadric (perturbed sphere or torus), 4 meshes | B, R1 M1 estimate | minutes |
| c. Curvature of the transported ψ (shear flow and deformation flow at T/2, exact curvature from Eq. 32), (i) and (ii) | B | field output, about 1 h |
| d. Translating droplet N = 80 with (i), and with a velocity extension (section 3) | the U16 growth | 2 runs, about 1.5 h |
| e. Counters in the logs: safety cap, fit fallback, Newton failures (inert, gated by bit identity) | L | code change, half a day |
| f. Symbol: dense scan of directions and the Brillouin zone; the closed Lax-Wendroff form; wall growth per unit time as Co → 0; max over n of the norm of G^n | G | local, one day |
| g. Uniform N_f = 256 deformation with the exact reference at T/2 | M (Table 10) | one run, 48 ranks |
| h. E_g against exact volume fractions (static sphere, ellipsoid), the corner cells, the plane-fit bias (R2 m2) | M | minutes |
| i. Time-step refinement at a fixed mesh with a non-quadratic ψ down to small Co | R1 M3.5, R3 M9 | 4 runs, short |
| j. Wall clock of adapted against uniform (from the existing logs), three repetitions of the balance runs, timer and binding stated | N | about 4 h |
| k. g = 1, 3, 5 with the described fit on the translating droplet and the deformation flow | E | 6 runs |

### Tier 3: a change of scope (weeks; version 3 or future work)

Translating droplet in a periodic box or with a fixed inlet (after d), the stationary droplet over
viscous times and at La = 12000 as in Popinet 2009, the oscillating droplet with a smaller
amplitude and the viscous reference of Prosperetti, a rising bubble, comparisons with Basilisk
and interFoam, polyhedral meshes, strong scaling, long non-reversed transport.

## 5. Decisions for the supervisor

1. Scope of the revision: Tier 1 + Tier 2 with narrowed claims (my recommendation), or Tier 3 now.
2. The curvature in the coupled solver: keep (ii) with the signed distance and say so, or move to
   (i) if Tier 2 b, c and d show that (ii) is first order on a transported ψ.
3. Release: tag and Zenodo DOI; push of the blastAMR branch.
4. Whether to run Tier 2 d first (it may also close STATUS 11.47 U16).
