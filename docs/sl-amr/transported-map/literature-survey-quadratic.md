# Method A (quadratic level set, least-squares fit, no reinitialisation) against the literature

State of the searches: 1 January 2027. BibTeX: `literature-survey-quadratic.bib` (same keys).

**Subject.** Only the method of the pre-print `leia-integration/docs/sl-amr/sl-amr-article/ms.tex` (2770 lines, last change e3b1e9d8).
Transported maps, restarts, composition and the choice per cell are not part of the novelty question. The first survey
(`literature-survey.md`) covers them.

| Mark | Meaning |
|---|---|
| [F] | full text read |
| [P] | full text at hand, only the passages needed here read |
| [A] | abstract only |
| [M] | bibliographic record only; a statement on content comes from another work, which is named |

"Not found" always means: not found in the searches of section 6. "Derived" marks our own reasoning, which has no measurement and no source behind it.

## 1. Answer on one page

### Closest works

1. **Terekhov et al. 2015 [P]** and **Nikitin et al. 2015 [P], 2018 [P]**: semi-Lagrangian level set on dynamic octrees with surface tension and an
   oscillating droplet. They reinitialise and correct the volume.
2. **Min & Gibou 2007 [P]**, **Mirzadeh et al. 2016 [P]**, **Theillard et al. 2019 [P]**, **Egan et al. 2021 [M]**: semi-Lagrangian level sets with quadratic
   interpolation on quadtrees and octrees, in parallel, and (Theillard) two-phase flow with surface tension. They reinitialise.
3. **Wang & Wang 2005 [A]**: a quadtree semi-Lagrangian level set coupled to a finite-volume two-phase solver with surface tension.
4. **Coquerelle & Glockner 2016 [F]**: a level set with curvature of fourth order and a translating column whose parasitic currents converge with order 4 to 5.
5. **Ge et al. 2018 [P]** and **Abu-Al-Saud et al. 2017 [P]**: level sets whose parasitic currents reach machine precision at rest.
6. **Valle et al. 2020 [P]**: the curvature interpolation in the force must match the transport operator of the interface, derived from the exchange of energy.
7. **Bermejo & Prieto 2013 [A]**, **Carlini & Ferretti 2016 [P]**, **Liu & Wang 2026 [M]**: semi-Lagrangian schemes on unstructured
   meshes or with meshfree functions; the first and the third include two-phase flow.

### What weakens the claims most

1. **The sphere tests do not test the estimation of a curvature.** The initial function of every sphere is a quadratic, and the fit reproduces a quadratic. The curvature is
   therefore exact at every resolution, at rest and in translation. With exact curvature, a balanced force gives machine-level currents; this has been known since
   Francois et al. 2006 (stated by Coquerelle & Glockner [F]; same result in Lin et al. 2019 [P] and Nangia et al. 2019 [P]). The factor of 10^3 against Basilisk and
   interFlow compares a case with exact curvature to codes that must estimate it from volume fractions. The manuscript does not say so.
2. **The idea of the common fit is not new.** Valle et al. derive from the energy balance that the transport operator determines the curvature
   interpolation. Only our operator (a least-squares fit at foot points, for a non-conservative semi-Lagrangian transport) was not found.
3. **The gap statement in l.221 to 223 holds only for the works that the manuscript cites.** Semi-Lagrangian level sets on unstructured meshes, with flow, exist since
   2005 (González Gutiérrez & Bermejo 2005 [A]).
4. **The known weakness is missing from the abstract and the conclusions.** In the non-retracing deformation flow the liquid volume grows by 94, 64 and 37 % (l.2170), and plicRDF is better by a
   factor of 3 to 60. The conclusions name thin sheets only as future work.
5. **The translating error grows under refinement** (3.8, 5.8, 8.5e-7 m/s), while the one of Coquerelle & Glockner converges.
6. **"Unstructured"** stands in the title and the abstract; the unit-cube operator, the wall treatment and all runs need cubes (l.262 to 265).

### Check by the main session (1 January 2027)

- Confirmed in the saved texts: Coquerelle & Glockner (curvature extended by closest points; Section 2 requires a fourth-order transport for a second-order
  curvature, for every representation of the interface; translating column with orders 4 to 5), and Valle et al. (eq. 45: the convective scheme determines
  the curvature interpolation). Confirmed in `ms.tex`: the lines quoted in points 1, 3, 4, 5 and 6.
- Point 1 is right for the comparison, the abstract and the conclusions. The manuscript does state the exactness and its reason in the section on the static
  sphere (l.1980 to 1982), but not beside the factor of 10^3.
- Limit of point 1: with two different operators for velocity and curvature the same sphere does develop growing currents (Section 8 of `ms.tex`), so the
  run at rest does test the stability of the coupling. It does not test the accuracy of a curvature estimate.
- The oscillating droplet is a moving interface that is not a sphere. It gives a decay rate and a period, but no curvature error.
- Not confirmed: Gonzalez Gutierrez & Bermejo 2005, Wang & Wang 2005, Bermejo & Prieto 2013 (abstracts only), Liu & Wang 2026 (record only).

### Not new

Semi-Lagrangian level sets; quadratic interpolation in them; a least-squares quadratic for curvature; least-squares or radial-basis reconstruction in semi-Lagrangian
transport; level sets that are not a distance and are not reinitialised; exact rigid translation of a field that the interpolant contains; octree or AMR with MPI and load
balancing for semi-Lagrangian two-phase flow; balanced force; consistent mass flux; machine-level currents for a level set without reinitialisation; matched operators for transport
and curvature on energy grounds.

### Appears to be new

| Item | Confidence | Reason |
|---|---|---|
| A non-distance quadratic initial function, chosen so that transport and curvature are exact for quadrics, in a two-phase solver | medium | not found; but it follows directly from polynomial reproduction, and a reviewer may call it a choice of the test |
| One weighted least-squares quadratic per cell for semi-Lagrangian transport **and** curvature, cell-centred finite volumes, no reinitialisation, two-phase flow, AMR | medium to high | each part exists, the combination was not found |
| Fixed 9 x 26 operator on cubes with a Fourier bound along an axis | medium | no Fourier proof for a least-squares quadratic update was found; Ferretti & Mehrenberger 2026 [P] treat P2 interpolation in 1D |
| Transported values on boundary faces, edges and corners with a tensor quadratic | medium | not found in two searches, which is a thin basis |
| Quadratic-exact rows at a level jump and quadratic-exact transfer for cell-centred values | low to medium | compact quadratic-type stencils on octrees exist (Min & Gibou; Terekhov et al.) |
| The operator T of the common fit | medium | the principle is from others, see above |
| Eigenvalue analysis of the coupled discrete operators for a droplet at rest | medium | Magnini et al. 2016 [A] and Harvie et al. 2006 [M] analyse parasitic currents in another way |
| First semi-Lagrangian level set in OpenFOAM with dynamic AMR | low | an OpenFOAM thesis couples a conservative semi-Lagrangian (CIP-CSL) scheme with a level set (seen as a search excerpt only); do not claim |

**Recommended claim.** One compact least-squares quadratic serves transport and curvature of a smooth level set that is never reinitialised, in a cell-centred
two-phase solver on adaptive cubic meshes. It is exact for quadric interfaces in rigid motion. It suits interfaces that stay resolved; it is not suited to thin sheets.

### Comparisons that reviewers will ask for

1. The same droplets with phi given as a signed distance, or as a quadratic with a perturbation, so that the curvature is not exact by construction.
2. An ellipsoid that relaxes to rest: does the velocity still fall to the pressure tolerance?
3. Translation of a shape that is not a quadric, with the order of the **curvature** error during motion. At present E_kappa is measured for static shapes and for spheres only.
4. Our solver with prescribed exact curvature next to our fitted curvature, and the other codes with prescribed curvature.
5. The translating column of Coquerelle & Glockner (their Table 7) or of Abadie et al. 2015 [M].
6. Basilisk with its level-set-based surface tension options, and equal domain, walls and time step in all codes. interFlow now runs at 0.23 of the common step.
7. A semi-Lagrangian level set with reinitialisation (Min & Gibou type), as the direct ablation.
8. Deformation flow at T/2 with lost and false liquid given separately.
9. A mesh that is not cubic, or the word "unstructured" removed from the claims.
10. The effect of the common fit on short capillary waves (it does not resolve waves below about four cells), and the cost per step.

### Sentences that must change

| Line | Problem | Section |
|---|---|---|
| 128 to 129, 2724 to 2725 | factor 10^3 without the statement that the curvature is exact by construction | 5, no. 7 |
| 221 to 223 | gap statement | 5, no. 14 |
| 1568 to 1569 | "this common fit is new" | 5, no. 20 |
| 166 to 169 | only "Eulerian" transport needs an order above two | 5, no. 11 |
| 186 to 187 | curvature "from the closest points" | 5, no. 12 |
| 121 to 122, 232 to 234, 2717 | replacement of the signed distance stated without limits | 5, nos. 2, 15, 22 |
| 126, 138 | exact translation: say "of a quadratic level-set function" and name the prescribed inflow values | 5, no. 5 |
| 2714 to 2739 | the gain of liquid in the deformation flow is not mentioned | 5, no. 24 |

## 2. The method as the manuscript defines it, and what the literature has

Numbers of sections and equations are those of `ms.tex`.

| Ingredient | Where | Prior work | Status |
|---|---|---|---|
| Level set that is any smooth function; quadratic for the sphere (eq. 41) and the ellipsoid (eq. 42); no reinitialisation | Sec. 2, 9.1 | Without reinitialisation: Kohno & Nave 2013 [P], Mercier et al. 2020 [F], Akkerman 2017 [P], Marchandise et al. 2006 [M, by secondary statements], Touré & Soulaïmani 2016 [M, by title]. Counter-view: Luddens et al. 2015 [A] "confirm the necessity of the reinitialization procedure" | not new in general; the quadratic chosen for exact curvature was not found |
| No limiter, but a safety cap of ten times the stencil range | Sec. 3, Table 1 | limiters are common (Bermejo & Prieto; Terekhov et al.) | its activity is not reported |
| Departure point by a second-order Taylor trace (eq. 10), velocity gradient by least squares over face neighbours (eq. 11) | Sec. 4 | standard; Strain 1999 [P], Min & Gibou 2007 [P] | not new |
| Quadratic least-squares fit, 26 point neighbours, 9 unknowns, weights 1/d^2, anchored at the cell value (eq. 12); one 9 x 26 matrix on cubes (eq. 13) | Sec. 4.1 | see 3.2 | the fit is not new; its use here is |
| Fourier symbol and bound along an axis, Courant number at most 1 (eqs. 14, 15) | Sec. 4.2 | see 3.2 | no equal result found |
| Boundary faces, edges and corners carry transported values; tensor quadratic with 27 nodes (eqs. 16 to 18) | Sec. 5 | not found | valid for wall-normal Courant number up to 1/2 at inflow; cubes only |
| Volume fraction from a plane fit and tetrahedra (eq. 19) | Sec. 6.1 | Detrixhe & Aslam (cited in the manuscript) | not new |
| Curvature of the fit at the foot point (eq. 20), Hessians of eight cells interpolated (eq. 21) | Sec. 6.2 | see 3.4 | variant |
| Band of ten layers, measured guard of five (eq. 22); rows at a level jump (eq. 23); transfer by the fit (eqs. 24, 25); load balancing | Sec. 7 | Min & Gibou; Mirzadeh et al.; Terekhov et al.; Zeng et al. 2022 [P] | principle not new |
| Balanced CSF force on collocated cells (eq. 26); mass flux from an auxiliary density (eq. 27) | Sec. 8 | see 3.6 | not new |
| Velocity extension (eqs. 28 to 31), read at the new time level (eq. 32) | Sec. 8.1 | Adalsteinsson & Sethian 1999 [M] for the extension | no equal statement on the volume rate found in one search |
| Common fit T for velocity and curvature (eqs. 33 to 37) | Sec. 8.2 | Valle et al. 2020 [P]; Jamet et al. 2002 [M]; Bao et al. 2017 [A] | principle not new, operator not found |
| Time step (eq. 38) | Sec. 8 | Denner & van Wachem 2015 [A] | not new |

**Where the code, STATUS.md or METHOD.md differ from the manuscript**

- *Unstructured meshes.* The title and l.121 to 122 say "unstructured finite volume method". METHOD.md lists no valid setting of this line for polyhedra (largest amplification about 1.05, one polyhedral run diverged at
  step 198 without a bound). The manuscript limits the scope only in l.262 to 265 and in the outlook.
- *False liquid.* STATUS 11.58 reports for the reversed deformation flow at T/2 and N = 64 a gain of 0.755 V0, 3733 cells with false liquid and 742 with lost liquid. The manuscript gives the gain for the
  non-retracing flow in l.2170 only, and not in the abstract or the conclusions.
- *One configuration.* The translating droplet needs the exact level set at the inflow (l.2497). STATUS notes this as the separate token `PSI_BOUNDARY rigidMotionProfile`.
- *Filtering.* The common fit does not resolve waves shorter than about four cells. The project rule forbids smoothing in the production method. The manuscript should say why T is not a filter, or call it one.

## 3. What was found for each question

### 3.1 Level sets that are not a distance, and exactness

- Mercier et al. 2020 [F] state that advection sharpens the linear, quadratic and cubic content of a transported function while the identity map is represented exactly. This contains our exactness argument: an interpolant
  that contains the function transports it exactly in rigid motion.
- Bellotti & Theillard 2019 [F] show machine-level errors for a translating interface, by a transported map.
- Abu-Al-Saud et al. 2017 [P] report pressure and surface tension "balanced up to machine precision for static **parabolic** interfaces", and a velocity error that decreases under refinement for an interface in uniform flow. It is the closest
  precedent for an interface whose shape the discretisation contains.
- Ge et al. 2018 [P], Sec. 6.5.1 and Fig. 10 (2D, 32^2, density ratio 1): "if we turn off the reinitialization, such spurious velocity will eventually go to machine zero".
- Abadie et al. 2015 [M] are cited by Abu-Al-Saud et al. for the statement that the balance is reached only without reinitialisation.
- No work was found that chooses a quadratic non-distance function on purpose so that transport and curvature of a sphere are exact in a two-phase solver.

### 3.2 Least squares and polynomial reconstruction in semi-Lagrangian transport

- Meteorology: Skamarock & Menchaca 2010 [A] use second-order reconstruction on icosahedral cells with the compact stencil of the first-order one. Lentine et al. 2011 [M] and Restelli et al. 2006 [M] give conservative variants.
- Plasma physics: Besse & Sonnendrücker 2003 [M] on triangles; Elarif et al. 2026 [P] prefer Hermite data on triangles and name least squares as the alternative with larger stencils and difficult stability.
- Scattered points: Shankar & Wright 2018 [M]; Hangelbroek et al. 2025 [P] prove stability with local polynomial reproduction; Carlini & Ferretti 2016 [P] use local radial basis functions for a level set.
- Finite volumes: Sun et al. 2025 [P] (fourth order and higher, 2D); Ziggaf et al. 2021 [P] interpolate by least squares at the foot of the characteristic; Barrett et al. 2021 [A] use cut cells.
- Meshless: Phurbas (Maron et al. 2011 [P]) fits moving least squares.
- Stability: Ferretti & Mehrenberger 2026 [P] prove stability of the P2 scheme in 1D on a uniform mesh and describe the theory for finite-element interpolation as incomplete. A Fourier bound for a weighted least-squares quadratic was not found.

### 3.3 Semi-Lagrangian or cell-centred level sets on unstructured meshes, and OpenFOAM

- With flow: González Gutiérrez & Bermejo 2005 [A] (finite elements, free surface, reinitialisation); Bermejo & Prieto 2013 [A] (rising bubble, particles, reinitialisation); Liu & Wang 2026 [M] (meshfree Galerkin, two-phase).
- Transport only: Aulisa et al. 2026 [P] (adaptive, reinitialisation), Böckmann & Vartdal 2014 [M].
- Eulerian, cell-centred, polyhedral: Hahn et al. 2019 [P] (second order, one ring of neighbours, parallel), Pringuey & Cant 2012 [A], Balcázar et al. 2014 [M], Janodet et al. 2022 [M].
- OpenFOAM: Ferro et al. 2025 [P] (level set with reinitialisation), Taran 2026 [P] (the level set is rebuilt from the volume fraction), Liu et al. 2023 [M] (front tracking, cited in the manuscript), Tolle et al. 2020 [M].

The manuscript cites none of Hahn, Pringuey, Balcázar, Ferro or González Gutiérrez. For a paper on a level set in an unstructured finite-volume code this is a visible gap.

### 3.4 Curvature

- Coquerelle & Glockner 2016 [F]: their Proposition 1 says that an error of order m in the interface gives an error of order m - 2 in the curvature, whatever the representation. They ask for transport errors below order h^4 to get a
  curvature of second order.
- *Consequence for method A (derived).* One fit has an error of h^3; a time step proportional to h leaves a global error of h^2. By Proposition 1 the curvature of a non-quadric interface may then not converge in motion. The proposition assumes an error at
  the grid frequency, so a smooth error may behave better. The manuscript reports no curvature error for a moving interface that is not a sphere. This is the measurement to make.
- Least-squares curvature on arbitrary meshes: Denner & van Wachem 2014 [M]; Desjardins et al. 2008 [M]. Parabolic fits: Renardy & Renardy 2002 [M], Gorges et al. 2025 [P], Remmerswaal & Veldman 2022 [P]. Hence "a quadratic fit gives the curvature" is not new;
  "the same fit also transports" was not found.
- Remmerswaal & Veldman [P]: for a translating 2D droplet with density ratio 10^-3, the kinetic energy of their volume-of-fluid method is nearly the same as at rest and its curvature converges. This is a better volume-of-fluid competitor for our translating droplet than height functions.

### 3.5 Adaptive, parallel, two-phase

| Work | Mesh | Transport | Reinitialisation or correction | Two-phase with surface tension |
|---|---|---|---|---|
| wangwang2005 [A] | quadtree | semi-Lagrangian | not stated in the abstract | yes |
| mingibou2007 [P] | quadtree, octree | semi-Lagrangian, quadratic | yes | no |
| terekhov2015 [P], nikitin2015 [P], nikitin2018 [P] | dynamic octree | semi-Lagrangian, higher-order nodal stencil | both | free surface, oscillating droplet |
| guittet2015 [M], egan2021 [M] | octree | semi-Lagrangian | not checked | single-phase flow solvers |
| mirzadeh2016 [P] | octree, MPI | semi-Lagrangian | yes | no |
| theillard2019sharp [P] | quadtree, octree | semi-Lagrangian | every step | yes |
| binswanger2026 [P] | octree, collocated | semi-Lagrangian map | rarely | yes |
| gomez2019 [A] | staggered octree | not checked | not checked | interfacial flow at high density ratio |
| zeng2022 [P], zeng2023 [P] | block AMR, collocated | Eulerian | yes | yes, density ratio up to 10^6 (2023) |
| shakoor2020 [P] | anisotropic triangles and tetrahedra | finite elements | every step | yes |
| **method A** | 2:1 octree of cubes, cell-centred, MPI | semi-Lagrangian, least squares | none | yes |

### 3.6 Force balance, mass flux, energy

- Exact curvature with a balanced force gives machine-level velocity: Francois et al. 2006 as quoted by Coquerelle & Glockner [F] ("applying a constant curvature ... leads to numerical equilibrium instantly"); Lin et al. 2019 [P], Table 4, on unstructured meshes at extreme density
  ratios; Nangia et al. 2019 [P], Tables 1 and 2, ratios 10^3 to 10^6, about 1e-13. In Nangia et al. the computed curvature with reinitialisation does not reach machine precision.
- Abu-Al-Saud et al. 2018 [A]: momentum-conserving surface tension with a level set that recovers the Laplace balance.
- Mass and momentum with level sets: Raessi & Pitsch 2012 [M], Ghods & Herrmann 2013 [M], Zuzio et al. 2020 [M], Nangia et al. 2019 [P], Zeng et al. 2023 [P], Owkes & Desjardins 2017 [M]; polyhedral: Patel & Natarajan 2017 [M],
  Xie et al. 2020 [M]. The manuscript cites only Liu et al. 2023.
- Energy. Valle et al. 2020 [P] derive the curvature interpolation in the force from the transport operator, through the exchange of surface and kinetic energy. Their sentence: "the convective scheme of the marker function determines the curvature shift operator". With the standard mid-point interpolation
  the energy of a droplet grows, with theirs it does not; recompression of the marker breaks the balance. Setting: conservative level set, staggered Cartesian mesh. In immersed-boundary methods the same pairing of velocity interpolation and force spreading is classical (Bao et al. 2017 [A]).

### 3.7 Thin sheets and false liquid

- No work was found that names the growth of the third derivative of a non-distance level set under strain as the cause of false liquid, and none that cures it while keeping a compact quadratic fit.
- The nearest statements are those of Mercier et al. (3.1) and Coquerelle & Glockner (3.4). Larios-Cárdenas & Gibou 2022 [A] correct semi-Lagrangian errors with a neural network.
- He et al. 2026 [P], Table 8: a plain quadratic semi-Lagrangian level set keeps 1.01 % of the volume at T/2 on 50^3. So the literature mostly reports **loss**, with reinitialisation; our method reports **gain**. The cause of this difference in sign was not found in the literature.

## 4. Reported errors

Error definitions are kept apart. *Net volume*: |V - V0|/V0, where loss and gain cancel. *Shape*: volume of wrong phase over V0 (our E_g). These columns must not be compared with each other.

**3D deformation flow, T = 3, after reversal unless stated**

| Work, source | Resolution | Definition | Error |
|---|---|---|---|
| **method A**, tab:kinematic-ladders | N = 32 / 64 / 128 / 256 | net volume | 8.42 / 3.43 / 1.90 / 0.964 % |
| **method A**, same | same | shape at T | 37.9 / 15.3 / 5.81 / 1.75 % |
| **method A**, same | same | shape at T/2 | 350 / 132 / 35.2 / 9.35 % |
| bellotti2019, Table 11, level set | 128 / 256 / 512 / 1024 | net volume | 24.6 / 10.3 / 1.93 / 0.399 % |
| bellotti2019, Table 11, map | same | net volume | 11.1 / 1.12 / 0.106 / 0.0286 % |
| mingibou2007, Sec. 7.5 (report version) | 256 / 512 | net volume | 3.49 / 0.91 % |
| lin2019, Table 2, no volume constraint | 150 | net volume | 0.227 % |
| lin2019, Table 2, with constraint | 150 | net volume | about 1e-16 (enforced) |
| nave2010, Table 1, gradient-augmented | 50 / 100 / 150 / 200, T = 2.5 | net volume | 6.4 / 2.9 / 2.0 / 1.3 % |
| losasso2006, Sec. 2.3 | 100 | net volume | about 80 % lost |
| he2026pfmls, Table 8, quadratic | 50, **at T/2** | volume left | 1.01 % |
| terekhov2015, text on the level-set test | 1/64 to 1/512 | pictures only, volume corrected every step | with linear interpolation the volume disappears on the coarsest grid |

At equal spacing method A has the smaller net volume error than the octree level sets, if the level of Bellotti & Theillard is read as 2^level cells per edge. Lin et al. without a constraint has a smaller one, yet their figure shows a final shape "nowhere near spherical". So net volume
says little, and the shape error is the right measure.

**Non-retracing deformation flow** (shape error at T, N = 32 / 64 / 128 / 256): method A 2.55 / 1.95 / 1.38 / 0.99 with order 0.5; plicRDF 0.74 / 0.38 / 0.14 / 0.016 (l.2167 to 2170). Net volume of method A +94 / +64 / +37 % for the first three.

**Shear flow.** Method A in 3D: shape at T 3.72e-2 / 5.47e-3 / 7.88e-4 / 1.21e-4, net volume 1.10e-2 to 1.91e-5 (N = 32 to 256). The tests found in the literature are mostly the 2D vortex, which is a different flow: Min & Gibou 2007, Table 3, net area 4.48 / 0.874 / 0.331 / 0.0954 % (64^2 to 512^2).

**Droplet at rest and in translation**

| Work | Case | Measure | Values |
|---|---|---|---|
| **method A** | 3D, water in air, R/h = 13.3, curvature exact by construction | L2 velocity (m/s) | 5.5e-12 at rest (uniform); 3.8 / 5.8 / 8.5e-7 in translation (adapted, R/h 10 to 17.3), growing |
| coquerelle2016, Table 7 | 2D column in translation, equal densities and viscosities, La = 1200, R/h = 6.4 to 102.4 | mean rms velocity, in the scale of the source | 7.83e-5 / 2.02e-6 / 6.94e-8 / 3.65e-9 / 1.17e-10 |
| ge2018, Table 2, Fig. 10 | 2D, at rest, 32^2, density ratio 1 | capillary number | 3e-6 with reinitialisation about every 100 steps, falling to machine zero without |
| theillard2019sharp, Table 4 | 2D, at rest, levels 4 to 10 | largest velocity | 4.4e-7 to 6.7e-8 |
| gorges2025, Sec. 4.2 | 3D, in translation, La = 12000, d/h = 26 | largest capillary number | about 2.4e-5; they quote 1e-6 to 1e-5 for the level sets and 1e-4 to 1e-3 for the volume-of-fluid methods of Abadie et al. 2015 (2D, d/h = 32) |

The values differ in dimension, density ratio and scaling. The table shows trends only. The last row matters for the comparison with Basilisk and interFlow: level sets beat volume-of-fluid methods by about two orders in translation **already in 2015**.

**Oscillating droplet.** nikitin2015, Table 3 (no physical viscosity): period 2.80 / 2.475 / 2.378 / 2.275 against 2.221 for h = 1/32 to 1/256; the numerical viscosity falls from 0.0157 to 0.0070. Method A: excess of the decay rate 3.0 to 1.6 1/s, first order. Different set-ups, both dissipative.

**Rising bubble.** Method A: rise velocity -1.33 %, largest volume error 0.10 % at N = 64. theillard2019sharp, Table 5: 2.8 to 30.6 % of the mass lost on levels 10 and 11, for other bubble regimes.

## 5. Claims of the manuscript, one by one

"Internal" means that the statement rests on our own tables; I compared it with the text and tables of `ms.tex`, not with raw data.

| No. | Line | Sentence (shortened where marked ...) | Verdict | Reason and source | Proposed wording or action |
|---|---|---|---|---|---|
| 1 | 121 | "an accurate curvature commonly requires a reinitialization that restores [phi] as a signed distance" | supported as common practice, needs a citation in the introduction | Luddens et al. 2015 [A] support it; Ge et al. 2018 [P] show that reinitialisation disturbs the balance at rest | keep; cite both in the introduction |
| 2 | 121-122 | "We propose a semi-Lagrangian level-set method for the unstructured finite volume method that needs no reinitialization." | too strong | cubes only (l.262-265); no reinitialisation is not new; thin sheets fail | "... a semi-Lagrangian level-set method for cell-centred finite volumes on adaptive cubic meshes that uses no reinitialization" |
| 3 | 122-123 | "One quadratic polynomial per cell, fitted by least squares to the 26 point neighbors, transports phi and also gives the curvature." | supported | combination not found elsewhere | keep |
| 4 | 126 | "The curvature of a static sphere is exact" | supported, but trivial without the reason | polynomial reproduction | add "because its level-set function is a quadratic polynomial" |
| 5 | 126, 138 | "... and so is the level-set function of a sphere in translation, also through an outflow boundary"; "exact at every resolution" | too strong | holds for a quadratic phi in a prescribed uniform velocity. In the coupled case the inflow needs the exact phi (l.2497), otherwise the error is 160 times larger | "the translation of a quadratic level-set function is exact, also through an outflow boundary" |
| 6 | 126-127, 139 | parasitic currents "do not grow for 0.2 s, and their size follows the tolerance of the pressure solver" | supported (internal), context missing | machine-level currents without reinitialisation: Ge et al. 2018 [P]; with exact curvature: Francois et al. 2006, Lin et al. 2019, Nangia et al. 2019 | add the citations. The new part is the absence of growth with a **computed** curvature, not the level |
| 7 | 128-129, 2724-2725, 2679 | "both errors are smaller than those of Basilisk and interFlow by a factor of about 10^3 or more" | too strong | curvature exact by construction; domain, walls and the time step of interFlow differ; the smallest factor is 0.9e3 after the domain correction | add to the abstract and the conclusions: "for this sphere, whose curvature the quadratic fit reproduces exactly, whereas the other codes estimate it from volume fractions". Better: remove the factor from the abstract |
| 8 | 129-130, 2726 | adapted mesh: decay rate within 0.1 % with 24 to 40 % of the cells | supported (internal) | | keep; state that the decay rate itself is 30 to 42 % above the reference at N_f = 80 (7.4 and 6.8 against 5.2 1/s) |
| 9 | 130, 2726 | bubble "within 1.4 % and keeps its volume within 0.1 %" | supported (internal), context missing | Basilisk -0.26 %, interFlow +0.12 % in the same table | add to the abstract or drop the comparison there |
| 10 | 125, 140, 2727 | "All coupled cases use one configuration." | too strong | the translating droplet alone prescribes the exact phi at the inflow | "... one configuration; the translating droplet also prescribes the level set at the inflow" |
| 11 | 166-169 | "An Eulerian transport scheme of an order higher than two is needed for a curvature that converges while the interface moves [coquerelle2016]" | too strong | their Proposition 1 holds for every representation and every transport, so also for ours | "A transport of an order higher than two is needed in general ... The transport of this work is exact for quadric interfaces in rigid motion; for other shapes the order of the curvature in motion is ..." and measure it |
| 12 | 186-187 | "have computed the curvature with fourth-order accuracy from the closest points of the interface" | wrong in detail | they compute it by finite differences of phi and **extend** it with closest points | "have computed the curvature with fourth-order accuracy and extended it from the interface with a closest-point method" |
| 13 | 195-203 | descriptions of Strain, Min & Gibou, Nave, Böckmann & Vartdal | supported for Min & Gibou and Nave [P]; not checked for Strain's tree paper and Böckmann & Vartdal [M] | | add González Gutiérrez & Bermejo, Bermejo & Prieto, Terekhov et al., Mirzadeh et al., Theillard et al. |
| 14 | 221-223 | "However, the semi-Lagrangian level-set methods above use the index structure of a regular or a tree-based grid, or they store the gradient ..." | needs a citation; misleading | true for the works listed, not for the field (section 3.3) | "Semi-Lagrangian level sets on unstructured meshes exist in finite-element methods [gonzalez2005, bermejo2013], with reinitialisation. We did not find one in a cell-centred finite-volume two-phase solver without reinitialisation." |
| 15 | 232-234, 137 | "a quadratic level-set function can replace the signed distance" | too strong | phi stays quadratic in rigid motion only (l.2162-2165). In the deformation flow the method gains liquid | "... as long as the interface stays resolved by several cells" |
| 16 | 240-245 | unit-cube operator; proof along a mesh axis | supported | not found elsewhere; the limits are stated | keep; cite Ferretti & Mehrenberger 2026 for the state of the theory |
| 17 | 246-249 | wall treatment | supported, novelty not claimed | | keep |
| 18 | 250-253 | refinement band, level jump, transfer | supported | | cite Terekhov et al. and Mirzadeh et al. |
| 19 | 254-256 | new-time-level velocity "removes a first-order error of the volume ... by more than a factor of ten" | supported (internal) | no equal statement found in one search | keep |
| 20 | 1568-1569 | "To our knowledge, this common fit is new." | too strong | Valle et al. 2020 | "Valle et al. derived for a conservative level set that the transport operator determines the curvature interpolation. We apply the same principle to a semi-Lagrangian transport, with one least-squares fit at the foot points; to our knowledge this fit is new." |
| 21 | 257-259 | linear analysis "explains why the parasitic currents ... grow" | supported with the limits that the text gives | related: Magnini et al. 2016 [A], Harvie et al. 2006 [M] | cite both. The argument of Sec. 8.2 is called a motivation there; say the same here |
| 22 | 2717 | "A quadratic level-set function replaces the signed distance, so that there is no reinitialization equation to solve and no parameter of it to choose." | too strong | as no. 15; the method has its own parameters (fit radius 3h, guard of five layers, cap of ten ranges) | limit to resolved interfaces; name these parameters as fixed in cells |
| 23 | 207-209 | "To our knowledge, Renardy & Renardy were the first to define its force-balanced formulation" | not verified | only the record of renardy2002 was read. Remmerswaal & Veldman [P] confirm a balanced formulation in it, not that it was the first | keep "to our knowledge" only after the original is read |
| 24 | 2714-2739 | conclusions on thin sheets: future work only | incomplete | l.2170: volume +94, +64 and +37 %; plicRDF better by 3 to 60 times | add one sentence with these numbers, and one to the abstract: "In flows that form sheets thinner than a few cells the method generates liquid" |
| 25 | 2732-2733 | the translating error "increases with refinement" | supported, honest | Coquerelle & Glockner converge at order 4 to 5 in their case | move to the results discussion and cite them |

Checks of other citations. `min2007` (here mingibou2007; non-graded, second order, with reinitialisation): correct [P]. `nave2010` (gradient transported, one-cell stencil): correct [P]. `strain1999` (semi-Lagrangian level set): correct [P].
`adalsteinsson1999`, `strain1999tree`, `bockmann2014`, `renardy2002`, `francois2006`: not checked against the originals. The remaining references of the manuscript were not part of this check.

## 6. Search log

Web searches, by subject (1 January 2027 and the day before):

1. Semi-Lagrangian level set: unstructured finite volume with least squares; OpenFOAM; polyhedral and particle finite elements; AMR with MPI 2023 to 2026; spurious currents in translation; inflow and outflow boundaries; element-free Galerkin; meshfree; the octree line of Terekhov, Nikitin, Olshanskii and Vassilevski; Bermejo & Prieto.
2. Without reinitialisation: balanced force; smooth or arbitrary level-set function; "need not be signed distance"; discontinuous Galerkin; finite-element quadratic level set with Lagrange-Galerkin.
3. Surface tension: energy-consistent operators (three searches); adjoint spreading and interpolation; energy-stable level sets; front-tracking curvature; linear stability of the discrete curvature; 3D droplet at rest at high density ratio; 3D parasitic currents with Basilisk; origin of the force balance; Coquerelle; Abadie; Abu-Al-Saud.
4. Thin sheets: third derivative and filaments; mass gain under strain; velocity extension and volume error.
5. Curvature from weighted least-squares quadrics; 3D rising-bubble benchmark.
6. Semi-Lagrangian least squares in meteorology, shallow water and plasma physics; Fourier stability of quadratic interpolation in several dimensions.
7. Level-set values at walls and contact lines without a boundary condition.
8. Polyhedral finite-volume level sets (Hahn et al.).

Registries: about 100 Crossref queries; arXiv full texts. Forward citations, filtered by title: Strain 1999 (156 works), Coquerelle & Glockner (64), Valle et al. (28), González Gutiérrez & Bermejo (23), Böckmann & Vartdal (20), Mirzadeh et al. (84), Abadie et al.
(first 100) from OpenAlex; Min & Gibou (250) and Herrmann 2008 (366) from Semantic Scholar. Backward citations were followed in the texts marked [F] and [P].

**Not done:** forward citations of Enright 2005, Desjardins 2008 and Adalsteinsson & Sethian 1999 (the service refused further queries). No query contained a project name or an unpublished number.

## 7. What stays unread

These copies are legal and open, but the servers refuse automated access. A person with a browser can read them. The first four matter most.

| Work | Why | Address |
|---|---|---|
| Abadie et al. 2015 | compares transport and curvature methods for parasitic currents, at rest and in translation | https://hal.science/hal-01347169v1/file/Abadie_15875.pdf |
| Bermejo & Prieto 2013 | semi-Lagrangian level set on unstructured meshes, rising bubble | https://oa.upm.es/29481/1/INVE_MEM_2013_160658.pdf |
| Touré & Soulaïmani 2016 | level set without reinitialisation | https://www.sciencedirect.com/science/article/pii/S0898122116300827/pdf |
| Marchandise et al. 2006, 2007 | level set without reinitialisation, bubbles | https://hal.science/hal-01004934v1/file/EMJF.pdf, https://hal.science/hal-01004949v1/document |
| Egan et al. 2021 | parallel octree flow solver | https://hal.science/hal-03897582 |
| Popinet 2018 | review of surface tension | https://hal.science/hal-01528255 |

No open copy was found for: Böckmann & Vartdal 2014, Desjardins et al. 2008, Strain 1999 (tree methods), Enright et al. 2005 (the report version could not be downloaded), Renardy & Renardy 2002, Jamet et al. 2002, Liu & Wang 2026, Raessi & Pitsch 2012, Herrmann 2008, González Gutiérrez & Bermejo 2005
(abstract only), Wang & Wang 2005 (abstract only). Liu & Wang 2026 is the newest direct competitor by title and must be read before submission.

Carlini & Ferretti 2016, unread before, has now been read in part: it treats surface reconstruction from points on a structured, local set of basis functions. It names unstructured grids as a possibility, so it is weaker prior art than its abstract suggests.

## 8. Errors and omissions of the first survey

- It counted Carlini & Ferretti 2016 as work on unstructured meshes. Their computations use a structured local basis (section 7).
- It omitted González Gutiérrez & Bermejo 2005, Wang & Wang 2005, the octree line of Terekhov et al., Valle et al. 2020, Coquerelle & Glockner's translating column, and Liu & Wang 2026.
- It rated method A as a combination "medium to high" and named polyhedral cells in it. The manuscript covers cubes only; the rating holds without polyhedra.
- Its statement that the novelty lies in the combination is unchanged, but it did not see that the sphere tests have an exact curvature by construction.
