# Semi-Lagrangian level sets and transported maps: literature survey

State of the searches: 1 January 2027. BibTeX: `literature-survey.bib` (same keys as in this text).

**Method A** is the base method of the pre-print: semi-Lagrangian transport of a quadratic level set on an unstructured
finite-volume mesh, with one compact least-squares quadratic fit. **Method B** is the research candidate: the same
transport for psi and for the backward map xi, composition of at most four stored maps, a fold of the whole history into
one quadratic per cell, and a choice per cell by an accumulated error estimate (STATUS.md 11.59, `map_transport.cpp`).

**How much of each work was read.** Each citation carries a mark.

| Mark | Meaning |
|---|---|
| [F] | full text read |
| [P] | full text at hand, only the sections or passages needed here read |
| [A] | abstract only |
| [M] | only the bibliographic record was opened; any statement on content comes from another work, which is named |

Bibliographic data come from the Crossref and arXiv registries, not from memory. Statements marked "derived" are our own
reasoning and have no source in the literature and no measurement behind them.

## 1. Answer on one page

### Closest works

1. **Bellotti & Theillard 2019 [F]**, continued by Theillard 2021 [P], Binswanger et al. 2026 [P] and Blomquist et al.
   2025 [P]. They transport the backward map with a semi-Lagrangian quadratic interpolation on adaptive quadtrees and
   octrees, restart it on a distortion criterion near the interface, and couple it to a two-phase Navier-Stokes solver
   with surface tension. This is the closest line to A and B together.
2. **Mercier, Yin & Nave 2020 [F]**. Short maps on a coarse grid are composed into one global map, stored as a cubic
   polynomial per cell on an adaptive fine grid. A restart follows when tracked particles show that the accumulated map
   error exceeds a tolerance. This is the structure of our "compose, then fold".
3. **Kohno & Nave 2013 [P]**. Level set from a transported mapping function, which is reset to the identity ("remapping")
   when its higher derivatives are no longer small; the earlier functions are then evaluated through the chain of maps.
   It is earlier than both works above.
4. **Li et al. 2023, GARM-LS [P]**. Map and map gradient in a narrow band, restart on a distortion criterion, free-surface
   flow with strong surface tension, aimed at thin sheets and small droplets.
5. **Narita & Ando 2022 [A]**. Many local maps in tiles, so that a restart stays inside one tile; aimed at thin sheets.
6. **Sun et al. 2024 [P]** and **Wang et al. 2026 [A]**. Two-phase flow on flow maps, graphics literature. The first has
   surface tension.
7. **He et al. 2026 [P]**. Level set on particles with a long and a short map; the widest recent comparison of level-set
   and map methods on the standard tests.

**Check by the main session (1 January 2027).** Confirmed in the saved texts: the reset and the chain of maps in Kohno & Nave
(Section 3.2), the fold and the tracked-particle criterion in Mercier et al. (Section 3), and Table 8 of He et al. One addition to
that table: the map lifts the quadratic scheme from 1.01 to 87.31 % of the volume, but it does not help the cubic one (90.78 % without,
89.18 % with the map). One objection to Idea 1 of section 4.1 (derived, not measured): w is built from grad psi of the fit, so at
a thin sheet the displacement along the normal carries the same third-derivative error that the map is meant to avoid.

### What is not new

- Obtaining the level set from a transported backward map, psi = psi0(xi) (Kohno & Nave; Bellotti & Theillard; Mercier et al.;
  before them the reference map in solid mechanics, Cottet et al. 2008 [M], Kamrin et al. 2012 [M]).
- The observation that the map is easier to interpolate than the level set. Mercier et al. state that the identity is
  represented exactly while a level set starts with linear, quadratic and cubic content of order one. Bellotti &
  Theillard argue from the kinks of a reinitialised level set.
- Restart on a distortion measure, evaluated near the interface.
- Composition of several short maps, and a fold of old maps into one piecewise polynomial map.
- A bounded number of stored maps: two levels in Qu et al. 2019 [P]; a bounded number of stored time levels in Sato et al. 2018 [P].
- Restart in parts of the domain only (Narita & Ando).
- An error that accumulates along the path as a restart criterion (Mercier et al.), and bounds that accumulate along path
  lines through concatenated flow maps (Hummel et al. 2016 [P]).
- Carrying a level set and a map at the same time. Bellotti & Theillard attribute this to Pons et al. 2003 [M], where the
  purpose was point correspondence and not accuracy.
- One polynomial per cell built only from sample points inside that cell: Desjardins & Pitsch 2008 [P] for a level set,
  and semi-Lagrangian discontinuous Galerkin methods in general.
- Semi-Lagrangian level sets on unstructured meshes (Bermejo & Prieto 2013 [A], Carlini & Ferretti 2016 [A], Aulisa et al. 2026 [P]).
- Map transport with adaptive refinement and surface tension (Bellotti & Theillard).
- Exact translation of an interface by a transported map (Bellotti & Theillard, Tables 1 and 2, errors near 1e-16).

### What appears to be new

"New" means: not found in the searches of section 5. It is not proof of absence.

| Item | Confidence | Reason for the confidence |
|---|---|---|
| Choice per cell between a transported level set and a transported map, by comparing two error estimates accumulated along the path | high | five dedicated searches (3, 8, 9, 30, 35) and the titles of works citing eleven central papers; the nearest works choose globally, by tile, or by distance from the interface |
| Fold of the map history into one quadratic per cell from points inside that cell, without neighbour data | medium | the two ingredients exist separately (Mercier; Desjardins & Pitsch). The step between them is small, and a reviewer may call it a variant |
| Explanation of false liquid at thin sheets by the third derivative of psi = q(xi) for a quadratic q | medium | the idea exists in words in Mercier et al.; the formula and its link to false volume were not found |
| Least-squares transport of the map in a cell-centred finite-volume code | medium | all level-set map methods found use node or cell data on Cartesian grids or trees, or particles |
| Method A as a combination: non-distance quadratic level set, no reinitialisation, one compact fit for transport and curvature, polyhedral cells, adaptive refinement, MPI, two-phase flow | medium to high | each part exists; the combination was not found |
| Lost and false volume reported separately for map methods | low | many papers report only net volume; this is a reporting choice, not a method |

**Recommended claim for B.** The contribution is the local choice between two transported fields by an accumulated
error estimate, and its use where a map alone fails. It should not be presented as a new flow-map level set, a new restart
or a new composition. Our own registered prediction failed in one row (reversed shear, N = 64, 0.0157 against 0.0067
for psi alone), so "never worse than the better field" cannot be claimed.

### Comparisons that reviewers will ask for

1. **Bellotti & Theillard**: 3D deformation with their time step and their error norms (section 2), including restart
   against no restart. The map without the rule is the direct ablation.
2. **Mercier et al.**: the fold on a finer grid against our fold in the cell, at equal memory.
3. **GARM-LS or the gradient-augmented level set**: the usual answer to "why not transport the gradient".
4. **Particle level set**: still the reference for thin sheets.
5. **Geometric Volume-of-Fluid**, with at least a discussion of sheet models (Chirco et al.; Han et al.).
6. Cost and memory per cell, net volume and symmetric difference at T/2 and T, and sensitivity to the threshold s.

### Consequences for the pre-print (method A)

These are suggestions; the manuscript was not changed.

- It cites none of the map-based level-set works. Bellotti & Theillard 2019 and Mercier et al. 2020 should be cited.
- The sentence that the semi-Lagrangian level-set methods "above" use a regular or tree index structure, or store the
  gradient, is true only for the works listed there. Bermejo & Prieto 2013 and Carlini & Ferretti 2016 work on
  unstructured meshes, and Aulisa et al. 2026 adds adaptive refinement. They should be cited and separated: no two-phase
  solver, and reinitialisation in Aulisa et al.
- Parallel octree level sets (Mirzadeh et al. 2016 [P]) are missing.
- "Needs no reinitialisation" should be worded as a property of this method, not as a first. Kohno & Nave, Mercier et al.
  and finite-element work without reinitialisation (Touré & Soulaïmani 2016 [M], by title) precede it.

## 2. The closest works in one table

### 2.1 Methods

"Map" is the backward map (reference map, characteristic map). "ST" is surface tension. "n.r." means not reported, or not
found in the parts that were read.

| Work | Field transported | Interpolation | Mesh | AMR / parallel | Restart or reinitialisation | ST |
|---|---|---|---|---|---|---|
| Method A | quadratic psi, not a distance | least-squares quadratic, 26 neighbours | unstructured, cell-centred | yes / MPI | none | yes |
| Method B | psi and map, both | the same fit | cubes only | no / no | map restart on \|grad xi - I\|, at most 4 maps, fold per cell | no |
| bellotti2019 [F] | map | quadratic, limited second derivatives | quadtree, octree, node data | yes / n.r. | restart on the angle between the rows of grad xi, then PDE reinitialisation of psi | yes |
| theillard2021 [P] | map, projected to det = 1 | WENO quadratic | octree | yes / n.r. | determinant-based restart | yes |
| blomquist2025cb [P] | one-step maps, projected, composed to a long map | semi-Lagrangian on trees | quadtree, octree | yes / n.r. | same criterion as theillard2021 | yes |
| binswanger2026 [P] | projected map | as theillard2021 | octree, collocated nodes | yes / n.r. | restart on loss of bijectivity | yes, sharp jumps |
| mercier2020 [F] | map and its derivatives | Hermite cubic | uniform Cartesian, two levels | fine grid adapts / n.r. | tracked-particle error, fold into one global map | no |
| kohno2013 [P] | map, by truncated gradient hierarchy | Taylor-type, local | uniform, 1D and 2D | no / no | reset to identity, chain of maps | no |
| li2023garmls [P] | map and gradient, narrow band | Hermite | uniform Cartesian | no / named as open | angle criterion, about every 10 steps, then reinitialisation | yes |
| narita2022 [A] | map per tile | n.r. | Cartesian tiles | tiles / n.r. | restart per tile | n.r. |
| sun2024igfm [P] | forward and backward map, marched through stored velocities | grid interpolation with forward-backward correction | uniform Cartesian | no / n.r. | every 5 or 10 steps in the tests, then reinitialisation | yes |
| he2026pfmls [P] | psi, gradient, Hessian and map on particles; long and short map | particle to grid | uniform, narrow band | no / n.r. | fixed schedule, redistancing | future work |
| qu2019bimocq [P] | forward and backward map | grid, error-corrected | uniform Cartesian | no / n.r. | round-trip distance; two map levels | no |
| nave2010 [P] | psi and gradient | Hermite cubic | uniform Cartesian | no / no | none needed in the tests | no |
| bockmann2014 [M] | psi and gradient | n.r. | unstructured (title) | n.r. | n.r. | n.r. |
| mingibou2007 [P] | psi | quadratic | non-graded trees | yes / no | PDE reinitialisation | no |
| mirzadeh2016 [P] | psi | quadratic | forest of octrees | yes / MPI, up to 4096 cores | 20 iterations in every step | no |
| bermejo2013 [A] | psi and particles | blend of first and second order | unstructured finite elements | n.r. | particle correction | no |
| aulisa2026 [P] | psi | quadratic finite elements | quad, tri, tet, wedge, hex | yes / n.r. | closest point, when \|grad psi\| leaves a range | no |
| preda2026 [P] | psi | constrained least squares, CWENO | quadtree, octree | yes / n.r. | yes | no, surface reconstruction |
| carlini2016 [A] | psi | radial basis functions | unstructured points | n.r. | n.r. | no, surface reconstruction |
| desjardins2008report [P] | psi at quadrature points in each cell | polynomial per cell, limited | structured | no / MPI | yes | yes, curvature on the flow mesh |
| enright2005 [M], losasso2006 [P] | psi and particles | first order is enough with particles | octree in losasso2006 | yes / n.r. | fast marching | in the cited works |

### 2.2 Reported errors

**The columns must not be compared across error definitions.** Three definitions occur:

- *net volume*: |V - V0| / V0. Lost and false liquid cancel. This is what most papers report.
- *distance*: a norm of psi, or of the distance to the exact interface, at nodes near the interface.
- *symmetric difference*: the volume where the exact and the computed phase differ, over V0. This is our E_s.

3D deformation flow (sphere of radius 0.15 at (0.35, 0.35, 0.35)):

| Work, source | Resolution | Time | Net volume error |
|---|---|---|---|
| bellotti2019, Table 11, map, CFL 10 | level 7 / 8 / 9 / 10 | after reversal | 11.1 % / 1.12 % / 0.106 % / 0.0286 % |
| same table, level set | level 7 / 8 / 9 / 10 | after reversal | 24.6 % / 10.3 % / 1.93 % / 0.399 % |
| mingibou2007, Section 7.5 (CAM report) | 256^3 / 512^3 | after reversal | 3.49 % / 0.91 % |
| mirzadeh2016, Table 1 | 128^3 to 2048^3 | after reversal | 1.85e-1 / 3.73e-2 / 6.87e-3 / 1.92e-3 / 5.17e-4, see note |
| nave2010, Table 1, gradient-augmented | 50^3 / 100^3 / 150^3 / 200^3 | T = 2.5 | 6.4 % / 2.9 % / 2.0 % / 1.3 % lost |
| same table, WENO with reinitialisation | same | T = 2.5 | 66.3 % / 9.0 % / 2.9 % / 1.3 % lost |
| he2026pfmls, Table 8, quadratic | 50^3 | T/2 | 1.01 % of the volume is left |
| same table, quadratic with map | 50^3 | T/2 | 87.31 % left |
| same table, cubic / gradient-augmented / GARM-LS | 50^3 | T/2 | 90.78 % / 94.31 % / 92.28 % left |
| same table, particle level set, 216 per cell / theirs | 50^3 | T/2 | 90.14 % / 99.68 % left |
| losasso2006, Section 2.3 (preprint) | 100^3 | after reversal | about 80 % lost with the level set, about 1 % with particles |

Note on Mirzadeh et al.: the column is headed "Volume loss (%)", but its values fit the other sources only if they are
fractions (0.00687 at 512^3 against 0.91 % in Min & Gibou). We infer fractions; the paper does not say so. The copy read
was an accepted manuscript.

Bellotti & Theillard also give the mean interface distance at the end of the same test: 5.54e-4, 1.54e-4, 2.57e-5 and
5.91e-6 on levels 7 to 10.

2D vortex or filament tests:

| Work, source | Resolution | Result |
|---|---|---|
| bellotti2019, Tables 7 to 9 | CFL 5, level 8 / 9 | 2.93 % / 0.228 % net volume loss with the selective restart |
| mingibou2007, Table 3 | 64^2 to 512^2, reversed at t = 1 | 4.48 / 0.874 / 0.331 / 0.0954 % |
| aulisa2026, Table 6 | level 9, triangles | 0.058 % relative mass error |
| he2026pfmls, Table 6 | 200^2, T/2 | quadratic 8.75 % left; quadratic with map 114.2 % |

Two points matter for us.

1. A quadratic map raised the kept volume from 1 % to 87 % in He et al. The gain from the map over a quadratic level
   set is therefore already on record for this flow, although only as net volume.
2. "Quadratic with map" gave 114.2 % in 2D, so their map implementation gains volume. Net volume alone hides
   this kind of error when it cancels. Our symmetric difference (T/2, N = 64: psi 1.217, map 0.0317, rule 0.0338; N = 128:
   0.373, 0.0066, 0.0066) is the stricter measure, but it has no published counterpart in this group. We must
   report both.

## 3. Topics

### 3.1 Semi-Lagrangian level sets

Strain introduced semi-Lagrangian level sets with interpolation at the departure point (strain1999 [P]), extended them to
trees (strain1999tree [M]) and replaced interpolated level-set values by distances to a contour (strain2001 [P]). Strain
notes that the linear scheme is unconditionally stable in the maximum norm because linear interpolation does not increase
that norm. Quadratic fits do not have this property.

Enright, Losasso & Fedkiw (enright2005 [M]) combined the scheme with particles. Losasso et al. (losasso2006 [P]) report that
first-order semi-Lagrangian transport and fast marching are then sufficient, and call the combination a good candidate for
adaptive and unstructured grids. Min & Gibou (mingibou2007 [P]) use second-order transport on non-graded trees with
reinitialisation. Mirzadeh et al. (mirzadeh2016 [P]) made this parallel on a forest of octrees, with remote evaluation of
departure points and up to 4096 cores. This is the reference for our MPI part. Shi et al. (shi2018 [A]) give a simple
second-order variant on block-structured adaptive meshes.

Error compensation (dupont2003 [M]) and the MacCormack form (selle2008 [M]) raise the order by a forward and a backward
step. He et al. list such a method at 102.45 % of the volume in 2D and 115.06 % in 3D at T/2. It can therefore gain volume.

Unstructured meshes: Bermejo & Prieto (bermejo2013 [A]) give a semi-Lagrangian particle level set for simplicial and
hexahedral finite elements with a stability proof in the maximum norm. Carlini & Ferretti (carlini2016 [A]) use radial basis
functions on unstructured points. Aulisa et al. (aulisa2026 [P]) use quadratic finite elements with tree refinement in 2D and
3D, kinematic tests only, and reinitialise when |grad psi| leaves a range. Pringuey & Cant (pringuey2012 [A]) treat
general polyhedra with WENO schemes for the level-set equation, but in Eulerian form. **No semi-Lagrangian level set in a
cell-centred polyhedral finite-volume code was found.**

Semi-Lagrangian discontinuous Galerkin methods (restelli2006 [M], cai2017 [M]) keep one polynomial per cell. We found no
such method for a backward map used as an interface representation.

### 3.2 Flow map, reference map, characteristic mapping

**Level sets.** Kohno & Nave (kohno2013 [P]) write psi(x,T) = psi0(xi(x,T)), reset xi to x at a remapping time, and evaluate
the level set through the chain of earlier functions (their Section 3.2). Mercier et al. (mercier2020 [F]) replace the chain by a fold:
the short map on a coarse grid is composed with the global map, and the result is projected on a fine grid that refines and coarsens by
the projection error. The restart uses particles whose starting points are known exactly, so the criterion measures an
accumulated error. It acts on the whole domain. In 3D they report 1430 s against 29687 s for the gradient-augmented method (Table 4.2).
They exclude topology change and name it as open.

**Level set and two-phase flow.** Bellotti & Theillard (bellotti2019 [F]) show that without a restart false contours appear
(their Fig. 7), which they attribute to a loss of bijectivity where the map is under-resolved. They also show that a restart in
every step gives back the level-set errors. The restart samples psi and reinitialises it, so each restart passes the
interface through a level set once. Our composition avoids that step. Theillard (theillard2021 [P]) projects the map to
det(grad xi) = 1 with a Poisson solve in a shell around the interface. The gain is small for an exact velocity field and large when the
velocity has a divergence error; the run is two to three times slower. Blomquist et al. (blomquist2025cb [P]) project a map that covers one step
only, and compose the results. Binswanger et al. (binswanger2026 [P]) use the projected map in a collocated octree solver with sharp jump
conditions, parasitic currents, oscillating and rising bubbles.

**Euler, Navier-Stokes and kinetic equations.** Yin et al. (yin2021euler2d [P], yin2023euler3d [P]) keep all short maps in
memory and restart when max|det(grad X) - 1| exceeds a tolerance. Krah et al. (krah2024vlasov [P]) state that memory
limits the choice of a small tolerance. Krah et al. (krah2026hybrid [P]) avoid part of the storage: the recent
part of the map is rebuilt from stored electric fields, the older part from stored short maps. Holman-Bissegger et al. (holman2026 [A]) extend
the method to dissipative equations. Yin et al. add source terms (yin2026mhd [M]) and collisions (yin2026bgk [P]);
Taylor & Nave (taylor2023sphere [P]) treat the sphere. The composition of short flow maps was also used for Lyapunov exponent fields (brunton2010 [A]), with
hierarchical (hlawatsch2011 [M]) and adaptively refined (barakat2013 [M]) variants.

**Graphics.** Qu et al. (qu2019bimocq [P]) carry a forward and a backward map, measure the distortion by the round trip, and
keep a previous map next to the current one. Sato et al. (sato2018 [P]) trace back over several stored steps. They report that
preliminary attempts to vary the maximum number of steps in space with the flow complexity often gave energy loss or excess diffusion and were hard to control. This is a
warning for every local choice, ours included. An earlier characteristic mapping with error compensation is li2014bfeccmm [M]. Deng et al. (deng2023nfm [A]) compress the stored velocity history;
Zhou et al. (zhou2024pfm [P]) move the history to particles, with a long map for values and a short map for
gradients. Li et al. (li2025edge [A]) report memory independent of the map length and up to 90 % less memory for the
backward map. Wang et al. (wang2025cirrus [A]) add octree-like refinement.

Sun et al. (sun2024igfm [P]) are close to our circulating drop. They evolve a torus in the steady velocity of a
vortex ring, 128^3 cells, reinitialisation every 10 steps. Two map methods (Qu et al. and GARM-LS) lose much volume
(Figs. 12 and 13), and marching the backward map through the stored velocities keeps it. They blame the interpolation error of a transported
map. **The difficulty of a map in a closed circulation is therefore known**, although the mechanism was not analysed.

**Solid mechanics.** The reference map gives the deformation gradient (cottet2008 [M], kamrin2012 [M], jain2019 [M]). Rycroft et al.
(rycroft2020 [P]) extend the map outside the solid with a weighted least-squares fit of a *linear* map, and call it
simpler than extrapolation by a differential equation. It is the only least-squares fit of a transported map found. We found no restart rule there;
elastic solids deform little compared with a drop interior.

### 3.3 Gradient-augmented, jet, Hermite and moment-carrying level sets

Nave et al. (nave2010 [P]) transport psi and its gradient; a Hermite cubic can hold two crossings in one cell. Table 1
shows the gain on coarse grids (section 2.2). Jet schemes generalise this (seibold2012 [M]). Extensions: adaptive trees by
multiresolution (kolomenskiy2016 [P]), a semi-implicit form for flow by curvature (kolahdouz2013 [A]), unstructured grids (bockmann2014 [M], already cited in the pre-print).
GARM-LS (li2023garmls [P]) transports map and map gradient in a narrow band and needs an extrapolation of the map beyond the band. Its authors state that a
thread does not break properly because surface tension is not resolved below the cell size. That limit applies to method B too.

Raessi et al. (raessi2007 [M]) transport normals next to the level set, by title for curvature. In all these methods the
additional unknowns describe the same field. In ours, psi and xi are two independent approximations of the same interface, which is what
makes a comparison per cell possible.

### 3.4 Thin sheets: hybrids and sub-cell models

- **Particles and markers.** The particle level set (enright2002 [M]) corrects psi near the interface. The marker
  level set (mihalef2007 [P]) places markers on the surface only. The grid-based and cell-based particle methods (leungzhao2009 [M],
  hon2014 [P]) store foot points and rebuild the surface by local least-squares fits, in hon2014 also with circles and spheres.
- **Coupled level set and volume or moments.** sussman2000 [M]; asuri2022 [M]: a level set combined with moments of fluid. The choice
  of the representation there is one of reconstruction, and we did not read the criterion.
- **Sub-cell level set.** Desjardins & Pitsch (desjardins2008report [P], article desjardins2009sri [M]) store psi at quadrature points in each
  cell near the interface, build the polynomial from these points only, and limit it by the nearest neighbours because the raw
  polynomial is unstable outside the points. With three points per direction a notched disk degraded quickly in their tests; with five it did not.
  **Our fold uses three points per direction and a quadratic**, so this result should be checked against our data. They filter the sub-cell interface before
  the curvature is computed on the flow mesh. Herrmann (herrmann2008 [M]) uses a refined level-set grid.
- **Volume-of-Fluid with sheets.** Two planes per cell with a surface-tension model for films below the cell size (han2024r2p [A]), a breakup
  model on top (han2024bag [A]), controlled perforation before a film reaches the cell size (chirco2022 [A]), cylinders for ligaments (pcic2025 [A]),
  parabolas (remmerswaal2021 [A]), parametric curves (pivof2026 [A]).
- **Front tracking.** gorges2025 [A]; edge-based tracking (pan2023ebit [P]); local surgery for filament breakup in 2D (ramani2026 [P]).

Chirco et al. state the physical point: numerical breakup at the cell size prevents convergence of the drop-size distribution.
A method that keeps thinner sheets postpones this and does not remove it. B needs a breakup rule before it can be used in a flow with breakup.

### 3.5 Least-squares and radial-basis interpolation, and stability

Preda & Semplice (preda2026 [P], preda2024 [A]) use local, constrained least-squares and WENO reconstructions in a
semi-Lagrangian level set on trees. Carlini & Ferretti use radial basis functions. Barrett et al. (barrett2021 [A]) combine a semi-Lagrangian step
with cut cells, and compare moving least squares with local radial basis functions near the boundary.

Theory: Falcone & Ferretti (falcone1998 [A]) analyse high-order semi-Lagrangian schemes; Ferretti (ferretti2010 [M]) relates them to
Lagrange-Galerkin schemes at constant speed. Hangelbroek et al. (hangelbroek2025 [P]) note that, apart from piecewise linear interpolation, no contractive
interpolation operator seems to be known. They drop the interpolation condition and ask for an operator norm of at most 1 + eps, which local polynomial
reproductions close to moving least squares can meet. **This is the most useful theoretical support for our fit**: the sum of the absolute weights at the departure point can be
computed per cell and compared with 1 + eps. Maron et al. (maron2011phurbas [P]) show by a Fourier analysis that a scheme with a non-interpolating
moving least-squares fit amplifies long waves at small time steps, and that an interpolating fit does not. Their scheme is
not semi-Lagrangian, so it does not carry over directly. Sun et al. (slfv2025 [P]) control the condition number of least-squares stencils by adding
points.

No stability analysis was found for semi-Lagrangian transport with an inverse-distance-weighted quadratic fit on general meshes. A reviewer
may ask for one. A Fourier analysis on cubes, plus the weight sum on polyhedra, would answer it.

### 3.6 Volume conservation, no reinitialisation, level sets that are not a distance

Conservative semi-Lagrangian methods exist for densities (lentine2011 [M], lauritzen2010 [M]). For level sets, volume is usually restored by
particles, by a volume fraction or by a global correction; khedkar2024 [A] uses a Lagrange multiplier. The projected
maps of Theillard and of Blomquist et al. are the map counterpart.

Work that avoids or reduces reinitialisation: stabilised finite elements (toure2016 [M]), a convected level set with a
filtered distance and built-in reinitialisation (ville2011 [A]), a variational level set "without frequent reinitialisation" (shao2023 [M], by title), and the review by
Shakoor (shakoor2025 [A]). Two-phase flow computed over long times with a quadratic level set that is *never* reset to a distance was not found as an explicit method. The
spheroidal level sets used in exact test cases are not evidence for one.

### 3.7 Choice between two fields, and accumulated error estimates

This is the part of B without a match.

- Hummel et al. (hummel2016 [P]) bound the error along each path line of a concatenated flow map. The bound adds the local error and a
  term with the local Lipschitz constant of the map. The structure is the one our estimate has without the Lipschitz term. Bujack & Joy (bujack2015 [M]) precede it.
- Mercier et al. measure the accumulated map error at particles and use its maximum for a global restart.
- Kolomenskiy et al. estimate the local interpolation error by multiresolution and use it for refinement.
- A posteriori estimates for semi-Lagrangian schemes exist for Hamilton-Jacobi equations (sagona2003 [A]) and for
  convection-diffusion (hu2012 [A]). Both serve mesh or time-step adaptation.
- The particle level set chooses locally between particles and grid, by particles on the wrong side. This is the closest *local correction*, and it
  uses an observed error, not an accumulated estimate.
- Graphics methods choose by distance from the interface (He et al.: map in the band, standard transport outside) or blend two map levels.

**Derived.** Our estimate e(x) = e(x_d) + |d| r omits the amplification of old error by the flow. For psi this is exact: a value is carried unchanged
along a path. For the map the error at the end is multiplied by grad psi0 and, after a composition, by the gradient of the older map. We include |J^-T grad psi| for the
present residual, but errors made before a fold are carried without the gradient of the map that follows. The recursion of Hummel et al. gives the missing factor. This is a candidate explanation
for the one failed row, and it can be tested on existing data.

### 3.8 Surface tension, adaptive refinement and curvature

Bellotti & Theillard, Theillard and Binswanger et al. compute curvature from psi recovered from the map. Bellotti & Theillard find second-order curvature for
rotation (Table 6) against about first order for the transported level set. Theillard et al. (theillard2019sharp [A]) is the octree solver behind this
line. Desjardins et al. (desjardins2008 [M]; the curvature is described in desjardins2008report, Section 3.4) use a conservative level set with least-squares curvature, as
does our method A, but with Eulerian transport, and recover first-order convergence of curvature on a distance built by fast marching (Table 3.4). Janodet et
al. (janodet2022 [M]) move this family to adaptive unstructured meshes, and Zeng et al. (zeng2022 [A]) give a parallel cell-centred adaptive level set. Li et al. and Sun et al.
cover surface tension on uniform grids.

Curvature where neighbouring cells take different fields has no precedent in these works, because none of them switches per cell. A jump between the two fields of size e
gives a curvature error of order e/h^2 if a fit mixes them (derived). This must be measured before B is coupled to a flow.

## 4. Ideas for the two open problems

All predictions below are proposals, not results. The reference numbers are those of STATUS.md 11.59.

### 4.1 Winding of the map in a circulating drop

Problem: in closed circulation the turnover time differs between streamlines, so grad xi grows with time although the interface
stands still. Restarts reset the short map and not the total one. For a rotation by an angle that varies across
the streamlines, the third derivative of the total map grows like the cube of time (derived), and a quadratic per cell cannot follow it.

**Idea 1: transport the map with the normal velocity only (first choice).** Use w = (u . grad psi) grad psi / |grad psi|^2 instead of u for the map.
Since w . grad psi = u . grad psi, psi(x,t) satisfies the same equation (derived). In the steady circulating
drop, in the frame of the drop, w is zero and the map stays the identity. The point correspondence that is lost is exactly what Pons et al.
wanted to keep, and an interface method does not need it. Extension velocities along the normal are known for level sets (adalsteinsson1999 [M], already cited in the
pre-print). One dedicated search found no use of a normal velocity for a transported map. The opposite
aim, recovery of tangential motion on a level set, is treated by Tao et al. (tao2016 [A]).
- Cost: no additional storage.
- Risks: w is undefined where grad psi = 0, so a fade-out away from the interface is needed; w is not divergence-free, so a determinant criterion no longer applies; w reads the gradient of a field that is itself inaccurate at sheets;
  the frame matters, because a moving drop has w different from zero.
- Cheapest test: Hill's vortex, 10 periods, N = 64. Pass: E_s of the map alone falls from 0.046 to below 1e-3. Then the deformation flow at T/2, N = 64. Falsified if
  E_s of the map exceeds 0.0317 by more than 25 %.

**Idea 2: restart on stretch, not on |grad xi - I|.** A rigid rotation by angle a has |R - I| = 2 sqrt(2) |sin(a/2)|, so the present
rule restarts although the map is linear and the fit is exact. Use the eigenvalues of J^T J, or the angle criterion of Bellotti & Theillard. Both vanish for a rotation.
- Expected effect: fewer restarts, and none in rigid rotation. It does not remove winding by shear. It is a correction of the criterion, not a solution.
- Cheapest test: count the restarts in the rigid rotation and in Hill's vortex.

**Idea 3: let psi replace the reference where psi is better.** When the error estimate of psi is smaller than that of the map in all near-interface cells, take psi as the new reference, set the map to the identity and drop the history. This ends the winding for the price of
one interpolation. The local version needs separate references per region, as in the tiles of Narita & Ando, because a fit cannot mix maps with different references.
- Cheapest test: Hill's vortex. Pass: E_s stays within a factor 2 of psi alone, and the deformation flow is unchanged because the rule never fires there.

**Idea 4: march the recent part of the map through stored velocities** (Sun et al., Krah et al. 2026). It removes the repeated interpolation of the map, at the cost of velocity
storage and, in parallel, of many remote evaluations. It is a good reference solution, and a poor production choice under domain decomposition.

### 4.2 Cost and memory of the stored maps

Count, derived: values of one map are 3 numbers per cell, so four maps are 12. The fold as quadratic coefficients is 30 numbers per cell.
The fold is thus the larger part, and psi needs 1.

1. **Short maps on a coarser mesh.** Mercier et al. use 16^3 cells for the short map and 128^3 for the folded one. Near the identity a map is smooth. With octree
   refinement the parent cells are a natural coarse level. Test: store the maps one level coarser. Pass: E_s within 10 % at N = 128.
2. **Narrow band with extrapolation.** GARM-LS and Rycroft et al. extend the map outside the band, the latter by a linear least-squares fit that our code could reuse.
   Needed only where paths enter the band from outside.
3. **Fold at each restart, keep one short map.** This is the two-level state of Mercier et al. and of Qu et al. It replaces up to four evaluations per point by
   two. In parallel, each evaluation in a chain can be on another rank, so the chain length is a communication cost and not only a memory cost (derived). Test: limit 1 against limit 4. The limit of four has to be justified by this comparison.
4. **More points or a higher degree in the fold.** The result of Desjardins & Pitsch with three points per direction suggests a check with 4^3 points or a cubic (60 numbers per cell).
5. **Projection to det = 1** (Theillard; Blomquist et al.). Only useful once the velocity comes from a flow solver. It adds a Poisson solve.

### 4.3 Order of work proposed

1. Idea 2 as a correction of the criterion, with counts only.
2. Idea 1 on Hill's vortex.
3. The Lipschitz factor of Hummel et al. in the error estimate, on the failed row.
4. Limit 1 against limit 4.
5. Only then unsteady velocity, adaptive refinement and MPI.

## 5. Search log and gaps

### 5.1 Searches

Web searches, in order. "ext" marks the extended mode. No query contained project names or our numbers.

1. backward characteristics, reference map, level set, restart, composition, thin filaments
2. characteristic mapping method, level set, jet scheme, submaps, remapping error criterion
3. (ext) hybrid of level set and reference map, switch by accumulated error, two-phase: no match
4. dual-mesh characteristics, bidirectional mapping, distortion criterion
5. spatially adaptive long-term semi-Lagrangian method
6. gradient-augmented reference map level set
7. tiled characteristic maps (two searches)
8. (ext) local restart, number of maps varying in space, error estimate per cell: no match beyond tiles
9. blend of short and long flow maps by an error indicator per cell: no match; led to Hummel et al.
10. semi-Lagrangian level set with moving least squares or radial basis functions, unstructured, stability
11. semi-Lagrangian level set, polyhedral finite volume: no match for the combination
12. level set without reinitialisation, quadratic least squares, not a distance: no match
13. parallel semi-Lagrangian level set on octrees
14. spectrally refined interface
15. two-plane reconstruction, controlled perforation
16. quadratic interface reconstruction for thin sheets
17. flow map composition, discontinuous Galerkin flow map: no discontinuous Galerkin map for interfaces
18. reference map technique, long times, remapping (two searches): no restart rule found for solids
19. point correspondence in level sets
20. error transport equation for level sets: none
21. conservative level set on adaptive unstructured meshes
22. thin sheets below the cell size, quadratic level set with two crossings
23. characteristic mapping for the 3D Euler equations, storage of submaps
24. (ext) two-phase flow with surface tension on flow maps, 2024 to 2026
25. (ext) backward map on unstructured or tetrahedral meshes: no match
26. (ext) semi-Lagrangian level set, octree, curvature, 2023 to 2026
27. hierarchical-gradient truncation and remapping
28. Fourier stability of semi-Lagrangian schemes with least-squares reconstruction: no match
29. level set not a distance, without reinitialisation, two-phase: no match for a quadratic level set
30. choice between two interface representations per cell by an error estimator: no match
31. semi-Lagrangian discontinuous Galerkin level set: no match for the combination
32. (ext) volume-conserving reference map, coalescence, topology change, 2025 and 2026
33. second-order level set on non-graded grids, volume loss table
34. transport with the normal velocity component only, circulating drop: no match
35. (ext) a posteriori error along characteristics, accumulated interpolation error, choice or restart: no match
36. two-phase impulse fluid on flow maps; buffer-free flow maps (two searches)
37. semi-Lagrangian level set with adaptive tetrahedral remeshing and surface tension
38. (ext) semi-Lagrangian level set, unstructured polyhedral finite volume, least squares, 2024 to 2026: no match
39. high-order level-set schemes on polyhedral meshes; method of characteristics on simplicial meshes (two searches)

Forward citations (OpenAlex, 1 January 2027; title lists read): bellotti2019 (28 citing works), theillard2021 (9), mercier2020 (40), narita2022 (7),
li2023garmls (13); for qu2019bimocq (79), sato2018 (28), hummel2016 (14), desjardins2009sri (83), kohno2013 (14) and pons2003 (23) only titles selected by keyword.
No title announced a choice per cell between a level set and a map. A choice described only inside a paper would be missed by this check.

### 5.2 Not accessed or not verified

- **narita2022**: the PDF was refused; abstract only. Its local restart is the nearest relative of a local choice, so **it should be read through the library before novelty is claimed**.
- **wang2026twophase**: project page and record only. Surface tension and restart rule not verified.
- **pons2003, pons2006**: not obtained. The statement on two independently transported fields is taken from bellotti2019.
- **bockmann2014, enright2005, desjardins2008, desjardins2009sri, asuri2022, toure2016, shao2023**: record only. For Desjardins & Pitsch the report of 2008 was read in
  parts instead of the articles.
- **aulisa2026**: the 3D tables were not transcribed. Read them before a comparison on unstructured meshes.
- **blomquist2025cb**: volume losses are given in figures only.
- **bellotti2019, mirzadeh2016, mingibou2007, losasso2006**: read as author copies, accepted manuscript or reports; table numbers can differ from the published articles.
- The number of papers on semi-Lagrangian discontinuous Galerkin, conservative and WENO semi-Lagrangian schemes is large, and only entry points are listed. The
  same holds for particle and front-tracking hybrids and for work in languages other than English.
- Theses and patents were not searched systematically.
