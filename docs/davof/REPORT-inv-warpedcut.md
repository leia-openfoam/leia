# Investigation warpedcut: the cell cut on non-planar faces, the CCS positioning that does not converge, and the cause of the mass error and the overshoot on perturbed hexahedral meshes

Pre-registration, written 2026-12-15 before the first scored job. Branch `davof-inv-warpedcut`
(from `davof-iso-locate` d23536e4), own clone `$W/inv-warpedcut/leia`,
W = /work/scratch/tm83tomy/davof/agents/iterlin. Main binaries: libleiaDavof.so dbf0bdea,
davofAdvectorFoam ff0180aa. Own library 65374b39 (build job 58650462, the code of the commit
that carries this file), davofInitShearFlow3D b8477c3b (rebuilt, option `-solenoidal`), the
solver is the main clone's file (ff0180aa). Each statement is marked MEASURED, DERIVED or
HYPOTHESIS.

## Question

On perturbed hexahedral meshes 2.5 to 3.5 % of the CCS positionings of the rows K and KCXL end
at `positioningMaxIter` 30 and return planes that miss the cell's volume by up to 3.8 % of V_k
(MEASURED by investigation kcxlcost, `REPORT-inv-kcxlcost-tables.md` section 6). On the same
meshes KCXL and plicRDF have a mass error of 6e-7 to 8e-6 and max alpha - 1 of 1e-3 to 1.5e-2.
Is the cut volume V(p) discontinuous on non-planar faces, which cut is consistent with
OpenFOAM's V_k, and is the cell cut or the flux integration the cause of the mass error and of
the overshoot.

## Known before this investigation (not measured again as a discovery)

- MEASURED, FINDINGS 2026-11-15 (leia `davof-ccs-cut` 25365e5a, test application
  `davofTestCutVolume`, 200 cells and 126 normals per mesh): the wet volume V(c) of leia's
  `davofCutCellPLIC` and of OpenFOAM v2606's `cutCellPLIC` and `cutCellIso` jumps at the vertex
  levels of a cell with warped faces (largest jump 0.125 V_k on a perturbed box, median over
  the inner levels 2.7e-4 V_k, polyhedra 8e-6 V_k). The volume just inside the full end differs
  from V_k by a median of 6.4e-4 V_k (perturbed) and 5.4e-5 V_k (polyhedra). A reference volume
  from the tetrahedra (cell centre, face centre, v_i, v_i+1) is continuous to the floor of the
  grid, monotone, reproduces V_k to 5.8e-16, and a bisection on it solved every target to
  1e-13 V_k. The open point of that entry is the one tested here: whether the CCS positioning
  on that volume removes the maxIter exits.
- MEASURED, read from stored logs on 2026-12-15 before any job of this investigation:
  `davofInitShearFlow3D` prints max |sum_f phi_f| / V_k = 4.4e-14 on the hexahedral mesh
  (S3_N64), 0.365 on the perturbed mesh (M2_S3_pert_N64) and 2.25 on the polyhedral mesh
  (M3_S3_poly_N64). In the first step of M2_S3_pert_N64 KCXL the liquid volume changes by
  4.8e-7 relative and max alpha - 1 is 1.38e-3. The stored E_mass is 1.1e-13 (S3_N64),
  1.4e-12 (M3_S3_poly_N64), 8.7e-8 (M3_S3_poly_N32), 6.7e-7 (M2_S3_pert_N64).

## Derivation (Q2)

File and line refer to OpenFOAM v2606 `src/transportModels/geometricVoF` (cellCuts,
advectionSchemes/isoAdvection) and `src/OpenFOAM/meshes/primitiveMesh`, and to leia at
d23536e4.

1. The cell geometry of OpenFOAM (DERIVED). `primitiveMeshTools::cellCentresAndVols`
   (primitiveMeshTools.C 327 to 380) sets V_k = (1/3) sum_f S_f^out . (x_f - c_est) with the
   face area vector S_f and the face centre x_f of `primitiveMeshTools::faceCentresAndAreas`
   (S_f is the vector area of the face polygon, x_f the area-weighted centroid of its fan
   about the point average). The integral of x . n over the fan of triangles
   (x_f, v_i, v_i+1) equals x_f . S_f, because every triangle of this fan contains x_f and the
   vector area of a closed polygon does not depend on the apex. So V_k is exactly the volume
   of the polyhedron P_k whose faces are the triangle fans about the face centres, for planar
   and non-planar faces, and sum_f S_f^out = 0 closes it.
2. The cut of P_k by a plane (DERIVED). Every fan triangle is planar, so its wetted part is a
   triangle or a quadrilateral with a closed-form vector area A_t. With b a point of the plane
   and n its unit normal, V(p) = (1/3) sum_t A_t . (x_f(t) - b) and A(p) n = sum_t A_t (the
   closure of the liquid part). V(p) is continuous, non-increasing, dV/dp = -A(p) exactly, a
   cubic between two consecutive levels of the cell's points and face centres, V = V_k when
   every point is wetted, 0 when none is. This is the cut of `davofFanCellCut.H` (key
   `cellCut fan`).
3. OpenFOAM's cut (DERIVED from the code). `cutFacePLIC::calcSubFace` (cutFacePLIC.C 86 to
   92) returns the mesh's x_f and S_f for a face whose points are all wetted. For a cut face
   `cutFace::calcSubFace` (cutFace.C 62 to 108) collects the wetted points and the cut points
   on the face's edges, and `cutFace::calcSubFaceCentreAndArea` (cutFace.C 292 to 334) takes
   the centre of this sub-face from the fan about the average of its own points (298 to 305)
   with the weights |n_i| (315 to 319, 331). `cutCell::calcCellData` (cutCell.C 55 to 91) sums
   max(|A . (c - c_est)|, VSMALL) / 3 over the sub-faces and the cut polygon, with c_est the
   average of their centres. Two consequences on a non-planar face. (a) The straight chord
   between two cut points of a face is not on the fan surface of the face, so the sub-face is
   the wetted part of another surface for every position of the plane. The cut's dV/dp is then
   not -|A_cut|, the slope CCS uses (`davofCcsPositioning.H` 215 to 222). (b) When the plane
   passes the last dry vertex of a face, the sub-face's centre is the centre of the fan about
   the average of five points, two of which coincide (quadrilateral face), and one position
   later it is the mesh's x_f. The pyramid of that face jumps, so V(p) jumps at the vertex
   level and V just inside the full end is not V_k, while CCS takes V(pMin) = V_k
   (`davofCcsPositioning.H` 225). A target volume inside a jump has no root. The same holds
   where the plane passes any vertex of a non-planar face (the point set of the sub-face
   changes).
4. Face fractions (DERIVED). In P_k the wetted part of a face has the vector area
   a_f = sum of the wetted parts of its fan triangles, and m_k = -sum_f a_f^out is exactly the
   area vector of the cut polygon (closure). The scalar alpha_f |S_f| S_f/|S_f| is not a_f on
   a warped face. The predictor (`isoAdvectorScheme.C` 143 to 147) stores the scalar
   |A_sub| / |S_f| of OpenFOAM's sub-face (chords, own fan). This is the known scalar-fraction
   defect on warped faces (FINDINGS 2026-10-14, method-state section 1) and is not changed
   here.
5. What the cut can do to the mass (DERIVED). isoAdvection updates
   alpha_new V = alpha_old V + dt V Su - sum_f dV_f (isoAdvectionTemplates.C 473 to 476, the
   bounding 405 to 410 keeps this form, `clip false`, `snapTol 0`), and every dV_f leaves one
   cell and enters its neighbour. So the change of sum_k alpha_k V_k in a step is
   dt sum_k V_k Su_k minus the boundary flux, whatever the planes are. A plane that misses its
   volume changes the fluxes, hence the shape, never the total. `davofAdvectorFoam.C` calls
   `advect(Sp, Su + divU*min(alpha1, 1))` with `divU = fvc::div(phi)` (alphaSuSp.H), so the
   change per step is dt sum_k min(alpha_k, 1) sum_f phi_f. The mass error is the time integral
   of the discrete divergence of phi over the liquid, for DAVOF and for plicRDF alike.
6. Why phi is not solenoidal on warped faces (DERIVED). `davofInitShearFlow3D.C` sets
   phi_f = U(x_f) . S_f. For a linear velocity the flux through the fan surface of a face is
   sum_t U(c_t) . S_t, which differs from U(x_f) . S_f by sum_t (grad U (c_t - x_f)) . S_t,
   first order in the warp. The discrete divergence error is of the size |grad U| times the
   relative warp and does not fall with h. On the uniform hexahedral mesh the midpoint flux
   of this field telescopes exactly (sin^2(pi (x + h/2)) - sin^2(pi (x - h/2)) =
   sin(2 pi x) sin(pi h)). HYPOTHESIS for the polyhedral mesh: its cells with a discrete
   divergence are near the domain boundary and the liquid at N 64 does not reach them.
7. What can put a cell above 1 that the bounding cannot repair (DERIVED, HYPOTHESIS for its
   size). `isoAdvection::boundFlux` moves an excess to the downwind faces up to the capacity
   |phi_f| dt - |dV_f| (isoAdvectionTemplates.C 336 to 349). A cell that is full before the
   step sends alpha_k |phi_f| dt through every outflow face, so it has no capacity. It ends
   above 1 iff an inflow face carries more than |phi_f| dt. With the divergence source the
   balance of a full cell with full inflow is exactly 1, so the divergence of phi alone does
   not produce this. On a planar face the time-integrated wetted area is at most |S_f| dt. On
   a non-planar face `cutFaceAdvect::timeIntegratedFaceFlux` (cutFaceAdvect.C 264) integrates
   an area that starts from |A_sub| of the sub-face (453) and adds planar-quadrilateral
   areas of the swept strips (483 to 488), which is not bounded by |S_f|, and where the
   arrival times change direction more than twice it decomposes the face into the triangles
   about x_f with phi_tri = phi |S_tri| / |S_f| (279 to 297), whose sum exceeds phi by
   sum_t |S_t| / |S_f| - 1, second order in the warp (about 1e-2 at a warp of 0.1). So on
   warped faces an inflow can exceed |phi_f| dt by a relative 1e-3 to 1e-2 and a full
   downwind cell rises by that times its Courant number. A plane that misses its volume
   changes dV_f of the cell's own downwind faces within [0, |phi_f| dt] and cannot produce
   this either.
8. How one run separates them (DERIVED). (i) The fan cut removes the positioning residual and
   leaves phi and the flux integration. (ii) phi_f as the circulation of the vector potential
   about the face's edges (Stokes, sum_f phi_f = 0 in every cell on any mesh) removes the
   divergence and leaves the cut and the flux integration. (iii) The per-step balance and the
   count of faces above |phi_f| dt attribute what remains.

## Code (own clone, every new behaviour behind a key, default off)

- `cellCut openfoam | fan` (davof dictionary, default openfoam). fan: the CCS positioning and
  the explicit plane's cut use `davofFanCellCut` (item 2). One mechanism, no number. On planar
  faces the two cuts are the same geometry in other arithmetic, so the results agree to
  round-off and are not bit-identical.
- `positioningExitDiag true` (print only): every positioning that ends at maxIter is
  classified with one-sided cuts at p = level -+ 1e-10 h of every vertex level of the cell,
  on the cut in use: endFull (target above V(pMin + eps)), endEmpty (target below
  V(pMax - eps)), innerJump (target between the one-sided volumes of an inner vertex level,
  farther from both than 4 eps A), other. One EXITDIAG line per reconstruction, with the sum
  of the signed and absolute positioning residuals times V_k of the final planes.
- `positioningScanCells N` (print only): the first N such cells are printed with points,
  faces, iterates, the one-sided volumes of OpenFOAM's cut and of the fan cut at every vertex
  level, a uniform scan of 4000 intervals (rises of V, largest difference of the two cuts) and
  a bisection for the target on both cuts.
- `advectDiag true` (isoAdvectorScheme, print only): one ADVDIAG line per step with
  dM = sum (alpha_new - alpha_old) V, the divergence source dt sum min(alpha_old, 1) sum_f
  phi_f, the boundary flux, max |sum_f phi_f| / V over the cells with alpha_old > 1e-8, the
  internal faces with |alphaPhi_f| > |phi_f| max(alpha_upwind_old, 1) (1 + 1e-10), and the
  cells above 1 + 1e-9, those that rise in the step, with the number that have an inflow face
  above |phi_f| dt, a negative sum_f phi_f, an own or a neighbour's positioning residual above
  1e-10. Processor faces are not in the face count.
- `davofInitShearFlow3D -solenoidal`: phi_f = circulation of A about the face's edges,
  A = (0, 0, sin^2(pi x) sin^2(pi y) / pi) + g(r) (-(y - 1/2), x - 1/2, 0),
  g = umax (1/2 - 2 r / (3 R) + r^2 / (4 R^2)), curl A = U of the shear flow. Four-point
  Gauss-Legendre per edge, evaluated from the lexicographically smaller end point.

## Rows

All rows: the stored source directory of the case, the same polyMesh, the same initial alpha
of `davofInitFields`, fixed time step, `nAlphaBounds 6`. The job prints the diff of
`system/fvSolution` against the source.

| row | keys added to the source row |
|---|---|
| O0 | KCXL source, own library, no key (gate of the library) |
| Kd | KCXL + `positioningExitDiag true` + `advectDiag true` (+ `positioningScanCells 6` on N 32) |
| F | Kd + `cellCut fan` |
| S | Kd, phi from `davofInitShearFlow3D -solenoidal` |
| FS | F, phi from `-solenoidal` |
| P6d | PLIC6 source + `advectDiag true` |
| P6S | P6d, phi from `-solenoidal` |
| KCXL, PLIC6 (stored) | `roundKCXL/a1` to `a4`, the PLIC6 directories of `roundKC/cases.tsv`, main binaries |
| timing | KCXL (main binaries), F without the print keys (own library), PLIC6 (main binaries), interleaved three times in one job |

## Cases

Q1 and Q3: M2_S3_pert_N32 (1 rank), M2_S3_pert_N64 Co 0.5 (8 ranks): rows O0, Kd, F, S, FS,
P6d, P6S. The solenoidal rows exist for the shear flow only (the deformation flow is set by
OpenFOAM's `setFlow`, not changed here).
Q4: rows Kd and F on M2_S3_pert_N32 (1), M2_D_pert_N32 (1), M2_S3_pert_N64 Co 0.5 and 0.2 (8),
M2_D_pert_N64 Co 0.5 and 0.2 (8), against the stored KCXL and PLIC6. Gates of F on the other
meshes: D_N32 (1), S3_N32 Co 0.5 (1, the resolved hexahedral gate, added by me), M1_2D_N64
Co 0.5 (8), D_N64 (8), M3_S3_poly_N32 (1), M3_S3_poly_N64 (8). Timing on M2_S3_pert_N64 (8).
A plane-translation case on a perturbed mesh under isoAdvector does not exist in `cases/davof`
of the clone (planeTranslation3D is hexahedral, its perturbed twin was a fork study). It is
not run.

## Predictions

- P0 (inertness). O0 reproduces the stored KCXL on M2_S3_pert_N32, D_N32, S3_N32 and
  M2_S3_pert_N64 in the strings of E_shape, E_mass, E_bound and in the md5 of all bounding
  lines of the log. Kd reproduces O0 in the same read-outs (the print keys change nothing).
  Falsifier: any difference.
- P1 (Q1, classes of the maxIter exits, row Kd, both resolutions). At least 90 % of the
  maxIter exits are no-root cases: endFull + endEmpty + innerJump. Falsifier: below 50 %.
  endEmpty is below 1 % of the exits (near the empty end the wetted parts are triangles of
  one corner, which are planar). HYPOTHESIS without a falsifier: endFull is the largest class.
- P2 (Q1, scan of at least three cells). OpenFOAM's cut: every scanned cell has a vertex
  level with |V- - V+| above 1e-6 V_k, and V(pMin + eps) differs from V_k by more than
  1e-6 V_k in at least half of the cells. The fan cut: |V- - V+| below 1e-8 V_k at every
  level, no rising interval among 4000, V(pMin + eps) = V_k within 1e-8 V_k, the bisection
  closes to a gap below 1e-12 V_k. Falsifier: a fan drop above 1e-8 V_k or a rise.
- P3 (Q2, balance). In every step of every row |dM - divSource + boundaryOut| is below
  1e-13 (the liquid volume is 1.4e-2). Falsifier: above 1e-11 in any step. So E_mass of a run
  is the accumulated divergence source.
- P4 (Q3, mass error). Row F: E_mass within a factor 2 of Kd's (0.5 to 2). Falsifier for "the
  cut is not the cause of the mass error": E_mass of F below 0.1 of Kd's. Rows S, FS and P6S:
  E_mass below 1e-11. Falsifier for "the divergence of phi is the cause": above 1e-9.
- P5 (Q3, overshoot). Row F: max alpha - 1 over the run within a factor 3 of Kd's. Falsifier
  for "the cut is not the cause of the overshoot": below 0.1 of Kd's. Rows S and P6S: within
  a factor 3 of Kd's and P6d's. Falsifier for "the divergence is not the cause": below 0.1.
  Attribution (ADVDIAG, serial N 32 rows, where the face count is complete): at least 80 % of
  the cells that rise above 1 in a step have an inflow face above |phi_f| dt. Falsifier:
  below 30 %. The largest relative excess of a face is between 1e-3 and 5e-2 on the perturbed
  mesh, and no face exceeds |phi_f| dt on D_N32 and S3_N32 (planar faces). Falsifier: a face
  above on the planar meshes, or none on the perturbed mesh.
- P6 (Q4, variant F on the six perturbed cases). maxIter exits at most 1e-4 of the
  positionings (KCXL 2.5 to 2.9 %), largest residual below 1e-12 V_k (KCXL 3.7e-2), cuts per
  positioning 3.0 to 3.6 (KCXL 8.5 to 9.1, falsifier above 4.5). E_shape of F within 0.95 to
  1.05 of KCXL's and below PLIC6's in all six (falsifier: above 1.05 of KCXL in any case, or
  above PLIC6). Planes at the end within 5 % of KCXL's. E_mass and max alpha - 1 as P4 and P5
  (the fan cut makes the reconstruction volume consistent, it does not make the row
  conservative or bounded). Time F / KCXL on M2_S3_pert_N64, median of three interleaved
  repeats: 0.75 to 0.92. Falsifier for "F saves time on the perturbed mesh": 0.97 or above.
- P7 (gates of F on the other meshes). S3_N32 (hexahedral, resolved): E_shape within 1e-10
  relative of the stored KCXL, cuts per positioning within 0.1. D_N32, D_N64, M1_2D_N64
  (liquid one to two cells thick, round-off amplified): E_shape inside the stored rank band of
  KCXL widened to 10 %. M3_S3_poly_N32 and N64 (49 % of the cells with a non-planar face):
  E_shape within 1e-3 relative of KCXL, no maxIter exit (KCXL 9 at N 64), E_mass and E_bound
  within a factor 2.

How a prediction could hold for the wrong reason. P4 for F: E_mass within a factor 2 would
also follow if the fan cut were not active. The log line `davof: cellCut fan`, zero maxIter
exits and the residual check it. P5 attribution: a cell above 1 can have an inflow face above
|phi| dt and still rise for another reason. The rows S and F check it by removal, and the
planar gates check that the face count is zero where no face is warped. P1: the one-sided
test at 1e-10 h reads a steep continuous change as a jump only above 4 eps A, about 4e-10 V_k.
The printed scans show the sizes.

## Decision rule (mine)

- The cell cut is named the cause of the mass error or of the overshoot only if the falsifier
  of P4 or P5 for F fires. Otherwise the report names what the rows S and the attribution
  measure.
- F (`cellCut fan`) is a candidate for the row on meshes with non-planar faces if P0 holds,
  the maxIter exits vanish, E_shape stays within 1.05 of KCXL and below PLIC6 on all six
  perturbed cases, E_mass and max alpha - 1 are not worse than a factor 2, P7 holds, and the
  time is not above KCXL's. The thresholds are mine. A default is Tomislav's decision.
- The solenoidal flux is a property of the verification cases, not of the method. If P4 holds
  for S it is reported as the cause of the mass error of both rows, with the recommendation
  to initialise phi this way on meshes with non-planar faces.


## Addendum A: which statement of the flux integration carries the overshoot (pre-registered 2026-12-15, before the first job with the test instrument)

State after the jobs 58650639 and 58650640, whose numbers stand in the results
section. MEASURED: the fan cut removes every maxIter exit, the mass error equals
the accumulated discrete divergence of phi, and the overshoot stays with the fan
cut and with solenoidal phi, for KCXL and for plicRDF. The cell cut is therefore
not the cause of the overshoot. On M2_S3_pert_N32 between 25725 and 29819
face-steps carry more than |phi_f| dt, the largest relative excess lies between
0.129 and 0.183, and no face does on the planar and on the polyhedral mesh.

### A.1 Reading of OpenFOAM v2606 cutFaceAdvect.C (DERIVED)

1. `cutFaceAdvect::timeIntegratedFaceFlux` (lines 187-331) integrates the whole
   face when the arrival times of the interface at the face points change
   direction 0 or 2 times around the face (lines 262-264). It decomposes the face
   into the triangles (x_f, v_i, v_i+1) when they change direction more than
   twice (lines 266-299). On a planar convex face the arrival time is a linear
   function in the plane of the face, so that the second path needs a face whose
   points do not lie in one plane, or equal times within round-off.
2. The overload `timeIntegratedArea(fPts, pTimes, dt, magSf, Un0)` of the
   triangle path (lines 381-517) differs from the overload of the whole face
   (lines 639-776) in two statements.
   D1, line 452: the initial submerged area is cut with `pTimes`. The whole-face
   overload cuts with `-sign(Un0)*pTimes_` (line 707), and the commented lines
   450-451 carry the same sign. For Un0 > 0 line 452 returns the area of the part
   of the triangle that the interface has NOT reached.
   D2, line 464: `for (const scalar timeI : order)` iterates the sort permutation
   (the labels 0, 1, 2) as if it were the vertex times. The whole-face overload
   reads `pTimes_[oI]` (lines 718-720). With dt < 1 no vertex time is inserted,
   the sweep goes in one quadrilateral from the first intersection line to the
   line at dt, and for a triangle that the interface passes completely within the
   step the sweep between the first and the last vertex time is left out.
3. On both paths the submerged area of a face that is cut during the step is a
   sum of magnitudes: `mag(subFaceArea())` (lines 453, 708) and the
   quadrilateral strips (lines 483-488, 739-746). The volume of the face is
   phi/|S_f| times the time integral of this sum (lines 264, 287-289). On a
   non-planar face the sum of the magnitudes can exceed |S_f| before the last
   vertex time, by an amount of second order in the warp. No statement of
   `timeIntegratedFaceFlux` limits the volume of a face to the interval between 0
   and phi dt.

### A.2 Hypotheses

H-A: the two statements D1 and D2 cause the overshoot.
H-B: the excess of the sum of magnitudes over |S_f| (item 3) causes it.
Both are the flux integration on non-planar faces, both act on plicRDF as on
DAVOF, and neither is the cell cut.

### A.3 Test instrument

`applications/test/wcCutFaceAdvectFix/wcCutFaceAdvectFix.C` of this branch, a
library that is loaded with LD_PRELOAD and replaces two member functions of
OpenFOAM's `cutFaceAdvect` (the calls in libgeometricVoF.so are bound through
the PLT). It is not linked by leia, it changes no default, and without
LD_PRELOAD no run sees it. Environment variable WC_TRIFIX: 0 the original
statements, 1 D2 corrected, 2 D1 corrected, 3 both, 4 the volume of a face
clipped to the interval between 0 and phi dt, 7 all three. It counts per path
the faces outside that interval before the clip.

### A.4 Runs

1 rank: M2_S3_pert_N32 KCXL with WC_TRIFIX 0, 1, 2, 3, 4, 7, fan with 3 and 7,
PLIC6 with 3 and 7, KCXL and fan with solenoidal phi and 7, M2_D_pert_N32 KCXL,
fan and PLIC6 with 7, gates S3_N32 (hexahedral), D_N32 and M3_S3_poly_N32 KCXL
with 7. 8 ranks: M2_S3_pert_N64 KCXL with 3 and 7, fan with 7, PLIC6 with 7,
M2_D_pert_N64 KCXL, fan and PLIC6 with 7, M2_S3_pert_N64_co0.2 KCXL with 7,
D_N64 KCXL with 7.

### A.5 Predictions

PA0 (gate of the instrument). M2_S3_pert_N32 KCXL with WC_TRIFIX 0 gives the
E strings and the md5 of the bounding lines of the stored KCXL run. Falsifier:
any difference. Then the instrument is not neutral and the test is void.
PA1. On M2_S3_pert_N32 the triangle path is taken and carries faces above
phi dt (count above 0 on path 2). On S3_N32 (hexahedral) and D_N32 no face of
any path lies above phi dt by more than 1e-10 relative, and E_shape with
WC_TRIFIX 7 equals the stored KCXL value to 1e-10 relative. Falsifier: a face
above phi dt on a planar mesh, or a larger change of E_shape.
PA2. With WC_TRIFIX 7 the largest max(alpha) - 1 over the run lies below 1e-6
on M2_S3_pert_N32 and M2_S3_pert_N64 for KCXL, fan and PLIC6 (without the
instrument 2.5e-3 to 5.5e-3). Falsifier: above 1e-4. Then face volumes above
phi dt are not the cause of the overshoot.
PA3 (H-A against H-B). With WC_TRIFIX 3 on M2_S3_pert_N32 KCXL, H-A predicts
max(alpha) - 1 at least 10 times smaller than 2.62e-3, H-B predicts a fall by
less than a factor 2. A value between the two means that both contribute.
PA4. E_shape with WC_TRIFIX 7 lies within 2 per cent of the value of the same
row without the instrument. Falsifier: worse by more than 2 per cent.
PA5. E_mass with the standard phi and WC_TRIFIX 7 lies within 5 per cent of
the value of the same row without the instrument, because the mass error is the
accumulated divergence of phi, which the clip does not change. With solenoidal
phi it stays below 1e-10.

### A.6 Decision rule

If PA2 holds, the overshoot on perturbed meshes is caused by face volumes above
phi dt of OpenFOAM's flux integration on non-planar faces, for DAVOF and for
plicRDF alike. The remedy then belongs in `cutFaceAdvect` or in a class of
leia that replaces it, and whether it is reported upstream is Tomislav's
decision. No change of leia follows from this addendum.


## Addendum B: the correction of the triangle path without a clip (written 2026-12-15, committed and pushed 2026-12-25 before the jobs with WC_TRIFIX 8 and 11)

State after the first runs of job 58651253 (M2_S3_pert_N32, KCXL, 1 rank).
MEASURED: the whole-face path returns no face volume above phi dt in 666871
evaluations, the triangle path returns 1033 of 3210 above phi dt, largest
1.129 phi dt. With D1 and D2 corrected (WC_TRIFIX 3) the largest is 1.0131
phi dt and max(alpha) - 1 over the run is 3.06e-3 against 2.62e-3, so H-A is
falsified. With the clip alone (WC_TRIFIX 4) max(alpha) - 1 over the run is
6.7e-16.

DERIVED: line 287 of cutFaceAdvect.C gives the triangle t the flux
phi |S_t| / |S_f|. The triangles about x_f of a non-planar face have
sum_t |S_t| > |S_f|, because |S_f| is the magnitude of the sum of the triangle
area vectors. A face that is submerged during the whole step therefore
receives phi dt sum_t |S_t| / |S_f| > phi dt on the triangle path. The
correction with one statement is the flux phi |S_t| / sum_t |S_t|.

Instrument: bit 3 of WC_TRIFIX (value 8) applies this statement. WC_TRIFIX 11
is D1, D2 and this statement, without the clip.

Runs: 1 rank M2_S3_pert_N32 KCXL with 8 and 11, fan and PLIC6 with 11,
M2_D_pert_N32 KCXL and PLIC6 with 11, S3_N32 (hexahedral) KCXL with 11.
8 ranks M2_S3_pert_N64 KCXL, fan and PLIC6 with 11, M2_D_pert_N64 KCXL and
PLIC6 with 11.

Predictions.
PB1. With WC_TRIFIX 11 no evaluation of `timeIntegratedFaceFlux` returns a
volume above phi dt by more than 1e-10 relative, and max(alpha) - 1 over the
run lies below 1e-6 for every row and case of the runs above. Falsifier: a face
above, or max(alpha) - 1 above 1e-4.
PB2. With WC_TRIFIX 8 alone on M2_S3_pert_N32 KCXL faces above phi dt remain
(D1) and max(alpha) - 1 over the run stays above 1e-4.
PB3. E_shape with WC_TRIFIX 11 lies within 2 per cent of the value of the same
row without the instrument, and E_mass within 5 per cent.

Decision rule: if PB1 holds, the three statements (lines 287, 452, 464) are
the correction to propose for `cutFaceAdvect`, and the clip is not needed.

## Results

Every number of this section is in `REPORT-inv-warpedcut-tables.md` (sections named
T1 to T7 below), generated by `inv-warpedcut-scripts/wc_tab.py` from the job outputs.
Jobs: builds 58650305 (superseded, no scored run) and 58650462 (library md5 65374b39),
runs 58650639 (wc_j1, 1 rank), 58650640 (wc_j2, 8), 58650841 (wc_j3, 8), 58650842
(wc_j4, 8), timing 58650848 (wc_t1, 8), instrument build 58651243 (md5 db1beb02),
instrument runs 58651253 (wc_f1, 1) and 58651254 (wc_f2, 8). Solver md5 ff0180aa, main
library md5 dbf0bdea.

### R1. Q1: V(p) of OpenFOAM's cut on the cells that end at maxIter (MEASURED, T1 and T2)

Six cells of the first step of M2_S3_pert_N32 were printed. All six have alpha_k between
0.9937 and 0.99993, so their target lies near the wet end of the cell.

1. V(p) of OpenFOAM's cut is discontinuous at the vertex levels. Just inside the wet end
   it is below V_k by 1.5e-4 to 1.0e-3 V_k in all six cells, while the positioning takes
   V(pMin) = V_k. At the inner vertex levels it jumps by up to 1.6e-3 V_k in these cells,
   in both directions, and the largest jump over all exits of the run is 0.139 V_k. At
   the dry end V goes to 0 without a jump (1e-30). Between the levels V is not monotone:
   66 to 190 of 4000 uniform intervals show a rise, the largest between 1.0e-6 and
   1.4e-3 V_k. The two cuts differ by up to 1.0e-2 V_k inside the cell.
2. The fan cut has no rise in 4000 intervals in any of the six cells, a one-sided
   difference of at most 2.6e-10 V_k at every level (the slope over 2e-10 h), V = V_k at
   the wet end to round-off, and the bisection closes to 1.2e-16 to 5.5e-16 V_k.
3. Two of the six cells (6963, 10028) have no plane position with the target volume: the
   bisection on OpenFOAM's cut ends with a gap of 1.0e-3 and 3.0e-4 V_k at the wet end,
   which is the jump there. The positioning bisects 25 to 30 times and returns residuals
   of 7.2e-4 and 1.2e-4 V_k. The other four cells have a position (bisection gap
   1e-15 V_k), but the positioning converges linearly: 29 cubic steps and one Newton
   step, residual ratio per step 0.50 to 0.85, residual at the exit 3e-14 to 5.5e-6 V_k.
   DERIVED: the bracket keeps the wet end with the value V_k, which the cut does not
   have just inside, and every iterate stays on the same side of the root, so the
   interpolant through the stale end is wrong by the size of the wet-end jump at every
   step.
4. Classes of all maxIter exits (row Kd). M2_S3_pert_N32: 10642 exits of 433090
   positionings (2.46 %), endFull 3371 (31.7 %), endEmpty 0, innerJump 1413 (13.3 %),
   other 5858 (55.0 %), 8873 exit cells (83.4 %) have a vertex level where V rises,
   largest residual 3.5e-2 V_k, largest residual of the class other 2.0e-3 V_k.
   M2_S3_pert_N64: 102232 of 3580961 (2.85 %), endFull 50.8 %, innerJump 11.7 %, other
   37.5 %. M2_D_pert_N32, M2_D_pert_N64 and the two Co 0.2 cases: 2.40 to 2.61 %, the
   same three classes. The class endFull counts a target between V_k and the value just
   inside the wet end. Cell 6956 shows that such a cell can still have a position
   farther inside, because V is not monotone. The classes are therefore an upper bound of
   the no-root cases, not their count.
5. Which code: `cutCellPLIC::calcSubCell` with `cutFacePLIC::calcSubFace`,
   `cutFace::calcSubFaceCentreAndArea` and `cutCell::calcCellData` (item 3 of the
   derivation). The jump at a vertex level is the change of the point set of the
   sub-face, whose centre is taken from the fan about the average of its own points.
6. The polyhedral mesh is not free of it. M3_S3_poly_N32: 619 maxIter exits of 392628
   positionings (0.158 %), endFull 199, innerJump 48, other 372, largest residual
   9.7e-5 V_k, largest jump 7.3e-2 V_k. M3_S3_poly_N64: 9 of 3282488, largest residual
   3.2e-6 V_k. The exits are 16 (N 32) and about 10000 (N 64) times rarer than on the
   perturbed mesh, and the fan cut removes them (0 exits, cuts per positioning 4.09 to
   3.35 and 3.18 to 3.17). The warp of the polyhedral faces was not measured.

### R2. Q3: the separation (MEASURED, T3 and T4)

M2_S3_pert_N32, 1 rank, 288 steps. E_shape, E_mass, max(alpha) - 1 over the run:

| row | E_shape | E_mass | max(alpha) - 1 | maxIter exits | face-steps above abs(phi_f) dt |
|---|---|---|---|---|---|
| KCXL (Kd) | 2.97434e-3 | 1.6384e-6 | 2.62e-3 | 10642 | 25979 |
| KCXL + fan (F) | 2.96685e-3 | 1.7014e-6 | 3.06e-3 | 0 | 29050 |
| KCXL, solenoidal phi (S) | 2.96560e-3 | 1.44e-12 | 2.53e-3 | 10596 | 25795 |
| KCXL + fan, solenoidal phi (FS) | 2.95951e-3 | 1.23e-12 | 2.34e-3 | 0 | 29819 |
| PLIC6 (P6d) | 4.55336e-3 | 2.2090e-6 | 2.46e-3 | - | 26106 |
| PLIC6, solenoidal phi (P6S) | 4.53274e-3 | 9.6e-13 | 2.79e-3 | - | 25725 |

M2_S3_pert_N64, 8 ranks, 576 steps: KCXL 8.96327e-4, 6.743e-7, 5.50e-3. F 8.92975e-4,
6.843e-7, 5.26e-3. S 8.94834e-4, 5.2e-13, 5.50e-3. FS 8.92291e-4, 3.6e-13, 5.29e-3.
PLIC6 1.31857e-3, 6.587e-7, 4.86e-3. P6S 1.31666e-3, 3.3e-13, 7.98e-3.

1. Mass error. In every step of every row the change of sum_k alpha_k V_k equals the
   divergence source minus the boundary flux to 5.6e-17 or better. The sum of the
   divergence source over the run equals E_mass in all digits printed (KCXL N 32:
   -1.638366e-6 against -1.638367e-6). With solenoidal phi E_mass is the boundary flux
   (1.4e-12 at N 32, 5e-13 at N 64). The fan cut changes E_mass by a factor 1.04 and
   1.015. The mass error of both methods on the perturbed mesh is the accumulated
   discrete divergence of phi_f = U(x_f) . S_f, at most 0.19 (N 32) and 0.23 (N 64) of
   1/time in a liquid cell. It is a property of the initialisation of the case, not of
   the cell cut and not of the flux integration.
2. Overshoot. It stays with the fan cut (factor 1.17 and 0.96 of KCXL), with solenoidal
   phi (0.96 and 1.00), and plicRDF has the same size. No face carries more than
   abs(phi_f) dt on the planar meshes (S3_N32, D_N32, D_N64, M1_2D_N64) and on the
   polyhedral meshes, where max(alpha) - 1 is at round-off. Neither the cell cut nor the
   divergence of phi is the cause. The cause is in the flux integration (R4).

### R3. Verdicts on the predictions P0 to P7

- P0 HELD. The own library without a key and with the print keys reproduces the stored
  KCXL in the three E strings and in the md5 of all bounding lines on M2_S3_pert_N32,
  D_N32, S3_N32 and M2_S3_pert_N64, and also on M2_D_pert_N32, M2_D_pert_N64, the two
  Co 0.2 cases, D_N64, M1_2D_N64 and both polyhedral cases. PLIC6 with `advectDiag`
  reproduces the stored PLIC6 on three cases.
- P1 FALSIFIED at N 32, not held at N 64. The classes without a position are 45.0 % of
  the exits at N 32 (falsifier below 50 %) and 62.5 % at N 64 (predicted at least 90 %).
  endEmpty is 0 (held). endFull is the largest class at N 64 and not at N 32. The class
  other, a linear convergence that runs out of iterations, was not expected.
- P2 HELD. All six cells have a level jump above 1e-6 V_k and a wet-end difference above
  1e-6 V_k. The fan cut meets every bound (R1 item 2).
- P3 HELD. Largest per-step balance residual of all rows 5.6e-17 (bound 1e-13).
- P4 HELD. E_mass of F over Kd 1.04 (N 32) and 1.015 (N 64). Solenoidal rows 3.3e-13 to
  1.4e-12 (bound 1e-11).
- P5 HELD in the two statements that decide (fan 1.17 and 0.96, solenoidal 0.96 to
  1.64, all inside a factor 3, no falsifier fired, no face above abs(phi_f) dt on planar
  meshes). NOT HELD in two clauses. Attribution: 76.5 to 79.8 % of the cells that rise
  above 1 at N 32 have an inflow face above abs(phi_f) dt (predicted at least 80 %,
  falsifier below 30 %), and 56 % at N 64, where processor faces are not counted.
  Size: the largest relative excess of a face is 0.129 to 0.183 at N 32 and up to 0.234
  at N 64 (predicted 1e-3 to 5e-2). The size is explained in R4 (statement D1).
- P6 HELD except two clauses. On the six perturbed cases the fan row has 0 maxIter exits
  (KCXL 10642 to 514121), a largest residual of 1.0e-14 to 1.2e-14 V_k (KCXL 3.5e-2 to
  3.9e-2), 3.24 to 3.56 cuts per positioning (KCXL 8.46 to 8.80). E_shape over KCXL:
  0.9975, 1.0053, 0.9963, 0.9991, 1.0000, 0.9817, and below PLIC6 in all six (0.652 to
  0.846 of PLIC6). E_mass over KCXL 0.93 to 1.26. max(alpha) - 1 over KCXL 0.57 to 1.19.
  NOT HELD: the planes at the end are 4 to 9 % fewer than KCXL's (0.907 to 0.961,
  predicted within 5 %, outside in four of six cases). Time fan over KCXL on
  M2_S3_pert_N64: 0.708 (medians of three interleaved repeats 20.12 s and 28.40 s,
  ranges 19.34 to 20.76 and 27.49 to 28.68), below the predicted band 0.75 to 0.92 on
  the favourable side. Not predicted and worse: E_bound (the end value) of the fan row
  on M2_D_pert is 1.9 (N 32), 3.0 (N 64) and 2.6 (N 64, Co 0.2) times KCXL's, at the
  level of PLIC6 at N 64 (3.79e-3 against 1.25e-3 and 2.86e-3). Also not predicted:
  min(alpha) over the run of the fan row at N 32 is -3.5e-7 (KCXL -6.9e-17), at N 64
  -5.7e-6 (KCXL -5.3e-6, PLIC6 -4.9e-6).
- P7 HELD. S3_N32: E_shape equal to 1.1e-14 relative, 3.031 against 3.037 cuts. D_N32
  1.0063 of the stored 1-rank value and 1.0053 of the largest value of the rank band,
  M1_2D_N64 1.00005, D_N64 0.9979. Polyhedral: E_shape 1.00006 (N 32) and 1 + 1e-9
  (N 64) of KCXL, no exit, E_mass equal to 2e-4 relative. Time on D_N64 (planar): fan
  over KCXL 0.967 (37.70 s against 38.97 s, three interleaved repeats).

### R4. Addendum A: the statement of the flux integration that carries the overshoot (MEASURED, T7)

- PA0 HELD. With the instrument and WC_TRIFIX 0 the E strings and the bounding lines of
  M2_S3_pert_N32 (1 rank) and M2_S3_pert_N64 (8 ranks) equal the stored KCXL.
- PA1 HELD. On M2_S3_pert_N32 the whole-face path returns no volume above phi dt in
  666871 evaluations (largest exactly 1.000000 phi dt). The triangle path is taken by
  3210 evaluations (0.48 %), and 1033 of them return more than phi dt, the largest
  1.129 phi dt. At N 64: 32471 of 5.59 million evaluations, 12476 above, largest 1.218.
  On S3_N32, D_N32, D_N64 and M3_S3_poly_N32 the triangle path is never taken. With
  WC_TRIFIX 7 the hexahedral results are bit-identical to the stored KCXL, and E_shape
  of the polyhedral case changes by 1.4e-6 relative.
- PA3: H-A FALSIFIED. With D1 and D2 corrected (WC_TRIFIX 3) the largest face volume of
  the triangle path falls from 1.129 to 1.0131 phi dt, the number of faces above phi dt
  stays (1042), and max(alpha) - 1 over the run is 3.06e-3 against 2.62e-3 for KCXL,
  3.06e-3 against 3.06e-3 for the fan row, 2.64e-3 against 2.46e-3 for PLIC6, 5.33e-3
  against 5.50e-3 for KCXL at N 64. D2 alone (WC_TRIFIX 1) raises it to 5.7e-2, D1 alone
  (WC_TRIFIX 2) leaves it at 2.62e-3. The triangle evaluations of the original
  statements return up to 1.64 times abs(S_tri) dt, the corrected ones never more than
  1.000000.
- PA2 HELD at N 32 and for the deformation cases, missed by a factor 3 at N 64 for two
  rows. With WC_TRIFIX 7 max(alpha) - 1 over the run is 4.4e-16 (KCXL, fan, PLIC6 on
  M2_S3_pert_N32 and M2_D_pert_N32, also with solenoidal phi), 6.7e-16 (KCXL and PLIC6
  on M2_D_pert_N64), 4.4e-16 (fan), 1.1e-15 (KCXL on M2_S3_pert_N64 at Co 0.2), 1.1e-14
  (fan on M2_S3_pert_N64). On M2_S3_pert_N64 at Co 0.5 KCXL has 2.9e-6 and PLIC6 1.2e-6
  (predicted below 1e-6, falsifier 1e-4, without the instrument 5.50e-3 and 4.86e-3):
  one cell-step in 576 steps rises above 1 + 1e-9, and three face-steps carry more than
  abs(phi_f) dt by 3.9e-6 and 1.3e-6 relative after the step, although no evaluation
  returned more. Their origin is not identified (HYPOTHESIS: the redistribution of
  `boundFlux` at a processor patch). The clip alone (WC_TRIFIX 4) gives 6.7e-16 on
  M2_S3_pert_N32. E_bound at the end lies between 1.6e-16 and 5.3e-10 in all runs with
  WC_TRIFIX 7 on the perturbed meshes (without the instrument 5.4e-6 to 2.9e-3).
- PA4 HELD. E_shape with WC_TRIFIX 7 over the same row without the instrument: 0.9967
  to 1.0078 in the 15 runs on perturbed meshes.
- PA5 HELD for the shear case, FALSIFIED for the deformation case. Shear: E_mass ratio
  0.993 to 1.009, with solenoidal phi 1.3e-12 and 1.1e-12. Deformation: 1.024 (KCXL
  N 32), 1.48 (fan N 32), 1.18 (KCXL N 64), 0.87 (fan N 64), 0.93 (PLIC6 N 64). The
  balance still closes in every step. The prediction was badly posed: E_mass is the
  magnitude of a signed sum of min(alpha_k, 1) sum_f phi_f over the liquid cells, which
  depends on where the liquid is, so a change of the transport of this size changes it.

DERIVED from PA1 and PA3: the face volumes above phi dt come only from the triangle path
of `cutFaceAdvect::timeIntegratedFaceFlux`. After D1 and D2 are corrected the excess
that remains, up to 1.3 to 1.9 % of phi dt, is the statement of line 287,
phi_tri = phi abs(S_tri) / abs(S_f): the magnitudes of the triangles about x_f add up
to more than abs(S_f) on a non-planar face. This remaining excess, not D1 or D2,
carries the overshoot. A full cell has no capacity on its outflow faces, so
`boundFlux` cannot remove it. Addendum B tests the correction of line 287.

### R5. Addendum B: the correction of the triangle path without a clip (MEASURED, T7)

Instrument md5 00e825f3 (job 59771886), runs 59771949 (wc_g1, 1 rank) and 59771951
(wc_g2, 8 ranks). The gate with WC_TRIFIX 0 is again bit-identical to the stored KCXL
on M2_S3_pert_N32. The addendum was written on 2026-12-15 and committed and pushed on
2026-12-25 (6139b631), before the build and the runs.

- PB1 HELD in the evaluations, missed in max(alpha) - 1 for two of twelve runs. With
  WC_TRIFIX 11 no evaluation of `timeIntegratedFaceFlux` returns more than phi dt in any
  run (largest 1.000000 on both paths, 2665 to 31415 triangle-path evaluations per
  run). max(alpha) - 1 over the run is 4.4e-16 for KCXL, fan and PLIC6 on
  M2_S3_pert_N32 and M2_D_pert_N32, 6.7e-16, 8.3e-14 and 8.9e-16 on M2_D_pert_N64, and
  on M2_S3_pert_N64 (8 ranks) 3.1e-6 (KCXL), 4.9e-7 (fan) and 9.2e-6 (PLIC6), against
  5.50e-3, 5.26e-3 and 4.86e-3 without the instrument (predicted below 1e-6, falsifier
  1e-4). On this case 1, 2 and 6 cell-steps of 576 steps rise above 1 + 1e-9, and 3, 6
  and 18 face-steps carry more than abs(phi_f) dt after the step, by at most 1.5e-5
  relative. The clip (WC_TRIFIX 7) leaves the same residue (R4). Its source is outside
  the replaced function and is not identified.
- PB2 FALSIFIED in its second clause. With the statement of line 287 alone (WC_TRIFIX 8)
  15 triangle-path evaluations still return more than phi dt (largest 1.147, statement
  D1), but max(alpha) - 1 over the run is 4.4e-16 and no cell-step lies above 1 + 1e-9.
  The statement of line 287 alone carries the overshoot on M2_S3_pert_N32. The faces
  that D1 and D2 change are faces that the interface crosses during the step, whose
  downwind cells have capacity.
- PB3 HELD for E_shape, NOT HELD for E_mass on the deformation case. E_shape with
  WC_TRIFIX 11 over the same row without the instrument: 0.990 to 1.013 in the twelve
  runs. E_mass: 0.989 to 1.001 on the shear case, 0.89 to 1.27 on the deformation case.
  The clause repeats the badly posed PA5.

With WC_TRIFIX 11 the comparison of the rows stays as it is: E_shape of KCXL over PLIC6
0.654 (M2_S3_pert_N32), 0.851 (M2_D_pert_N32), 0.671 (M2_S3_pert_N64), 0.697
(M2_D_pert_N64), and of the fan row over PLIC6 0.652, 0.860, 0.670, 0.696.

### R6. Answers

Q1 (MEASURED). On non-planar faces the volume of OpenFOAM's cut as a function of the
plane position jumps at the vertex levels (up to 0.139 V_k, at the wet end 1.5e-4 to
1.0e-3 V_k in the printed cells) and is not monotone between them. The positioning
ends at maxIter either because the target lies in a jump (at most 45 % of the exits at
N 32 and 62.5 % at N 64) or because it converges linearly against a bracket end whose
assumed value V_k the cut does not have (55 % and 37.5 %).

Q2 (DERIVED, items 1 to 8 of the derivation, and A.1). V_k of OpenFOAM is the volume of
the polyhedron whose faces are the triangle fans about the face centres. Its cut by a
plane is continuous and monotone with dV/dp = -A. OpenFOAM's cut takes the centre of a
sub-face from the fan about the average of the sub-face's own points and is therefore
the cut of another body for every plane position. The mass balance of isoAdvection
does not contain the planes. `cutFaceAdvect` assumes on its triangle path that the
magnitudes of the triangles about x_f add up to abs(S_f).

Q3 (MEASURED). The mass error on the perturbed meshes is the accumulated discrete
divergence of phi_f = U(x_f) . S_f (balance closed to 5.6e-17 per step, E_mass 1e-12
with a solenoidal phi). The overshoot is the triangle path of
`cutFaceAdvect::timeIntegratedFaceFlux`, line 287 of cutFaceAdvect.C: with this one
statement corrected max(alpha) - 1 falls from 2.6e-3 to 4.4e-16 at N 32, and with the
three statements corrected it falls in twelve runs of KCXL, the fan row and PLIC6 from
values between 1.7e-3 and 9.1e-3 to values between 4.4e-16 and 9.2e-6. Neither is
caused by the cell cut.

Q4 (MEASURED). `cellCut fan` removes every maxIter exit on the six perturbed and the two
polyhedral cases, brings the cuts per positioning from 8.46 to 8.80 down to 3.24 to
3.56, keeps E_shape at 0.982 to 1.005 of KCXL and 0.652 to 0.846 of PLIC6, and runs in
0.708 of KCXL's time on M2_S3_pert_N64 (0.328 of PLIC6's) and 0.967 on D_N64. Its end
normal error (mean abs(n - n_exact)) is 0.93 to 1.03 of KCXL's and 0.73 to 0.97 of
PLIC6's on the six perturbed cases. It does
not change the mass error or the overshoot, it ends with 4 to 9 % fewer planes, and its
E_bound on M2_D_pert is 1.9 to 3.0 times KCXL's as long as the flux integration is not
corrected.

### R7. Recommendation (the decisions are Tomislav's)

1. `cellCut fan` is a candidate for the row on meshes with non-planar faces. Against the
   goal "same or lower errors, lower CPU hours": E_shape equal within 2 %, time 0.71 of
   KCXL on the perturbed mesh and 0.97 on the planar mesh at 8 ranks, positioning exact
   to 1e-14 V_k. Open before a default: the rank dependence of the row (1, 2, 4, 8 ranks
   on one case was not run), the cause of the 4 to 9 % fewer planes at the end, and
   E_bound on M2_D_pert together with the corrected flux integration (with WC_TRIFIX 7
   and 11 it is 2.2e-16).
2. The verification cases on meshes with non-planar faces should take phi from the
   vector potential (`davofInitShearFlow3D -solenoidal` of this branch for the shear
   flow, a twin for the deformation flow is not written). Until then E_mass of the M2
   cases measures the initialisation of phi for every row.
3. The three statements of `cutFaceAdvect.C` (lines 287, 452, 464) are defects of
   OpenFOAM v2606 that act on plicRDF and on DAVOF alike. max(alpha) - 1 and E_bound of
   every M2 row measured so far are line 287. Whether this is reported upstream, and
   whether leia carries a corrected class until then, needs Tomislav. The test
   instrument of this branch is not a remedy: it is loaded with LD_PRELOAD and evaluates
   every triangle twice.

### R8. Unclosed points

1. The source of the 3 to 18 face-steps above abs(phi_f) dt and of max(alpha) - 1 of
   4.9e-7 to 9.2e-6 that remain on M2_S3_pert_N64 at 8 ranks with WC_TRIFIX 7 and 11.
   HYPOTHESIS: `isoAdvection::boundFlux` at a processor patch, or the overload
   `timeIntegratedFaceFlux(faceI, times, ...)` (cutFaceAdvect.C 334 to 378), which the
   instrument does not replace. The case was not run on 1 rank.
2. Why the fan row ends with 4 to 9 % fewer planes than KCXL.
3. min(alpha) over the run: -3.5e-7 to -1.3e-6 for the fan row at N 32 (KCXL -7e-17),
   -4.9e-6 to -5.7e-6 for all three rows on M2_S3_pert_N64, down to -2.0e-5 for PLIC6
   with WC_TRIFIX 11. Not examined.
4. The rank dependence of `cellCut fan` (not run).
5. E_bound of the fan row on M2_D_pert without the correction of the flux integration
   (1.9 to 3.0 times KCXL's). Not examined.
6. With the corrected flux integration KCXL has more maxIter exits (113831 against
   102232 on M2_S3_pert_N64). Not examined.
7. The warp of the faces of the polyhedral meshes was not measured. On them the triangle
   path is never taken and the exits are 16 to 10000 times rarer.
8. The class endFull counts some cells that have a position farther inside (cell 6956).
   The share of the exits without any position is therefore bounded from above only.
9. The scalar face fraction abs(A_sub) / abs(S_f) of the predictor on warped faces
   (item 4 of the derivation) was not changed and not measured.
10. A plane-translation case on a perturbed mesh under isoAdvector does not exist in the
    clone and was not run.
11. A solenoidal phi for the deformation flow is not written, so the rows S exist for
    the shear flow only.
12. Whether the current OpenFOAM development line still has the three statements was not
    checked.
13. The positioning on OpenFOAM's cut was not made robust (bracket end from the value
    just inside the wet end), because the fan cut removes the cause.

### R9. Errors of my own

1. The library md5 65374b39 was built from the working tree before the commit b906bd22.
   Its version stamp reads d23536e4-dirty. The sources are those of the commit.
2. The first build (58650305) was superseded before any scored run.
3. P1 was wrong at N 32 (falsifier fired). Two clauses of P5 (attribution, size of the
   excess) and the planes clause of P6 did not hold. PA5 and the E_mass clause of PB3
   were badly posed for the deformation case. H-A, which I held more likely, was
   falsified, and PB2 was falsified in its second clause.
4. The header of Addendum B first carried the date of writing (2026-12-15) as the date
   of pre-registration. It was committed on 2026-12-25, before its runs. The header is
   corrected.
5. The timing job 58650848 ran on the node of my jobs 58650841 and 58650842 during its
   first minutes, on a node with a load of 190 to 276 on 192 cores. The three repeats of
   each row differ by at most 7.3 %.
6. The first table header named 1e-9 V_k for the residual threshold of `advectDiag`. The
   code uses 1e-10.


## Addendum C: the corrected flux integration as library code, the solenoidal phi of the deformation flow (code task, brief_code_fluxfix.md)

Written 2026-12-25 after Tomislav's decisions on the report above (all four points of the recommendation approved), committed and pushed before the first scored job of this addendum. The task is code, not a new investigation. The gates below decide whether the code may be cherry-picked. The test instrument applications/test/wcCutFaceAdvectFix stays on this branch as it is.

### C.0 What is gated

Two code commits on d23536e4 + b906bd22 (branch davof-inv-warpedcut, on top of the documentation commits).

1. 16f42b16, key `isoFluxIntegration openfoam|corrected` of the alpha solver dictionary (system/fvSolution, solvers."alpha.water.*"), default `openfoam`, read in the constructor of `isoAdvectorScheme`. `corrected` changes lines 287, 452 and 464 of OpenFOAM v2606 `src/transportModels/geometricVoF/cellCuts/cutFace/cutFaceAdvect.C` and nothing else. New files `src/davof/advection/davofCutFaceAdvect.{H,C}` and `davofIsoAdvectionCorrected.{H,C}`.
   - The name is not `fluxIntegration`, as the brief suggested, because `davofSweptAdvection.C` (lines 162 and 476) reads `fluxIntegration prism|sweptFaceCells` from the same dictionary and every case dictionary of the standing matrix carries `fluxIntegration sweptFaceCells` (MEASURED by grep and in the stored system/fvSolution).
   - Route (DERIVED from isoAdvection.H of v2606): `isoAdvection` holds `cutFaceAdvect advectFace_` as a private member object and calls it from the private, non-virtual `timeIntegratedFlux()`. A corrected class can therefore neither be passed in nor reached by derivation. The public member template `isoAdvection::advect<SpType, SuType>` is specialised for the argument type `davofCorrectedFlux`. The specialisation is a member of `isoAdvection`, it works on the same object and calls the same bounding functions of libgeometricVoF. Copied from OpenFOAM-v2606: `isoAdvection::timeIntegratedFlux()` (isoAdvection.C 241-421), `isoAdvection::advect` (isoAdvectionTemplates.C 429-515), `cutFaceAdvect::timeIntegratedArea(fPts, pTimes, dt, magSf, Un0)` (cutFaceAdvect.C 381-517) and the arrival times and the triangle path of `cutFaceAdvect::timeIntegratedFaceFlux` (cutFaceAdvect.C 227-260 and 266-299). The alternative is a copy of the whole class (1670 lines) with a second object in the registry.
   - With `advectDiag true` and `isoFluxIntegration corrected` the line `FLUXINT triangleFaces <n>` per step gives the number of faces integrated on the triangle path since the start of the run.
2. 1bc8a266, application `davofInitDeformationFlow3D [-solenoidal]`, the twin of `davofInitShearFlow3D -solenoidal` for the case isoDeformation3D. The library and the solver are not changed by it.
   - How the case sets the flow today (MEASURED in the stored dictionaries and in davofAdvectorFoam.C): system/fvSolution has the dictionary `setFlow` (mode vortex3D, scale cosine, period 2 T). The solver executes OpenFOAM's `functionObjects::setFlow` in every step at the half-step time, which sets U at the cell centres and phi_f = U(x_f) . S_f times the factor.
   - The solenoidal route uses the mechanism of the shear cases, which exists in the solver: without the dictionary `setFlow` and with `spirallingFlow T` in the dictionary `isoAdvector`, davofAdvectorFoam applies cos(pi (t + dt/2) / T) to the U and phi read at t = 0. The run script removes the dictionary `setFlow` and adds `spirallingFlow 3` (init modes dstd and dsol of cg.sbatch).
   - Vector potential (DERIVED, in the file header with the check): A = (1/pi) sin^2(pi x) (0, -sin(2 pi y) sin^2(pi z), sin^2(pi y) sin(2 pi z)).
   - 2D shear flow: `davofInitVortex2D` has no such option and needs none. It sets phi_f from the stream function at the face's points (line integral of (0, psi, 0) around the face), which sums to zero in every cell of any mesh extruded along y (DERIVED from its source, lines 93 to 103).

Binaries: the library is built from the committed tree by job 59774872. Its md5 is recorded in section C.7 and pinned in every run (OWNMD5). Main library dbf0bdea, solver ff0180aa as before.

### C.1 Gate GA: key absent or `openfoam` is bit-identical to the main binaries

Cases and ranks: S3_N32 hex (1), D_N64 (8), M1_2D_N64 Co 0.5 (8), M2_S3_pert_N32 (1), M3_S3_poly_N32 (1). Rows KCXL and PLIC6. Three runs per case and row in the same job: main binaries (dbf0bdea), own library without the key, own library with `isoFluxIntegration openfoam`.

PASS if in all 20 own runs the printed E_shape, E_mass, E_bound (17 significant digits) and the md5 of all lines "After conservative bounding" of the log (min(alpha) and max(alpha) - 1 of every step) are equal to those of the main run of the same job. The main run is also compared with the stored run (information: the stored PLIC6 runs come from older libraries).

### C.2 Gate GB: `corrected` on planar-faced cases

Cases S3_N32 hex (1), D_N64 (8), M1_2D_N64 (8), M3_S3_poly_N32 (1), rows KCXL and PLIC6, keys `isoFluxIntegration corrected` and `advectDiag true`.

PASS if the last line FLUXINT gives triangleFaces 0 and E and the bounding lines are equal to the main run of GA.

Prediction PC1 (DERIVED for the hexahedral cases: on a planar convex face the arrival times are a linear function, which changes direction at most twice around the face. MEASURED with the instrument: triangleCalls 0 on S3_N32 hex, D_N32, D_N64 and on M3_S3_poly_N32 with mode 7): triangleFaces 0 in all 8 runs. If the polyhedral case shows a count above zero its faces are not planar, the run is then not expected to be identical, and the count and the differences are reported.

### C.3 Gate GC: `corrected` equals the instrument's mode 11

Cases M2_S3_pert_N32 (1 rank), M2_D_pert_N32 (1), M2_S3_pert_N64 (8). Rows KCXL, KCXL + `cellCut fan`, PLIC6. Keys `isoFluxIntegration corrected`, `advectDiag true`. Reference: the runs of jobs 59771949 and 59771951 with LD_PRELOAD and WC_TRIFIX=11 (directories g1/S3p32_{K,F,P}_m11, g1/Dp32_{K,F,P}_m11, g2/S3p64_{K,F,P}_m11).

PASS if E_shape, E_mass, E_bound are equal in every printed digit and the md5 of all lines "After conservative bounding" is equal (this contains min(alpha) and max(alpha) - 1 of every step, which is stronger than the extremes over the run).

Prediction PC2 (DERIVED: the copied functions carry the statements of OpenFOAM in the same order, the three corrected statements are those of the instrument): equal in all 9 runs. If a run is not equal the cause is found before anything else. A different operation order is a reason, a different result of the three statements is a defect.

### C.4 Side question SQ: is the residue on M2_S3_pert_N64 at 8 ranks a processor-patch effect

Known (R9 above, MEASURED): with mode 11 at 8 ranks max(alpha) - 1 over the run is 3.14e-6 (KCXL), 4.88e-7 (fan), 9.16e-6 (PLIC6) with 1 to 6 cell-steps above 1 + 1e-9 and 3 to 18 face-steps above |phi_f| dt, although no evaluation of the face integration returns above phi dt.

Runs: M2_S3_pert_N64 with `isoFluxIntegration corrected` and `advectDiag true`, KCXL and PLIC6, on 1 rank (job s1) and on 2 and 4 ranks (job s2). At most three jobs for this question.

Decision rule: if on 1 rank max(alpha) - 1 over the run is below 1e-12 and cellStepsAbove1 and facesAbovePhi are 0 in both rows, while they are not at 2, 4 or 8 ranks, the residue is a processor-patch effect and the function is to be named. If the residue is present on 1 rank it is not a processor-patch effect.

HYPOTHESIS H-C1: absent on 1 rank.

Excluded before any run (MEASURED by grep over OpenFOAM-v2606/src): the overload `cutFaceAdvect::timeIntegratedFaceFlux(faceI, times, Un0, dt, phi, magSf)` (cutFaceAdvect.C 334-378) has no caller. The only callers of `timeIntegratedFaceFlux` are isoAdvection.C lines 337 and 387, both the overload with (x0, n0). The second hypothesis of R9 is therefore void.

### C.5 Gate GD: solenoidal phi of the deformation flow

GD1, hexahedral mesh (D_N32, D_N64): `davofInitDeformationFlow3D -solenoidal` prints max |phi_sol - U(x_f) . S_f| / max |phi_sol|.
Prediction PC3 (DERIVED: U(x_f) . S_f is the midpoint rule of the face flux, relative error h^2 (u_yy + u_zz)/(24 u) = pi^2 h^2/3 for this field): between 1e-3 and 4e-3 at N32 (pi^2 h^2/3 = 3.2e-3), smaller by a factor 4.0 +- 0.2 at N64. Without the option max |sum_f phi_f| / V_k on the hexahedral mesh is at round-off (DERIVED: sin^2(pi x+) - sin^2(pi x-) = sin(2 pi x_c) sin(pi h) for each direction, the three contributions are (2 - 1 - 1) times the same product).

GD2, D_N32 KCXL on 1 rank, three runs: (i) the utility without the option and `spirallingFlow 3` (init dstd), (ii) with -solenoidal (init dsol), reference the stored run roundKCXL/a4/D_N32_KCXL_np1 (setFlow).
PASS (i): E_shape equal to the stored run in at least 8 significant digits (the time factor is evaluated by a different expression, cos(pi (t + dt/2)/T) instead of setFlow's cosine function of period 2 T, so bit-identity is not required). This shows that the route without setFlow reproduces the case.
PASS (ii): E_shape of KCXL inside the rank band of D_N32, 6.56623e-3 to 6.62669e-3 (stored np 1, 2, 4, 8).
Prediction PC4 (HYPOTHESIS, the solenoidal flux differs from the present one by 3e-3 relative, which is a real change of the transported field): inside the band. If outside, the relative distance to the band is reported and the main session decides.

GD3, M2_D_pert_N32 (1 rank) and M2_D_pert_N64 (8 ranks), rows KCXL, KCXL + `cellCut fan`, PLIC6, init dsol, each with `isoFluxIntegration openfoam` and `corrected`, plus one run KCXL N32 with init dstd (the present flux through the new route).
PASS: max over cells of |sum_f phi_f| / V_k printed by the utility below 1e-11 with -solenoidal (the value without the option is printed for comparison).
Prediction PC5 (DERIVED from R3 above: E_mass is the accumulated divergence source dt sum_k min(alpha_k, 1) sum_f phi_f): |E_mass| below 1e-10 in all 12 runs with -solenoidal (the shear case gave 1.44e-12). For comparison E_mass with the present flux: KCXL 6.77e-6 (N32), 1.72e-6 (N64).
Prediction PC6 (DERIVED from R8 and R9): with `openfoam` the overshoot max(alpha) - 1 stays (triangle path). With `corrected` it is below 1e-12 on 1 rank.

### C.6 Jobs

cg.sbatch (from wcf.sbatch, without the preload, with the reference directory as a field and the init modes dstd and dsol). At most 3 jobs at a time: h1 (GA and GB, the 1-rank cases), h2 (GA and GB, the 8-rank cases), h3 (GC), then s1, s2 (SQ) and d1 (GD). No timing claim is made in this addendum.

### C.7 Binaries of this addendum

Job 59774872 (COMPLETED, 30 s) built from the committed tree 1bc8a266 (stamp davof-iso-2026-12-12-14-g1bc8a266, no -dirty, no compiler warning): libleiaDavof.so md5 ef9ede00 (main dbf0bdea), davofInitDeformationFlow3D 69e0bc49, davofAdvectorFoam ff0180aa (the copy of the main binary, unchanged), davofInitShearFlow3D b8477c3b (unchanged).

### C.8 Two further jobs, pre-registered 2026-12-25 after the jobs h1, h2, h3, s1, s2 and d1 were read

What was read before this section was written (MEASURED, the numbers are in the results below): the residue of
`corrected` on M2_S3_pert_N64 is present on 1, 2, 4 and 8 ranks in the row KCXL (max(alpha) - 1 between 3.11e-06
and 3.14e-06, one cell step, 3 faces). In the row PLIC6 it is 2.78e-03 on 1 rank, 9.3e-14 on 2 ranks, 2.99e-04 on
4 ranks and 9.16e-06 on 8 ranks. H-C1 is refuted. The counters of the test instrument in the stored runs of mode 11
(8 ranks) show no face whose volume returned by `cutFaceAdvect::timeIntegratedFaceFlux` lies outside the interval
between 0 and phi_f dt by more than 1e-10 relative (5.6e6 faces on the path of the whole face, 31415 on the
triangle path). The first cell above 1 of PLIC6 on 1 rank (step 57) has a negative sum of phi_f and no face
above phi_f dt. All these runs use the point-wise phi of the case (max |sum_f phi_f|/V_k = 0.23).

**Job s3 (third and last job of the side question).** M2_S3_pert_N64 with `davofInitShearFlow3D -solenoidal` and
`isoFluxIntegration corrected`: KCXL on 1 and 8 ranks, KCXL with `cellCut fan` on 8 ranks, PLIC6 on 1, 4 and 8
ranks. This is the configuration of the paper after Tomislav's decisions (2) and (3).

HYPOTHESIS H-C2: the residue needs the divergence of phi. Prediction: max(alpha) - 1 below 1e-12, no face above
phi_f dt and no cell step above 1 in all six runs. Basis: the three rows on M2_D_pert_N64 with the solenoidal phi
and `corrected` (job d1, 8 ranks) have max(alpha) - 1 at most 6.7e-16. If a run of s3 shows the residue, H-C2 is
refuted and the residue is a property of the bounding of bounded face fluxes that this investigation does not
locate. In both cases the answer to the brief's question is the one measured in s1 and s2: the residue is not an
effect of the processor patches.

**Job p1 (check of the upstream patch).** The patched `cutFaceAdvect.C` of `pbuild.sbatch` (OpenFOAM v2606 source
with the four hunks, compiled alone into `libwcPatchedCutFaceAdvect.so`, md5 53ceeba3) is loaded with LD_PRELOAD,
key `isoFluxIntegration` absent. Runs: PLIC6 and KCXL on M2_S3_pert_N32 (1 rank), PLIC6 on M2_D_pert_N32 (1 rank),
PLIC6 on M2_S3_pert_N64 (8 ranks), PLIC6 on S3_N32 hexahedral (1 rank).

Prediction PC7 (DERIVED: the patch changes the same three statements as `corrected`): the four runs on the
perturbed meshes are equal to the runs of `corrected` (job h3) in every printed digit of E_shape, E_mass, E_bound
and in all bounding lines. The hexahedral run is equal to the stored run. If a run is not equal, the patch file is
not handed over before the cause is known.

## Results of Addendum C (2026-12-25)

All numbers are in section 8 of `REPORT-inv-warpedcut-tables.md` (generated). Jobs: 59774872 (build), 59775064,
59775065, 59775066 (h1, h2, h3: gates GA, GB, GC), 59775481 (patch build), 59775537, 59775538, 59776742 (s1, s2,
s3: side question), 59775539 (d1: gate GD), 59776743 (p1: patch check). All COMPLETED. No timing claim is made in
this addendum.

### R10. The code

Three commits hold the code. They apply in this order with `git cherry-pick -x` on `origin/davof-iso-locate`
(d23536e4) without a conflict, and the tree that results is equal to this branch in `src`,
`applications/utilities` and `applications/solvers` (MEASURED in a temporary worktree of this clone, which was
removed afterwards).

1. b906bd22: keys `cellCut openfoam|fan`, `positioningExitDiag`, `positioningScanCells`, `advectDiag`, option
   `davofInitShearFlow3D -solenoidal`.
2. 16f42b16: key `isoFluxIntegration openfoam|corrected`.
3. 1bc8a266: utility `davofInitDeformationFlow3D` with the option `-solenoidal`.

The library of this clone, md5 ef9ede00, was built from the committed tree 1bc8a266 (job 59774872, no warning).

**`isoFluxIntegration openfoam|corrected`** is read from the solver dictionary of the volume fraction
(`system/fvSolution`, `solvers."alpha.water.*"`) where `isoAdvectorScheme` is constructed. Default `openfoam`.
It acts on every reconstruction that is advected by `isoAdvectorScheme` (plicRDF and every DAVOF row). The name
differs from the one the brief suggests because `fluxIntegration prism|sweptFaceCells` is already read from the
same dictionary by `davofSweptAdvection` and every case of the matrix carries it.

Route (DERIVED from the headers of OpenFOAM v2606): `isoAdvection` holds a private `cutFaceAdvect advectFace_`
and calls `advectFace_.timeIntegratedFaceFlux` from the private, non-virtual `timeIntegratedFlux()`. Neither can
be replaced by a derived class. `isoAdvection::advect<SpType, SuType>` is a public member template. leia defines
the explicit specialisation `isoAdvection::advect<davofCorrectedFlux, davofCorrectedFlux>`, which is a member of
`isoAdvection` and reaches its private data. Its body is a copy of `advect` (isoAdvectionTemplates.C lines 429 to
515) and of `timeIntegratedFlux` (isoAdvection.C lines 241 to 421) in which `advectFace_` is replaced by a
`davofCutFaceAdvect`. `davofCutFaceAdvect` is derived from `cutFaceAdvect`. Its `timeIntegratedFaceFlux` computes
the arrival times and the number of direction changes as OpenFOAM does (cutFaceAdvect.C lines 227 to 260). A face
with more than two changes goes to the triangle path with the three corrected statements (copy of lines 266 to
299 and 381 to 517). Every other face is handed to `cutFaceAdvect::timeIntegratedFaceFlux` unchanged. About 270
lines of OpenFOAM are copied in place of the 1670 lines of the two classes. With `advectDiag true` the line
`FLUXINT triangleFaces <n>` prints the number of faces on the triangle path since the start of the run.

### R11. Gates GA, GB, GC (MEASURED, tables 8.1 to 8.3)

- GA: key absent and `isoFluxIntegration openfoam` are equal to the main binaries (library dbf0bdea) in E_shape,
  E_mass, E_bound (17 digits) and in min(alpha) and max(alpha) - 1 of every step, in 20 of 20 runs (S3_N32
  hexahedral, M2_S3_pert_N32, M3_S3_poly_N32 on 1 rank, D_N64 and M1_2D_N64 on 8 ranks, KCXL and PLIC6). The 10
  runs with the main binaries are equal to the stored runs.
- GB: `corrected` on the planar-faced cases (S3_N32 hexahedral, M3_S3_poly_N32, D_N64, M1_2D_N64, both rows) is
  equal to the main run in 8 of 8 runs. The count of triangle faces is 0 in all 8.
- GC: `corrected` is equal to the test instrument with WC_TRIFIX=11 in 9 of 9 runs (M2_S3_pert_N32 and
  M2_D_pert_N32 on 1 rank, M2_S3_pert_N64 on 8 ranks, KCXL, KCXL with `cellCut fan`, PLIC6), in E_shape, E_mass,
  E_bound and in every bounding line.

### R12. Side question: the residue on M2_S3_pert_N64 (MEASURED, table 8.4)

The residue is not an effect of the processor patches.

- KCXL with `corrected` and the point-wise phi: max(alpha) - 1 over the run is 3.1194e-06 on 1 rank, 3.11372e-06
  on 2, 3.14463e-06 on 4 and 3.14441e-06 on 8 ranks. In each run it is one cell step and 3 faces.
- PLIC6 with `corrected` and the point-wise phi: 2.78142e-03 on 1 rank (32404 cell steps above 1 in 115 steps),
  9.34808e-14 on 2 ranks, 2.98583e-04 on 4 ranks, 9.15798e-06 on 8 ranks. The value on 1 rank is the largest.
  The first cell above 1 on 1 rank appears at step 57: one cell that was not full before, with a negative sum
  of phi_f, 2.7814e-03 above 1 after the six bounding passes, and no face above phi_f dt in that step. The faces
  above phi_f dt of the later steps follow it (redistribution by the bounding).
- The function `cutFaceAdvect::timeIntegratedFaceFlux` does not produce it: in the stored runs of the test
  instrument with WC_TRIFIX=11 (8 ranks) no face of 5.6e6 on the path of the whole face and of 31415 on the
  triangle path returns a volume outside the interval between 0 and phi_f dt by more than 1e-10 relative, in all
  three rows.
- The overload `timeIntegratedFaceFlux(faceI, times, ...)` (cutFaceAdvect.C lines 334 to 378) has no caller in
  `src` of OpenFOAM v2606.
- The divergence of phi is not needed (job s3, `davofInitShearFlow3D -solenoidal`, max |sum_f phi_f|/V_k =
  6.2e-13, with `corrected`): PLIC6 has 1.29125e-06 on 1 rank (34 cell steps), 1.3664e-05 on 4 ranks (666 cell
  steps), 9.51292e-05 on 8 ranks (3 cell steps). KCXL with `cellCut fan` has 5.07943e-07 on 8 ranks (one cell
  step). KCXL has 8.88178e-16 on 1 and on 8 ranks. H-C2 is refuted for PLIC6 and for the fan row. For KCXL two
  runs without an event do not show that the event cannot occur, since the runs with the point-wise phi had one
  event each.
- min(alpha) lies between -3.5e-06 and -2.1e-05 in all these runs. The stored runs on the hexahedral mesh of the
  same resolution and Courant number show the same size: S3_N64 at Co 0.5, PLIC6 -1.43464e-05 (2, 4 and 8
  ranks), KCXL -1.75069e-05 with max(alpha) - 1 = 6.68771e-06 (8 ranks). The undershoot and the overshoot of
  KCXL are therefore not a property of the non-planar faces. The overshoot of PLIC6 on the perturbed mesh has no
  counterpart on the hexahedral mesh (1.11e-15).

What is excluded: the processor patches (`syncProcPatches`, `boundFlux` at a processor patch), the face flux
function and its unused overload, the divergence of phi. What is left (HYPOTHESIS, not tested): face volumes that
are each inside their interval overfill a cell, and the bounding of `limitFluxes` and `boundFlux` with
`nAlphaBounds 6` does not remove the excess of that cell. The three jobs of this question are spent.

Consequence for the round of the main session (DERIVED from the above): on M2_S3_pert_N64 the value max(alpha) - 1
of PLIC6 with `corrected` changes by ten orders of magnitude with the rank count (9.3e-14 to 2.8e-03 with the
point-wise phi, 1.3e-06 to 9.5e-05 with the solenoidal phi). One run per row does not characterise it. E_bound at
the end is at most 2.5e-09 in all of them.

### R13. Gate GD: `davofInitDeformationFlow3D` (MEASURED, table 8.5)

- Hexahedral mesh, `-solenoidal` against U(x_f) . S_f: max |phi_f - U(x_f) . S_f| / max |phi_f| is 3.21896e-03
  at N32 and 8.03578e-04 at N64 (factor 4.006). PC3 holds (pi^2 h^2/3 = 3.213e-03 at N32). On the perturbed mesh
  the ratio is 4.81216e-03 at N32 and 2.50820e-03 at N64 (factor 1.92, not predicted).
- max |sum_f phi_f|/V_k with `-solenoidal`: 9.9e-14 (D_N32), 4.5e-13 (D_N64), 1.5e-13 (M2_D_pert_N32), 6.9e-13
  (M2_D_pert_N64). Without the option it is 3.9e-14 on D_N32 and 0.496 on M2_D_pert_N32.
- E_mass with `-solenoidal` is between 1.4e-16 and 5.4e-16 in all 14 runs (two hexahedral, twelve perturbed). PC5
  holds. The stored runs with the point-wise phi have 7.58e-06 (KCXL) and 9.03e-06 (PLIC6) at N32, 1.55e-06 and
  2.09e-06 at N64.
- With `-solenoidal` and `isoFluxIntegration openfoam` the overshoot stays: max(alpha) - 1 is 1.67651e-03 (KCXL
  and fan) and 9.28117e-03 (PLIC6) at N32, 9.21298e-03, 5.26354e-03 and 7.45201e-03 at N64, and E_bound at N64 is
  4.31e-03, 3.36e-03 and 1.78e-03. With `corrected` max(alpha) - 1 is at most 6.7e-16 in all six runs (N32 on 1
  rank, N64 on 8 ranks), no face is above phi_f dt and no cell step is above 1. PC6 holds. The solenoidal phi
  removes the mass error and the corrected flux integration removes the overshoot. Neither does the work of the
  other.
- E_shape with both corrections against the stored run of the same row: M2_D_pert_N32 KCXL 6.75074e-03 (ratio
  1.0037), PLIC6 7.96050e-03 (0.9964), fan 6.74181e-03. M2_D_pert_N64 KCXL 2.18815e-03 (0.9853), PLIC6
  3.11607e-03 (0.9928), fan 2.14659e-03.

The two criteria on D_N32 failed as posed.

- Criterion (i), the utility without the option against the stored run with `setFlow`, equal in 8 digits: not
  met. E_shape is 6.67974e-03 against 6.61999e-03 (ratio 1.0090). The lines "t = ..., sum(alpha*V) = ..." of the
  two solver logs are equal in every printed digit for the first 32 of 480 steps and differ in the last digit at
  step 33. The numbers of interface cells are equal for the first 341 reconstructions. E_shape at the write times
  0.75, 1.5 and 2.25 agrees in 11 or more digits. The same holds on M2_D_pert_N32 (first difference at step 33,
  E_shape 6.75964e-03 against 6.72608e-03, E_mass 8.92e-06 against 7.58e-06). The two routes therefore apply the
  same flux up to round-off, and the end value of this case amplifies a difference of round-off size to 0.5 to
  0.9 % of E_shape (MEASURED). The cause of the round-off difference is the time factor, which `setFlow` takes
  from a `Function1` and the solver computes as cos(pi (t + dt/2)/T) (HYPOTHESIS, not checked statement by
  statement). The criterion was badly posed: a case with this sensitivity cannot be equal in 8 digits after 480
  steps.
- PC4, `-solenoidal` inside the rank band of the stored KCXL runs (6.56623e-03 to 6.62669e-03): not met. E_shape
  is 6.47891e-03, which is 1.33 % below the lower end. The run without the option lies 0.80 % above the upper
  end, with a flux that is equal to the stored one up to round-off. The band of the rank counts (0.9 % wide)
  therefore understates the sensitivity of this case, and a distance of 1.33 % cannot be told from it with one
  run. On D_N64 (8 ranks) E_shape is 2.10274e-03 against the stored 2.05579e-03 (ratio 1.0228). A rank band at
  N64 is not known to me. The decision is the main session's.

Recipe for a case of `isoDeformation3D` (the template is not changed by this branch): remove the dictionary
`setFlow` from `system/fvSolution`, add `spirallingFlow 3;` to the dictionary `isoAdvector`, run
`davofInitDeformationFlow3D -solenoidal` after `davofInitFields` and before `decomposePar`. The solver then
multiplies the phi and U of the utility by cos(pi (t + dt/2)/T), as it does for the shear cases.

`davofInitVortex2D` has no such option and needs none (DERIVED from its source, lines 93 to 103): its phi_f is
already the difference of the stream function around the face, which is divergence-free on every mesh that is
extruded along y.

### R14. The patch for the upstream report (MEASURED, table 8.6)

`docs/davof/inv-warpedcut-scripts/cutFaceAdvect-v2606.patch` is a unified diff of
`src/transportModels/geometricVoF/cellCuts/cutFace/cutFaceAdvect.C` against OpenFOAM-v2606 (md5 of the installed
file 6a10303db2f92ecc0186d857f986ebdf, 999 lines), to be applied with `patch -p1` in the OpenFOAM directory. It
has four hunks, 18 added and 3 removed lines. The three statements are lines 287, 452 and 464. The fourth hunk
(after line 272) computes the sum of the triangle magnitudes that the corrected line 287 divides by. Applied to
the installed file with patch(1) it gives the file that was compiled (round trip equal). The patched file,
compiled alone and loaded with LD_PRELOAD (md5 53ceeba3), gives the results of `isoFluxIntegration corrected` in
every printed digit in 4 of 4 runs on the perturbed meshes and the stored result on the hexahedral mesh. PC7
holds.

Smallest reproduction: plicRDF of OpenFOAM v2606 with `nAlphaBounds 6`, 3D shear flow, M2_S3_pert_N32 (32768
cells), 1 rank, 288 steps, Co 0.5. As it is: max(alpha) - 1 = 2.46065e-03, E_bound 6.78837e-04, E_mass
2.20905e-06, E_shape 4.55336e-03. With the patch: max(alpha) - 1 = 4.44089e-16, E_bound 6.62408e-14, E_mass
2.20838e-06, E_shape 4.54867e-03, min(alpha) -5.41619e-07.

### R15. Verdicts on the predictions of Addendum C

| prediction | verdict |
|---|---|
| PC1 (triangle faces 0 on planar-faced cases) | holds, 8 of 8 |
| PC2 (`corrected` equals instrument mode 11) | holds, 9 of 9 |
| H-C1 (residue absent on 1 rank) | refuted |
| PC3 (ratio 1e-3 to 4e-3 at N32, factor 4.0 +- 0.2 to N64) | holds (3.219e-03, factor 4.006) |
| GD criterion (i) (utility without option equal to `setFlow` in 8 digits) | not met, badly posed |
| PC4 (`-solenoidal` inside the rank band on D_N32) | not met (1.33 % below the band) |
| PC5 (E_mass below 1e-10 with `-solenoidal`) | holds, at most 5.4e-16 in 14 runs |
| PC6 (overshoot stays with `openfoam`, below 1e-12 with `corrected`) | holds |
| H-C2 (the residue needs the divergence of phi) | refuted for PLIC6 and the fan row, not contradicted in two KCXL runs |
| PC7 (the patch equals `corrected`) | holds, 5 of 5 |

### R16. Unclosed points after Addendum C

1. The overshoot of PLIC6 on M2_S3_pert_N64 with the corrected flux integration (1.3e-06 to 2.8e-03 depending on
   the rank count and on phi) is not located. Excluded: processor patches, the face flux function, the divergence
   of phi. Not tested: which cell `boundFlux` leaves above 1 and why.
2. The undershoots at N64 and Co 0.5 (min(alpha) -3.5e-06 to -2.1e-05 in all rows) have the size of the stored
   hexahedral runs. They are not examined.
3. KCXL with `cellCut fan`: one cell step 5.1e-07 above 1 on M2_S3_pert_N64 with both corrections. The points of
   R8 on the fan row stay (4 to 9 % fewer planes, rank dependence not measured).
4. D_N32 amplifies round-off to 0.5 to 0.9 % of E_shape at the end. Comparisons of rows on this case below 1 %
   are not resolved by one run. The value with `-solenoidal` lies 1.33 % below the rank band of the stored runs.
5. E_mass with the point-wise phi on M2_D_pert_N32 differs by 18 % between two runs whose fluxes are equal up to
   round-off (7.58e-06 and 8.92e-06).
6. The case template `isoDeformation3D` and the workflow are not changed. The recipe is in R13.
7. The corrected path is a copy of `advect` and `timeIntegratedFlux` of OpenFOAM v2606. After a change of the
   OpenFOAM version the copy has to be compared with the new source. It is copied whole and is tested on static
   meshes only.
8. The count of triangle faces is 0 on M3_S3_poly_N32 in both rows. Polyhedral meshes at other resolutions are
   not run.
9. Carried from R8 without change: the class endFull is an upper bound, the predictor's scalar face fraction on
   non-planar faces, no plane-translation case on a perturbed mesh, the development line of OpenFOAM is not
   checked for the three statements, the positioning on OpenFOAM's cut is not made robust, more exits at maxIter
   of KCXL with the corrected flux.

### R17. Errors of my own in the code task

- The key is `isoFluxIntegration`, not `fluxIntegration` as the brief suggests (collision, see R10).
- Criterion (i) of GD was badly posed, PC4 was wrong, H-C1 and H-C2 were refuted (R13, R12).
- Section C.8 was pre-registered after the jobs s1 and s2 had been read. It says so.
- The line INIT of `cg.sbatch` printed the header line of the utility in place of the difference of the fluxes in
  the runs with `-solenoidal` of the jobs d1 and s3. The tables read the logs of the utility. The script is
  corrected.
- The copy of `cg.sbatch` committed with the pre-registration (9f032831) had no variable PRELOAD. It was added
  before job p1 (5f6be368).
