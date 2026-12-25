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


## Addendum B: the correction of the triangle path without a clip (pre-registered 2026-12-15, before the jobs with WC_TRIFIX 8 and 11)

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
