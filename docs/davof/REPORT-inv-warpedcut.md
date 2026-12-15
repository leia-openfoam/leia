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

## Results

(appended after the runs)
