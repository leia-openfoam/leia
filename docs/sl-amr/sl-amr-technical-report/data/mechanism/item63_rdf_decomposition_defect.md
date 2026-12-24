# STATUS 11.49 item 63: the decomposition defect of the RDF curvature of TwoPhaseFlow

Sub-agent report, 2026-12-24. Pre-registration: commit 0145404b. `$R` is the leia folder on the FE host.
This folder holds the scripts and the pulled read-outs. Nothing was committed or pushed anywhere.

## Verdict

1. MEASURED: the fault is in `src/surfaceForces/surfaceTensionForceModels/surfaceTensionForceModel/RDF/RDF.C`,
   function `Foam::RDF::correct()`, lines 330 to 338 (TwoPhaseFlow 865555a; the host tree has the same file,
   `cmp` equal; the fork branch `performance-engineering` has the same file, `diff` empty):

   ```cpp
   if (curvFromTr_)                       // the default: curvFromTr true
   {
       const fvBoundaryMesh& boundary = mesh.boundary();

       forAll(boundary, patchi)
       {
               fvPatchVectorField& nHatp = gradRDF.boundaryFieldRef()[patchi];
               nHatp = normalVec.boundaryFieldRef()[patchi];
       }
   }
   ...
   K_ = -tr(fvc::grad(gradRDF));          // line 347
   ```

   The loop writes the face normal into the patch field of the cell normal `gradRDF` on EVERY patch, the
   processor patches included.
2. DERIVED from the OpenFOAM-v2606 source: `processorFvPatchField<Type>::patchNeighbourField()` returns `*this`
   (the stored patch values are the values of the neighbour cells), and the linear interpolation on a coupled
   patch is `w*patchInternalField() + (1 - w)*patchNeighbourField()`. After the overwrite the face value of the
   normal on a processor face is 0.5 n_P + 0.5 n_f = 0.75 n_P + 0.25 n_N, not 0.5 n_P + 0.5 n_N. The Gauss
   gradient of the normal in the cell next to a processor boundary loses a quarter of the derivative of the normal
   across that boundary: the error of the curvature is -0.25 (1 - n_s^2)/R for a sphere (n_s the component of the
   normal along the boundary normal), -0.25/R = 12.5 % of 2/R where the interface crosses the boundary. The
   relative size does not depend on the mesh width; only the width of the layer does.
3. MEASURED: with the overwrite restricted to non-coupled patches, the run on (2 1 1) and on (1 2 1) equals the
   serial run (curvature of the interface cells to 1.6e-10/R). The patch is `fix/RDF-coupled-patch.patch`.
4. `efficientPlicRDF` (fork branch `performance-engineering`) does not hold the fault and is
   decomposition-invariant in the static test. The curvature model `RDF` of that branch holds the fault (same
   file).

## S1: static test, one time step (pre-registered)

Case: the benchmark's case (resolution 100, archive settings, deltaT 1.6532781410816546e-05 s), fields of
`$R/leia-amr-rp/studies/slAmr/bench59rB0` (0.org, system, constant), `blockMesh` and `setAlphaField` once
(`$R/studies63/base`), one step, ascii, precision 14. Driver `static63.sh`, comparison `cmp63.py`,
`cmp63s.py` (cell by cell, cell layers from the planes x = 0 and y = 0; layer 0 is the layer next to the plane).
Binaries: the existing build `$R/TwoPhaseFlow` (arms A*), read only.

MEASURED (`cmp63_s1.txt`), difference to the serial run A0 after one step, in units of 1/R, mean over the
interface cells of a layer (largest size in brackets); alpha, the reconstructed distance, the PLIC normals and
centres are equal to round-off (0, 7e-11 h, 6e-12, 1.4e-10 h):

| arm | decomposition | layer 0 | layer 1 | layer 2 and beyond |
|---|---|---|---|---|
| A1 | (2 1 1), boundary x = 0 | -0.195 (0.213) | -0.026 (0.055) | 0.0000 |
| A2 | (1 2 1), boundary y = 0 | -0.228 (0.267) | -0.032 (0.080) | 0.0000 |

Serial mean of K_ R in the interface cells: 1.9969. In all cells that hold a value (the copy to the neighbour
cells included) the difference reaches the third layer: -0.195, -0.019, -0.003 (A1).

Against the pre-registered S1: the defect is there after ONE step, so it is a property of the operator and not a
feedback through the shape, and the static test can find its place. The predicted numbers are FALSIFIED in their
form: the footprint is -0.20/R to -0.23/R in the first layer and -0.03/R in the second, and zero from the third
layer on, not -0.06 to -0.12/R over 4.5 h. DERIVED: the band of about 9 cells of item 61 (face curvature against
the fitted ellipsoid in the running case) is the response of the shape to this two-layer error, not the error
itself.

## S2: the first field that differs (pre-registered)

Diagnostic tree `$R/TwoPhaseFlowDbg63` (copy of the sources of `$R/TwoPhaseFlow`, own `platforms`, built with
`build63.sh`; `RDF.C` replaced by `diag_RDF.C`: environment switch `TPF63_DBG=1` writes the intermediate fields at
a write time, `TPF63_FIX=1` skips the coupled patches in the loop). `$R/TwoPhaseFlow`, `$R/TwoPhaseFlowHF` and
`$R/leia-amr-rp` were not changed.

MEASURED (`cmp63_s2.txt`, `cmp63_s2_layers.txt`):

- D0 (diagnostic build, serial, no switch but the output) equals A0: difference 0 in K_ and in the distance. The
  diagnostic build is inert.
- D1 ((2 1 1), no fix) against D0, the chain in the order of the code:

| field | meaning | largest difference |
|---|---|---|
| alpha.dispersed | | 0 |
| dbgCentre, dbgNormal | PLIC centres and normals from `surf.reconstruct(false)` | 1.4e-10 h, 6.5e-12 (area-weighted, over h^2) |
| dbgNear | the cells marked by `markCellsNearSurf` | 0 |
| dbgRDF | the distance after `constructRDFOctree` and `correctBoundaryConditions` | 6.9e-11 h |
| dbgGradRDF | the normalised gradient, cell values | 6.5e-11 |
| **dbgKtr** | `-tr(fvc::grad(gradRDF))` after the patch overwrite | **interface cells of layer 0: -0.224/R (largest 0.242); 0 in every other layer** |
| dbgKint | interpolated to the PLIC centre (`interpolationCellPoint`) | layer 0 -0.195, layer 1 -0.026 |
| K_ | after the copy to the neighbour cells | -0.195, -0.019, -0.003 in layers 0, 1, 2 |

  S2 names the place: the first differing field is the trace of the gradient of the normal, and the only code
  between the last equal field and it is the loop quoted above. The measured -0.224/R in the first layer agrees
  with the derived -0.25 (1 - n_s^2)/R.
- Control without the trace form: `curvFromTr false;` in `surfaceForces` (K_ = -fvc::div(nHatf_)), existing
  build. A4 ((2 1 1)) against A3 (serial): largest difference 5.0e-4/R, mean 0.0000 in every layer. The divergence
  form has no defect. A3 against A0 (the two forms in serial): largest difference 3.2e-3/R.

## Step 4: the fix

`fix/RDF-coupled-patch.patch` (one `if (!boundary[patchi].coupled())` around the two lines; `fix/RDF.C` is the
patched file). Applied in the diagnostic tree only, through the switch `TPF63_FIX=1`.

MEASURED, static (`cmp63_s2.txt`, `cmp63_fix_layers.txt`):

- D2 ((2 1 1), fix) and D3 ((1 2 1), fix) against the serial run D0: dbgKtr equal to 1.2e-9/R, the curvature of
  the interface cells (dbgKint) equal to 1.6e-10/R, mean of K_ 0.0000 in every layer.
- A difference of 5.1e-4/R at the largest remains in K_, in a cell that is NOT an interface cell (layer 2); the
  arms with `curvFromTr false` show the same 5.0e-4/R. DERIVED, not tested: the copy to the neighbour cells takes
  the curvature of the nearest PLIC element from an octree, and two elements at equal distance are taken in the
  order of the list, which differs between the ranks.
- D4 (serial, fix) equals D0 exactly: the fix is inert in a serial run.

MEASURED, dynamic (driver `dyn63.sh`, prediction in its header, written before the run): the benchmark's case,
archive settings, 1210 steps, decomposition simple (2 1 3), 6 ranks, one processor boundary through the drop
(x = 0); F1 with the fix, U1 without; shape amplitude eps about x from the reconstructed alpha fields every 20
steps (`eps63.py`, fit `fit63.py`).

| arm | library | rows | eps(0) | offset c | amplitude A | rate (1/s) | omega (rad/s) | smallest eps |
|---|---|---|---|---|---|---|---|---|
| F1 | with the fix | 71 | +0.0498 | +0.0007 | 0.0484 | 63.6 | 2137.6 | -0.0406 |
| U1 | without the fix | 71 | +0.0498 | -0.0266 | 0.0753 | 58.1 | 2110.5 | -0.0909 |

Both arms completed 1210 steps (`foam_log_state.sh`: COMPLETED). The prediction holds: with the fix |c| < 0.005
and A is within 0.045 to 0.055; without the fix c = -0.027 and A = 0.075. F1 agrees with arm D2 of item 61 (no
processor boundary through the drop: c = +0.0006, A = 0.0483, rate 63.3 1/s, omega 2138.2 rad/s), and U1 with arm
B0 (c = -0.0266, A = 0.0752, rate 57.8 1/s, omega 2110.6 rad/s). Expected values of the fit for a run without the
defect: eps(0) = 0.050 (ellipsoid 1.05 R), c = 0, A = eps(0), omega = 2158.7 rad/s (Lamb); F1 has them to 0.0007,
0.0014 and 1.0 %. The overwrite of the coupled patch is the whole cause of the displaced equilibrium of item 61.
Tables: `eps_F1.txt`, `eps_U1.txt`, `fit63.txt`; the interim fit over the first 9 ms gave the same
(`eps_interim_*.txt`: c = +0.0011 and -0.0257).

## S3: efficientPlicRDF (fork branch performance-engineering, commit 45852a7)

- DERIVED from the source (laptop worktree, read only): `src/efficientPlicRDF` is a reconstruction scheme
  (`reconstructionScheme efficientPlicRDF`, library `libefficientPlicRDF`, linked against OpenFOAM's
  `libgeometricVoF`, for `interIsoFoam`; its README says not to load it into the TwoPhaseFlow solvers). It has no
  curvature model. Its code writes patch values only on `calculated` patches
  (`efficientReconstructedDistanceFunction.C:368-371`) and on contact-angle patches (`:472`); it never assigns
  the patch field of a cell field on a coupled patch. It does not hold the fault.
- DERIVED: the curvature model `RDF` of the same branch
  (`src/surfaceForces/surfaceTensionForceModels/surfaceTensionForceModel/RDF/RDF.C`) is byte-identical to the
  file of 865555a, lines 330 to 338 included. A parallel run of the branch's `interFlow` with
  `surfaceTensionForceModel RDF` has the defect, with any reconstruction scheme, because the model reads the PLIC
  elements through `reconstructionSchemes` and builds its own distance.
- MEASURED (driver `eff63.sh`, prediction in its header; tree `$R/effPlic63`, sources by rsync, built with
  OpenFOAM-v2606 of the image, rc 0; one step of `interIsoFoam` on the benchmark's case; `cmp63_s3.txt`):

| comparison | alpha | reconstructed distance `RDF` |
|---|---|---|
| efficientPlicRDF (2 1 1) against serial | 0 | 7.2e-11 h |
| OpenFOAM plicRDF (2 1 1) against serial | 0 | 7.2e-11 h |
| efficientPlicRDF against plicRDF, serial | 0 | 0 |

  The prediction holds. Limits of this test: `interIsoFoam` does not write the PLIC normals and centres, so the
  reconstructed distance is the proxy; one step from rest, so alpha does not move and tests nothing; two ranks
  only.

## Other places checked (DERIVED from the source, not run)

- `grep` for an assignment of a patch field of a cell field in `src/VoF` and `src/surfaceForces`: only `RDF.C`
  has it. The lines `nHatp = ...` in `gradAlpha.C`, `heightFunction.C`, `fitParaboloid.C`, `plicRDF.C` and
  `reconstructedDistanceFunction.C` act on face fields inside a contact-angle branch.
- The wedge case sets `curvFromTr false` in the constructor (`RDF.C:79-93`), so axisymmetric runs are not
  affected. No case of the benchmark archive on the laptop sets `curvFromTr`.
- The self-send in `RDF::distributeField` (the own rank is in `neiProcs`) duplicates list entries; the
  distance is equal to 7e-11 h with it, so it is harmless for the result.

## Not checked

- The height function model and `fitParaboloid` under decomposition (item 62 of the main session covers the
  height function).
- A run with the patched library on the archive's decomposition (2 3 3) with 18 ranks (no free core set of that
  size); the dynamic check used (2 1 3) with the same boundary x = 0.
- Cyclic patches: `coupled()` is true for them too; their `patchNeighbourField()` is computed from the cell
  values, so the old overwrite did not reach the gradient there and the fix changes nothing (DERIVED).
- The decomposition dependence of 5e-4/R in the copied values of the cells that are not interface cells.

## Files on the FE host (all mine, small or removable)

- `$R/TwoPhaseFlowDbg63` (diagnostic tree), `$R/effPlic63` (efficientPlicRDF tree).
- `$R/studies63/{base,A0..A4,D0..D4,E0..E3,F1,U1}`: 9 GB in total before the dynamic arms ended (their processor folders are kept; remove `$R/studies63` when the record is written).
- `$R/tmp/item63/` (drivers), `$R/logs/{static63,dyn63,eff63,build63,eff63_build}.log`, `$R/logs/cmp63_*.txt`.
- tmux sessions `build63`, `st63*`, `eff63`, `dyn63f`, `dyn63u` are recorded in `$R/jobs.tsv`; all ended by
  themselves.
- `eff63.log` on the host holds the user name (an `ls -la` line); the copy in this folder is cleaned. The
  scripts use `$(id -un)` and container paths only.
