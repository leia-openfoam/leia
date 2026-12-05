# Cost 3: the parallel rounds of the normal model at 64 ranks

Pre-registration, 2026-12-05, branch `davof-iso-locate`. Binaries before the change (md5, first
8 characters): libleiaDavof.so ad41430e, davofAdvectorFoam ff0180aa.

## What was measured

Profiled pair at 3D N 128, shear 3D, OF Co 0.5, 64 ranks (job 58112845, shared node; sections
only, not a timing). G6xn: loop 68.7 s, advection call 53.5 s, reconstruction 29.2 s. On the
rank with the most interface cells (processor 17): A 2.0, B 2.2, C (normal model) 14.4, D
(positioning, about three cell cuts per interface cell) 5.1, E (boundaries and report) 5.3 s;
the five ring exchanges of the fit together 2.2 s; the face-fraction predictor 4.1 s;
isoAdvection's flux integration 12 s. plicRDF in the same job: reconstruction 79.7 s.

The normal model is half of DAVOF's reconstruction, and the exchanges explain 2.2 of its 14.4
s. Its loop over the interface cells does a weighted sum over 27 ring members per cell; it
cannot cost three times the positioning with its three cell cuts.

## Mechanism (read from OpenFOAM v2606, not yet measured)

`ringLinear::fit` calls `zoneDistribute::setUpCommforZone(zone, true)` in every reconstruction.
With `true` it calls `zoneCPCStencil::calculateStencil`, which, also when every cell of the zone
already has its stencil (`uptodate_`), scans all boundary points of the rank, builds a map of
the points next to the zone and their face cells, and runs two `syncTools::syncPointMap`
rounds. The stencil of a cell does not change on a static mesh. The fit then performs five
exchanges and five reductions, section E two boundary evaluations and about fourteen
reductions, the predictor five boundary swaps and one sync. At 64 ranks every such round is a
synchronisation of all ranks, and most ranks hold no interface cell and wait.

## Change

1. Profiling triggers only (no change of results): `ringLinear::fit::setup`, `::loop`,
   `::reduce and report`; `davof::reconstruct::E2 boundary conditions`, `E3 report`;
   `predictFaceFractions::internal faces`, `::swaps`, `::boundary faces and sync`.
2. Key `ringLinearStencilWhenNew` (default false): the stencil is updated only when some rank
   holds an interface cell that was never in the zone (a bit set of the cells seen, one
   reduction per call); otherwise `setUpCommforZone(zone, false)`. The stencils are the same, so
   every result must be the same.

## Rows

G6xn (key off) and G6xnS (G6xn with `ringLinearStencilWhenNew true`). Reference PLIC6 from the
N 128 pilot (job 58111510, exclusive node: 108.35, 106.40, 106.15 s; G6xn 58.22, 58.28, 58.34 s).

## Predictions

PC0. Key off, new binary: E_shape, E_mass and E_bound equal the stored G6xn values in every
     printed digit on S3_N128_co0.5 (2.28927381705073852e-04), D_N64 and M3_S3_poly_N64 (round
     Xa), and on D_N32 serial (round Q, 6.502268694881977e-03).
PC1. Key on: the same digits on the same four cases.
PC2. Profile at N 128, 64 ranks, key off: `fit::setup` is more than 40 % of section C on the
     rank with the smallest C (the rank that does not wait). Falsifier: below 15 %; then the
     loop is the cost and the key is worth little. With the key on `fit::setup` falls to less
     than a third.
PC3. Timing on an exclusive node, three interleaved repeats of G6xn and G6xnS at N 128, 64
     ranks: median ExecutionTime G6xnS / G6xn at most 0.93. At N 64, 8 ranks (shear 3D, Co
     0.5): at most 0.97. Falsifier: above 0.98 at N 128.
PC4. The profile names the next largest synchronisation cost (exchanges, reductions, boundary
     evaluations, predictor swaps); no prediction, it decides the next change.

How PC3 could hold for the wrong reason: a faster node. The repeats are interleaved in one job
on an exclusive node, where the pilot's repeats scattered by 0.2 to 2 %.

## Decision rule (mine)

If PC0 and PC1 hold, the key is a cost reduction without change of results and becomes part of
the current row's dictionary (it stays a key, default off, until Tomislav says otherwise). If
PC1 fails in any digit the key is rejected.
