# Cost 4: fewer synchronisations of the ranks per reconstruction

Pre-registration, 2026-12-06, branch `davof-iso-locate`, head bfbd0b0a. Binaries before the
change (md5, first 8 characters): libleiaDavof.so e3998f82, davofAdvectorFoam ff0180aa.

## What cost 3 measured (REPORT-cost3-tables.md)

Shear 3D, N 128, OF Co 0.5, 64 ranks, row G6xn, profile of the two ranks with the most
interface cells (they do not wait inside the normal model): reconstruction 24.1 to 24.5 s, of
which the four computing parts A (area normal and cells) 1.5, B (explicit planes) 1.8, the
loop of the fit 2.7 to 3.0 and D (positioning) 4.0 to 4.4 s give 10 to 10.7 s. The other 14 s
are spent in the places where all ranks synchronise: the setup of the exchange pattern 3.95 to
5.3 s, the five ring exchanges 1.8 to 1.9 s, the reductions after the fit 1.5 to 1.8 s, the
three reductions after the positioning 2.2 to 2.7 s, the two boundary evaluations 1.95 s. The
key `ringLinearStencilWhenNew` took 1.4 s out of the setup and 0.75 % out of the run (my
prediction of 7 % was falsified: the setup without the stencil update still costs 3.95 s).

A reduction itself is cheap (the twenty reductions of the report cost 0.14 s in the whole
run). A reduction placed between two computing parts makes every rank wait for the rank that
is slowest in the first part of that step.

## Changes (results must not change in any digit)

1. Key `davofFewSyncs` (default false):
   a. the reductions of the fit's counters and its log lines move to the end of the
      reconstruction (hook `davofNormalModel::endOfReconstruct`), so that no rank waits between
      the fit's loop and the positioning (only with one pass of the fit);
   b. the three reductions after the positioning move behind the boundary evaluations;
   c. between the write times the fields of the planes (normal, centre) are evaluated on the
      patches that are not coupled only. Their coupled values are read by the face-fraction
      corrector alone (checked by a search of leia and of OpenFOAM's geometricVoF), so with a
      corrector every patch is evaluated as before.
2. Key `ringLinearCommPatternReuse` (default false): the exchange pattern of
   `zoneDistribute::setUpCommforZone` is set up for the interface cells and their point
   neighbours and kept until an interface cell of some rank lies outside that set (one
   reduction per reconstruction). The stencil of a cell and the values fetched for it are the
   same. The log prints a line whenever the pattern is set up.

Limits (stated, not tested here): pattern reuse assumes that nothing else sets up the shared
`zoneDistribute` object between two reconstructions (true for the rows of this track; not for
the face-fraction corrector, the plicRDF normal model or the swept advection).

## Rows

G6xn with: off (no key), F (`davofFewSyncs true`), R (`ringLinearCommPatternReuse true`), FR
(both).

## Predictions

PD0. Off, new binary: E_shape, E_mass, E_bound equal the stored rows in every printed digit on
     D_N32 (1 rank), D_N64, M3_S3_poly_N64 and M1_2D_N64 (8 ranks), S3_N128_co0.5 (64 ranks).
PD1. FR: the same digits on the same cases; F and R alone on D_N64. The number of
     `ringLinear gradAlpha in` lines equals the number of steps in every variant.
PD2. R: the pattern is set up in 25 to 60 % of the steps at Co 0.5 (the interface moves at most
     half a cell per step, the kept set is one cell wider than the interface).
PD3. Profile at N 128, 64 ranks, the rank with the smallest section C: reconstruction of FR at
     most 19.5 s (off: 24.1 to 24.5 s on that node, to be re-measured in the same job).
PD4. Timing on an exclusive node, three interleaved repeats at N 128, 64 ranks: median
     ExecutionTime FR / off at most 0.93 (the run then stands at about 0.51 of plicRDF's
     106.4 s); N 64, 8 ranks: at most 0.97. Falsifier: above 0.97 at N 128.
PD5. F and R alone (one run each, same job): each between 0.95 and 0.99 of off.

How PD4 could hold for the wrong reason: none that the interleaving does not exclude. How PD0
or PD1 could hold although a change is wrong: a coupled value that nobody reads in these cases
but that a two-phase solver reads. Gate against that before the keys are used under
`davofInterIsoFoam`: 200 steps of the jet with and without the keys, equal liquid volume and
p_rgh iteration lines.

## Decision rule (mine)

A key whose rows equal the off rows in every digit and that lowers the time is a cost reduction
without change of results. It stays a key, default off, and enters the current row's
dictionary only on Tomislav's word. A key that changes a digit is rejected.
