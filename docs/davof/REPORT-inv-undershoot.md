# Investigation: the undershoot of the current row on deformation 3D, N 128, Co 0.5 (pre-registration)

Branch `davof-inv-undershoot` (off fb0a92b1), workspace `$W/inv-undershoot`, 2026-12-07.
Binaries: the main clone's installed `libleiaDavof.so` / `davofAdvectorFoam` (md5 printed by every
job); no code change in this round.

## Measured already (logs of round N, jobs 58112801, 58112802, 58111510)

Time series of `After conservative bounding: min(alpha)` (script `$W/inv-undershoot/ts.py`):

- D_N128_co0.5, 64 ranks, G6xn and G6x: the run minimum is ONE event at step 59 (t = 0.0922,
  -2.4536e-5 / -2.499e-5), in the first 3 % of the run, on the still nearly spherical, resolved
  interface. It decays by a factor 1.7 to 3.5 per step (-7.1e-6, -4.2e-6, -1.8e-6, -1.0e-6, ...);
  a second, smaller event at step 46 (-3.7e-6). Between step 100 and step 1764 the DAVOF rows
  stay above -1e-8; late events -3e-7 (G6xn, step 1764), -1.45e-6 (G6x, step 1794). Steps below
  -1e-6: 7 (G6xn), 8 (G6x).
- The same step in PLIC6: -1.4e-18. PLIC6's own minimum is late (steps 1785 and 1834, -1.5e-6 and
  -1.65e-6), when the body is thin.
- The log of step 59 (G6xn): 0 cells take the gradient of alpha (5 in step 57), 0 end-of-interval
  cells of the CCS positioning, 0 maxIter exits.
- Co 0.2: all rows above -7e-14 over 4800 steps.
- S3_N128_co0.5: both rows undershoot in recurring events (G6xn 8 steps below -1e-5, PLIC6 19).

## Derivation (OpenFOAM v2606 isoAdvectionTemplates.C, limitFluxes and boundFlux)

- Bounded set: the surface cells (cells with a plane) plus one layer (extendMarkedCells). A
  negative cell outside it is never corrected in that step.
- An undershooting cell has its outflow through its downwind faces reduced, by at most |dVf| per
  face, shared in proportion to |phi|, at most 10 iterations per cell and pass. The deficit is at
  most the outflow, so the cell itself is repaired in one pass if its downwind faces carry liquid.
  The reduction lowers the inflow of the downwind neighbour, which goes negative if it held less
  than the reduction: the deficit moves one cell downstream per pass and stays where the chain
  leaves the bounded set or where the six passes end.
- A remaining undershoot therefore needs a deficit chain of more than six cells through
  near-empty cells, a negative cell outside the bounded set, or a downwind face without liquid
  flux (dVf = 0 or of the wrong sign, e.g. the upwind flux of a slightly negative alpha).

## Rows and cases

Case D_N128_co0.5 (deformation 3D, 2 097 152 hexahedra, OF Co 0.5, nAlphaBounds 6), copied from
`$W/roundN/D_N128_co0.5/{G6xn_r1,PLIC6_r1}` (keys of round N, without the two cost keys, which
are results-identical).

| Row | Difference to G6xn | Ranks | Steps |
|---|---|---|---|
| U64s | none | 64 | 64 (end 0.1) |
| U8s | none | 8 | 64 |
| U1s | none | 1 | 64 |
| U1d | `DebugSwitches { isoAdvection 1; }` (print only) | 1 | 64 |
| P1d | PLIC6 with the same debug switch | 1 | 64 |
| U8f | none | 8 | 1920 |
| G6n | `ringLinearExplicitCentroids false` | 64 | 1920 |
| G6xng | `ringLinearGradAlpha false` | 64 | 1920 |
| G6xnP | `normalModel plicRDF` (control: plicRDF's normal in the DAVOF loop) | 64 | 1920 |

The short rows write alpha.water, alphaf.water, interfaceNormal.water, interfaceCentre.water and
phi at steps 57 to 60 (writeObjects, timeStart 0.089, timeEnd 0.094), and the decomposition
(`decomposePar -cellDist`).

## Predictions

- PU0 (setup): U64s reproduces round N's G6xn_r1 min(alpha) at each of the 64 steps in every
  printed digit (-2.4535872422576104e-05 at step 59). Falsifier: any digit differs.
- PU1 (rank; derived from "serial and parallel agree to round-off for about 300 steps"): U8s and
  U1s show the step-59 event with min(alpha) within 1 % of -2.4536e-5. Falsifier: outside 1 %, or
  no value below -1e-6 in steps 55 to 64. If it holds, the processor-boundary face fractions are
  not the mechanism of this event.
- PU2 (debug inertness): U1d's min(alpha) series equals U1s's in every digit.
- PU3 (location): the cell of the step-59 minimum held alpha below 1e-2 at step 58 (near-empty),
  lies in the bounded set, and is not next to a processor boundary of the 64-rank decomposition.
  Falsifier: alpha_58 >= 1e-2, outside the bounded set, or on a processor face.
- PU4 (size of the violation): DAVOF's min(alpha) BEFORE the bounding at step 59 (U1d) is at least
  3 times plicRDF's (P1d) in magnitude at the same step, and its pass-by-pass minimum decays by
  less than a factor 3 per pass (plicRDF: a factor 3 to 4 in the fork's control). Falsifier:
  within a factor 3 of plicRDF's before the bounding (then the difference sits in the
  redistribution, not in the flux).
- PU5 (normal model; full runs, 64 ranks): G6xnP's run minimum within a factor 3 of PLIC6's
  (-1.65e-6); G6n and G6xng within a factor 3 of G6xn's (-2.45e-5). Falsifier of "the ring fit's
  normal is the cause": G6xnP below -1e-5. Passing for the wrong reason: a single event moves in
  time with any perturbation, so a row without the step-59 event may carry one elsewhere; I read
  the whole series, not the minimum alone.
- PU6 (rank, full run): U8f's run minimum within a factor 3 of the 64-rank -2.45e-5, at step 59.

## Decision rule

A mechanism is named only if one row removes the event while E_shape stays within 1.05 of G6xn's
(my band), and the event's cell and its pass-by-pass trace agree with it. A fix is proposed only
behind a new key, default off, after the mechanism is named; a fix that adds a bounding pass or a
second positioning is charged against cost.

## Addendum 1 (2026-12-07, about 14:10, before job iu_j5): the number of bounding passes

Reading of jobs 58219780 to 58219782, 58221147 (judged in the tables file): the event is a cascade
of the bounding correction along a sheet of trailing cells that all empty in step 59; the summed
deficit decays by a gain of 0.25 to 0.41 per pass in the DAVOF row (0.11 to 0.27 in plicRDF's).
Derived: with that gain, twelve passes leave 2.45e-5 x 0.41^6 = 1.2e-7 at most.

| Row | Difference | Ranks | Steps |
|---|---|---|---|
| G6xn6 | none (control of this job) | 64 | 1920 |
| G6xn12 | `nAlphaBounds 12` | 64 | 1920 |
| PLIC6 | plicRDF, 6 passes (control) | 64 | 1920 |
| PLIC12 | plicRDF, `nAlphaBounds 12` | 64 | 1920 |

- PU7: G6xn12's run minimum is above -1e-6, PLIC12's above -1e-6. Falsifier: either below -1e-6.
- PU8: E_shape of G6xn12 within 0.1 % of G6xn6's, of PLIC12 within 1.5 % of PLIC6's (the fork:
  plicRDF +1.35 % from 3 to 6 passes). Falsifier: outside.
- PU9: ExecutionTime G6xn12 / G6xn6 and PLIC12 / PLIC6 at most 1.02 (one job, exclusive node,
  single runs; a pass only runs while a bound is violated). Falsifier: above 1.02.

Correction: the addendum's heading says "about 14:10"; it was committed at 13:44 cluster time
(1d5d2448), before job 58221434 was submitted.

## Verdicts (2026-12-07, tables `REPORT-inv-undershoot-tables.md`; jobs 58219780 to 58219782, 58221147, 58221434)

- PU0 held: U64s equals round N's G6xn_r1 in all 64 steps; G6xn6 and PLIC6 (new library 278ffa40)
  equal round N (ad41430e) in all 1920 steps.
- PU1 held: 1, 8 and 64 ranks give -2.453587e-05 at step 59 (7 digits) although the series differ
  at round-off from step 1 or 2. Processor-boundary face fractions are not the mechanism.
- PU2 held (0 of 64 steps differ).
- PU3 held in two clauses (alpha_58 = 5.2e-3; a surface cell), the processor clause was not
  evaluated (my locator script needed numpy, which the cluster's python lacks; made moot by PU1).
  Detail: the cell of the minimum is not negative before the bounding; it goes negative through
  the corrections of its upwind neighbours.
- PU4 falsified: before the bounding DAVOF's step-59 minimum is -9.6e-4, plicRDF's -3.8e-3; the
  pass-1 deficit summed over 64 steps is 0.83 cell volumes for DAVOF and 1.03 for plicRDF. The
  violation is not larger in DAVOF. The difference is in the redistribution: the summed deficit
  entering passes 3 to 6 decays by 0.25 to 0.41 per pass in DAVOF and 0.11 to 0.27 in plicRDF; 9
  of 64 DAVOF steps still carry more than 1e-6 into pass 6, one plicRDF step.
- PU5 held: G6xnP (plicRDF's normal in the DAVOF loop) has no early event and a run minimum of
  -9.0e-7; G6n -2.47e-5 and G6xng -2.45e-5 at step 59. G6xng's run minimum is the known late debris
  of the rule switched off (-1.06e-3). G6xnP's E_shape is 1.45 times G6xn's: the control removes
  the event together with DAVOF's accuracy, it is not a fix.
- PU6 held: 8 ranks over the whole run, -2.4536e-5 at step 59; E_shape 4.7214e-4 against
  4.7193e-4 at 64 ranks.
- PU7 held: run minimum G6xn12 -3.3e-14, PLIC12 -1.0e-13 (all 1920 steps).
- PU8 falsified for DAVOF (E_shape +0.59 %, predicted within 0.1 %), held for plicRDF (-0.001 %).
  E_shape G6xn12 / PLIC12 = 0.687 (6 passes: 0.683).
- PU9 held: ExecutionTime 176.8 / 174.8 s (1.012) and 328.2 / 325.8 s (1.007), single runs in one
  job on one exclusive node.

Mechanism (derived from isoAdvectionTemplates.C and measured in the pass-by-pass trace of step 59):
the trailing face of the body, normal about (0.99, 0.09, 0.09), nearly parallel to the mesh plane
x = 33/128, leaves the cell layer i = 32 along a diagonal line of cells. In the DAVOF row these
cells hold 3e-4 to 2.8e-2 at step 58 and all are empty at the end of step 59; each overfluxes by up
to 0.3 % of its content (-7.5e-5, -9.4e-5). boundFlux reduces a cell's outflow on its downwind faces
that carry liquid in proportion to |phi|: about 58 % through +x into the full layer, about 42 %
through the lateral face into the next cell of the same line, which is empty too and goes
negative. The deficit runs along the line and loses a factor 1.3 to 2 per pass; six passes leave
-2.45e-5. In plicRDF's run the same cells keep 2.4e-4 to 5.9e-4 after step 59 and absorb the
corrections; they empty one step later from a content ten times smaller.

Hypothesis, not tested: that DAVOF empties the trailing layer in one step more often than plicRDF
because it leaves smaller residuals behind a receding face (alpha_58 5.2e-3 against 1.2e-2 in the
same cell). The sample is two events (steps 46 and 59).
