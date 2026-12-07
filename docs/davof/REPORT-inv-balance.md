# inv-balance: load imbalance of the interface work at many ranks (pre-registration)

Date 2026-12-07. Branch `davof-inv-balance` (from leia fb0a92b1). No code change: the binaries
are those of the main clone `$W/leia` (libleiaDavof.so and davofAdvectorFoam md5 printed by every
job). Scripts in `$W/inv-balance/` (copied to `docs/davof/inv-balance/`): `rb_count.py`
(interface cells per rank), `rb_stat.sbatch` (static read-out), `rb.sbatch` (solver runs),
`rb_tab.py` (tables, written after the runs). Tables: `REPORT-inv-balance-tables.md`.

## Question

At 3D N 128 on 64 ranks (scotch) the reconstruction of both rows is dominated by waiting for the
rank with the most interface cells (cost 3 and 4: DAVOF 24 s of reconstruction, of which about
10 s computing on the busiest rank; 40 to 55 of 64 ranks hold no interface cell). (1) How is the
interface distributed over the ranks in time, how much of the step is waiting, and what would
perfect balance of the interface work gain for DAVOF and plicRDF (a bound)? (2) Which of: (a) a
different static decomposition, (b) fewer ranks for the same cells, (c) redistribution of the
interface work inside the step (design sketch only), pays against "same or lower errors, lower
CPU hours" and KISS? (3) One recommendation with its measured CPU-hour effect for both rows.

## Mechanism (derived before running)

Per step, with P ranks, the wall time is approximately

    T(P) = M / P  +  max_r I_r(P)  +  C(P),

M the work proportional to all cells (isoAdvection's upwind fluxes of the bulk, limiter, alpha
update, mesh-wide field operations), I_r the interface work of rank r (reconstruction,
face-fraction predictor, isoAdvection's geometric fluxes of the surface cells), C the pure
communication. The synchronising collectives make every rank wait for max_r I_r; perfect balance
would replace it by mean_r I_r = I/P. The load factor lambda = max_r N_r / mean_r N_r of the
interface cells N_r per rank measures the loss: the interface part costs lambda times its balanced
value.

- Shear 3D: u = sin(2 pi y) sin^2(pi x), v = -sin(2 pi x) sin^2(pi y), w = 0, box 1 x 1 x 2,
  sphere at (0.5, 0.75, 0.25), r = 0.15. The interface never leaves z in [0.1, 0.4], 15 % of the
  height. Every decomposition that cuts z (scotch does) leaves most ranks without interface.
  Decompositions that do not cut z (slabs normal to x or y, columns along z) put every rank over
  the whole height, so the number of ranks with interface is set by the x-y footprint alone.
- Deformation 3D (unit cube, fully 3D flow, sphere at 0.35): no free direction; a static
  decomposition can at most spread the band at one time.
- Weights from the initial band (scotch with weightField): the band grows 2.3 (shear) to 4
  (deformation) times and moves, so initial weights describe the wrong cells after a quarter
  period. This is the rejected route of the fork (FINDINGS 2026-11-04); it is read out statically
  only, to show why, and is not run with the solver.
- Fewer ranks: M / P grows linearly with 1/P, the interface part less than linearly (lambda falls
  when domains grow), so the CPU hours P T(P) fall when the interface part is a large share at 64
  ranks. On an exclusive node fewer ranks also get more memory bandwidth per rank.

## Rows

- PLIC6: `reconstructionScheme plicRDF`, `nAlphaBounds 6` (fvSolution of `roundN/<case>/PLIC6_r1`).
- G6xnK: the current row (fvSolution of `roundN/<case>/G6xn_r1`) plus `ringLinearStencilWhenNew
  true; davofFewSyncs true;` (results equal in every digit to G6xn, FINDINGS 2026-12-07).

The job prints the diff of every row's fvSolution and controlDict against the round-N source.
Profiling on only in the profile runs; timed runs without profiling.

## Cases

S3_N128_co0.5 (shear 3D, 4 194 304 cells, OF Co 0.5, T = 3) and D_N128_co0.5 (deformation 3D,
2 097 152 cells, OF Co 0.5, T = 3), hexahedral. Mesh copied from round N, fields initialised as in
round N. Solver runs on exclusive nodes of one type (`--constraint=i02`, mpsd, 104 cores), rows
interleaved in one job; rank counts 16, 32, 64.

## Steps

S1 (static, no solver): interface cells per rank at the five written times of the stored round-N
runs (PLIC6_r1, G6xn_r1, scotch, 64 ranks).
S2 (static): the same interface cells counted per domain of candidate decompositions of the same
mesh (`decomposePar -cellDist`): scotch, simple slabs (64 1 1), (1 64 1), (1 1 64), hierarchical
(8 8 1), (16 4 1), (4 4 4), multiLevel scotch (8 8), scotch with weightField 10 and 100 on the
initial interface cells. Also the number of processor faces of each.
S3 (profile, 64 ranks, scotch): both rows of both cases with profiling, per-rank sections and
interface cells per rank at the written times.
S4 (rank count): both rows of both cases at 16, 32 and 64 ranks, scotch, interleaved.
S5 (decomposition): the candidate with the lowest time-mean lambda from S2 that does not raise
the processor faces more than five-fold, both rows, 64 ranks, against scotch in the same job. The
choice is appended to this file before S5 is submitted.

## Predictions

P0  Gate: G6xnK and PLIC6 at 64 ranks with scotch reproduce round N's E_shape, E_mass and E_bound
    in every printed digit. Other rank counts and decompositions: E_shape within 1e-3 (relative)
    of the 64-rank value on S3 (resolved interface), within 2 % on D.
P1  S1: at 64 ranks with scotch, at every written time at least 35 ranks hold no interface cell
    on S3 and at least 25 on D; time-mean lambda between 4 and 12 on S3, 2.5 and 8 on D.
P2  S2, shear: simple (64 1 1) or (1 64 1) has a time-mean lambda at most 0.6 of scotch's.
    Falsifier: above 0.8.
P3  S2, deformation: no candidate has a time-mean lambda below 0.7 of scotch's.
P4  S2, weights from the initial band: at t = 1.5 lambda at least 0.9 of scotch's on both cases.
P5  Bound (S3 profiles, derived): perfect balance of the interface work at 64 ranks would bring
    DAVOF's run on S3 to 0.55 to 0.80 of its measured time, plicRDF's to 0.40 to 0.75; the time
    ratio DAVOF / plicRDF under perfect balance 0.55 to 0.85 (it is 0.548 measured).
P6  S4, CPU hours (wall x ranks) relative to 64 ranks on the same node: 16 ranks 0.55 to 0.85 for
    DAVOF and 0.45 to 0.80 for plicRDF; 32 ranks 0.70 to 0.95 and 0.65 to 0.90. Falsifier: 16
    ranks cost at least as much as 64 for either row.
P7  S4: the time ratio DAVOF / plicRDF at 16 ranks between 0.50 and 0.75 (0.548 at 64).
P8  S5 (shear): the chosen static decomposition gives 0.75 to 0.95 of scotch's execution time
    for DAVOF and 0.70 to 0.95 for plicRDF. Falsifier: 0.98 or above (more processor faces eat
    the gain).

How a prediction could hold for the wrong reason: a lower time at 16 ranks can come from memory
bandwidth on an exclusive node (fewer ranks share a socket) and not from the interface balance;
the per-rank profiles (flux and limiter sections, which hold no interface work on most ranks)
separate the two. A decomposition can be faster because it changes the result (rank dependence):
P0 bounds the change of E_shape.

## Decision rule

The recommended option is the one with the largest measured CPU-hour reduction for both rows that
keeps E_shape within P0's band and needs no rule in the method. A rank count or a decomposition is
a run setting, not a method change: it changes both rows; how it is reported (equal ranks, or each
row at its cheapest rank count) is Tomislav's decision. Thresholds and bands in this file are mine.

## Amendment 1 (2026-12-07, about 13:40, before S5 is submitted)

S1/S2 are read (jobs 58220270, 58220271). Processor faces in total (scotch = 1): S3 simpleX and
simpleY 6.77, simpleZ 3.39, hier1641 1.93, hier881 1.50; D simpleX/Y/Z 5.43, hier1641 1.55.
Time-mean lambda relative to scotch: S3 simpleX 0.22, simpleY 0.23, simpleZ 0.30, hier1641 0.44;
D simpleX 0.18, simpleY/Z 0.19, hier1641 0.49.

By the rule of S5 (lowest time-mean lambda with at most five times the processor faces):
S3 -> simpleZ (64 slabs normal to z), D -> hier1641 (16 4 1). The five-fold limit was my guess,
not a measurement; I add simple (64 1 1) as an information row in both cases (6.8 and 5.4 times
the processor faces), judged against the same P8 band but not used for the rule.

S5 jobs: per case one job, 64 ranks, rows PLIC6 and G6xnK, decompositions scotch (control),
the rule's candidate, simpleX, in this order, profiling on as in all runs of this round.
P8 applies to S3 simpleZ; for D hier1641 the same band is my prediction (P8D).

## Amendment 2 (2026-12-07, about 13:45, after S3a, before the remaining submissions)

S3a (job 58220272) measured on shear 3D: 16 ranks cost 0.396 (plicRDF) and 0.432 (DAVOF) of the
CPU hours of 64 ranks. The per-rank profiles show that part of it is not the interface: the
flux section of the ranks without interface work (minimum over ranks) takes 5.1 s for 65 536
cells at 64 ranks and 9.4 s for 262 144 cells at 16 ranks, the limiter 3.8 s and 7.8 s: per cell
the mesh-wide work is about twice as fast at 16 ranks. OpenMPI binds each rank to a NUMA domain
of 13 cores (8 domains per node, `--report-bindings`): 64 ranks put 8 ranks on each domain, 16
ranks only 2. On a node that is shared with other jobs (the normal case) the 16-rank run would
not get that memory bandwidth.

Control added (job rbK, `rb2.sbatch`): both rows at 16 ranks, scotch, with
`--map-by ppr:8:numa --bind-to core` (8 ranks per NUMA domain, the density of the 64-rank run),
shear 3D and deformation 3D. P9 (mine): with the packed placement 16 ranks still cost at most
0.75 of the 64-rank CPU hours for both rows on shear 3D (the interface-balance part of the
saving); falsifier above 0.9.

To stay within six exclusive jobs, the S5 solver job of the deformation case (amendment 1) is
dropped; S5 runs on shear 3D only (job rbXS3). The static S2 numbers of the deformation case
stand as measured.

## Judgement (2026-12-07, about 14:45; tables in REPORT-inv-balance-tables.md)

Jobs 58220270, 58220271 (static), 58220272 (S3a), 58221132 (S3b), 58221133 (Da), 58221209
(S3x), 58221504 (K, packed), 58221900 (Db). All solver runs on exclusive mpsd nodes, profiling on
in every run, libleiaDavof.so 278ffa40, davofAdvectorFoam ff0180aa (main clone, unchanged during
the round).

- P0 held. The 64-rank scotch runs reproduce round N's E_shape, E_mass, E_bound in every digit in
  all five jobs (both rows). Other rank counts and decompositions: S3 at most 5.3e-4 relative
  (plicRDF, simpleZ), D at most 8.1e-3 (DAVOF, 16 ranks; rank dependence where the deformed
  sheet is thin).
- P1 partly falsified. Ranks without interface cells: S3 50 to 59, D 35 to 55 (held). Time-mean
  lambda 19.9 (S3) and 15.8 (D): far above my 4 to 12 and 2.5 to 8. The busiest rank holds 3000
  to 3700 interface cells, the mean is 108 to 432.
- P2 held: simple (64 1 1) 0.22, (1 64 1) 0.23 of scotch's lambda on S3.
- P3 falsified: on D the slabs give 0.18 to 0.19 of scotch's lambda (the sphere is small against
  a scotch domain at 64 ranks; slabs spread it at every time).
- P4 partly falsified: weights 100 give 1.42 (S3) and 1.05 (D) at t = 1.5 (held), weights 10 give
  0.76 on S3 (falsified) and 1.00 on D.
- P5 falsified in the size, held in the ratio. Upper bound of perfect balance at 64 ranks: DAVOF
  0.46 (S3) and 0.54 (D) of its loop time, plicRDF 0.36 and 0.39 (my bands 0.55 to 0.80 and
  0.40 to 0.75). DAVOF / plicRDF under perfect balance 0.69 (S3) and 0.74 (D) against 0.53
  measured (band 0.55 to 0.85 held). Waiting share of DAVOF's step 0.44 (S3) and 0.41 (D).
- P6 falsified in the favourable direction (the falsifier did not fire): CPU hours relative to
  64 ranks, default placement: 16 ranks S3 0.396 (plicRDF) and 0.432 (DAVOF), D 0.385 and 0.481;
  32 ranks S3 0.607 and 0.633, D 0.585 and 0.648. All below my bands.
- P7 held: DAVOF / plicRDF at 16 ranks 0.585 (S3) and 0.667 (D).
- P8 held for simpleZ on S3: DAVOF 0.874, plicRDF 0.708 of scotch's time. Information row
  simpleX: DAVOF 1.297 (slower: flux 20.4 s and predictor 8.8 s against 10.3 and 3.5, the six-
  to sevenfold processor faces), plicRDF 0.998.
- P9 held: with the packed placement (8 ranks per NUMA domain, the density of 64 ranks) 16 ranks
  cost 0.544 (plicRDF) and 0.695 (DAVOF) of the 64-rank CPU hours on S3, 0.491 and 0.677 on D.
  About half of the default-placement saving is memory bandwidth of the emptier node, the rest
  is the interface balance. DAVOF / plicRDF packed: 0.672 (S3), 0.738 (D).

Verdict: fewer ranks is the option. It changes no method, needs no rule, keeps the errors within
the rank spread, and lowers the CPU hours of both rows at every measured step from 64 to 32 to
16 ranks. It lowers plicRDF's more than DAVOF's: plicRDF's reconstruction is the more
interface-bound section, so it suffers more from the imbalance at 64 ranks. The DAVOF saving at
equal ranks is 0.53 at 64 ranks and 0.58 to 0.74 at 16 ranks. A static decomposition is a
per-case choice (slabs normal to z help the shear case because w = 0) and costs DAVOF more in
processor-face work than plicRDF; not recommended. Redistribution inside the step (sketch in the
final report) could at most bring DAVOF to the balanced bound and would not touch plicRDF's
OpenFOAM code: it would make the comparison asymmetric.
