// Transport of the backward map xi(x,t) instead of psi, on a cube mesh, reversed 3D deformation flow (Enright/LeVeque), CFL 0.3 (sum norm).
//   g++ -O3 -march=native -fopenmp map_transport.cpp -o map_transport;  ./map_transport N psi|map lsq|tensor [remapEvery=0]
// WHY (DERIVED): psi = q(xi), q(y) = (|y-x0|^2 - R^2)/(2R). The step is exact for a quadratic. For psi the third derivative is
// (3 xi' xi'' + (xi-x0) xi''')/R, for xi it is xi''' alone. The first term grows with the stretching xi', the second with the distance to the
// drop. Evaluated as q(xi), psi cannot fall below -R/2. Literature: Bellotti & Theillard, JCP 392 (2019) 266; Theillard, JCP 442 (2021) 110478;
// Mercier, Yin & Nave, arXiv:1309.2731. They report false contours without restarts on coarse meshes.
// Departure points: RK4, so that only the interpolation differs. Walls: quadratic extrapolation of the transported field.
// READ-OUT at T/2 and T: SPUR (psi<0, exact >=0), LOST, cells; Em = volume of the symmetric difference over V0 with the phase indicator of the
// mesh (vertex means of psi, trilinear, 4^3 points) for the computed AND the exact psi; Vm = the signed value; Es, Vs = the same with the
// method's own polynomial at the 4^3 points against the exact solution there (sub-cell truth); min psi over -R/2; L1 error of psi in the
// exactly liquid cells over R/2 (the inside of the drop).
// remapEvery k > 0: psi is sampled at the cells every k steps and the map restarts (Bellotti & Theillard without redistancing).
// remapEvery k < 0: CHAIN. The map restarts every |k| steps, the old map is kept, and psi = q(xi_1(xi_2(...xi_m(x)))) is evaluated by lookups. No
//   composite is sampled. An optional 5th argument c keeps at most c maps; then psi is sampled through the oldest ones (a lossy collapse).
//   PREDICTION (before the chain runs; after the runs of remap 10 and 40), chain -40, lsq, N = 64: each short map is smooth, so Em(T/2) below
//   0.05 and Es(T/2) below 0.15, Em(T) below 0.05, LOST and SPUR both below 300 at T/2. FALSIFIED if Es(T/2) >= 0.28 (the value of remap 40).
//   RESULT N = 64 (T/2, T): all maps Es 0.018, 0.036; keep 8 0.055, 0.067; keep 4 0.102, 0.117; psi 1.217, 0.175. PASS.
//   keep c > 0: when c maps are stored, psi is sampled through all of them and the chain is emptied. keep c < 0: only the OLDEST map is
//   folded into the sampled psi (sliding window of |c| maps).
// ONEWAY=1 (environment): no reversal, the second half continues the stretching to 2 x T/2; the sheet is then far below h everywhere.
//   PREDICTION (before the one-way runs, N = 64, at 2 x T/2): psi: liquid generated, Vs > +0.5; all maps: Es < 0.15; keep 4 and keep -4: the
//   sheet breaks up (Vs between -0.9 and -0.2) and generates little: SPUR below 10 % of the psi value. FALSIFIED as a transport with the
//   criterion of the supervisor (breakup allowed, no new volume) if Vs > +0.1 or SPUR above 25 % of the psi value with the limited memory.
//   RESULT N = 64 at 2 x T/2 (Es, Vs, SPUR): psi 2.664, +1.257, 7740; all maps 0.074, -0.006, 112; keep 4 0.486, -0.129, 594 (PASS);
//   keep -4 0.639, -0.189, 794 (10.3 %, just outside the prediction, not falsified). Vs of both lies above the predicted range (less loss).
//   Reversed flow, keep -4, T: Es 0.421, worse than psi (0.175): each sampling of psi costs, and the sliding window samples most often.
// FOLD=1 (environment): a full chain (keep c) is folded into ONE long map, sampled at the cells; psi is never sampled.
//   PREDICTION (before the runs, N = 64, keep 4): one-way 2 x T/2: Es below 0.30 (keep 4 without fold 0.486), SPUR below 400;
//   reversed: T/2 Es below 0.08, T Es below 0.10. FALSIFIED as the better limit if Es at 2 x T/2 is above 0.486.
//   RESULT FOLD, N = 64: one-way Es 0.411, SPUR 594; reversed T/2 0.045, T 0.180. Two of the three predictions MISSED; not falsified by the
//   registered limit (0.486), but no clear gain over keep 4 (T: 0.117). The loss is the sampling of a structure below h, for psi and for xi.
// CLIP=1 (environment): the SAMPLED psi (base) is read with its quadratic value limited to the range of the 8 cell values around the point.
//   This acts once for each collapse, not in each step (in each step such bounds failed, STATUS 11.49).
//   PREDICTION (before the runs, N = 64, chain -40 keep 4, one-way at 2 x T/2): false volume (Es+Vs)/2 from 0.18 to below 0.09; lost volume
//   (Es-Vs)/2 at most 0.40 (0.31 without). FALSIFIED if the false volume stays above 0.14. Resolved accuracy: reversed T at most 0.13 (0.117).
//   Matrix interval x keep (40x8, 100x2, 100x4, 20x8): fewer collapses are better at equal map count (HYPOTHESIS: 100x4 beats 40x4 one-way).
//   RESULT N = 128 (job 60130684; Es at T/2, T): psi 0.373, 0.061; all maps 0.0023, 0.0047 (order 3.0, 2.9 from N = 64); keep 4 with 40 steps
//   0.079, 0.078: at T WORSE than psi. A restart counted in steps comes twice as often in flow time on the finer mesh, so psi is sampled twice
//   as often. PREDICTION for the same flow time for each map as at N = 64 (80 steps), N = 128, keep 4: Es below 0.04 at T/2 and below 0.05 at T.
//   FALSIFIED (the count of samplings is not the cause) if Es at T stays above 0.07.
//   RESULT N = 128, 80 steps, keep 4: Es 0.018 (T/2), 0.023 (T): PASS. But the count of samplings is NOT shown to be the cause: 200 steps, keep 4
//   samples less often and has 0.083, 0.084. The bad rows are those that sample at 0.99 of T/2, where the sheet is thinnest (64: 100x4;
//   128: 40x4, 200x4); the good rows sample last at about 0.8. The reversed flow rewards lucky timing; the one-way flow is the test.
//   RESULT CLIP (64, 40x4, one-way): false volume 0.18 -> 0.12 (registered below 0.09: MISSED; falsified above 0.14: not), lost 0.33, T 0.123 (held).
//   RESULT matrix, one-way Es: 40x4 0.486, 40x8 0.270, 100x2 0.486, 100x4 0.505, 20x8 0.429 (psi 2.66); the hypothesis 100x4 < 40x4 is FALSE.
// LOCAL=1 (environment): at a collapse each cell stores its OWN quadratic of psi, a least-squares fit to 27 points INSIDE the cell (offsets 0, +-h/3),
//   read through the chain, instead of one value for each cell. Across a sheet psi is close to a parabola, so one cell can hold both sides.
//   Ten numbers for each cell, no neighbour data, exact for a quadratic. (The prototype keeps the 27 values; the quadratic is the same.)
//   PREDICTION (before the runs, N = 64): one-way 40x4: Es below 0.15, false volume (Es+Vs)/2 below 0.05. Reversed T: 40x4 below 0.06, and the
//   unlucky 100x4 falls from 0.321 to below 0.12. FALSIFIED if one-way Es of 40x4 is above 0.35.
//   RESULT LOCAL, N = 64: one-way 40x4 Es 0.312, false 0.179, lost 0.133; reversed T 40x4 0.085, 100x4 0.175. ALL predictions MISSED, not falsified.
//   Better than one value for each cell in every row (T/2: 0.031 for 0.102), but the false volume does not fall; min psi is 22 x (-R/2): overshoot.
// LOCAL=1 CLIP=1: the local value is limited to the range of the 27 values of its own cell.  LOCAL=1 FOLD=1: each cell stores the quadratic of the
//   MAP (3 x 10 numbers), psi = q(xi) cannot fall below -R/2 and the gas values stay exact functions of the map.
//   PREDICTION (before the runs, N = 64, 40x4, one-way): CLIP: false below 0.12, lost at most 0.18. FOLD: false below 0.10, Es below 0.25.
//   Each is FALSIFIED as a remedy for the false liquid if its false volume stays above 0.16.
//   RESULT, one-way 2 x T/2, N = 64, 40x4: CLIP Es 0.220, false 0.063, lost 0.157; FOLD Es 0.200, false 0.079, lost 0.121: both PASS.
//   FOLD (map quadratic in each cell), Es at T/2 and T: N = 64 0.026, 0.052; N = 128 (80x4) 0.0054, 0.0108 (order 2.3); psi 1.22, 0.175; 0.373, 0.061.
//   One-way N = 128: Es 0.075, false 0.027, lost 0.048. The unlucky 100x4 still has 0.154 at T and false 0.112 one-way: it depends on the interval.
// TAYLOR=1 (environment): departure point of the solver, x_d = x - dt v + dt^2/2 (v.grad)v, grad v from the 6 face neighbours (steady velocity only).
//   PREDICTION (before the runs): N = 64, 40x4, LOCAL FOLD: each Es changes by less than 20 %. FALSIFIED as harmless if one changes by more than 50 %.
//   RESULT TAYLOR: every Es within 1.5 % of the RK4 row (N = 64, 128): PASS. psi one-way at N = 128: Es 1.516, Vs +0.744 (the map: 0.075, -0.021).
// AUTO=s (environment, with remapEvery < 0): the restart rule. Every 5 steps: restart when max |grad xi - I|_F > s in the cells within 3 layers of a cell
//   with psi < 0. s is one dimensionless number for every mesh and flow; |remapEvery| is then not read.
//   PREDICTION (before the runs; LOCAL FOLD TAYLOR, keep 4, s = 0.25, 0.5, 1, 2): N = 64 one-way Es of s = 0.5, 1, 2 within a factor 1.5 of each other
//   and at most 0.25; number of restarts at N = 64 and 128 equal within 10 %. FALSIFIED as a rule without tuning if the factor is above 2.5.
// FLOW=hill (environment): Hill's spherical vortex, radius R = 0.2, tapered to zero outside 0.3 < rho < 0.48 (the sphere stays a stream surface). The
//   exact interface does not move; the liquid circulates. Each "half" is one period T0 = 2.96 R/U of the vortex ring. psi has no special place
//   here: |x-x0| is not constant on the stream lines, so psi winds up as the map does. At the front pole the normal strain is 3U/R.
//   PREDICTION N = 64: the map (s = 1) has an Es at most one third of that of psi after one and two periods. FALSIFIED as safe for a circulating
//   drop if the Es of the map is above that of psi at either time. (The columns on the inside of the drop are not meaningful for this flow.)
//   RESULT AUTO: one-way N = 64 Es 0.191, 0.174, 0.224 for s = 0.5, 1, 2 (factor 1.3), restarts 48/46 and 23/23 on the two meshes: PASS. s = 0.25: 0.258.
//   Reversed T, N = 64: 0.089, 0.060, 0.098 (factor 1.6); N = 128, s = 1: T/2 0.0066, T 0.0106, one-way 0.065.
//   RESULT hill, Es after one and two periods: N = 64 psi 0.393, 0.454, map 0.088, 0.224; N = 128 psi 0.201, 0.324, map 0.037, 0.115. The limit of one
//   third holds after one period and is MISSED after two (0.49); not falsified. The map loses 21 % of the drop after two periods at N = 64.
// EXT=1 (environment, hill only): the velocity of the closest point of the sphere, u(R n), tapered to zero for rho < R/2, as a velocity extension gives
//   in the coupled solver. It is tangential, so |x-x0| and psi do not change in the exact solution, while the map still winds along the surface.
//   PREDICTION (before the runs, N = 64): psi has Es below 0.005 after two periods; the map is WORSE than psi by more than a factor 5. If so, the map
//   cannot simply replace psi in the coupled solver. If the map has Es below 0.02 the concern is unfounded.
//   RESULT EXT, N = 64, after two periods: psi Es below 5e-5, map 0.0027 (net +0.0009); N = 32: psi 0.0002, map 0.029. Both registered limits are met
//   at once (psi better by far more than 5; the map below 0.02): in a drop at a fixed shape psi is the better transport, the map error is small.
// TURNS=m (environment, hill): each "half" is m periods. PREDICTION, N = 64, EXT, m = 5: the Es of the map after 10 periods is at most 0.015 (linear
//   growth from 0.0027). FALSIFIED as usable for long circulation if it is above 0.03.
//   RESULT TURNS: map Es 0.0125 after 5 and 0.0457 after 10 periods (psi below 5e-5): FALSIFIED as usable alone for long circulation.
// HYB=tau (environment, with map): psi is transported as well. In each step a cell takes the value of the normal quadratic step if its fit residual
//   r = rms_k (psi_k - P(d_k)) / |coefficients of P times h| is at most tau, else psi = q(map). r is 0 for a quadratic; tau is one dimensionless number.
//   PREDICTION (before the runs, N = 64, s = 1, keep 4, tau = 0.003, 0.01, 0.03): deformation one-way and T: Es at most 1.5 x the map (0.174, 0.060);
//   hill EXT after 10 periods: Es below 0.001. PASS needs both flows for at least two neighbouring tau. FALSIFIED if no tau passes both.
//   RESULT HYB, N = 64 (one-way Es, T Es, hill EXT 10 periods Es): tau 0.003: 0.174, 0.060, 0.046; 0.01: 0.174, 0.059, < 5e-5; 0.03: 0.180, 0.059,
//   < 5e-5; 0.1: 0.345, 0.081, < 5e-5; 0.3: 1.418, 0.213, < 5e-5. PASS for 0.01 and 0.03; the window is about one decade wide.
//   HELD-OUT CHECK, tau = 0.03 fixed (before the runs): N = 128 deformation: one-way at most 0.098, T at most 0.016 (1.5 x the map); hill EXT 10 periods
//   below 0.001 (N = 128) and 0.003 (N = 32); hill plain velocity, two periods: at most 1.2 x the map (0.224 at N = 64, 0.115 at N = 128).
//   FALSIFIED as one setting for every mesh if the deformation or the EXT limit is missed by more than a factor 2 on any mesh.
//   RESULT held-out, tau = 0.03: N = 128 one-way 0.073, T 0.0123, hill EXT < 5e-5, hill plain 0.224 (64), 0.116 (128): all hold. hill EXT N = 32: 0.575
//   against 0.003: FALSIFIED as one setting for every mesh. CAUSE (MEASURED): inside the drop the residual of psi creeps to 0.042 > tau while psi is
//   still accurate (error 0.016 of R/2); the wound map is worse (0.15), its value raises the residual to 0.39 and the switch spreads.
// MAPQ=1 (environment, with HYB, LOCAL, FOLD): the map carries its own error: at each fold the residual of the quadratic in the cell, in the units of the
//   residual of psi, plus the value carried by the old map at the same point. A cell uses the map only if r_psi > tau AND r_psi > r_map.
//   PREDICTION (before the runs, tau = 0.03): hill EXT 10 periods N = 32 below 0.003; deformation within 1.5 x the map: N = 64 one-way 0.261, T 0.090;
//   N = 128 one-way 0.098, T 0.016. FALSIFIED if hill N = 32 is above 0.006 or a deformation limit is missed by more than a factor 2.
//   RESULT MAPQ N = 32: hill EXT 10 periods 0.0006 (PASS), one-way 0.532 (map 0.521).
//   SWEEP at N = 64: tau = 1e-9 (no tau), 0.003, 0.03, 0.1. HYPOTHESIS (before the runs): with r_map the lower end of the window opens, so 0.003 passes
//   hill EXT (below 0.001; without r_map 0.046). tau = 1e-9 is a test whether tau can be dropped: dropped only if it passes all limits on all meshes.
//   RESULT MAPQ, tau = 0.03: N = 64 one-way 0.181, T 0.059, hill EXT < 5e-5; N = 128 one-way 0.073, T 0.0144 (limit 0.016); hill plain N = 64 0.225.
//   PASS of all registered limits. HYPOTHESIS on tau = 0.003: holds at N = 64 (< 5e-5), FAILS at N = 32 (0.562). tau = 1e-9 FAILS in hill EXT (0.309 at
//   N = 64, 0.562 at N = 32): tau cannot be dropped. tau = 0.1: one-way 0.346 (limit 0.261), FAILS. Of the values run only 0.03 passes everywhere.
// FLOW=shear: u = (sin^2(pi x) sin(2 pi y), -sin(2 pi x) sin^2(pi y), 0), R = 0.15 at (0.5, 0.75, 0.5), S = 3/pi. A flow that did not choose tau.
// FLOW=two: two drops, R = 0.12 at z = 0.5 -+ 0.2, psi0 = min of the two quadratics, pushed together by u = (sin(2 pi X) cos(2 pi Z), 0,
//   -cos(2 pi X) sin(2 pi Z)), X = x - 0.5, Z = z - 0.5, S = 0.35. The gas film between them (0.16) thins to 0.018 at S (1.1 h at N = 64).
//   HELD-OUT FLOWS, tau = 0.03, s = 1, keep 4, MAPQ, all fixed. PREDICTION (before the runs), N = 64 and 128, both flows, T/2, T and one-way: Es of the
//   local choice is at most 1.5 x the smaller Es of psi alone and the map alone. FALSIFIED if it is above 2 x that, or above psi by more than 10 %, in any
//   row with Es > 0.005. Two drops: the false volume (Es+Vs)/2 is at most the one of psi.
//   FINER SWEEP of tau with MAPQ: 0.01, 0.02, 0.05 on the two limiting cases, hill EXT N = 32 (limit 0.003) and deformation one-way N = 64 (limit 0.261).
//   PREDICTION: 0.02 and 0.05 pass both, 0.01 fails hill EXT N = 32 (the residual of psi reaches 0.042 there).
//   RESULT, rule with tau = 0.03, Es at T/2 (psi, map, rule): shear N = 64 0.174, 0.0076, 0.174; N = 128 0.0425, 0.0022, 0.0425; two N = 64 0.138,
//   0.0039, 0.098; N = 128 0.0264, 0.0008, 0.0264. One-way: shear 0.598, 0.032, 0.087 and 0.224, 0.0084, 0.050; two 1.097, 0.012, 0.126 and 0.360,
//   0.0025, 0.082. FALSIFIED (limit 2 x the smaller): the map is not used at T/2, psi loses accuracy with residuals below tau.
//   False volume of the two drops at most the one of psi: HOLDS. At T (reversed) psi is better than the map at N = 128: 0.0008 against 0.0049 (shear).
//   SWEEP: 0.05 passes both limiting cases (0.221, 0.0006); 0.01 fails hill EXT (0.562) as predicted; 0.02 FAILS too (0.489), prediction MISSED.
// ERR=1 (environment, with HYB > 0, which then has no effect): the choice without tau. The rule with tau compares the residual of ONE step of psi with the
//   error that the map has ADDED UP, so errors of psi below tau grow unseen (N = 32: two drops 0.32 against 0.017 of the map). Both fields now carry an
//   estimate of their error in psi: e(x) = e(x_d) + |d| (rms residual of the quadratic fit of the field), |d| the displacement in cells. For the map the
//   residual is a length and is multiplied with |J^-T grad psi|, J the gradient of the current map; each fold adds its residual times |grad q|. A cell
//   uses the map if e_psi > e_map, and then e_psi = e_map.
//   PREDICTION (before the runs), N = 32 and 64: in the flows deformation, shear, two (T/2, T, one-way) Es at most 1.5 x the smaller Es of psi and map;
//   hill EXT 10 periods below 0.003 (N = 32) and 0.001 (N = 64). FALSIFIED if any row with Es > 0.005 is above 2 x the smaller one, or hill EXT N = 32
//   is above 0.006.
//   RESULT ERR N = 32, T/2 and one-way, as a factor of the map alone: deformation 1.05, 1.32; shear 1.00, 1.00; two 1.00, 1.54 (MISSED 1.5, below 2).
//   hill EXT 10 periods 0.0006: PASS. The same limits are also read at N = 128 (registered here, before the runs; hill EXT below 0.001).
//   RESULT ERR, factor of the smaller of psi and map: T/2 and one-way, N = 64: deformation 1.07, 1.00; shear 1.00, 1.00; two 1.54, 1.55 (1.5 MISSED);
//   N = 128: 1.00 in all six. hill EXT 10 periods < 5e-5 (64, 128): PASS. Reversed T, N = 64: deformation 1.00, shear 0.0157 against 0.0067 of psi
//   (2.3: FALSIFIED as registered), two 1.6 (MISSED). The factor at T comes from psi, whose error cancels on the way back; the map alone has 0.0157 too.
//   In the two drops the mesh phase indicator of rule and map is equal (one-way 0.0098), so the cell values agree and the sub-cell read-out differs.
// KAPPA (extra output line): L2 over the cells at the interface (|psi_exact| < h |grad|) of R (kappa_h(psi) - kappa_h(psi_exact)), both with the same
//   quadratic fit at the cell centre, only where |kappa_h(psi_exact)| h < 0.25; 'used' is the share of the interface cells that this keeps.
//   QUESTION: does the switch between two fields inside the stencil make the curvature noisy? PREDICTION (before the runs), N = 64 and 128, T/2 and one-way,
//   flows deformation, shear, two, hill EXT (2 periods): the L2 of the rule is at most 1.5 x the smaller one of psi and map. FALSIFIED as input for the
//   surface tension if it is above 3 x that in any row with L2 > 0.02.
//   RESULT KAPPA, one-way runs: the rule equals the better field in deformation, shear, hill EXT (N = 64, 128) and two at N = 128. two, N = 64: T/2 0.0458
//   against 0.0095 (4.8: FALSIFIED as registered), one-way 0.421 against 0.160 (2.6). One-way deformation: 12.1 and 13.6, no convergence for map or rule.
//   CAUSE (MEASURED, N = 64): 32 cells at the symmetry plane of the film use psi although its error is 12 times that of the map (1.7e-3, 1.4e-4); both
//   estimates are 5.4e-5. DERIVED: a quadratic fits any three values along one axis exactly, so the residual is ZERO for a kink or a cubic that
//   varies along one mesh axis only.
// ERR=2: the step estimate uses sqrt(residual^2 + J^2), J the rms over the faces of the difference between the quadratics of the two cells at the face
//   centre. In 1D it is h^3 psi''' / 8 for a cubic and O(h) for a kink; it needs the neighbour's coefficients only.
//   PREDICTION (before the runs): two N = 64, T/2 and one-way: Es and KAPPA of the rule at most 1.5 x the map. All other rows of ERR=1 (Es, KAPPA; N = 32,
//   64, 128; hill EXT 10 periods) change by less than 10 %. FALSIFIED if two N = 64 stays above 2 x the map or hill EXT N = 32 is above 0.003.
//   RESULT ERR=2, first rows: two N = 64 equals the map (Es 0.0039, 0.0123; KAPPA 0.0095, 0.160): PASS. hill EXT N = 32, 10 periods 0.0006: PASS.
//   N = 32 one-way: two 1.20 x the map, shear 1.00, deformation 1.26.
// NUMBER OF STORED MAPS (after the literature survey: Mercier et al. and Qu et al. keep two levels). keep = 1 and 2 against 4 with ERR=2, s = 1, N = 64,
//   flows deformation, shear, two, hill EXT (10 periods). In parallel each map of the chain is a lookup that can be on another rank, so fewer are better.
//   PREDICTION (before the runs): keep = 2 has one-way Es at most 1.25 x and keep = 1 at most 2 x the value of keep = 4; hill EXT stays below 0.001.
//   DECISION RULE: the smallest keep whose Es and KAPPA are at most 1.25 x those of keep = 4 in all rows.
//   RESULT, Es as a factor of keep = 4 (T/2, one-way): keep = 2: deformation 2.01, 1.18; shear 1.01, 1.00; two 0.97, 1.55 (1.25 MISSED).
//   keep = 1: deformation 2.18, 1.37; shear 1.01, 1.00; two 0.97, 1.56 (limit 2 HOLDS). hill EXT < 5e-5 for both. By the decision rule keep = 4 stays.
//   NOTED AFTER the runs: the mesh phase indicator Em, which a finite-volume solver reads, changes by at most 7 % for keep = 1 (0.0508 against 0.0475).
//   RESULT ERR=2, N = 64 and 128, T/2 and one-way: Es and KAPPA equal those of the map in deformation, shear and two, and those of psi in hill EXT
//   (10 periods, Es < 5e-5): PASS. Reversed T: 0.0598, 0.0157, 0.0083 (N = 64), 0.0106, 0.0048, 0.0016 (N = 128); psi alone is better at T in the shear
//   flow and the two drops (0.0067, 0.0052; 0.0008, 0.0009), its error cancels on the way back.
// CONTROL: psi lsq must give SPUR/LOST 3733/742 (N=64) and 1069/190 (N=32) at T/2 as in the solver, Em near 0.994 and 1.806.
// PREDICTION (before the first run), map lsq, N=64, T/2: SPUR below 1100 (-70 %), Em below 0.35; at T Em at most 0.153 (the psi value).
// FALSIFIED as the route if Em(T/2) >= 0.6. Wrong-reason check: LOST must not grow beyond 742 (a sheet that vanishes also has no SPUR).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <algorithm>
using namespace std; typedef vector<double> V; const double PI = M_PI; double R = 0.15, X0 = 0.35; bool hill = false, shear = false, two = false;
int N; double h;
struct P3 { double x, y, z; };
static P3 velHill(const P3& p) { double x=p.x-X0,y=p.y-X0,z=p.z-X0,r2=x*x+y*y,d2=r2+z*z,d=sqrt(d2),a2=R*R; P3 u; if (d<R) { double c=1.5/a2; u={c*x*z,c*y*z,c*(a2-2*r2-z*z)}; }
  else { double k=.5*R*a2/(d2*d),n=-z/d; u={-k*3*n*x/d,-k*3*n*y/d,-1-k*(3*n*z/d+1)}; } double g=d<.3?1:d>.48?0:pow(cos(.5*PI*(d-.3)/.18),2); return {g*u.x,g*u.y,g*u.z}; }
bool ext=false;
static inline P3 vel(const P3& p) { if (hill&&ext) { double x=p.x-X0,y=p.y-X0,z=p.z-X0,d=sqrt(x*x+y*y+z*z); if (d<.5*R||d>.48) return {0,0,0}; double c=R*(1-1e-12)/d; P3 u=velHill({X0+c*x,X0+c*y,X0+c*z});
    double g=d<.75*R?pow(sin(.5*PI*(d-.5*R)/(.25*R)),2):d>.3?pow(cos(.5*PI*(d-.3)/.18),2):1; return {g*u.x,g*u.y,g*u.z}; } if (hill) return velHill(p); if (shear) { double a=sin(PI*p.x),b=sin(PI*p.y); return {a*a*sin(2*PI*p.y),-sin(2*PI*p.x)*b*b,0}; }
  if (two) { double a=2*PI*(p.x-.5),b=2*PI*(p.z-.5); return {sin(a)*cos(b),0,-cos(a)*sin(b)}; } double sx = sin(PI*p.x), sy = sin(PI*p.y), sz = sin(PI*p.z), a = sin(2*PI*p.x), b = sin(2*PI*p.y), c = sin(2*PI*p.z);
  return {2*sx*sx*b*c, -a*sy*sy*c, -a*b*sz*sz}; }
static inline P3 ax(const P3& p, double s, const P3& k) { return {p.x + s*k.x, p.y + s*k.y, p.z + s*k.z}; }
static inline P3 rk4(const P3& p, double s) { P3 a = vel(p), b = vel(ax(p, .5*s, a)), c = vel(ax(p, .5*s, b)), d = vel(ax(p, s, c));
  return {p.x + s/6*(a.x+2*b.x+2*c.x+d.x), p.y + s/6*(a.y+2*b.y+2*c.y+d.y), p.z + s/6*(a.z+2*b.z+2*c.z+d.z)}; }
static bool dist=false; static inline double q(double x, double y, double z) { if (shear) y-=.25; if (two) z=.5+fabs(z-.5)-.2; double e=((x-X0)*(x-X0) + (y-X0)*(y-X0) + (z-X0)*(z-X0) - R*R); return dist?sqrt(max(0.,e+R*R))-R:e/(2*R); }
double Bop[9][27]; int O[27][3];
void setup() { int m = 0; for (int i=-1;i<2;i++) for (int j=-1;j<2;j++) for (int k=-1;k<2;k++,m++) { O[m][0]=i; O[m][1]=j; O[m][2]=k; }
  double A[27][9], M[9][18] = {}; for (m=0;m<27;m++) { double x=O[m][0], y=O[m][1], z=O[m][2], a[9]={x,y,z,.5*x*x,.5*y*y,.5*z*z,x*y,x*z,y*z}, r=x*x+y*y+z*z, w = r>0?1/r:0;
    memcpy(A[m],a,sizeof a); for (int i=0;i<9;i++) for (int j=0;j<9;j++) M[i][j]+=w*a[i]*a[j]; }
  for (int i=0;i<9;i++) M[i][9+i]=1; for (int i=0;i<9;i++) { int p=i; for (int r=i;r<9;r++) if (fabs(M[r][i])>fabs(M[p][i])) p=r; swap(M[i],M[p]); double d=M[i][i];
    for (int j=0;j<18;j++) M[i][j]/=d; for (int r=0;r<9;r++) if (r!=i) { double f=M[r][i]; for (int j=0;j<18;j++) M[r][j]-=f*M[i][j]; } }
  for (int i=0;i<9;i++) for (m=0;m<27;m++) { double r=O[m][0]*O[m][0]+O[m][1]*O[m][1]+O[m][2]*O[m][2], w=r>0?1/r:0, s=0; for (int j=0;j<9;j++) s+=M[i][9+j]*A[m][j]; Bop[i][m]=s*w; } }
// 27 weights of the step at the lattice displacement (x,y,z)
static inline void weights(bool T, double x, double y, double z, double* w) {
  if (T) { double L[3][3]; double t[3]={x,y,z}; for (int a=0;a<3;a++) { L[a][0]=.5*t[a]*(t[a]-1); L[a][1]=1-t[a]*t[a]; L[a][2]=.5*t[a]*(t[a]+1); }
    for (int m=0;m<27;m++) w[m]=L[0][O[m][0]+1]*L[1][O[m][1]+1]*L[2][O[m][2]+1]; return; }
  double b[9]={x,y,z,.5*x*x,.5*y*y,.5*z*z,x*y,x*z,y*z}, s=0; for (int m=0;m<27;m++) { w[m]=0; for (int i=0;i<9;i++) w[m]+=b[i]*Bop[i][m]; s+=w[m]; } w[13]=1-(s-w[13]); }
inline long id(int i,int j,int k) { return (long(i)*(N+2)+j)*(N+2)+k; }
void ghosts(V& f) { int n=N+2; for (int a=0;a<3;a++) { 
  #pragma omp parallel for collapse(2)
  for (int u=0;u<n;u++) for (int v=0;v<n;v++) { auto I=[&](int w){ return a==0?id(w,u,v):a==1?id(u,w,v):id(u,v,w); };
    if ((u==0||u==n-1||v==0||v==n-1) && a<2) {} f[I(0)]=3*f[I(1)]-3*f[I(2)]+f[I(3)]; f[I(N+1)]=3*f[I(N)]-3*f[I(N-1)]+f[I(N-2)]; } } }
int main(int c, char** v) { dist=getenv("PROFILE")&&!strcmp(getenv("PROFILE"),"distance"); hill=getenv("FLOW")&&!strcmp(getenv("FLOW"),"hill"); if (hill) { R=.2; X0=.5; ext=getenv("EXT"); } const string flow=getenv("FLOW")?getenv("FLOW"):""; shear=flow=="shear"; two=flow=="two"; if (shear) X0=.5; if (two) { X0=.5; R=.12; } N=atoi(v[1]); bool map=!strcmp(v[2],"map"), T=!strcmp(v[3],"tensor"); int remap=c>4?atoi(v[4]):0; h=1.0/N; setup();
  long G=long(N+2)*(N+2)*(N+2); int nf=map?3:1; const double hyb=map&&getenv("HYB")?atof(getenv("HYB")):0; V hp(hyb>0?G:0), hn(hyb>0?G:0); vector<char> hf(hyb>0?G:0,0); vector<V> f(nf,V(G)), g(nf,V(G)); vector<vector<V>> chain; int keep=c>5?atoi(v[5]):1<<30; V base; // base: psi at the last restart (empty: the analytic q)
  auto C=[&](int i){ return (i-.5)*h; };
  for (int i=0;i<N+2;i++) for (int j=0;j<N+2;j++) for (int k=0;k<N+2;k++) { double x=C(i),y=C(j),z=C(k); if (map) { f[0][id(i,j,k)]=x; f[1][id(i,j,k)]=y; f[2][id(i,j,k)]=z; if (hyb>0) hp[id(i,j,k)]=q(x,y,z); } else f[0][id(i,j,k)]=q(x,y,z); }
  const bool taylor=getenv("TAYLOR"); auto tay=[&](P3 p,double s){ P3 u=vel(p),a=vel({p.x+h,p.y,p.z}),b=vel({p.x-h,p.y,p.z}),c1=vel({p.x,p.y+h,p.z}),d=vel({p.x,p.y-h,p.z}),e=vel({p.x,p.y,p.z+h}),g1=vel({p.x,p.y,p.z-h});
    auto A=[&](double P3::*m){ return (u.x*(a.*m-b.*m)+u.y*(c1.*m-d.*m)+u.z*(e.*m-g1.*m))/(2*h); }; P3 q1={A(&P3::x),A(&P3::y),A(&P3::z)}; return ax(ax(p,s,u),.5*s*s,q1); };
  const bool clip=getenv("CLIP");
  auto Xi=[&](double x,double y,double z){ for (size_t l=chain.size();l-->0;) { int i=min(N,max(1,int(x/h)+1)),j=min(N,max(1,int(y/h)+1)),k=min(N,max(1,int(z/h)+1)); double w[27],r[3]; weights(T,(x-C(i))/h,(y-C(j))/h,(z-C(k))/h,w);
      for (int e=0;e<3;e++) { r[e]=0; const double* F=chain[l][e].data()+id(i,j,k); for (int m=0;m<27;m++) r[e]+=w[m]*F[(O[m][0]*(N+2)+O[m][1])*(N+2)+O[m][2]]; } x=r[0]; y=r[1]; z=r[2]; }
    return P3{x,y,z}; };
  const bool loc=getenv("LOCAL"); V lb; const bool mloc=loc&&getenv("FOLD"); V lm, lq; const bool mq=getenv("MAPQ"); /* 3 x 27 map values inside each cell */ // 27 values inside each cell at the last collapse
  auto Full=[&](double x,double y,double z){ P3 p=Xi(x,y,z); if (!lm.empty()) { x=p.x; y=p.y; z=p.z; int i=min(N,max(1,int(x/h)+1)),j=min(N,max(1,int(y/h)+1)),k=min(N,max(1,int(z/h)+1)); double w[27]; weights(false,3*(x-C(i))/h,3*(y-C(j))/h,3*(z-C(k))/h,w);
      const double* L=&lm[81*((long(i-1)*N+j-1)*N+k-1)]; p={0,0,0}; for (int m=0;m<27;m++) { p.x+=w[m]*L[3*m]; p.y+=w[m]*L[3*m+1]; p.z+=w[m]*L[3*m+2]; } } return p; };
  auto Mq=[&](double x,double y,double z){ if (lq.empty()) return 0.; P3 p=Xi(x,y,z); int i=min(N,max(1,int(p.x/h)+1)),j=min(N,max(1,int(p.y/h)+1)),k=min(N,max(1,int(p.z/h)+1)); return lq[(long(i-1)*N+j-1)*N+k-1]; };
  auto Q=[&](double x,double y,double z){ P3 p=Full(x,y,z); x=p.x; y=p.y; z=p.z;
    if (loc && !lb.empty()) { int i=min(N,max(1,int(x/h)+1)),j=min(N,max(1,int(y/h)+1)),k=min(N,max(1,int(z/h)+1)); double w[27],s=0; weights(false,3*(x-C(i))/h,3*(y-C(j))/h,3*(z-C(k))/h,w);
      const double* L=&lb[27*((long(i-1)*N+j-1)*N+k-1)]; double lo=1e300,hi=-1e300; for (int m=0;m<27;m++) { s+=w[m]*L[m]; lo=min(lo,L[m]); hi=max(hi,L[m]); } return clip?min(hi,max(lo,s)):s; }
    if (base.empty()) return q(x,y,z); int i=min(N,max(1,int(x/h)+1)),j=min(N,max(1,int(y/h)+1)),k=min(N,max(1,int(z/h)+1)); double w[27]; weights(T,(x-C(i))/h,(y-C(j))/h,(z-C(k))/h,w);
    double s=0; for (int m=0;m<27;m++) s+=w[m]*base[id(i+O[m][0],j+O[m][1],k+O[m][2])];
    if (clip) { int a=max(0,min(N,int(x/h+.5))),b=max(0,min(N,int(y/h+.5))),d=max(0,min(N,int(z/h+.5))); double lo=1e300,hi=-1e300; for (int t=0;t<8;t++) { double e=base[id(a+(t>>2),b+((t>>1)&1),d+(t&1))]; lo=min(lo,e); hi=max(hi,e); } s=min(hi,max(lo,s)); } return s; };
  double vm=0; for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { P3 u=vel({C(i),C(j),C(k)}); vm=max(vm,fabs(u.x)+fabs(u.y)+fabs(u.z)); }
  bool one=getenv("ONEWAY"); double S=two?.35:hill?2.96*R*(getenv("TURNS")?atof(getenv("TURNS")):1):3/PI; const double dur=getenv("DURATION")?atof(getenv("DURATION")):1; if (!hill) S*=dur; const int nd=max(60,int(ceil(60*dur))); // DURATION = f (environment): each half lasts f x the usual time
  if (!strcmp(v[2],"sheet")) { // exact surface: area A, mean thickness 2V/A and the quantiles (over the area) of the local thickness, the way from the surface to the other side along the inward normal
    const int na=200, nb=400; double c0[3]={X0,X0+(shear?.25:0),X0}; for (int half=1;half<3;half++) { vector<P3> M(long(na+1)*(nb+1)); auto move=[&](P3 p,double sg){ for (int s=0;s<nd*half;s++) p=rk4(p,sg*S/nd); return p; };
      #pragma omp parallel for
      for (int i=0;i<=na;i++) for (int j=0;j<=nb;j++) { double t=PI*i/na,u=2*PI*j/nb; M[long(i)*(nb+1)+j]=move({c0[0]+R*sin(t)*cos(u),c0[1]+R*sin(t)*sin(u),c0[2]+R*cos(t)},1); }
      vector<array<double,2>> L(long(na)*nb); const double st=5e-4;
      #pragma omp parallel for schedule(dynamic)
      for (int i=0;i<na;i++) for (int j=0;j<nb;j++) { P3 a=M[long(i)*(nb+1)+j],b=M[long(i+1)*(nb+1)+j],c=M[long(i+1)*(nb+1)+j+1],e=M[long(i)*(nb+1)+j+1]; P3 d1={c.x-a.x,c.y-a.y,c.z-a.z},d2={e.x-b.x,e.y-b.y,e.z-b.z};
        P3 nn={.5*(d1.y*d2.z-d1.z*d2.y),.5*(d1.z*d2.x-d1.x*d2.z),.5*(d1.x*d2.y-d1.y*d2.x)}; double ar=sqrt(nn.x*nn.x+nn.y*nn.y+nn.z*nn.z); P3 m={.25*(a.x+b.x+c.x+e.x),.25*(a.y+b.y+c.y+e.y),.25*(a.z+b.z+c.z+e.z)}; L[long(i)*nb+j]={-1,ar}; if (ar<1e-14||i%2||j%2) continue;
        double sg=0; for (int t=-1;t<2;t+=2) { P3 y=move(ax(m,t*st/ar,nn),-1); if (q(y.x,y.y,y.z)<0) { sg=t; break; } } if (sg==0) { L[long(i)*nb+j][0]=0; continue; } double w=st; while (w<2*R) { w+=st; P3 y=move(ax(m,sg*w/ar,nn),-1); if (q(y.x,y.y,y.z)>=0) break; } L[long(i)*nb+j][0]=w; }
      double A=0,T=0; for (auto& l:L) { A+=l[1]; if (l[0]>=0) T+=l[1]; } L.erase(remove_if(L.begin(),L.end(),[](const array<double,2>& l){ return l[0]<0; }),L.end()); sort(L.begin(),L.end()); printf("SHEET %s time %.4f area/initial %.3f 2V/A %.5f quantiles 10 25 50 75 90:",flow.empty()?"deformation":flow.c_str(),S*half,A/(4*PI*R*R),8./3*PI*R*R*R/A);
      double g=0; size_t k=0; for (double f:{.1,.25,.5,.75,.9}) { while (k+1<L.size()&&g+L[k][1]<f*T) g+=L[k++][1]; printf(" %.5f",L[k][0]); } printf("\n"); } return 0; }
  int n=ceil(S/(.3*h/vm)); double ds=S/n; fprintf(stderr,"steps for each half: %d\n",n); V W(27L*N*N*N); int step=0, K=4; double V0=(two?2:1)*4./3*PI*R*R*R, vs=h*h*h/(K*K*K);
  auto resid=[&](const V& F,long I,const int* off){ double c0=F[I],b[9]={},d=0,e=0; for (int i=0;i<9;i++) { for (int m=0;m<27;m++) b[i]+=Bop[i][m]*(F[I+off[m]]-c0); d+=b[i]*b[i]; }
    for (int m=0;m<27;m++) { double x=O[m][0],y=O[m][1],z=O[m][2]; double P=b[0]*x+b[1]*y+b[2]*z+.5*(b[3]*x*x+b[4]*y*y+b[5]*z*z)+b[6]*x*y+b[7]*x*z+b[8]*y*z, t=F[I+off[m]]-c0-P; e+=t*t; } return sqrt(e/26/(d+1e-300)); };
  const bool err=hyb>0&&getenv("ERR"); const bool jmp=err&&atoi(getenv("ERR"))==2; V cf(jmp?36*G:0); V ep(err?G:0),em(err?G:0),en(err?G:0); // error estimates of psi and of the map, in the units of psi
  auto rmsr=[&](const V& F,long I,const int* off,double* b){ double c0=F[I],e=0; for (int i=0;i<9;i++) { b[i]=0; for (int m=0;m<27;m++) b[i]+=Bop[i][m]*(F[I+off[m]]-c0); }
    for (int m=0;m<27;m++) { double x=O[m][0],y=O[m][1],z=O[m][2],P=b[0]*x+b[1]*y+b[2]*z+.5*(b[3]*x*x+b[4]*y*y+b[5]*z*z)+b[6]*x*y+b[7]*x*z+b[8]*y*z,t=F[I+off[m]]-c0-P; e+=t*t; } return sqrt(e/26); };
  auto lin=[&](const V& F,double x,double y,double z){ x=min(N+.5,max(.5,x/h+.5)); y=min(N+.5,max(.5,y/h+.5)); z=min(N+.5,max(.5,z/h+.5)); int i=min(N-1,max(1,int(x))),j=min(N-1,max(1,int(y))),k=min(N-1,max(1,int(z)));
    double a=min(1.,max(0.,x-i)),b=min(1.,max(0.,y-j)),d=min(1.,max(0.,z-k)),s=0; for (int t=0;t<8;t++) s+=((t>>2)?a:1-a)*(((t>>1)&1)?b:1-b)*((t&1)?d:1-d)*F[id(i+(t>>2),j+((t>>1)&1),k+(t&1))]; return s; };
  const double autoS=getenv("AUTO")?atof(getenv("AUTO")):0; int nre=0;
  auto due=[&](){ for (auto& F:f) ghosts(F); vector<char> A(G,0),B2; 
    #pragma omp parallel for collapse(3)
    for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); A[I]=(hyb>0?hp[I]:Q(f[0][I],f[1][I],f[2][I]))<0; }
    long st[3]={long(N+2)*(N+2),N+2,1}; for (int l=0;l<3;l++) { B2=A;
      #pragma omp parallel for collapse(3)
      for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); for (int a=0;a<3;a++) if (B2[I+st[a]]||B2[I-st[a]]) A[I]=1; } }
    double mx=0;
    #pragma omp parallel for collapse(3) reduction(max:mx)
    for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); if (!A[I]) continue; double e=0; for (int a=0;a<3;a++) for (int b=0;b<3;b++) { double g1=(f[a][I+st[b]]-f[a][I-st[b]])/(2*h)-(a==b); e+=g1*g1; } mx=max(mx,e); }
    return sqrt(mx)>autoS; };
  const int fup=!strcmp(v[2],"up2")?2:!strcmp(v[2],"up1")?1:!strcmp(v[2],"hq")?3:!strcmp(v[2],"hl")?4:0; V CU(fup||!strcmp(v[2],"e12")||!strcmp(v[2],"e8")||!strcmp(v[2],"e3")?9*G:0); // up2: quadratic at the faces, up1: linear at the faces; hq, hl: quadratic, linear at the faces at t + dt/2
  // e12, e8: flux form, upwind face value psi_U + g.d + q H_aa from the quadratic FIT; e12 (q = 1/12): the polynomial keeps the cell mean; e8 (q = 1/8): it keeps the value at the cell centre
  // weno: the classical advection of the level set method, Hamilton-Jacobi WENO of fifth order with SSP-RK3, velocity at the cell centre, no reinitialisation
  // e3: cell MEANS of psi, e12 face value, the MEAN normal velocity of the face (3 x 3 Gauss points) and the covariance of velocity and psi on the face, h^2/12 sum_b d_b u_a d_b psi: third order for a variable solenoidal velocity
  const bool e3=!strcmp(v[2],"e3"); V MN; const int eq=e3||!strcmp(v[2],"e12")?1:!strcmp(v[2],"e8")?2:0; const bool weno=!strcmp(v[2],"weno"), eul=!strcmp(v[2],"eul")||weno||eq; V E1(eul?G:0); vector<vector<float>> UF(eul?3:0,vector<float>(eul?G:0)); // UF[a][I]: velocity component a at the face between I and I + e_a
  for (int a=0;a<3&&eul;a++) for (int i=0;i<=N;i++) for (int j=0;j<=N;j++) for (int k=0;k<=N;k++) { P3 u=vel({C(i)+(a==0)*h/2,C(j)+(a==1)*h/2,C(k)+(a==2)*h/2}); UF[a][id(i,j,k)]=a==0?u.x:a==1?u.y:u.z; }
  for (int a=0;a<3&&e3;a++) for (int i=0;i<=N+1;i++) for (int j=0;j<=N+1;j++) for (int k=0;k<=N+1;k++) { const double gx=h*sqrt(.15); double s=0; for (int l=-1;l<2;l++) for (int m=-1;m<2;m++) { double x[3]={C(i),C(j),C(k)}; x[a]+=h/2; x[(a+1)%3]+=l*gx; x[(a+2)%3]+=m*gx; P3 u=vel({x[0],x[1],x[2]}); s+=(l?5:8)*(m?5:8)/324.*(a==0?u.x:a==1?u.y:u.z); } UF[a][id(i,j,k)]=s; }
  for (int half=0;half<2;half++) { double sg=half&&!one?-1:1;
    #pragma omp parallel for collapse(3)
    for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { P3 p={C(i),C(j),C(k)}, d=taylor?tay(p,-sg*ds):rk4(p,-sg*ds); weights(T,(d.x-p.x)/h,(d.y-p.y)/h,(d.z-p.z)/h,&W[27*((long(i-1)*N+j-1)*N+k-1)]); }
    int off[27]; for (int m=0;m<27;m++) off[m]=(O[m][0]*(N+2)+O[m][1])*(N+2)+O[m][2];
    auto lap=[&](double c){ ghosts(f[0]); V D(G); // adds c x the trace of the Hessian of the fit: 1/24 turns values at the cell centres into cell means, -1/24 turns means into values
      #pragma omp parallel for collapse(2)
      for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); double t=0; for (int a=3;a<6;a++) for (int m=0;m<27;m++) t+=Bop[a][m]*(f[0][I+off[m]]-f[0][I]); D[I]=c*t; } for (long I=0;I<G;I++) f[0][I]+=D[I]; };
    if (e3) { if (half) f[0]=MN; else lap(1./24); }
    const bool file=!strcmp(v[2],"file"); // psi of an OpenFOAM run on the same cube mesh (blockMesh order, ascii volScalarField): FIELD1 at T/2, FIELD2 at the end; only the read-out of this program is used
    if (file) { const char* fn=getenv(half?"FIELD2":"FIELD1"); FILE* fp=fn?fopen(fn,"r"):0; if (!fp) { printf("no field %s\n",fn?fn:"?"); return 1; } char l[512]; bool at=false; while (fgets(l,512,fp)) if (strstr(l,"internalField")) { at=strstr(l,"nonuniform"); break; }
      long nc=0; if (!at||fscanf(fp,"%ld",&nc)!=1||nc!=long(N)*N*N||fscanf(fp," (")) { printf("%s: no list of %ld cells\n",fn,long(N)*N*N); return 1; } for (int k=1;k<=N;k++) for (int j=1;j<=N;j++) for (int i=1;i<=N;i++) if (fscanf(fp,"%lf",&f[0][id(i,j,k)])!=1) { printf("%s: short list\n",fn); return 1; } fclose(fp); }
    for (int s=0;s<n&&!file;s++) { if (err) { for (auto& F:f) ghosts(F); ghosts(hp);
        if (jmp) {
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); for (int e=0;e<4;e++) { const V& F=e<3?f[e]:hp; double* b=&cf[36*I+9*e]; for (int a=0;a<9;a++) { b[a]=0; for (int m=0;m<27;m++) b[a]+=Bop[a][m]*(F[I+off[m]]-F[I]); } } } }
        auto jump=[&](const V& F,int e,int i,int j,int k){ long I=id(i,j,k),st[3]={long(N+2)*(N+2),N+2,1}; int x[3]={i,j,k}; double s2=0; int nf2=0; for (int a=0;a<3;a++) for (int t=-1;t<2;t+=2) { if (x[a]+t<1||x[a]+t>N) continue;
            long L=I+t*st[a]; const double *b=&cf[36*I+9*e],*g1=&cf[36*L+9*e]; double d=F[I]+.5*t*b[a]+.125*b[3+a]-F[L]+.5*t*g1[a]-.125*g1[3+a]; s2+=d*d; nf2++; } return s2/max(1,nf2); };
        #pragma omp parallel for collapse(2) schedule(dynamic,16)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); P3 p={C(i),C(j),C(k)},d=taylor?tay(p,-sg*ds):rk4(p,-sg*ds); double D=sqrt(pow(d.x-p.x,2)+pow(d.y-p.y,2)+pow(d.z-p.z,2))/h;
          double gp[9],J[3][9],rf=0; double rp=rmsr(hp,I,off,gp); if (jmp) rp=sqrt(rp*rp+jump(hp,3,i,j,k)); for (int a=0;a<3;a++) { double t=rmsr(f[a],I,off,J[a]); rf+=t*t; if (jmp) rf+=jump(f[a],a,i,j,k); } rf=sqrt(rf); // J[a][b] = h d f_a / d x_b
          double c[3][3]; for (int a=0;a<3;a++) for (int b=0;b<3;b++) { int a1=(a+1)%3,a2=(a+2)%3,b1=(b+1)%3,b2=(b+2)%3; c[a][b]=J[a1][b1]*J[a2][b2]-J[a1][b2]*J[a2][b1]; } double det=J[0][0]*c[0][0]+J[0][1]*c[0][1]+J[0][2]*c[0][2],gn=0;
          for (int a=0;a<3;a++) { double t=(c[a][0]*gp[0]+c[a][1]*gp[1]+c[a][2]*gp[2])/(fabs(det)+1e-300); gn+=t*t; } gn=sqrt(gn);
          en[I]=lin(em,d.x,d.y,d.z)+D*rf*gn; double e=lin(ep,d.x,d.y,d.z)+D*rp; hf[I]=e>en[I]; hn[I]=min(e,en[I]); }
        swap(em,en); swap(ep,hn); }
      if (eul) { const long st[3]={long(N+2)*(N+2),N+2,1}; auto rhs=[&](V& A,V& B) { ghosts(A);
          if (weno) { auto W5=[](double a,double b,double c,double d,double e){ double s1=13./12*pow(a-2*b+c,2)+.25*pow(a-4*b+3*c,2),s2=13./12*pow(b-2*c+d,2)+.25*pow(b-d,2),s3=13./12*pow(c-2*d+e,2)+.25*pow(3*c-4*d+e,2),ep=1e-6*max({a*a,b*b,c*c,d*d,e*e})+1e-99;
                double x=.1/pow(s1+ep,2),y=.6/pow(s2+ep,2),z=.3/pow(s3+ep,2); return (x*(a/3-7*b/6+11*c/6)+y*(-b/6+5*c/6+d/3)+z*(c/3+5*d/6-e/6))/(x+y+z); };
            #pragma omp parallel for collapse(2)
            for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); int x[3]={i,j,k}; P3 u=vel({C(i),C(j),C(k)}); double c[3]={sg*u.x,sg*u.y,sg*u.z},r=0;
              for (int a=0;a<3;a++) { const int t=c[a]>0?1:-1; auto D=[&](int m){ int p=min(N,max(0,t>0?x[a]+m:x[a]-m-1)); long J=I+(p-x[a])*st[a]; return A[J+st[a]]-A[J]; }; r-=c[a]*W5(D(-3),D(-2),D(-1),D(0),D(1)); } B[I]=r/h; } // D(m): one-sided differences from the upwind side
            return; }
          if (eq) {
            #pragma omp parallel for collapse(2)
            for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); for (int a=0;a<(e3?9:6);a++) { double t=0; for (int m=0;m<27;m++) t+=Bop[a][m]*(A[I+off[m]]-A[I]); CU[9*I+a]=t; } } }
          // Gauss linearUpwind with the Gauss linear gradient, flux form, face velocity at the face centre
          #pragma omp parallel for collapse(2)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); int x[3]={i,j,k}; double r=0; for (int a=0;a<3;a++) for (int t=-1;t<2;t+=2) { int y=x[a]+t; if (y<1||y>N) continue; float u=UF[a][I+(t<0?-st[a]:0)]; double phi=sg*t*u; // outflow > 0
                long U=phi>0?I:I+t*st[a]; int d=phi>0?t:-t; double v=eq?A[U]+.5*d*CU[9*U+a]+(eq==1?1./12:.125)*CU[9*U+3+a]:A[U]+.25*d*(A[U+st[a]]-A[U-st[a]]); r-=phi*(v-A[I]);
                if (e3) { const long J=I+(t<0?-st[a]:0); const int X[3][3]={{0,6,7},{6,0,8},{7,8,0}}; double cv=0; for (int b=0;b<3;b++) if (b!=a) cv+=.5*(UF[a][J+st[b]]-UF[a][J-st[b]])*(CU[9*U+b]+.5*d*CU[9*U+X[a][b]]); r-=sg*t*cv/12; } } B[I]=r/h; } };
        V &A=f[0],&B=g[0]; rhs(A,B); 
        #pragma omp parallel for
        for (long I=0;I<G;I++) E1[I]=A[I]+ds*B[I];
        rhs(E1,B);
        #pragma omp parallel for
        for (long I=0;I<G;I++) E1[I]=.75*A[I]+.25*(E1[I]+ds*B[I]);
        rhs(E1,B);
        #pragma omp parallel for
        for (long I=0;I<G;I++) A[I]=A[I]/3+2./3*(E1[I]+ds*B[I]); continue; }
      if (fup) { ghosts(f[0]); const V& F=f[0]; const long st[3]={long(N+2)*(N+2),N+2,1}; // the quadratic fit with upwinded faces: psi_c + sum_a |d_a| (P_up(x_up) - P_c(x_dn)) + d.H.d/2; exact for a quadratic
        #pragma omp parallel for collapse(2)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); for (int a=0;a<9;a++) { double t=0; for (int m=0;m<27;m++) t+=Bop[a][m]*(F[I+off[m]]-F[I]); CU[9*I+a]=t; } }
        #pragma omp parallel for collapse(2)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); P3 p={C(i),C(j),C(k)},e=taylor?tay(p,-sg*ds):rk4(p,-sg*ds); double d[3]={(e.x-p.x)/h,(e.y-p.y)/h,(e.z-p.z)/h}; const double* c=&CU[9*I]; int x[3]={i,j,k};
          if (fup>2) { double r=F[I]; for (int a=0;a<3;a++) { int t=d[a]>0?1:-1,y=x[a]+t; double z[3]={d[0]/2,d[1]/2,d[2]/2}; z[a]-=.5*t; const double o=F[I]; auto pol=[&](const double* b){ double s=b[0]*z[0]+b[1]*z[1]+b[2]*z[2]; if (fup==3) s+=.5*(b[3]*z[0]*z[0]+b[4]*z[1]*z[1]+b[5]*z[2]*z[2])+b[6]*z[0]*z[1]+b[7]*z[0]*z[2]+b[8]*z[1]*z[2]; return s; };
              if (y<1||y>N) { double e0=pol(c); z[a]+=t; r+=fabs(d[a])*(pol(c)-e0); continue; } long J=I+t*st[a]; r+=fabs(d[a])*(F[J]+pol(&CU[9*J])-o-pol(c)); } g[0][I]=r; continue; } // faces at t + dt/2 (Hancock, unsplit)
          double r=F[I]+.5*(d[0]*d[0]*c[3]+d[1]*d[1]*c[4]+d[2]*d[2]*c[5])+d[0]*d[1]*c[6]+d[0]*d[2]*c[7]+d[1]*d[2]*c[8];
          for (int a=0;a<3;a++) { int t=d[a]>0?1:-1,y=x[a]+t; double q1=fup==2?.125:0; if (y<1||y>N) { r+=d[a]*c[a]; continue; } long J=I+t*st[a]; const double* n=&CU[9*J]; r+=fabs(d[a])*(F[J]-.5*t*n[a]+q1*n[3+a]-F[I]+.5*t*c[a]-q1*c[3+a]); } g[0][I]=r; }
        swap(f[0],g[0]); continue; }
      for (int a=0;a<nf;a++) { ghosts(f[a]); const double* F=f[a].data();
        #pragma omp parallel for collapse(2)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { const double* w=&W[27*((long(i-1)*N+j-1)*N+k-1)]; long I=id(i,j,k); double r=0; for (int m=0;m<27;m++) r+=w[m]*F[I+off[m]]; g[a][I]=r; }
        swap(f[a],g[a]); }
      if (hyb>0) { ghosts(hp); 
        #pragma omp parallel for collapse(2) schedule(dynamic,16)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); if (!err) { double rr=resid(hp,I,off); hf[I]=rr>hyb&&(!mq||rr>Mq(f[0][I],f[1][I],f[2][I])); } if (hf[I]) hn[I]=Q(f[0][I],f[1][I],f[2][I]);
          else { const double* w=&W[27*((long(i-1)*N+j-1)*N+k-1)]; double r=0; for (int m=0;m<27;m++) r+=w[m]*hp[I+off[m]]; hn[I]=r; } }
        swap(hp,hn); }
      if (map && remap<0 && (++step, autoS>0 ? step%5==0&&due() : step%-remap==0)) { nre++; if (keep<0 && (int)chain.size()>=-keep) { V b(G); vector<vector<V>> tail(chain.begin()+1,chain.end()); vector<V> old=chain[0]; chain.clear();
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); b[I]=Q(old[0][I],old[1][I],old[2][I]); }
          ghosts(b); base.swap(b); chain=tail; for (auto& F:f) ghosts(F); chain.push_back(f); } else if (keep>0 && mloc && (int)chain.size()>=keep) { for (auto& F:f) ghosts(F); chain.push_back(f); V b(81L*N*N*N);
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) for (int m=0;m<27;m++) { P3 p=Full(C(i)+O[m][0]*h/3,C(j)+O[m][1]*h/3,C(k)+O[m][2]*h/3); double* B=&b[81*((long(i-1)*N+j-1)*N+k-1)+3*m]; B[0]=p.x; B[1]=p.y; B[2]=p.z; }
          if (err) {
            #pragma omp parallel for collapse(3)
            for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { const double* B=&b[81*((long(i-1)*N+j-1)*N+k-1)]; double num=0; for (int a=0;a<3;a++) { double t[9]={}; for (int u=0;u<9;u++) for (int m=0;m<27;m++) t[u]+=Bop[u][m]*(B[3*m+a]-B[39+a]);
                for (int m=0;m<27;m++) { double x=O[m][0],y=O[m][1],z=O[m][2],P=t[0]*x+t[1]*y+t[2]*z+.5*(t[3]*x*x+t[4]*y*y+t[5]*z*z)+t[6]*x*y+t[7]*x*z+t[8]*y*z,e=B[3*m+a]-B[39+a]-P; num+=e*e; } }
              double y=B[40]-X0-(shear?.25:0),z=two?fabs(B[41]-.5)-.2:B[41]-X0,x=B[39]-X0; em[id(i,j,k)]+=sqrt(num/26)*sqrt(x*x+y*y+z*z)/R; } }
          if (mq) { V nq(long(N)*N*N);
            #pragma omp parallel for collapse(3)
            for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=(long(i-1)*N+j-1)*N+k-1; const double* B=&b[81*I]; double num=0,den=0;
              for (int a=0;a<3;a++) { double t[9]={}; for (int u=0;u<9;u++) { for (int m=0;m<27;m++) t[u]+=Bop[u][m]*(B[3*m+a]-B[39+a]); double e=t[u]*(u<3?3:9); den+=e*e; }
                for (int m=0;m<27;m++) { double x=O[m][0],y=O[m][1],z=O[m][2],P=t[0]*x+t[1]*y+t[2]*z+.5*(t[3]*x*x+t[4]*y*y+t[5]*z*z)+t[6]*x*y+t[7]*x*z+t[8]*y*z,r=B[3*m+a]-B[39+a]-P; num+=r*r; } }
              nq[I]=sqrt(num/26/(den+1e-300))+Mq(C(i),C(j),C(k)); }
            lq.swap(nq); }
          lm.swap(b); chain.clear(); } else if (keep>0 && getenv("FOLD") && (int)chain.size()>=keep) { for (auto& F:f) ghosts(F); chain.push_back(f); vector<V> L(3,V(G));
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); P3 p=Xi(C(i),C(j),C(k)); L[0][I]=p.x; L[1][I]=p.y; L[2][I]=p.z; }
          for (auto& F:L) ghosts(F); chain.assign(1,L); } else if (keep>0 && loc && (int)chain.size()>=keep) { for (auto& F:f) ghosts(F); chain.push_back(f); V b(27L*N*N*N);
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) for (int m=0;m<27;m++) b[27*((long(i-1)*N+j-1)*N+k-1)+m]=Q(C(i)+O[m][0]*h/3,C(j)+O[m][1]*h/3,C(k)+O[m][2]*h/3);
          lb.swap(b); chain.clear(); } else if (keep>0 && (int)chain.size()>=keep) { // collapse all kept maps into one sampled psi
          V b(G); 
          #pragma omp parallel for collapse(3)
          for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); b[I]=Q(f[0][I],f[1][I],f[2][I]); }
          ghosts(b); base.swap(b); chain.clear(); } else { for (auto& F:f) ghosts(F); chain.push_back(f); }
        for (int i=0;i<N+2;i++) for (int j=0;j<N+2;j++) for (int k=0;k<N+2;k++) { long I=id(i,j,k); f[0][I]=C(i); f[1][I]=C(j); f[2][I]=C(k); } }
      if (map && remap>0 && ++step%remap==0) { V b(G); 
        #pragma omp parallel for collapse(3)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); b[I]=Q(f[0][I],f[1][I],f[2][I]); }
        ghosts(b); base.swap(b); for (int i=0;i<N+2;i++) for (int j=0;j<N+2;j++) for (int k=0;k<N+2;k++) { long I=id(i,j,k); f[0][I]=C(i); f[1][I]=C(j); f[2][I]=C(k); } } }
    if (e3) { MN=f[0]; lap(-1./24); }
    for (auto& F:f) ghosts(F); if (hyb>0) { ghosts(hp); long cnt=0; for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); if (!err) { double rr=resid(hp,I,off); hf[I]=rr>hyb&&(!mq||rr>Mq(f[0][I],f[1][I],f[2][I])); } cnt+=hf[I]; } printf("tau = %g, map cells %.3f: ",hyb,double(cnt)/N/N/N); } V P(G), E(G);
    auto exact=[&](P3 p){ if (!hill&&(!half||one)) { const int ne=nd*(half+1); for (int s=0;s<ne;s++) p=rk4(p,-S/nd); } return q(p.x,p.y,p.z); };
    #pragma omp parallel for collapse(3)
    for (int i=0;i<N+2;i++) for (int j=0;j<N+2;j++) for (int k=0;k<N+2;k++) { long I=id(i,j,k); P[I]=hyb>0?hp[I]:map?Q(f[0][I],f[1][I],f[2][I]):f[0][I]; E[I]=exact({C(i),C(j),C(k)}); }
    // exact sub-cell values at T/2, cached (they do not depend on the method)
    const char* dir=getenv("MAPCACHE"); char fn[500]; snprintf(fn,500,"%s/exact_%d%s%s.bin",dir?dir:"/tmp",N,flow.empty()?"":("_"+flow).c_str(),half?"_2":""); static vector<float> X; if (!half||one) { X.assign(64L*N*N*N,0); FILE* fp=fopen(fn,"rb"); size_t got=0; if (fp) { got=fread(X.data(),4,X.size(),fp); fclose(fp); }
      if (got!=X.size()) {
        #pragma omp parallel for collapse(3)
        for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) for (int t=0;t<64;t++) X[64*((long(i-1)*N+j-1)*N+k-1)+t]=exact({C(i)+((t/16+.5)/4-.5)*h,C(j)+((t/4%4+.5)/4-.5)*h,C(k)+((t%4+.5)/4-.5)*h});
        fp=fopen(fn,"wb"); fwrite(X.data(),4,X.size(),fp); fclose(fp); } }
    if (!map&&getenv("INTPSI")) { double a=0,b=0; for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { a+=f[0][id(i,j,k)]; b+=q(C(i),C(j),C(k)); } printf("INTPSI %d %s %s change of the integral of psi, relative: %.3e\n",N,half?"end":"T/2",v[2],(a-b)/fabs(b)); }
    long sp=0,lo=0,ne=0; double mn=0,in=0,Em=0,Vm=0,Es=0,Vs=0,Ve=0,Vx=0;
    #pragma omp parallel for collapse(3) reduction(+:sp,lo,ne,in,Em,Vm,Es,Vs,Ve,Vx) reduction(min:mn) schedule(dynamic,64)
    for (int i=1;i<=N;i++) for (int j=1;j<=N;j++) for (int k=1;k<=N;k++) { long I=id(i,j,k); sp+=P[I]<0&&E[I]>=0; lo+=P[I]>=0&&E[I]<0; if (E[I]<0) { ne++; in+=fabs(P[I]-E[I]); } mn=min(mn,P[I]);
      double a[8]={},b[8]={}; for (int u=0;u<8;u++) for (int t=0;t<8;t++) { long J=id(i+((u>>2)&1)-((t>>2)&1),j+((u>>1)&1)-((t>>1)&1),k+(u&1)-(t&1)); a[u]+=P[J]/8; b[u]+=E[J]/8; }
      int na=0,nb=0; double M=0,Z=0; for (int A=0;A<K;A++) for (int B=0;B<K;B++) for (int D=0;D<K;D++) { double x=(A+.5)/K,y=(B+.5)/K,z=(D+.5)/K,pa=0,pb=0; 
        for (int u=0;u<8;u++) { double w=((u>>2)&1?x:1-x)*((u>>1)&1?y:1-y)*(u&1?z:1-z); pa+=w*a[u]; pb+=w*b[u]; } na+=pa<0; nb+=pb<0;
        double w[27],r[3]; weights(T,x-.5,y-.5,z-.5,w); for (int e=0;e<nf;e++) { r[e]=0; for (int m=0;m<27;m++) r[e]+=w[m]*f[e][I+off[m]]; }
        double ps; if (hyb>0&&!hf[I]) { ps=0; for (int m=0;m<27;m++) ps+=w[m]*hp[I+off[m]]; } else ps=map?Q(r[0],r[1],r[2]):r[0]; double ex=half&&!one?q(C(i)+(x-.5)*h,C(j)+(y-.5)*h,C(k)+(z-.5)*h):X[64*((long(i-1)*N+j-1)*N+k-1)+16*A+4*B+D]; M+=(ps<0)!=(ex<0); Z+=(ps<0)-(ex<0); Vx+=(ex<0)*vs; }
      Em+=abs(na-nb)*vs; Vm+=(na-nb)*vs; Ve+=nb*vs; Es+=M*vs; Vs+=Z*vs; }
    if (getenv("KAPPA")) { double kL=0; long kn=0,ka=0; auto kap=[&](const V& F,long I,double& g){ double b[9]={}; for (int a=0;a<9;a++) for (int m=0;m<27;m++) b[a]+=Bop[a][m]*(F[I+off[m]]-F[I]); double g2=b[0]*b[0]+b[1]*b[1]+b[2]*b[2]; g=sqrt(g2);
        double H=b[0]*b[0]*b[3]+b[1]*b[1]*b[4]+b[2]*b[2]*b[5]+2*(b[0]*b[1]*b[6]+b[0]*b[2]*b[7]+b[1]*b[2]*b[8]); return ((b[3]+b[4]+b[5])*g2-H)/(g2*g+1e-300)/h; };
      #pragma omp parallel for collapse(3) reduction(+:kL,kn,ka)
      for (int i=2;i<N;i++) for (int j=2;j<N;j++) for (int k=2;k<N;k++) { long I=id(i,j,k); double ge,gp,ke=kap(E,I,ge); if (fabs(E[I])>=ge) continue; ka++; if (fabs(ke)*h>=.25) continue; double d=R*(kap(P,I,gp)-ke); kL+=d*d; kn++; }
      printf("KAPPA %d %s %s L2 %.4f used %.3f of %ld\n",N,half?"2xT/2":"T/2",err?"rule":v[2],sqrt(kL/max(1L,kn)),double(kn)/max(1L,ka),ka); }
    fprintf(stderr,"restarts so far: %d\n",nre); if (autoS>0) printf("s = %g, restarts %d: ",autoS,nre);
    printf("| %d | %s %s%s%s | %s | %ld | %ld | %ld | %.4f | %+.4f | %.3f | %.4f | %+.4f | %.3f | %.2f | %.3f |\n",N,v[2],v[3],remap?(remap>0?" remap ":" chain "):"",(string(remap?v[4]:"")+(c>5?string(" keep ")+v[5]:"")).c_str(),half?(one?"2xT/2":"T"):"T/2",sp,lo,ne,Em/V0,Vm/V0,Ve/V0,Es/V0,Vs/V0,Vx/V0,mn/(-R/2),in/ne/(R/2)); fflush(stdout); } }
