# Jet in cross flow, coarse copy: is the divergence of the stock solver the convection scheme?

Pre-registration, 2026-12-05, branch `davof-iso-locate`. Binaries as built (md5, first 8
characters): libleiaDavof.so ad41430e, davofInterIsoFoam 22a0f1f4; OpenFOAM v2606
`interIsoFoam`. No code change in this round.

## What is known, and what I attributed without measuring it

The coarse copy (100 x 50 x 50 cells, fixed time step 1e-6, `nOuterCorrectors 2`,
`nCorrectors 3`, p_rgh to 1e-12) of the jet in cross flow of J. Liu, T. Tolle, D. Zuzio, J.-L.
Estivalezes, S. Marquez Damian, T. Maric, "Inconsistencies in unstructured geometric
volume-of-fluid methods for two-phase flows with high density ratios", Computers & Fluids 281
(2024) 106375, doi:10.1016/j.compfluid.2024.106375, arXiv:2312.10434, diverged with the stock
`interIsoFoam` and plicRDF near t = 1.93e-3 (REPORT-jet.md and its tables), and with DAVOF
under `davofInterIsoFoam` near 2.2e-3. I wrote that the cause is the density-ratio inconsistent
mass flux. That was an attribution, not a measurement.

Read on 2026-12-05 from the case files: every jet row so far ran with `div(rhoPhi,U) Gauss
cubic` (the entry of the fork's case file, with `upwind` as a comment). The paper states that
mass and volume conservation are equivalent only with the Euler scheme and without limiting or
blending of the momentum mass flux, and recommends Euler with upwind.

Derivation (mine). With Euler and isoAdvector's flux the stock solver satisfies the discrete
mass balance exactly: alpha^{n+1} = alpha^n - dt div(alphaPhi), rho = rho(alpha), rhoPhi =
(rho_1 - rho_2) alphaPhi + rho_2 phi, hence (rho^{n+1} - rho^n)/dt + div(rhoPhi) = rho_2
div(phi), which is the residual of the pressure solve (`snapTol 0; clip false`). A uniform
velocity is therefore preserved by the stock solver for any convection scheme. What the
convection scheme changes is the face velocity in a sheared flow at a density ratio of 816:
the cubic scheme is unbounded and puts velocity extrema into the momentum flux of the heavy
phase. So the divergence may be the scheme alone.

## Rows (one change against the stored rows: `div(rhoPhi,U) Gauss upwind`)

- JSu: stock `interIsoFoam`, plicRDF, the case `jet/c100` with `Gauss upwind`.
- JGu: `davofInterIsoFoam`, the current DAVOF row with three bounding passes (G3xn:
  `ringLinear`, `ringLinearKernelWidth 0.75`, `ringLinearGradAlpha true`,
  `ringLinearExplicitCentroids true`, `interfaceCellRule alphaOnly`, CCS; the case `jet/jgx`
  with the width set to 0.75 and `Gauss upwind`).

Both from the empty domain at t = 0, 8 ranks, profiling on. Three chained jobs; each job runs
900 steps of JSu and then 900 steps of JGu on the same node (end times 0.9e-3, 1.8e-3, 2.7e-3).

## Predictions

PU1. JSu passes t = 1.93e-3 and reaches 2.7e-3 with a maximum Courant number below 1, min alpha
     above -1e-4 and max alpha below 1 + 1e-4. Falsifier: a Courant number above 5 or alpha
     outside [-0.5, 1.5] before 2.7e-3. Then the scheme is not the cause, and the next step is
     the consistent-flux solver.
PU2. The liquid volume fraction of JSu at t = 1.5e-3 lies within 3 % of the inflow law
     (1.7297e-3; the cubic run had 2.2156e-3, 28 % above).
PU3. JGu reaches 2.7e-3 with min alpha above -1e-5 and max alpha - 1 below 1e-5.
PU4. The liquid volume fraction of JGu differs from JSu's by less than 1 % at 0.9e-3, 1.8e-3
     and 2.7e-3.
PU5. Cost, from the profile of the processor with the largest reconstruction time, per job
     window: reconstruction of JGu at most 0.45 of plicRDF's in JSu, the advection call at most
     0.70; the p_rgh solve within 0.95 to 1.05 (it is the same linear solver; a larger
     difference is node noise or a different flow).
PU6. The share of the reconstruction in the time loop of JSu stays below 12 % in every window,
     so the whole run of JGu is expected within 0.92 to 1.00 of JSu's. This is not the factor
     0.4 of the paper goal; with these pressure settings the jet cannot give it.

How PU1 could hold for the wrong reason: upwind's diffusion could smear the jet so that
nothing sharp is left to diverge. Read-out against that: the liquid volume against the inflow
law (PU2) and the number of interface cells over time in JGu's log.

## Decision rule (mine)

If PU1 and PU3 hold, the jet comparison of the paper's final section runs with the published
pairing Euler and upwind on the existing solver, and the consistent-flux solver is not needed
for this case. If PU1 fails, the consistent-flux solver with rho_f from DAVOF's alpha_f is the
next round. Whether the fine published meshes are run is Tomislav's decision.
