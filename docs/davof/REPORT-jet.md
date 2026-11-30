# Jet in crossflow, coarse copy: share of the reconstruction in the two-phase time step, and DAVOF under a two-phase solver (pre-registration)

Written 2026-12-01. Case: the liquid jet in crossflow of J. Liu, T. Tolle, D. Zuzio, J.-L. Estivalezes,
S. Marquez Damian, T. Maric, Inconsistencies in unstructured geometric volume-of-fluid methods for
two-phase flows with high density ratios, Comput. Fluids 281 (2024) 106375,
doi:10.1016/j.compfluid.2024.106375 (arXiv:2312.10434), as set up in the TwoPhaseFlow fork
(run/rhoVoF/jetCrossFlow at 562e1a0: box 40 x 20 x 20 mm, 200 x 100 x 100 cells, water jet of radius 1 mm
with the measured inlet profile into air at 65 m/s, deltaT 5e-7, PIMPLE with 2 outer and 3 pressure
correctors, p_rgh by DIC-PCG to 1e-12). The dictionaries are the fork's.

Coarse copy (the small-case rule on Lichtenberg): 100 x 50 x 50 cells (h = 0.4 mm, 5 cells per jet
diameter), deltaT 1e-6 (the same Courant number), blockMesh with topoSet/createPatch for the inlet, every
other dictionary unchanged; 8 ranks (scotch), deflt_short.

## Measured before this pre-registration (OpenFOAM's interIsoFoam, plicRDF, profiling; jobs 57805417, 57805732)

t = 0 to 1.5e-3 s, 1500 steps, 0.74 to 0.99 s per step. Cumulative (job 2, 1400 steps): time loop 1094 s,
p_rgh solve 812 s (74 %), isoAdvection::advect 65.2 s (6.0 %), of it plicRDF::reconstruct 55.4 s (5.1 % of
the loop, 85 % of advect). Per window of 1e-4 s the reconstruction rises with the jet's length:
0.9e-3 to 1.0e-3: 4.45 of 78.2 s (5.7 %); 1.4e-3 to 1.5e-3: 10.7 of 98.7 s (10.8 %). The run is continued
to 3.6e-3 (jobs 57806752, 57806753) to see where the share settles.

Consequence, before any DAVOF run: with these pressure settings the total run time cannot fall below
1 - share of the reconstruction, whatever the reconstruction costs. At 250 000 cells and t <= 1.5e-3 that
is 0.89 to 0.95 of plicRDF's run time. On the original mesh the PCG iteration count is higher and the
interface cells are a smaller part of the mesh, so the share there is expected to be lower.

## Solver (leia, new application davofInterIsoFoam)

A copy of OpenFOAM v2606 interIsoFoam in which the isoAdvection object is replaced by leia's
davofAdvectionScheme (advectionScheme isoAdvector: OpenFOAM's isoAdvection plus the face-fraction update
after every advection). With nOuterCorrectors > 1 interIsoFoam resets alpha to its value before the first
advection and advects again; the face fractions alpha_f are part of the DAVOF state and are stored and
reset together with alpha. Nothing else changes (momentum, pressure, surface tension as in interIsoFoam).

## Rows

    JS   interIsoFoam, plicRDF, nAlphaBounds 3                         existing run (above)
    JP   davofInterIsoFoam, advectionScheme isoAdvector, plicRDF       100 steps, verification
    JG   davofInterIsoFoam, davof, ringLinear, kernel 1.0, alphaOnly,  t = 0 to 1.5e-3
         ringLinearGradAlpha true, nAlphaBounds 3 (row G3 of REPORT-gradalpha.md)

## Predictions

PJ0  JP reproduces JS over the first 100 steps: identical p_rgh residual and "Phase-1 volume fraction"
     lines of the log.
PJ1  JG runs to 1.5e-3 without failure. The liquid volume ("Phase-1 volume fraction") agrees with JS
     within 1e-4 relative at every write time (the inflow is prescribed; the difference is the boundedness
     and outflow error); min alpha above -1e-5 and max alpha - 1 below 1e-5 at every write time
     (JS at 1.5e-3: min alpha -2.9e-7).
PJ2  Reconstruction time of JG (the profiling entry of davof's reconstruct, plus the face-fraction update
     of the wrapper if it is profiled separately) at most 0.5 of plicRDF::reconstruct of JS over
     t = 1.0e-3 to 1.5e-3; advection in total (advect plus the update) at most 0.65.
PJ3  Total time of the loop of JG between 0.93 and 1.00 of JS over the same window.
PJ4  The interface of JG at 1.5e-3 is the same jet: the liquid's centre of volume differs from JS by less
     than one cell (0.4 mm) in x and y. (Not a convergence statement; the flow is unsteady and the two
     runs separate in time.)

Falsifiers: JG fails or loses the jet (PJ1, PJ4); reconstruction of JG above 0.8 of plicRDF's (PJ2).

## Limitations

One coarse mesh, the early jet (before breakup), one run per row, wall clock of single jobs on shared
nodes of the same type. The inlet starts from an empty domain: the first interface cells have no resolved
interface in their ring and take the gradient of alpha by the rule of REPORT-gradalpha.md.
