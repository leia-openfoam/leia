# DAVOF under the two-phase solver on a stable case: 3D dam break (pre-registration)

Written 2026-12-01 before any run. The coarse jet in crossflow (REPORT-jet.md) diverges with OpenFOAM's
interIsoFoam at t = 1.93e-3 with plicRDF and at 2.2e-3 with DAVOF: the solver's density-ratio inconsistency
(Liu et al., Comput. Fluids 281 (2024) 106375, doi:10.1016/j.compfluid.2024.106375), so it cannot show a long
two-phase run, and its pressure solve (PCG to 1e-12, six solves per step) takes 74 % of the step. This round
asks two questions on a case the stock solver runs: does the DAVOF reconstruction (row G3x: ringLinear,
kernel 1.0, alphaOnly, gradient of alpha where the ring holds no resolved interface, explicit centroids,
nAlphaBounds 3) stay bounded and conservative through wall contact, impact and splashing, and what does it
save of the whole run with the tutorial's own solver settings?

## Case

OpenFOAM v2606 tutorial multiphase/interIsoFoam/damBreak (water column collapsing over an obstacle, laminar),
made three-dimensional: every block twice as fine in x and y, 16 cells over a depth of 0.292 m (the patch
frontAndBack a wall), about 145 000 cells; the tutorial's solver settings, time-step control and end time
unchanged. 8 ranks. Both rows through leia's davofInterIsoFoam in the same job, one after the other:

    DP   advectionScheme isoAdvector, reconstructionScheme plicRDF (the tutorial's other alpha keys)
    DG   row G3x

The face fractions of DG at t = 0 are the linear interpolation of alpha (1 inside the water, 0 in the air,
1/2 on the faces of the initial free surface, which lies on mesh faces); no cell is an interface cell at
t = 0 in either row.

## Measures

Per write time: liquid volume, min alpha, max alpha - 1, number of cells with 1e-8 < alpha < 1 - 1e-8, the
liquid's centre of volume (x, y), from the reconstructed fields. From the profiling of each run: time loop,
p_rgh solves, isoAdvection::advect, the reconstruction entry. ExecutionTime.

## Predictions

PDB1  DG runs to the end time. Liquid volume of DG constant within 1e-5 relative at every write time and
      within one decade of DP's deviation.
PDB2  min alpha above -1e-3 and max alpha - 1 below 1e-3 at every write time for DG, within one decade of
      DP's.
PDB3  Up to t = 0.2 s the centres of volume of DG and DP differ by less than 1 % of the domain width
      (0.584 m); afterwards (impact, splashing) the difference is reported, not predicted.
PDB4  Profiled reconstruction, DG/DP: at most 0.5 over the run. ExecutionTime DG/DP: at most 0.95.
PDB5  Cells with 1e-8 < alpha < 1 - 1e-8 at the end: DG within 0.5 to 2 times DP's.
Falsifiers: DG fails or leaves the bounds of PDB2; the interface-cell count of DG above 3 times DP's (debris).

## Limitations

One mesh, one run per row, shared node (both rows in one job on the same cores); a chaotic flow after the
impact, so only integral measures are compared.

## Amendment before any run (2026-12-01)

The tutorial's x-y mesh is kept as it is (9072 cells per layer; it is not refined), with 16 cells over a depth
of 0.102 m: 145 152 cells. The front and back patch (defaultFaces) is a wall. maxCo is set to 0.5 like
maxAlphaCo (the tutorial has maxCo 10; the studies never run above OpenFOAM Co 1). The alpha keys of the
tutorial (isoFaceTol 1e-6, surfCellTol 1e-6, snapTol 1e-12, clip true, nAlphaBounds 3) are used in both rows.
The tutorial's sampling function object is removed; fields are written in binary.
