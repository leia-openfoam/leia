/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilRefinementBand

Description
    The refinement band of the interface by the rule of the supervisor
    (2026-12-01): the interface must stay in the uniformly refined region, and
    the width of that region is the number of cell neighbours that the
    surface-tension force reads, counted from the interface.

    SEED (layer 0). Every cell that has a face across which psi changes its
    sign (internal faces and faces of processor patches). Any level-set
    function gives the same seed.

    LAYERS. Layer l holds the cell-point-cell neighbours of layer l - 1 (the
    stencil of the fit is cell-point-cell, so a layer of face neighbours would
    leave stencil members outside). The layers are found by a front: only the
    cells that changed in the last pass mark their points, ONE parallel
    exchange of point values per pass carries the front across processor
    boundaries, and only the cells at the marked points are visited.

    THE COUNT, from the stencils of the balanced CSF force
    f_f = sigma kappa_f snGrad(alpha) (no tuning):
      a  a cell with 0 < alpha < 1 lies in the layers l <= 1 (a cell that the
         interface cuts at a corner has no face with a sign change, but a
         point neighbour that has one);
      b  the force is not zero on the faces of those cells: their other cells
         lie in l <= 2;
      c  kappa_f is interpolated from the curvature of the two cells of the
         face, and each cell curvature comes from the quadratic fit of that
         cell alone (scaled to the interface by the parallel-surface inverse;
         nothing is extended from the interface layer): psi is read in l <= 3;
      d  the cells of l <= 3 are transported with a complete stencil of their
         own level only if l = 4 is at the finest level;
      e  the cells of l = 4 then read l = 5. With guardLayers = 1, l = 5 is at
         the finest level too, so that a value that the curvature reads was
         not computed from a ghost value in the last step.
      = 3 + 1 + guardLayers layers of neighbours, plus the travel:
      f  travelLayers = ceil(refineInterval maxCo): the interface moves at
         most maxCo cells per step, and the mesh adapts every refineInterval
         steps (constant/dynamicMeshDict; maxCo of system/controlDict, 1 if
         the time step is not adapted). A longer interval saves adaptations
         and pays with a thicker band.
    A second derivative divides an error of psi by h^2: a fit that reads
    ghost values is third order in psi and first order in the curvature. So
    the transition must stay outside this chain; the accuracy of the fit at
    the transition is not relied on for the force.

    guardLayers (levelSet.semiLagrangian.refinementBandGuardLayers, default 1)
    is the one count that the stencils do not fix: the transport carries a
    disturbance of the band edge inward (docs/analysis-amplification-sl/numpy/
    band_edge_upstream_mode.py). It is an instrument for the gate that
    measures the curvature on the adapted mesh; one value for every case.

    WHOLE CELLS. A cell below the finest level is refined if any part of it
    lies inside the band (its near side, not its centre). The class
    interfaceGraded tests the centre, and its band is up to two layers
    narrower than its count (MEASURED 2026-12-01, bandMarginDiagnostic3D).

    COARSER LEVELS. As interfaceGraded: the same count of cell layers of every
    coarser level around the finer one. Mesh dictionary blastAMRgraded.

    The log has, in every step, the count of seed cells below the finest level
    and the number of complete finest layers between the seed and the nearest
    cell below the finest level.

    Selected with `refinementBand interfaceStencil`.

SourceFiles
    slInterfaceStencilRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilRefinementBand_H
#define slInterfaceStencilRefinementBand_H

#include "slInterfaceGradedRefinementBand.H"

namespace Foam
{

class slInterfaceStencilRefinementBand
:
    public slInterfaceGradedRefinementBand
{
    //- Layers of neighbours that the curvature of the force reads (c), the
    //  layer for their complete stencils (d), the guard (e), the travel (f).
    label curvatureLayers_, fitLayers_, guardLayers_, travelLayers_;

    //- The finest layers of neighbours around the seed: the sum of the four.
    label nNeighbourLayers_;

protected:

    //- The finest layers of neighbours around the seed (3 + 1 + guard + travel).
    label nNeighbourLayers() const
    {
        return nNeighbourLayers_;
    }

public:

    TypeName("interfaceStencil");

    explicit slInterfaceStencilRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilRefinementBand() = default;

    virtual void calc(const volScalarField& psi);
};

} // End namespace Foam

#endif
