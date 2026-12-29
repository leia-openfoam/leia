/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilAndWallsTravelRefinementBand

Description
    The band interfaceStencilAndWalls, renewed only when the interface can have
    used up the travel layer.

    The band holds 3 + 1 + guard + 1 finest layers around the seed. The last
    layer is the travel: the interface can move by one cell before a layer that
    the curvature or its stencils read is missing. The parent renews the band in
    every step, also if the Courant number is 0.02 and the interface needs 50
    steps for one cell. This class adds up the largest displacement of a step
    and renews the band in the step in which the sum would exceed one cell:

        s <- s + max_c (dt/(2 V_c) sum_f |phi_f|),   renew if s > 1,

    over the cells of the finest level, which hold the interface. The sum of the
    face fluxes is at least the displacement in each direction in cell sizes, so
    the seed moves by at most one layer of point neighbours between two renewals,
    and the guarantee of the parent (3 + 1 + guard layers at every time) holds.
    There is no new setting and the band is not wider.

    After a renewal the band is computed again in every step until the mesh does
    not change any more, because the mesh refines and coarsens one level per
    step. In all other steps the indicator is 0.5 (keep) in every cell.

    The class needs refineInterval 1 (constant/dynamicMeshDict): with a longer
    interval the mesh could miss the step of the renewal.

    Selected with `refinementBand interfaceStencilAndWallsTravel`.

SourceFiles
    slInterfaceStencilAndWallsTravelRefinementBand.C
\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilAndWallsTravelRefinementBand_H
#define slInterfaceStencilAndWallsTravelRefinementBand_H

#include "slInterfaceStencilAndWallsRefinementBand.H"

namespace Foam
{

class slInterfaceStencilAndWallsTravelRefinementBand
:
    public slInterfaceStencilAndWallsRefinementBand
{
    //- Largest displacement of the present step, in finest cells (advance()).
    scalar step_;

    //- Sum of the displacements since the last renewal.
    scalar travelled_;

    //- Cells of the mesh at the last call of calc(); -1 before the first one.
    label lastCells_;

    //- The last computed band asked for refinement.
    bool requested_;

    //- True if advance() was called since the last calc().
    bool advanced_;

public:

    TypeName("interfaceStencilAndWallsTravel");

    explicit slInterfaceStencilAndWallsTravelRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilAndWallsTravelRefinementBand() = default;

    virtual void advance(const surfaceScalarField& phi);

    virtual void calc(const volScalarField& psi);
};

} // End namespace Foam

#endif
