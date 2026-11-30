/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceAndWallsRefinementBand

Description
    The refinement band of the interface (slRefinementBand) and, in addition,
    the cell layers at the domain boundary. The mesh keeps these layers at the
    finest level in every step.

    WHY (MEASURED 2026-11-25, STATUS 11.45 item 2). A wall cell next to a 2:1
    transition is unstable with the fit of the base class: in the rotation of a
    sphere along the walls a level-0 wall cell next to the level-1 buffer grew
    by 2.4 per step, and false sign changes refined the mesh to the wall. The
    wall treatment cubicLatticeWallTensor needs the 27 points of a wall cell at
    the level of the cell. With the boundary layers at one level, no transition
    touches the boundary: every wall cell is a uniform cube with its own
    boundary points, and the transitions lie inside the domain, parallel to the
    boundary, where the ghost-cell fit treats them.

    wallLayers is a cell count that follows from the stencil (no tuning):
        the tensor interpolant of a wall cell has the nodes {wall, 0, 1} normal
        to the wall: it reads the layers 0 and 1,
      = 2  (levelSet.semiLagrangian.refinementBandWallLayers, default 2).
    The fit of a cell of layer 1 reads layer 2, which may be a ghost value.

    COST. The layers add 6 N^2 wallLayers cells of the finest size on a cube of
    N^3 finest cells (and the buffer of the mesh), a surface term as the band of
    the interface. A wall treatment across a transition would remove this cost;
    it is a roadmap item.

    Coupled and empty patches are not boundaries in this sense.

    Selected with `refinementBand interfaceAndWalls`.

SourceFiles
    slInterfaceAndWallsRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceAndWallsRefinementBand_H
#define slInterfaceAndWallsRefinementBand_H

#include "slRefinementBand.H"

namespace Foam
{

class slInterfaceAndWallsRefinementBand
:
    public slRefinementBand
{
    label wallLayers_;

public:

    TypeName("interfaceAndWalls");

    explicit slInterfaceAndWallsRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceAndWallsRefinementBand() = default;

    virtual void calc(const volScalarField& psi);

    label wallLayers() const { return wallLayers_; }
};

} // End namespace Foam

#endif
