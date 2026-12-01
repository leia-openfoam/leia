/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilAndWallBandRefinementBand

Description
    The band interfaceStencil with a LOCAL wall zone (the supervisor, 2026-12-01:
    "use the same narrow band propagation on the patch that we use in the bulk").

    THE WALL ZONE is the one of interfaceStencilAndWalls: the cells within two
    base-cell sizes of a domain boundary. In interfaceStencilAndWalls the whole
    zone takes the highest target of any zone cell. Here a zone cell takes a
    level L only where the bulk band brings level L into the zone: for every
    level L, from the finest down, the zone cells with a target of L or more
    are the seed, and the seed grows ALONG THE ZONE by the same count of layers
    as the bulk band (3 + 1 + guard + travel cells of level L), with the same
    front of point neighbours and one parallel point exchange per sweep. Zone
    cells inside that distance take level L. The zone keeps the coarse level
    where no band is near the wall.

    A refined region on a wall ends somewhere: the wall cells at its edge still
    have cells of another level in their stencil. This class moves that edge
    away from the interface by the layer count; it does not remove it.

    Selected with `refinementBand interfaceStencilAndWallBand`.

SourceFiles
    slInterfaceStencilAndWallBandRefinementBand.C
\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilAndWallBandRefinementBand_H
#define slInterfaceStencilAndWallBandRefinementBand_H

#include "slInterfaceStencilAndWallsRefinementBand.H"

namespace Foam
{

class slInterfaceStencilAndWallBandRefinementBand
:
    public slInterfaceStencilAndWallsRefinementBand
{
protected:

    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const;

public:

    TypeName("interfaceStencilAndWallBand");

    explicit slInterfaceStencilAndWallBandRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilAndWallBandRefinementBand() = default;
};

} // End namespace Foam

#endif
