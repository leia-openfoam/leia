/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceGradedAndWallsRefinementBand

Description
    The graded refinement band of the interface (slInterfaceGradedRefinementBand)
    and, in addition, the cell layers at the domain boundary at the finest
    level, as slInterfaceAndWallsRefinementBand: no 2:1 transition touches a
    boundary, which the wall treatment cubicLatticeWallTensor needs on a
    dynamic mesh (STATUS 11.45 item 2, 11.47 E3).

    A cell gets the finest level as its target if it overlaps the first
    wallLayers finest cell sizes at a boundary patch (not coupled, not empty).
    The gap g of a cell (the distance of its near side from the boundary, in
    finest cell sizes) is 0 for a cell with a boundary face and
    g_c = min_n (g_n + 2 r_n) through cell-point-cell neighbours otherwise; the
    target is the finest level where g < wallLayers. The mesh keeps the 2:1
    rule next to these layers by itself.

    wallLayers is the count of slInterfaceAndWallsRefinementBand
    (levelSet.semiLagrangian.refinementBandWallLayers, default 2: the nodes
    {wall, 0, 1} of the wall interpolant).

    Selected with `refinementBand interfaceGradedAndWalls`, with the mesh
    dictionary blastAMRgraded.

SourceFiles
    slInterfaceGradedAndWallsRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceGradedAndWallsRefinementBand_H
#define slInterfaceGradedAndWallsRefinementBand_H

#include "slInterfaceGradedRefinementBand.H"

namespace Foam
{

class slInterfaceGradedAndWallsRefinementBand
:
    public slInterfaceGradedRefinementBand
{
    label wallLayers_;

protected:

    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const;

public:

    TypeName("interfaceGradedAndWalls");

    explicit slInterfaceGradedAndWallsRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceGradedAndWallsRefinementBand() = default;
};

} // End namespace Foam

#endif
