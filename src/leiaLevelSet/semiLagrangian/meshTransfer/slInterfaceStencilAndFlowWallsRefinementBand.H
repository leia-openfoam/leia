/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilAndFlowWallsRefinementBand

Description
    The band interfaceStencil with a wall zone for each wall (the supervisor,
    2026-12-27; route (a) of STATUS 11.47 S6).

    WHY. interfaceStencilAndWalls gives the zone of EVERY wall the highest level
    that the band brings to ANY wall. MEASURED 2026-12-27 on the translating
    droplet (N = 80), which starts next to the inflow wall: 250 000 of 355 000
    cells are zone cells at the finest level.

    THE RULE.
      - A patch without flow through it takes a level only where the bulk band
        brings that level, and the level grows along the zone by the layer
        count of the bulk band (interfaceStencilAndWallBand). A level edge on
        such a wall had no event in any run (STATUS 11.47 S5).
      - A patch that the flow crosses keeps one level in its whole zone: the
        highest target of any cell of that zone. A level edge on such a wall is
        unstable: outflow wall of the translation (S2, S5), walls of the shear
        flow (S7).
      - Two crossed walls share the cells at their common edge, so the second
        part is repeated until no zone level changes.

    FLOW THROUGH A PATCH: the largest |U_f . n_f| of the patch is above 1e-6 of
    the largest |U| in the domain (the tolerance of stencilBoundaryFaces
    inflowOnly: a slip wall has a normal velocity of round-off). The velocity
    is levelSet.semiLagrangian.refinementBandVelocity, default U. If the field
    does not exist yet or is zero everywhere, every wall counts as crossed, and
    the class then gives the zone of a wall one level.

    Selected with `refinementBand interfaceStencilAndFlowWalls`.

SourceFiles
    slInterfaceStencilAndFlowWallsRefinementBand.C
\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilAndFlowWallsRefinementBand_H
#define slInterfaceStencilAndFlowWallsRefinementBand_H

#include "slInterfaceStencilAndWallBandRefinementBand.H"

namespace Foam
{

class slInterfaceStencilAndFlowWallsRefinementBand
:
    public slInterfaceStencilAndWallBandRefinementBand
{
    //- Name of the velocity field.
    word velocityName_;

    //- The patches of the domain boundary with flow through them. Collective.
    labelList crossedPatches() const;

protected:

    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const;

public:

    TypeName("interfaceStencilAndFlowWalls");

    explicit slInterfaceStencilAndFlowWallsRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilAndFlowWallsRefinementBand() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
