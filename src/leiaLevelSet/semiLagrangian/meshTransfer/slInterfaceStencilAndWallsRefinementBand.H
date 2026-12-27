/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilAndWallsRefinementBand

Description
    The band interfaceStencil (the rule of the supervisor of 2026-12-01: the cells
    with a sign change of psi across a face and 3 + 1 + guard + travel finest
    layers of neighbours) with a WALL ZONE that has no level transition in it.

    THE WALL ZONE: the cells within two base-cell sizes of a domain boundary (a
    patch that is not coupled and not empty). Two sizes, derived: the wall cell
    and the one layer of cells that its stencil reads. The size is the base size,
    so the zone is the same region of space at every level and does not change
    when the zone itself is refined.

    THE RULE: every cell of the zone takes the highest target level of any cell
    of the zone (one reduction over all ranks). The zone then has one level, and
    no wall cell has a cell of another level in its stencil. MEASURED 2026-12-01
    (config/slAmr/wallTransitionDiagnostic3D.yaml): with the band interfaceStencil
    a transition between the base level and level 1 ran along the outflow wall of
    the translating case from t = 0.912; the error of the coarse wall cells next
    to it grew by about 3.4 times per step, to 0.16 at t = 0.950, and the band
    then refined the false sign changes (error 4.5 one step later).

    COST: none while the band is away from every wall; when the band reaches a
    wall, the zone of every wall takes the level of the band there.
    Selected with `refinementBand interfaceStencilAndWalls`.

SourceFiles
    slInterfaceStencilAndWallsRefinementBand.C
\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilAndWallsRefinementBand_H
#define slInterfaceStencilAndWallsRefinementBand_H

#include "slInterfaceStencilRefinementBand.H"

namespace Foam
{

class slInterfaceStencilAndWallsRefinementBand
:
    public slInterfaceStencilRefinementBand
{
    //- Width of the wall zone in base-cell sizes (derived: 2).
    static const label wallZoneBaseCells_ = 2;

protected:

    //- Distance from the domain boundary in finest cell sizes (point-neighbour
    //  sweeps, the wall cells at 0), exact below width; GREAT beyond.
    tmp<scalarField> wallDistance(const scalarField& r, const scalar width) const;

    //- The same distance from the walls of the given patches only.
    tmp<scalarField> wallDistance
    (
        const scalarField& r,
        const scalar width,
        const labelUList& patches
    ) const;

    //- The patches of the domain boundary: not coupled and not empty.
    labelList domainPatches() const;

    //- Width of the wall zone in finest cell sizes.
    scalar zoneWidth() const
    {
        return scalar(wallZoneBaseCells_*(label(1) << maxLevel_));
    }

    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const;

public:

    TypeName("interfaceStencilAndWalls");

    explicit slInterfaceStencilAndWallsRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilAndWallsRefinementBand() = default;
};

} // End namespace Foam

#endif
