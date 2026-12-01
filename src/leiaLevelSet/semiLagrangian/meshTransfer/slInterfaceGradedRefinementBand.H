/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceGradedRefinementBand

Description
    The refinement band of the interface with ONE layer count for every
    refinement level: nLayers cell layers of the finest level around the
    interface (as slRefinementBand), then nLayers cell layers of the next
    coarser level around those, and so on down to the base mesh.

    WHY (MEASURED 2026-12-01, STATUS 11.47 F). With the band `interface` the
    mesh goes from the finest level to the base level over two cells of the
    middle level. In the deformation flow the adapted run with the finest cell
    1/128 then has the shape error of the uniform mesh N = 64: the compression
    of the flow carries level sets from the coarse region into the stencils of
    the interface cells, and those values were transported on cells 4 times
    larger. A prototype of the step that replaces the field outside the band by
    its coarse representation reproduces the measured deficit (1.68 against
    1.64 times the uniform error at the finest size 1/64); a ratio of 2 outside
    the band, or 6 layers of the middle level, removes most of it (1.15 and
    1.18).

    THE INDICATOR. The distance d of a cell from the start layer (the cells
    with a sign change of psi among their cell-point-cell neighbours) is
    counted in finest cell sizes through cell-point-cell neighbours:
    d_c = min_n (d_n + r_n + r_c), with r = half the cell size in finest cell
    sizes, 2^(maxLevel - level)/2, and d = 0 in the start layer. On a band of
    finest cells d is the layer index of slRefinementBand. The target level of
    a cell is maxLevel - k for the smallest k with
        d <= D_k,   D_0 = nLayers - 1,   D_k = D_(k-1) + nLayers 2^k,
    and 0 beyond. The registered field `amrBand` is
        1    the cell is coarser than its target (refine),
        0.5  the cell is at its target (keep),
        0    the cell is finer than its target (unrefine).
    The mesh dictionary dynamicMeshDict.blastAMRgraded reads it with thresholds
    between these values and without buffer layers of its own: the levels come
    from this class alone.

    maxLevel is `maxRefinement` of constant/dynamicMeshDict; the level of a cell
    is the registered list `cellLevel` of the mesh refiner (level 0 for every
    cell if there is none). The base mesh is uniform.

    No new setting: the count is levelSet.semiLagrangian.refinementBandLayers
    (default 6, derived from the stencils in slRefinementBand.H).

    Selected with `refinementBand interfaceGraded`.

SourceFiles
    slInterfaceGradedRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceGradedRefinementBand_H
#define slInterfaceGradedRefinementBand_H

#include "slRefinementBand.H"

namespace Foam
{

class slInterfaceGradedRefinementBand
:
    public slRefinementBand
{
protected:

    //- maxRefinement of constant/dynamicMeshDict.
    label maxLevel_;

    //- Hook of a derived class: raise the target level of cells for a reason
    //  other than the interface. r is half the cell size in finest cell sizes.
    //  This class changes nothing.
    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const
    {}

public:

    TypeName("interfaceGraded");

    explicit slInterfaceGradedRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceGradedRefinementBand() = default;

    virtual void calc(const volScalarField& psi);
};

} // End namespace Foam

#endif
