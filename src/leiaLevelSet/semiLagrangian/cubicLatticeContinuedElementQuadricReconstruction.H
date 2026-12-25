/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeContinuedElementQuadricReconstruction

Description
    The element quadric with TWO-SIDED interface elements, for a level set
    whose light side is the continuation of its heavy side (STATUS 11.49
    item 67, 2026-12-25, arm H4).

    WHY (MEASURED, item 67). With heavy-side elements only
    (cubicLatticeLiquidElementQuadric) a 5 x 5 x 5 block holds 27 to 31
    elements and some fits degenerate (arm H3, isolated wrong curvatures from
    0.99 ms on). With two-sided elements on the transported level set (arm
    E2) the light side is distorted within 40 steps and the elements move
    with it. With the source model heavySideExtension the light side carries
    no information of its own, so a two-sided element reads heavy-side
    values and their continuation only, and a block holds about twice the
    elements.

    The class is the liquid-side class with the element function of
    cubicLatticeElementQuadric. It keeps heavyQuadric() and extendLightSide(),
    so the source model heavySideExtension accepts it.

    Selected with `geometryFit { type cubicLatticeContinuedElementQuadric; }`
    together with `semiLagrangian { source { type heavySideExtension; } }`.

SourceFiles
    cubicLatticeContinuedElementQuadricReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeContinuedElementQuadricReconstruction_H
#define cubicLatticeContinuedElementQuadricReconstruction_H

#include "cubicLatticeLiquidElementQuadricReconstruction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class cubicLatticeContinuedElementQuadricReconstruction
:
    public cubicLatticeLiquidElementQuadricReconstruction
{
protected:

    //- The two-sided element of cubicLatticeElementQuadric.
    virtual bool cellElement(const label c, vector& y, vector& n) const override;

public:

    TypeName("cubicLatticeContinuedElementQuadric");

    explicit cubicLatticeContinuedElementQuadricReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeContinuedElementQuadricReconstruction() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
