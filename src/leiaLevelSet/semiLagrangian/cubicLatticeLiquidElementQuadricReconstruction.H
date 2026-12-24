/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeLiquidElementQuadricReconstruction

Description
    The element quadric (cubicLatticeElementQuadric) with interface elements
    from the HEAVY-PHASE side only (STATUS 11.49 item 67, 2026-12-25).

    WHY (MEASURED, item 67). With two-sided elements the oscillating droplet
    is destroyed within 0.6 ms: the level set on the gas side is distorted
    within 40 steps (the gas reacts to every force imbalance), the two-sided
    fit of a cut cell reads those values, and the elements move with them.
    The heavy phase carries the interface; its side of the level set has the
    small, smooth normal strain.

    THE ELEMENT of a cell c on the heavy side (heavySign psi_c > 0): the
    anchored weighted quadric through the points of its 5 x 5 x 5 lattice block
    on the same side (weights 1/|xi|^2, at least 12 points); the closest point
    of the cell centre on its zero set, if that point lies in the cell, and
    the unit normal there. A cell on the light side has no element. No value
    of psi of the light side enters the curvature.

    heavySign: -1 if the first phase of transportProperties (alpha = 1, psi < 0)
    has the larger density, +1 otherwise; -1 with a message if the dictionary
    is not found.

    Selected with `geometryFit { type cubicLatticeLiquidElementQuadric; }`.

SourceFiles
    cubicLatticeLiquidElementQuadricReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeLiquidElementQuadricReconstruction_H
#define cubicLatticeLiquidElementQuadricReconstruction_H

#include "cubicLatticeElementQuadricReconstruction.H"

namespace Foam
{

class cubicLatticeLiquidElementQuadricReconstruction
:
    public cubicLatticeElementQuadricReconstruction
{
    //- -1: the heavy phase is where psi < 0; +1: where psi > 0.
    scalar heavySign_;

protected:

    virtual bool cellElement(const label c, vector& y, vector& n) const override;

public:

    TypeName("cubicLatticeLiquidElementQuadric");

    explicit cubicLatticeLiquidElementQuadricReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeLiquidElementQuadricReconstruction() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
