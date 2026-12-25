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

    //- geometryFit { perCellCurvature yes; }: curvatureAtFootPoint is the
    //  per-cell value of the production fit (the class then only serves the
    //  source heavySideExtension). Default no.
    bool perCellCurvature_;

protected:

    //- The heavy-side quadric of cell c about its centre, in the global axes
    //  and in units of h: Q(y) = Fc + b0.y + y.Hq.y/2. False if c is not a
    //  heavy-side cell whose 27 data change sign, or the fit fails.
    bool heavyQuadric(const label c, scalar& Fc, vector& b0, symmTensor& Hq) const;

    virtual bool cellElement(const label c, vector& y, vector& n) const override;

public:

    TypeName("cubicLatticeLiquidElementQuadric");

    explicit cubicLatticeLiquidElementQuadricReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeLiquidElementQuadricReconstruction() = default;

    //- CONTINUATION of the heavy side (slHeavySideExtensionSource): psi of the
    //  light-side cells within nLayers stencil layers of a heavy-side cell
    //  with a quadric is replaced by the value of the heavy-side quadric of
    //  the nearest such cell (layer by layer; a cell of layer k takes the
    //  quadric that its nearest set neighbour carries). update(psi) must have
    //  run on the same psi. Returns the number of cells set (this rank).
    //  blend (default no, the nearest cell): the cell takes the mean of the
    //  quadrics of ALL set cells of its stencil, weights 1/|xi|^2, so that
    //  the choice between equally near cells does not enter (item 67, K2).
    label extendLightSide
    (
        volScalarField& psi,
        const label nLayers,
        const bool blend = false
    ) const;

    virtual scalar curvatureAtFootPoint
    (
        const label c,
        const point& p,
        bool& ok
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
