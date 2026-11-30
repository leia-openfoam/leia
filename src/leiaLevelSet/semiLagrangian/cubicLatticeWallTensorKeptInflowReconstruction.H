/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeWallTensorKeptInflowReconstruction

Description
    The wall treatment of cubicLatticeWallTensor for a boundary WITHOUT data of
    psi (a patch that does not fix the value, e.g. zeroGradient).

    MEASURED 2026-11-30 (config/slAmr/paperShear3D.yaml): the base class reads
    the patch value as the datum of an inflow boundary point. On a zeroGradient
    patch this is the value of the adjacent cell, a first-order extrapolation
    that the transport feeds back in every step; the 3D shear flow lost its
    order with it (negative log, 2026-11-30).

    THE RULE. A transport equation needs a datum where the flow enters. If the
    case gives none, the boundary value itself is the datum: a boundary point
    whose departure point lies outside the domain KEEPS its value. The values
    are then a Dirichlet datum that is constant in time at an inflow point, and
    they are advected as before at an outflow point. The first values are the
    linear extrapolation of the two cell values along the wall normal (second
    order), not the patch value.

    A patch that fixes the value (fvPatchField::fixesValue) is a datum, and the
    base class treats it. A boundary edge or corner has a datum only if every
    wall face of the cell that meets it has one.

    Symbol (docs/analysis-amplification-sl/sympy/wall_edges_corners.py
    --inflow kept, 2026-12-01): no growth for Courant numbers of at most 0.75
    at an edge and a corner; growth 1.15 to 1.29 per step at Co = 1 in a
    wall-normal direction, where a wall cell evaluates its interpolant outside
    its nodes. The class is for wall-normal Courant numbers of at most 1/2,
    as the base class.

    Selected with `reconstruction cubicLatticeWallTensorKeptInflow`.

SourceFiles
    cubicLatticeWallTensorKeptInflowReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeWallTensorKeptInflowReconstruction_H
#define cubicLatticeWallTensorKeptInflowReconstruction_H

#include "cubicLatticeWallTensorReconstruction.H"

namespace Foam
{

class cubicLatticeWallTensorKeptInflowReconstruction
:
    public cubicLatticeWallTensorReconstruction
{
    //- True if the patch of the boundary face of cell c on axis a fixes psi.
    bool faceHasDatum
    (
        const label c,
        const label a,
        const volScalarField& psi
    ) const;

protected:

    virtual bool hasBoundaryDatum
    (
        const label c,
        const label k,
        const volScalarField& psi
    ) const override;

    virtual scalar initialFaceValue
    (
        const label c,
        const label a,
        const volScalarField& psi
    ) const override;

public:

    TypeName("cubicLatticeWallTensorKeptInflow");

    explicit cubicLatticeWallTensorKeptInflowReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeWallTensorKeptInflowReconstruction() = default;
};

} // End namespace Foam

#endif
