/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slHeavySideExtensionSource

Description
    The CONTINUATION of the level set from the heavy-phase side (STATUS 11.49
    item 67, 2026-12-25). After the characteristic step, psi of the light-side
    cells within `layers` stencil layers of the interface is replaced by the
    value of the heavy-side quadric of the nearest heavy-side cell
    (cubicLatticeLiquidElementQuadric::extendLightSide). The heavy side keeps
    its transported values; the zero set seen from the heavy side does not
    move.

    WHY (MEASURED, item 67). The level set on the gas side does not move in
    phase with the interface, and in a loop whose curvature does not read it,
    it is destroyed within 100 steps: the gas answers every force imbalance,
    and the phase indicator and the two-sided fits read the gas-side values.
    With the continuation the gas side carries no information of its own.

    layers: a count of stencil layers with one default for every case, 3: the
    two-sided fit of a support cell reads psi two layers beyond the cut cells,
    and the foot of the transport adds less than one (CFL <= 1).

    A screen model. It needs geometryFit cubicLatticeLiquidElementQuadric.
    Selected with `semiLagrangian { source { type heavySideExtension; } }`.

SourceFiles
    slHeavySideExtensionSource.C

\*---------------------------------------------------------------------------*/

#ifndef slHeavySideExtensionSource_H
#define slHeavySideExtensionSource_H

#include "slSource.H"

namespace Foam
{

class slHeavySideExtensionSource
:
    public slSource
{
    const label nLayers_;

    label nCalls_;

public:

    TypeName("heavySideExtension");

    explicit slHeavySideExtensionSource(const fvMesh& mesh);

    virtual ~slHeavySideExtensionSource() = default;

    virtual bool active() const { return true; }

    virtual void apply
    (
        volScalarField& psi,
        const volVectorField& Utrajectory,
        slReconstruction& geometryFit,
        const scalar dt
    );
};

} // End namespace Foam

#endif

// ************************************************************************* //
