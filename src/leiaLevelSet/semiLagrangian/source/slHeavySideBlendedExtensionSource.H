/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slHeavySideBlendedExtensionSource

Description
    The continuation of the heavy side (slHeavySideExtensionSource) with a
    BLENDED donor (STATUS 11.49 item 67, arms K2 and H6, 2026-12-25): a
    light-side cell takes the mean of the heavy-side quadrics of all set cells
    of its 27-point stencil, weights 1/|xi|^2, layer by layer.

    WHY (MEASURED, item 67). With the nearest cell as the donor, two or three
    cells are equally near where the interface is oblique to the mesh, and
    the stencil order decides. The defect of psi that ends the coupled arm H4
    grows at such places, and the replay K1 has its largest residuals there.

    layers: as in heavySideExtension (3, from the stencils). A screen model.
    It needs geometryFit cubicLatticeLiquidElementQuadric or a class derived
    from it.

    Selected with `semiLagrangian { source { type heavySideBlendedExtension; } }`.

SourceFiles
    slHeavySideBlendedExtensionSource.C

\*---------------------------------------------------------------------------*/

#ifndef slHeavySideBlendedExtensionSource_H
#define slHeavySideBlendedExtensionSource_H

#include "slSource.H"

namespace Foam
{

class slHeavySideBlendedExtensionSource
:
    public slSource
{
    const label nLayers_;

    label nCalls_;

public:

    TypeName("heavySideBlendedExtension");

    explicit slHeavySideBlendedExtensionSource(const fvMesh& mesh);

    virtual ~slHeavySideBlendedExtensionSource() = default;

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
