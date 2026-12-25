/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slHeavySideBlendedExtensionSource.H"
#include "addToRunTimeSelectionTable.H"
#include "cubicLatticeLiquidElementQuadricReconstruction.H"

namespace Foam
{
    defineTypeNameAndDebug(slHeavySideBlendedExtensionSource, 0);
    addToRunTimeSelectionTable(slSource, slHeavySideBlendedExtensionSource, Mesh);
}


Foam::slHeavySideBlendedExtensionSource::slHeavySideBlendedExtensionSource(const fvMesh& mesh)
:
    slSource(mesh),
    nLayers_(dict_.getOrDefault<label>("layers", 3)),
    nCalls_(0)
{
    Info<< "slHeavySideBlendedExtensionSource: blended continuation of psi from the heavy side, "
        << nLayers_ << " layers" << endl;
}


void Foam::slHeavySideBlendedExtensionSource::apply
(
    volScalarField& psi,
    const volVectorField&,
    slReconstruction& geometryFit,
    const scalar
)
{
    const auto* fit =
        dynamic_cast<const cubicLatticeLiquidElementQuadricReconstruction*>(&geometryFit);
    if (!fit)
    {
        FatalErrorInFunction
            << "source heavySideBlendedExtension needs geometryFit cubicLatticeLiquidElementQuadric"
            << exit(FatalError);
    }
    psi.correctBoundaryConditions();
    geometryFit.update(psi);
    label nSet = fit->extendLightSide(psi, nLayers_, true);
    reduce(nSet, sumOp<label>());
    if (nCalls_ < 3 || nCalls_ % 600 == 0)
    {
        Info<< "slHeavySideBlendedExtensionSource: " << nSet << " light-side cells set" << endl;
    }
    ++nCalls_;
}


// ************************************************************************* //
