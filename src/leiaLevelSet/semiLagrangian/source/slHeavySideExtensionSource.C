/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slHeavySideExtensionSource.H"
#include "addToRunTimeSelectionTable.H"
#include "cubicLatticeLiquidElementQuadricReconstruction.H"

namespace Foam
{
    defineTypeNameAndDebug(slHeavySideExtensionSource, 0);
    addToRunTimeSelectionTable(slSource, slHeavySideExtensionSource, Mesh);
}


Foam::slHeavySideExtensionSource::slHeavySideExtensionSource(const fvMesh& mesh)
:
    slSource(mesh),
    nLayers_(dict_.getOrDefault<label>("layers", 3)),
    nCalls_(0)
{
    Info<< "slHeavySideExtensionSource: continuation of psi from the heavy side, "
        << nLayers_ << " layers" << endl;
}


void Foam::slHeavySideExtensionSource::apply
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
            << "source heavySideExtension needs geometryFit cubicLatticeLiquidElementQuadric"
            << exit(FatalError);
    }
    psi.correctBoundaryConditions();
    geometryFit.update(psi);
    label nSet = fit->extendLightSide(psi, nLayers_);
    reduce(nSet, sumOp<label>());
    if (nCalls_ < 3 || nCalls_ % 600 == 0)
    {
        Info<< "slHeavySideExtensionSource: " << nSet << " light-side cells set" << endl;
    }
    ++nCalls_;
}


// ************************************************************************* //
