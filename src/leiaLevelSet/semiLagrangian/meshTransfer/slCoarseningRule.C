/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slCoarseningRule.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slCoarseningRule, 0);
    defineRunTimeSelectionTable(slCoarseningRule, Mesh);
    addToRunTimeSelectionTable(slCoarseningRule, slCoarseningRule, Mesh);
}


Foam::autoPtr<Foam::slCoarseningRule> Foam::slCoarseningRule::New(const fvMesh& mesh)
{
    const word modelType
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<word>("coarseningRule", "always")
    );

    auto* ctorPtr = MeshConstructorTable(modelType);
    if (!ctorPtr)
    {
        FatalErrorInLookup
        (
            "slCoarseningRule", modelType, *MeshConstructorTablePtr_
        ) << exit(FatalError);
    }
    Info<< "slCoarseningRule: " << modelType << endl;
    return autoPtr<slCoarseningRule>(ctorPtr(mesh));
}


Foam::slCoarseningRule::slCoarseningRule(const fvMesh& mesh)
:
    mesh_(mesh)
{}


Foam::label Foam::slCoarseningRule::apply(const volScalarField&, volScalarField&)
{
    return 0;
}
