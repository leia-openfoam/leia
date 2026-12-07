/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slFarField.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slFarField, 0);
    defineRunTimeSelectionTable(slFarField, Mesh);
    addToRunTimeSelectionTable(slFarField, slFarField, Mesh);
}


Foam::autoPtr<Foam::slFarField> Foam::slFarField::New(const fvMesh& mesh)
{
    const word modelType
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<word>("farField", "transported")
    );

    auto* ctorPtr = MeshConstructorTable(modelType);
    if (!ctorPtr)
    {
        FatalErrorInLookup
        (
            "slFarField", modelType, *MeshConstructorTablePtr_
        ) << exit(FatalError);
    }
    Info<< "slFarField: " << modelType << endl;
    return autoPtr<slFarField>(ctorPtr(mesh));
}


Foam::slFarField::slFarField(const fvMesh& mesh)
:
    mesh_(mesh)
{}


void Foam::slFarField::apply(volScalarField&)
{}
