/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

\*---------------------------------------------------------------------------*/

#include "fluxReconstruction.H"
#include "fvcSurfaceIntegrate.H"
#include "extrapolatedCalculatedFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fluxReconstruction, 0);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluxReconstruction::fluxReconstruction(const fvMesh& mesh)
:
    MeshObject_type(mesh),
    SfHat_
    (
        IOobject
        (
            "leiaSfHat", mesh.pointsInstance(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        mesh.Sf()/mesh.magSf()
    ),
    invS_
    (
        IOobject
        (
            "leiaInvSumSfSf", mesh.pointsInstance(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        inv(fvc::surfaceSum(SfHat_*mesh.Sf()))
    )
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField> Foam::fluxReconstruction::reconstruct
(
    const surfaceScalarField& ssf
) const
{
    const fvMesh& mesh = ssf.mesh();
    tmp<volVectorField> tU
    (
        new volVectorField
        (
            IOobject
            (
                "volIntegrate(" + ssf.name() + ')',
                ssf.instance(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            invS_ & fvc::surfaceSum(SfHat_*ssf),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );
    tU.ref().correctBoundaryConditions();
    return tU;
}


Foam::tmp<Foam::volVectorField> Foam::leiaReconstruct
(
    const surfaceScalarField& ssf
)
{
    return fluxReconstruction::New(ssf.mesh()).reconstruct(ssf);
}


Foam::tmp<Foam::volVectorField> Foam::leiaReconstruct
(
    const tmp<surfaceScalarField>& tssf
)
{
    tmp<volVectorField> tU(leiaReconstruct(tssf()));
    tssf.clear();
    return tU;
}

// ************************************************************************* //
