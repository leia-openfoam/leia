/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "fluxReconstruction.H"
#include "pressureFaceCoefficient.H"
#include "addToRunTimeSelectionTable.H"
#include "fvSolution.H"
#include "fvc.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(pressureFaceCoefficient, 0);
    defineRunTimeSelectionTable(pressureFaceCoefficient, Mesh);

    // The base class is the inert default model.
    addToRunTimeSelectionTable
    (
        pressureFaceCoefficient,
        pressureFaceCoefficient,
        Mesh
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pressureFaceCoefficient::pressureFaceCoefficient(const fvMesh& mesh)
:
    mesh_(mesh)
{}

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::pressureFaceCoefficient>
Foam::pressureFaceCoefficient::New(const fvMesh& mesh)
{
    const fvSolution& sol(mesh);
    const word modelType
    (
        sol.subOrEmptyDict("levelSet")
           .subOrEmptyDict("pressureFaceCoefficient")
           .getOrDefault<word>("type", "interpolatedCellCoefficient")
    );
    Info<< "Selecting pressureFaceCoefficient " << modelType << endl;

    auto* ctorPtr = MeshConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            sol,
            "pressureFaceCoefficient",
            modelType,
            *MeshConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<pressureFaceCoefficient>(ctorPtr(mesh));
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::surfaceScalarField>
Foam::pressureFaceCoefficient::rAUf(const volScalarField& rAU) const
{
    return fvc::interpolate(rAU);
}


Foam::tmp<Foam::volVectorField>
Foam::pressureFaceCoefficient::cellVelocityCorrection
(
    const volScalarField& rAU,
    const surfaceScalarField& rAUf,
    const surfaceScalarField& faceFlux
) const
{
    return rAU*leiaReconstruct(faceFlux/rAUf);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::pressureFaceCoefficient::ddtCorrCoeff
(
    const volScalarField& rho,
    const volScalarField& rAU,
    const surfaceScalarField&
) const
{
    return fvc::interpolate(rho*rAU);
}


Foam::tmp<Foam::volVectorField>
Foam::pressureFaceCoefficient::cellForce
(
    const fvVectorMatrix&,
    const surfaceScalarField& faceForce
) const
{
    return leiaReconstruct(faceForce);
}

// ************************************************************************* //
