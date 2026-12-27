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
#include "meanDensityFaceCoefficient.H"
#include "addToRunTimeSelectionTable.H"
#include "fvc.H"
#include "linear.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(meanDensityFaceCoefficient, 0);
    addToRunTimeSelectionTable
    (
        pressureFaceCoefficient,
        meanDensityFaceCoefficient,
        Mesh
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::meanDensityFaceCoefficient::meanDensityFaceCoefficient
(
    const fvMesh& mesh
)
:
    pressureFaceCoefficient(mesh)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::surfaceScalarField>
Foam::meanDensityFaceCoefficient::rAUf(const volScalarField& rAU) const
{
    // 1/(the linear interpolate of A): the coefficient of the mean density
    return 1.0/linearInterpolate(1.0/rAU);
}


Foam::tmp<Foam::volVectorField>
Foam::meanDensityFaceCoefficient::cellVelocityCorrection
(
    const volScalarField&,
    const surfaceScalarField&,
    const surfaceScalarField& faceFlux
) const
{
    // the cell velocity from the face flux corrections themselves
    return leiaReconstruct(faceFlux);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::meanDensityFaceCoefficient::ddtCorrCoeff
(
    const volScalarField& rho,
    const volScalarField&,
    const surfaceScalarField& rAUf
) const
{
    // rho_f/A_f with A_f = linearInterpolate(A): its time term holds the
    // linear interpolate of rho
    return rAUf*linearInterpolate(rho);
}


Foam::tmp<Foam::volVectorField>
Foam::meanDensityFaceCoefficient::cellForce
(
    const fvVectorMatrix& UEqn,
    const surfaceScalarField& faceForce
) const
{
    // A U = H + A reconstruct(rAUf faceForce): the same cell velocity as
    // cellVelocityCorrection gives in the corrector
    const volScalarField A(UEqn.A());
    const surfaceScalarField rAUf(this->rAUf(1.0/A));
    return A*leiaReconstruct(rAUf*faceForce);
}

// ************************************************************************* //
