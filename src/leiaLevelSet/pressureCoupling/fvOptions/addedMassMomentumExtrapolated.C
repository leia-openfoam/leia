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
#include "addedMassMomentumExtrapolated.H"
#include "fvMatrices.H"
#include "fvcDdt.H"
#include "fvcDiv.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(addedMassMomentumExtrapolated, 0);
    addToRunTimeSelectionTable(option, addedMassMomentumExtrapolated, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::addedMassMomentumExtrapolated::addedMassMomentumExtrapolated
(
    const word& sourceName,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::option(sourceName, modelType, dict, mesh),
    rhoPhiName_("rhoPhi")
{
    read(dict);
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fv::addedMassMomentumExtrapolated::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    const auto& rhoPhi = mesh_.lookupObject<surfaceScalarField>(rhoPhiName_);

    // the mass that the bound added, with the schemes of the momentum equation
    const volScalarField r(fvc::ddt(rho) + fvc::div(rhoPhi));

    // v^(n+1) from the two previous levels; in the first step both levels are equal and the increment is zero
    const volVectorField& Un = eqn.psi().oldTime();
    const scalar ratio = mesh_.time().deltaTValue()/mesh_.time().deltaT0Value();
    eqn += r*(Un + ratio*(Un - Un.oldTime()));
}


bool Foam::fv::addedMassMomentumExtrapolated::read(const dictionary& dict)
{
    if (!fv::option::read(dict)) { return false; }

    coeffs_.readEntry("fields", fieldNames_);
    if (fieldNames_.size() != 1)
    {
        FatalIOErrorInFunction(coeffs_)
            << "exactly one field (the velocity) expected, got "
            << fieldNames_ << exit(FatalIOError);
    }
    coeffs_.readIfPresent("rhoPhi", rhoPhiName_);
    fv::option::resetApplied();
    return true;
}

// ************************************************************************* //
