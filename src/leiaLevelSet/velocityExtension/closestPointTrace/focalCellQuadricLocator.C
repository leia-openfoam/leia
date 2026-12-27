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

#include "focalCellQuadricLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(focalCellQuadricLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        focalCellQuadricLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::focalCellQuadricLocator::focalCellQuadricLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    newtonCellQuadricLocator(mesh, dict)
{}

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

bool Foam::focalCellQuadricLocator::inBand
(
    const scalar l,
    const scalar k1,
    const scalar k2
) const
{
    return 1 + l*k1 > 0 && 1 + l*k2 > 0;
}

// ************************************************************************* //
