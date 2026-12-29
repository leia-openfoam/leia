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

#include "stiffExactGradientLineLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(stiffExactGradientLineLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        stiffExactGradientLineLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::stiffExactGradientLineLocator::stiffExactGradientLineLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    exactGradientLineLocator(mesh, dict)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::stiffExactGradientLineLocator::advance
(
    const lineCells& v,
    const label k,
    const point& x,
    const scalar P,
    const vector& k1,
    vector& step,
    bool& last
) const
{
    // the two limits of the step in gradientLineLocator::advance
    if (0.25/max(mag(k1)*mag(v.H[k]), VSMALL) < 0.5*v.size[k])
    {
        return exactGradientLineLocator::advance(v, k, x, P, k1, step, last);
    }
    return gradientLineLocator::advance(v, k, x, P, k1, step, last);
}

// ************************************************************************* //
