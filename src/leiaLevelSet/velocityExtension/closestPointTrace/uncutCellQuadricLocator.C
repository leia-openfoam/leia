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

#include "uncutCellQuadricLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(uncutCellQuadricLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        uncutCellQuadricLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::uncutCellQuadricLocator::uncutCellQuadricLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    interfaceCellQuadricLocator(mesh, dict),
    cellRadius_(mesh.nCells(), Zero),
    nTakenOut_(0),
    nBandUncut_(0)
{
    const pointField& pts = mesh.points();
    const labelListList& cp = mesh.cellPoints();
    const vectorField& C = mesh.C().primitiveField();
    forAll(cp, c)
    {
        scalar r2 = 0;
        for (const label p : cp[c]) { r2 = max(r2, magSqr(pts[p] - C[c])); }
        cellRadius_[c] = Foam::sqrt(r2);
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::uncutCellQuadricLocator::locate(const volScalarField& psi)
{
    interfaceCellQuadricLocator::locate(psi);

    const vectorField& C = mesh_.C().primitiveField();
    nTakenOut_ = 0;
    nBandUncut_ = 0;
    forAll(inBand_, c)
    {
        if (!inBand_[c]) { continue; }
        if (mag(points_[c] - C[c]) <= cellRadius_[c])
        {
            inBand_[c] = false;
            ++nTakenOut_;
        }
        else { ++nBandUncut_; }
    }
    reduce(nTakenOut_, sumOp<label>());
    reduce(nBandUncut_, sumOp<label>());
}


void Foam::uncutCellQuadricLocator::report(Ostream& os) const
{
    os  << "uncut cells only: " << nTakenOut_
        << " cells that the zero set can cut keep their own trace velocity; ";
    interfaceCellQuadricLocator::report(os);
}

// ************************************************************************* //
