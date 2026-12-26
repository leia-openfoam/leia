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

#include "offInterfaceCellQuadricLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(offInterfaceCellQuadricLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        offInterfaceCellQuadricLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::offInterfaceCellQuadricLocator::offInterfaceCellQuadricLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    interfaceCellQuadricLocator(mesh, dict),
    nTakenOut_(0),
    nBandOff_(0)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::offInterfaceCellQuadricLocator::locate(const volScalarField& psi)
{
    interfaceCellQuadricLocator::locate(psi);

    // the interface cells: a sign change of psi against a face neighbour
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    boolList isIface(mesh_.nCells(), false);
    forAll(nei, f)
    {
        if (psi[own[f]]*psi[nei[f]] <= 0)
        {
            isIface[own[f]] = true;
            isIface[nei[f]] = true;
        }
    }
    forAll(psi.boundaryField(), p)
    {
        if (!psi.boundaryField()[p].coupled()) { continue; }
        const scalarField pn(psi.boundaryField()[p].patchNeighbourField());
        const labelUList& fc = mesh_.boundary()[p].faceCells();
        forAll(fc, i)
        {
            if (psi[fc[i]]*pn[i] <= 0) { isIface[fc[i]] = true; }
        }
    }

    nTakenOut_ = 0;
    nBandOff_ = 0;
    forAll(inBand_, c)
    {
        if (!inBand_[c]) { continue; }
        if (isIface[c]) { inBand_[c] = false; ++nTakenOut_; }
        else { ++nBandOff_; }
    }
    reduce(nTakenOut_, sumOp<label>());
    reduce(nBandOff_, sumOp<label>());
}


void Foam::offInterfaceCellQuadricLocator::report(Ostream& os) const
{
    os  << "off interface: " << nTakenOut_
        << " interface cells keep their own trace velocity; ";
    interfaceCellQuadricLocator::report(os);
}

// ************************************************************************* //
