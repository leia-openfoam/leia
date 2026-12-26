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
Class
    Foam::offInterfaceCellQuadricLocator

Description
    The locator interfaceCellQuadric with ONE change (STATUS 11.49 item 73,
    2026-12-26): the interface cells themselves are not in the band. An
    interface cell is a cell with a sign change of psi against a face
    neighbour (processor faces included; the same test as in the base
    class). These cells keep the trace velocity of the solver, which is
    consistent with their own face fluxes; the cells off the interface take
    the velocity of their interface point as before.

    The points and the normals of all cells come from the base class; this
    class changes the band mask only.

    Dictionary:
        type    offInterfaceCellQuadric;
        (the entries of interfaceCellQuadric)

SourceFiles
    offInterfaceCellQuadricLocator.C

\*---------------------------------------------------------------------------*/

#ifndef offInterfaceCellQuadricLocator_H
#define offInterfaceCellQuadricLocator_H

#include "interfaceCellQuadricLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class offInterfaceCellQuadricLocator
:
    public interfaceCellQuadricLocator
{
    //- Global counts of the last locate: the interface cells taken out of
    //  the band, and the band cells that stay
    label nTakenOut_;
    label nBandOff_;


public:

    TypeName("offInterfaceCellQuadric");

    offInterfaceCellQuadricLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~offInterfaceCellQuadricLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual label nBand() const { return nBandOff_; }
    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
