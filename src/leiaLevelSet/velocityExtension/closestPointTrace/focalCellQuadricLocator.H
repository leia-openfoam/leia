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
    Foam::focalCellQuadricLocator

Description
    interfaceCellQuadricNewton with the band end at the focal points
    (STATUS 11.49 item 95).

    A point of the interface is a closest point of the cell only if the cell
    lies before the focal points of the interface on this normal,
        1 + l k1 > 0 and 1 + l k2 > 0
    (l grad(P): the offset of the cell, k1 and k2: the eigenvalues of the
    Hessian on the tangent plane). On the outer side of a convex interface
    there is no focal point, so the band has no end there. The rule of the
    base class, |l| max(|k1|, |k2|) < 1, ends the band also on that side, and
    next to a rim with a radius of one or two cells it leaves cells without a
    point that the curvature reads.

    The band can be the whole domain. `layers` limits it.

    Dictionary: as interfaceCellQuadric, with
        type    interfaceCellQuadricFocal;

SourceFiles
    focalCellQuadricLocator.C

\*---------------------------------------------------------------------------*/

#ifndef focalCellQuadricLocator_H
#define focalCellQuadricLocator_H

#include "newtonCellQuadricLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class focalCellQuadricLocator
:
    public newtonCellQuadricLocator
{
protected:

    virtual bool inBand
    (
        const scalar l,
        const scalar k1,
        const scalar k2
    ) const;


public:

    TypeName("interfaceCellQuadricFocal");

    focalCellQuadricLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~focalCellQuadricLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
