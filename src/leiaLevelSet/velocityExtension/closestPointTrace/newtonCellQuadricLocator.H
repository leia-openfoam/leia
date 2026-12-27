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
    Foam::newtonCellQuadricLocator

Description
    interfaceCellQuadric with Newton's method for the closest point
    (STATUS 11.49 item 93). The search, the choice of the interface cell and
    the fit are those of the base class.

    The closest point d of the point a on P(d) = ps + g.d + d.H.d/2 = 0 is
    d(l) = (I + l H)^-1 . (a - l g) with P(d(l)) = 0: one scalar equation for
    l. Two steps of the fixed-point iteration of the base class give the start
    value, so that Newton's method follows the same solution.

    The band: a point is accepted if its distance to the interface is smaller
    than the radius of curvature at its closest point,
        |l| max|eigenvalue of H on the tangent plane| < 1.
    The base class has the same limit, but implicitly: its fixed-point
    iteration converges with this product as the factor, and it gives up after
    200 iterations (at a factor of about 0.9). There is no width to set.

    Dictionary: as interfaceCellQuadric, with
        type    interfaceCellQuadricNewton;

SourceFiles
    newtonCellQuadricLocator.C

\*---------------------------------------------------------------------------*/

#ifndef newtonCellQuadricLocator_H
#define newtonCellQuadricLocator_H

#include "interfaceCellQuadricLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class newtonCellQuadricLocator
:
    public interfaceCellQuadricLocator
{
protected:

    virtual bool footOn
    (
        const vector& a,
        const scalar ps,
        const vector& g,
        const symmTensor& H,
        vector& d
    ) const;

    //- The rule for the end of the band. The offset of the cell from its
    //  closest point is l grad(P); k1 <= k2 are the eigenvalues of H on the
    //  tangent plane. Here: closer than the radius of curvature.
    virtual bool inBand
    (
        const scalar l,
        const scalar k1,
        const scalar k2
    ) const;


public:

    TypeName("interfaceCellQuadricNewton");

    newtonCellQuadricLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~newtonCellQuadricLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
