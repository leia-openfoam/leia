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

#include "newtonCellQuadricLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(newtonCellQuadricLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        newtonCellQuadricLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::newtonCellQuadricLocator::newtonCellQuadricLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    interfaceCellQuadricLocator(mesh, dict)
{}

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

bool Foam::newtonCellQuadricLocator::footOn
(
    const vector& a,
    const scalar ps,
    const vector& g,
    const symmTensor& H,
    vector& d
) const
{
    auto value = [&](const vector& x)
    {
        return ps + (g & x) + 0.5*(x & (H & x));
    };

    // the start value: two fixed-point steps
    scalar l = 0;
    d = a;
    for (label k = 0; k < 2; ++k)
    {
        const vector gr(g + (H & d));
        const scalar gr2 = magSqr(gr);
        if (gr2 < VSMALL) { return false; }
        const vector e(d - (value(d)/gr2)*gr);
        const vector grE(g + (H & e));
        l = ((a - e) & grE)/max(magSqr(grE), VSMALL);
        d = a - l*grE;
    }

    // Newton's method for P(d(l)) = 0
    bool converged = false;
    for (label k = 0; k < 20 && !converged; ++k)
    {
        const symmTensor M(symmTensor::I + l*H);
        const scalar D = det(M);
        if (!(D > 1e-3)) { return false; }   // at or beyond the centre of curvature
        const symmTensor Mi(inv(M, D));
        d = Mi & (a - l*g);
        const vector gr(g + (H & d));
        const scalar slope = gr & (Mi & gr);
        if (!(slope > VSMALL)) { return false; }
        const scalar dl = value(d)/slope;
        l += dl;
        converged = mag(dl)*mag(gr) < 1e-14*h();
    }
    if (!converged) { return false; }

    const vector n(g + (H & d));
    const scalar magN = mag(n);
    if (mag(value(d)) >= 1e-10*h()*mag(g)) { return false; }

    // the largest |eigenvalue| of H on the tangent plane, from the trace and
    // the determinant of the 2 x 2 block, without a basis of the plane
    const symmTensor T(symmTensor::I - sqr(n/magN));
    const symmTensor Ht(symm(T & H & T));
    const scalar half = 0.5*tr(Ht);
    const scalar root = Foam::sqrt(max(0.5*magSqr(Ht) - sqr(half), scalar(0)));
    return inBand(l, half - root, half + root);
}


bool Foam::newtonCellQuadricLocator::inBand
(
    const scalar l,
    const scalar k1,
    const scalar k2
) const
{
    return mag(l)*max(mag(k1), mag(k2)) < 1;
}

// ************************************************************************* //
