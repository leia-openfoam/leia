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
    Foam::beyondPatchGradientLineLocator

Description
    gradientLineStiffExact whose lines go on behind a wall (STATUS 11.59 item
    40).

    WHY. Next to a contact line with an angle other than 90 degrees there is a
    wedge of cells, in the gas below 90 degrees and in the liquid above, whose
    line meets the wall before the interface. Without a point these cells keep
    their own velocity, which differs from that of the interface by about the
    distance times grad(U). The level set then gets another slope inside the
    wedge than outside, and the free contact angle is read across both.

    HOW. The line goes on behind the patch on the quadratic of the last cell, to
    the zero of this quadratic: the interface continued behind the wall. The
    sampler forceConjugate reads the velocity there with the fit along the
    interface that it uses everywhere; the fit loses its degree and then ends by
    itself where its data are too far away. No parameter.

    NEEDS a sampler that gives a value outside the domain: forceConjugate. With
    cellPoint the point is in no cell, and the cell keeps its own velocity as
    before.

    A line that meets no patch keeps its bits.

    Dictionary:
        type    gradientLineStiffExactBeyondPatch;   // the rest as gradientLineStiffExact

SourceFiles
    beyondPatchGradientLineLocator.C

\*---------------------------------------------------------------------------*/

#ifndef beyondPatchGradientLineLocator_H
#define beyondPatchGradientLineLocator_H

#include "stiffExactGradientLineLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class beyondPatchGradientLineLocator
:
    public stiffExactGradientLineLocator
{
    virtual bool beyondPatch(tracer& t, const scalar maxLength) const
    {
        return continueBeyondPatch(t, maxLength);
    }


public:

    TypeName("gradientLineStiffExactBeyondPatch");

    beyondPatchGradientLineLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~beyondPatchGradientLineLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
