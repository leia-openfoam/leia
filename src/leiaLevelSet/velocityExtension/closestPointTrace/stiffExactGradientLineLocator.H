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
    Foam::stiffExactGradientLineLocator

Description
    gradientLineLocator that takes the exact line of the quadratic only where
    the Runge-Kutta step is limited by the curvature of the quadratic
    (STATUS 11.49 item 139).

    The base class limits a step to half a cell and to 0.25 |g|/|H|. On the
    floor of a flat valley of |psi| the second limit is about 0.01 cells and a
    line takes thousands of steps. gradientLineExact has no such limit, but it
    changes the points of all lines by the error of the Runge-Kutta steps.

    Here a step in which 0.25 |g|/|H| is less than half a cell is the exact
    step of gradientLineExact. Every other step is that of the base class, so
    a line that meets no such step keeps its bits. No parameter: the switch is
    the point where the second limit of the base class takes effect.

    Dictionary:
        type    gradientLineStiffExact;
        layers  1000;   // as gradientLine
        reach   1;      // as gradientLineExact, for the exact steps

SourceFiles
    stiffExactGradientLineLocator.C

\*---------------------------------------------------------------------------*/

#ifndef stiffExactGradientLineLocator_H
#define stiffExactGradientLineLocator_H

#include "exactGradientLineLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class stiffExactGradientLineLocator
:
    public exactGradientLineLocator
{
    virtual bool advance
    (
        const lineCells& v,
        const label k,
        const point& x,
        const scalar P,
        const vector& k1,
        vector& step,
        bool& last
    ) const;


public:

    TypeName("gradientLineStiffExact");

    stiffExactGradientLineLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~stiffExactGradientLineLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
