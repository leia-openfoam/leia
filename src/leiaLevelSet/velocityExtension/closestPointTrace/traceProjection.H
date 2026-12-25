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
    Foam::traceProjection

Description
    Strategy family of the velocity extension closestPointTrace (STATUS 11.49
    item 72, 2026-12-25): which part of the velocity at the interface point a
    band cell takes. Selected by
    `levelSet.velocityExtension.traceProjection { type ...; }`.

        fullVector   the velocity vector at the point
        normalSpeed  (u . n) n with the unit normal n of the interface at the
                     point: the normal speed only, as isoAdvector uses it.
                     DERIVED (item 70): the normal velocity has a continuous
                     normal derivative at the interface; only the tangential
                     velocity has the kink.

SourceFiles
    traceProjection.C

\*---------------------------------------------------------------------------*/

#ifndef traceProjection_H
#define traceProjection_H

#include "vector.H"
#include "dictionary.H"
#include "autoPtr.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class traceProjection
{
public:

    TypeName("traceProjection");

    declareRunTimeSelectionTable
    (
        autoPtr,
        traceProjection,
        dictionary,
        (const dictionary& dict),
        (dict)
    );

    traceProjection(const dictionary&) {}

    static autoPtr<traceProjection> New(const dictionary& dict);

    virtual ~traceProjection() = default;

    //- The velocity of a band cell from the velocity u at its interface
    //  point and the unit normal n there
    virtual vector project(const vector& u, const vector& n) const = 0;
};


namespace traceProjections
{

class fullVector
:
    public traceProjection
{
public:

    TypeName("fullVector");

    fullVector(const dictionary& dict) : traceProjection(dict) {}

    virtual vector project(const vector& u, const vector&) const
    {
        return u;
    }
};


class normalSpeed
:
    public traceProjection
{
public:

    TypeName("normalSpeed");

    normalSpeed(const dictionary& dict) : traceProjection(dict) {}

    virtual vector project(const vector& u, const vector& n) const
    {
        return (u & n)*n;
    }
};

} // End namespace traceProjections
} // End namespace Foam

#endif

// ************************************************************************* //
