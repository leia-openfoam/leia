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
    Foam::cellPointTraceSampler

Description
    The velocity at a point from OpenFOAM's cell-point interpolation
    (interpolationCellPoint: inverse-distance weights from the cell centres to
    the mesh points, linear in the tetrahedra of the cell; the interpolation
    that isoAdvector uses for the velocity of its interface). The value is a
    function of the point and of the field only. Exact for a linear field on
    a uniform cubic mesh (STATUS 11.49 items 70 and 71).

    The cell that holds a point is found by a walk from the band cell over
    the cell-cell neighbours, then by polyMesh::findCell. A point that this
    rank does not hold is sent to all ranks; the rank that holds it returns
    the value (a point on a processor face: the mean of the two equal
    values).

    Dictionary:
        type    cellPoint;

SourceFiles
    cellPointTraceSampler.C

\*---------------------------------------------------------------------------*/

#ifndef cellPointTraceSampler_H
#define cellPointTraceSampler_H

#include "tracePointSampler.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class cellPointTraceSampler
:
    public tracePointSampler
{
    label nRemote_, nNotFound_;


public:

    TypeName("cellPoint");

    cellPointTraceSampler(const fvMesh& mesh, const dictionary& dict);

    virtual ~cellPointTraceSampler() = default;

    virtual void sample
    (
        const volVectorField& U,
        const boolList& mask,
        const pointField& points,
        vectorField& values,
        boolList& found
    );

    virtual label nRemote() const { return nRemote_; }
    virtual label nNotFound() const { return nNotFound_; }
};

} // End namespace Foam

#endif

// ************************************************************************* //
