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

    The place of every point (rank, cell, weights in its tetrahedron) is kept.
    A call with the same mesh, mask and points, bit for bit on every rank, uses
    the kept places, and only the ranks that hold a point and the ranks that
    ask for it exchange the values (STATUS 11.49 item 94). The two time levels
    and the outer iterations of one step have the same points.

    Dictionary:
        type    cellPoint;

SourceFiles
    cellPointTraceSampler.C

\*---------------------------------------------------------------------------*/

#ifndef cellPointTraceSampler_H
#define cellPointTraceSampler_H

#include "tracePointSampler.H"
#include "cellPointWeight.H"
#include "treeBoundBox.H"
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class cellPointTraceSampler
:
    public tracePointSampler
{
protected:

    label nRemote_, nNotFound_;

    //- The input of the last search for the places
    boolList lastMask_;
    pointField lastPoints_;
    vectorField lastCentres_;
    bool placed_;

    //- The boxes of the cells for the test of polyMesh::pointInCell, and the
    //  cell centres they were built for (kept while the mesh does not change)
    List<treeBoundBox> box_;
    vectorField boxCentres_;

    //- The points that this rank holds itself: cell of the trace, weights
    labelList ownCell_;
    std::vector<cellPointWeight> ownPlace_;

    //- The points of other ranks that this rank holds, per asking rank
    List<std::vector<cellPointWeight>> servePlace_;

    //- The values that arrive per holding rank: the cells of the trace and
    //  the number of ranks that hold the point
    labelListList askCell_;
    labelList askSize_;
    labelList nHolders_;

    //- Find the places, unless the input is that of the last search
    virtual void place(const boolList& mask, const pointField& points);

    //- The boxes of the cells, built again if the mesh changed
    const List<treeBoundBox>& boxes();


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
