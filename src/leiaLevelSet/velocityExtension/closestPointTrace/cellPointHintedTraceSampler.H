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
    Foam::cellPointHintedTraceSampler

Description
    cellPoint with the search for the cell of a point started where the
    locator knows the point to be (STATUS.md 11.53, 2026-12-31). NOT the
    default. The value at a point is that of cellPoint: the same
    interpolation in the cell that holds the point.

    WHY (MEASURED with HPCToolkit, STATUS.md 11.53): cellPoint walks from
    the band cell to the point over the cell-cell neighbours (the mean
    distance is 18 cells when every cell of the mesh has a point), and it
    sends every point that this rank does not hold to ALL ranks, which each
    search their octree for it.

    HOW. The locator gives, for each cell, the rank and the cell that held
    its point (tracePointLocator::pointRank, pointCell; the model passes
    them with setHints before each sample).
      1. Hint on this rank: the walk of cellPoint starts in the hint cell.
      2. Hint on another rank: the point goes to THAT rank only, with the
         hint cell; that rank walks from the hint cell and answers whether
         it holds the point.
      3. No hint, or the hint failed (the point left the rank): the search
         of cellPoint (walk from the band cell, then all ranks).
    Without hints on any rank the class is cellPoint.

    DIFFERENCE to cellPoint in the numbers: a point on a face between two
    ranks is held by one rank here (the rank of the hint) and by both in
    cellPoint, which takes the mean of the two values; the two values are
    equal up to the round-off, because the interpolation is continuous
    across a face.

    Dictionary:
        type    cellPointHinted;

SourceFiles
    cellPointHintedTraceSampler.C

\*---------------------------------------------------------------------------*/

#ifndef cellPointHintedTraceSampler_H
#define cellPointHintedTraceSampler_H

#include "cellPointTraceSampler.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class cellPointHintedTraceSampler
:
    public cellPointTraceSampler
{
    //- The hints of the next sample (copies: the lists of the locator can
    //  change before the places are searched again)
    labelList hintRank_, hintCell_;

    //- Global counts of the last search: points started in a hint cell of
    //  this rank, points sent to the rank of the hint, hints that failed
    label nHintOwn_, nHintRemote_, nHintFailed_;

protected:

    virtual void place(const boolList& mask, const pointField& points);

public:

    TypeName("cellPointHinted");

    cellPointHintedTraceSampler(const fvMesh& mesh, const dictionary& dict);

    virtual ~cellPointHintedTraceSampler() = default;

    virtual void setHints(const labelUList& rank, const labelUList& cell);
};

} // End namespace Foam

#endif

// ************************************************************************* //
