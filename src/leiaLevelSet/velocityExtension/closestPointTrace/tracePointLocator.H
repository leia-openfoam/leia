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
    Foam::tracePointLocator

Description
    Strategy family of the velocity extension closestPointTrace (STATUS 11.49
    item 72, 2026-12-25): for a level set psi, the band cells of the extension,
    the point of the interface that every band cell takes its velocity from,
    and the unit normal of the interface at that point.

    Selected by `levelSet.velocityExtension.traceLocator { type ...; }`. A new way
    to find the points (another fit, another band rule) is a new class of this
    family; closestPointTrace and the solvers do not change.

SourceFiles
    tracePointLocator.C

\*---------------------------------------------------------------------------*/

#ifndef tracePointLocator_H
#define tracePointLocator_H

#include "fvMesh.H"
#include "volFields.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class tracePointLocator
{
protected:

    const fvMesh& mesh_;

    //- Per cell: in the band; the point of the interface; the unit normal there
    boolList inBand_;
    pointField points_;
    vectorField normals_;


public:

    TypeName("tracePointLocator");

    declareRunTimeSelectionTable
    (
        autoPtr,
        tracePointLocator,
        dictionary,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

    tracePointLocator(const fvMesh& mesh, const dictionary& dict);

    //- Select by dict "type"
    static autoPtr<tracePointLocator> New
    (
        const fvMesh& mesh,
        const dictionary& dict
    );

    virtual ~tracePointLocator() = default;

    //- Find the band, the points and the normals for this level set
    virtual void locate(const volScalarField& psi) = 0;

    //- As locate(), for the listed cells of this rank only: a cell that is
    //  not listed is left without a point. The default is the search of all
    //  cells (a locator that cannot search a part). Collective: every rank
    //  calls it, also with an empty list (STATUS.md 11.53)
    virtual void locateCells
    (
        const volScalarField& psi,
        const labelUList& cells
    )
    {
        locate(psi);
    }

    const boolList& inBand() const { return inBand_; }
    const pointField& points() const { return points_; }
    const vectorField& normals() const { return normals_; }

    //- Per cell: the rank and the cell that hold the point, where the locator
    //  knows them (a hint for a sampler; -1: not known). Default: empty lists
    virtual const labelList& pointRank() const { return labelList::null(); }
    virtual const labelList& pointCell() const { return labelList::null(); }

    //- Global count of the band cells of the last locate
    virtual label nBand() const = 0;

    //- Global count of the cells inside the reach of the band that did not
    //  get a point in the last locate (they keep their own velocity)
    virtual label nWithoutPoint() const = 0;

    //- One line on the last locate
    virtual void report(Ostream& os) const = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
