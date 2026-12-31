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
    Foam::tracePointSampler

Description
    Strategy family of the velocity extension closestPointTrace (STATUS 11.49
    item 72, 2026-12-25): the value of a cell velocity field at given points
    (one point per band cell). Selected by
    `levelSet.velocityExtension.traceSampler { type ...; }`.

    The value must be a function of the point and of the field only, so that
    all cells with the same point get the same velocity.

SourceFiles
    tracePointSampler.C

\*---------------------------------------------------------------------------*/

#ifndef tracePointSampler_H
#define tracePointSampler_H

#include "fvMesh.H"
#include "volFields.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class tracePointSampler
{
protected:

    const fvMesh& mesh_;


public:

    TypeName("tracePointSampler");

    declareRunTimeSelectionTable
    (
        autoPtr,
        tracePointSampler,
        dictionary,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

    tracePointSampler(const fvMesh& mesh, const dictionary& dict);

    static autoPtr<tracePointSampler> New
    (
        const fvMesh& mesh,
        const dictionary& dict
    );

    virtual ~tracePointSampler() = default;

    //- values[c] = U at points[c] for every cell with mask[c]; found[c] is
    //  false where no rank holds the point (values[c] is then not set).
    //  Collective: every rank calls it, also a rank without a masked cell.
    virtual void sample
    (
        const volVectorField& U,
        const boolList& mask,
        const pointField& points,
        vectorField& values,
        boolList& found
    ) = 0;

    //- Between beginSet() and endSet() the points, the level set and the flux
    //  do not change: a sampler can keep what depends on them only.
    virtual void beginSet() {}
    virtual void endSet() {}

    //- The level set of the present flux and face fractions, where it is not
    //  the registered one; nullptr: the registered one. Base: not read.
    virtual void setLevelSet(const volScalarField* psi) {}

    //- Per cell of the mask: the rank and the cell that held the point of
    //  the cell, or a point near it (-1 or an empty list: not known). A
    //  sampler can start its search there. Base: not read (STATUS.md 11.53)
    virtual void setHints(const labelUList& rank, const labelUList& cell) {}

    //- Global counts of the last sample: points held by another rank, and
    //  points that no rank holds
    virtual label nRemote() const = 0;
    virtual label nNotFound() const = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
