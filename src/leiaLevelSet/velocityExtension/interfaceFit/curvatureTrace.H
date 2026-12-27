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
    Foam::curvatureTrace

Description
    Strategy family (STATUS 11.49 item 117, 2026-12-27): how the curvatures at
    the interface points of the support cells enter the capillary force.
    Selected by `levelSet.curvatureExtension.trace { type ...; }`. The base
    class, type none, changes nothing: every cell delivers its own value.

SourceFiles
    curvatureTrace.C

\*---------------------------------------------------------------------------*/

#ifndef curvatureTrace_H
#define curvatureTrace_H

#include "volFields.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class curvatureTrace
{
protected:

    const fvMesh& mesh_;

public:

    TypeName("none");

    declareRunTimeSelectionTable
    (
        autoPtr,
        curvatureTrace,
        dictionary,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

    curvatureTrace(const fvMesh& mesh, const dictionary& dict);

    //- From the sub-dictionary trace of dict; none if there is none
    static autoPtr<curvatureTrace> New
    (
        const fvMesh& mesh,
        const dictionary& dict
    );

    virtual ~curvatureTrace() = default;

    //- Does apply() read the interface points?
    virtual bool active() const { return false; }

    //- kappa[c]: the curvature at points[c] for every cell with has[c]; the
    //  values that the force takes on return. Collective.
    virtual void apply
    (
        const volScalarField& alpha,
        const boolList& has,
        const pointField& points,
        scalarField& kappa
    ) const
    {}
};

} // End namespace Foam

#endif

// ************************************************************************* //
