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

#include "movingClosestPointTrace.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(movingClosestPointTrace, 0);
    addToRunTimeSelectionTable(velocityExtension, movingClosestPointTrace, Mesh);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingClosestPointTrace::movingClosestPointTrace(const fvMesh& mesh)
:
    closestPointTrace(mesh)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField> Foam::movingClosestPointTrace::extendAt
(
    const word& name,
    const volVectorField& U,
    const pointField& points,
    boolList& found
)
{
    const fvMesh& mesh = U.mesh();
    auto tUe = tmp<volVectorField>::New
    (
        IOobject
        (
            name, mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        U
    );
    volVectorField& Ue = tUe.ref();

    vectorField values;
    sampler_->setHints(locator_->pointRank(), locator_->pointCell());
    sampler_->sample(U, locator_->inBand(), points, values, found);
    const vectorField& n = locator_->normals();
    vectorField& ue = Ue.primitiveFieldRef();
    forAll(ue, c)
    {
        if (found[c]) { ue[c] = projection_->project(values[c], n[c]); }
    }
    Ue.correctBoundaryConditions();
    return tUe;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movingClosestPointTrace::newLevelSet(const volScalarField& psiNew)
{
    psiNew_.reset
    (
        new volScalarField
        (
            IOobject
            (
                "psiNewTrace", psiNew.time().timeName(), psiNew.mesh(),
                IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
            ),
            psiNew
        )
    );
}


void Foam::movingClosestPointTrace::extendTrace
(
    const volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    tmp<volVectorField>& tUnew,
    tmp<volVectorField>& tUold
)
{
    const scalar dt = psi.time().deltaTValue();
    const bool first = !psiNew_;
    const bool searched = locate(psi);
    label lost = 0;

    if (first)
    {
        UoldExt_.reset
        (
            extendAt("UtraceOldExt", Uold, locator_->points(), oldFound_).ptr()
        );
        lost = sampler_->nNotFound();

        const vectorField& n = locator_->normals();
        const vectorField& u = UoldExt_().primitiveField();
        newPoints_ = locator_->points();
        forAll(newPoints_, c)
        {
            if (oldFound_[c]) { newPoints_[c] += dt*(u[c] & n[c])*n[c]; }
        }
    }
    else if (!UoldExt_ || searched)
    {
        FatalErrorInFunction
            << "newLevelSet() was called, but this level set or mesh is not "
            << "that of the first call of the step" << exit(FatalError);
    }

    sampler_->setLevelSet(first ? nullptr : psiNew_.get());
    boolList newFound;
    tUnew = extendAt("UtraceNewExt", Unew, newPoints_, newFound);
    sampler_->setLevelSet(nullptr);
    psiNew_.reset(nullptr);

    // a cell takes both velocities from the interface, or none
    vectorField& uN = tUnew.ref().primitiveFieldRef();
    vectorField& uO = UoldExt_().primitiveFieldRef();
    label nPart = 0;
    forAll(uN, c)
    {
        if (newFound[c] != oldFound_[c])
        {
            uN[c] = Unew[c]; uO[c] = Uold[c];
            ++nPart;
        }
    }
    reduce(nPart, sumOp<label>());
    if (nPart)
    {
        tUnew.ref().correctBoundaryConditions();
        UoldExt_().correctBoundaryConditions();
    }
    tUold.cref(UoldExt_());

    Info<< "closestPointTrace: " << locator_->nBand() << " band cells, "
        << locator_->nWithoutPoint() << " without a point, "
        << (lost + sampler_->nNotFound())
        << " points not found by the sampler (" << sampler_->nRemote()
        << " on another rank), " << nPart
        << " cells with one of the two points; ";
    locator_->report(Info);
    if (!searched) { Info<< "; points of the last search reused"; }
    Info<< endl;
}

// ************************************************************************* //
