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

#include "closestPointTrace.H"
#include "addToRunTimeSelectionTable.H"
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(closestPointTrace, 0);
    addToRunTimeSelectionTable(velocityExtension, closestPointTrace, Mesh);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::dictionary Foam::closestPointTrace::strategyDict
(
    const dictionary& parent,
    const word& key,
    const word& defaultType
)
{
    dictionary d(parent.subOrEmptyDict(key));
    if (!d.found("type")) { d.add("type", defaultType); }
    return d;
}


Foam::tmp<Foam::volVectorField> Foam::closestPointTrace::extend
(
    const word& name,
    const volVectorField& U,
    const tracePointLocator& locator,
    tracePointSampler& sampler,
    const traceProjection& projection,
    boolList& extended
)
{
    const fvMesh& mesh = U.mesh();
    tmp<volVectorField> tUe
    (
        new volVectorField
        (
            IOobject(name, mesh.time().timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE,
                     IOobject::NO_REGISTER),
            U
        )
    );
    volVectorField& Ue = tUe.ref();

    vectorField values;
    sampler.setHints(locator.pointRank(), locator.pointCell());
    sampler.sample(U, locator.inBand(), locator.points(), values, extended);

    const vectorField& n = locator.normals();
    vectorField& ue = Ue.primitiveFieldRef();
    forAll(ue, c)
    {
        if (extended[c]) { ue[c] = projection.project(values[c], n[c]); }
    }
    Ue.correctBoundaryConditions();
    return tUe;
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::closestPointTrace::closestPointTrace(const fvMesh& mesh)
:
    velocityExtension(mesh),
    locator_
    (
        tracePointLocator::New
        (
            mesh,
            strategyDict(velExtDict_, "traceLocator", "interfaceCellQuadric")
        )
    ),
    sampler_
    (
        tracePointSampler::New
        (
            mesh,
            strategyDict(velExtDict_, "traceSampler", "cellPoint")
        )
    ),
    projection_
    (
        traceProjection::New
        (
            strategyDict(velExtDict_, "traceProjection", "normalSpeed")
        )
    ),
    lastCentres_(),
    lastPsi_(),
    located_(false)
{
    Info<< "closestPointTrace: locator " << locator_->type()
        << ", sampler " << sampler_->type()
        << ", projection " << projection_->type() << endl;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::closestPointTrace::locate(const volScalarField& psi)
{
    const vectorField& C = psi.mesh().C().primitiveField();

    label n = psi.primitiveField().size();
    forAll(psi.boundaryField(), p) { n += psi.boundaryField()[p].size(); }
    scalarField now(n);
    n = 0;
    for (const scalar v : psi.primitiveField()) { now[n++] = v; }
    forAll(psi.boundaryField(), p)
    {
        for (const scalar v : psi.boundaryField()[p]) { now[n++] = v; }
    }

    // bits, not values: 0 and -0 are different inputs, a NaN is not
    auto sameBits = [](const auto& a, const auto& b)
    {
        return
            a.size() == b.size()
         && (
                a.empty()
             || !std::memcmp(a.cdata_bytes(), b.cdata_bytes(), a.size_bytes())
            );
    };
    const bool same =
        located_ && sameBits(now, lastPsi_) && sameBits(C, lastCentres_);

    // one decision for all ranks: the search communicates
    if (returnReduceAnd(same)) { return false; }

    locator_->locate(psi);
    lastPsi_.transfer(now);
    lastCentres_ = C;
    located_ = true;
    return true;
}


void Foam::closestPointTrace::extendTrace
(
    const volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    tmp<volVectorField>& tUnew,
    tmp<volVectorField>& tUold
)
{
    // one search for the two slots: both belong to the same level set
    const bool searched = locate(psi);

    boolList extN, extO;
    sampler_->beginSet();
    tUnew = extend("UtraceNewExt", Unew, locator_(), sampler_(), projection_(), extN);
    const label lostN = sampler_->nNotFound();
    tUold = extend("UtraceOldExt", Uold, locator_(), sampler_(), projection_(), extO);
    sampler_->endSet();

    Info<< "closestPointTrace: " << locator_->nBand() << " band cells, "
        << locator_->nWithoutPoint() << " without a point, "
        << (lostN + sampler_->nNotFound()) << " points not found by the sampler ("
        << sampler_->nRemote() << " on another rank); ";
    locator_->report(Info);
    if (!searched) { Info<< "; points of the last search reused"; }
    Info<< endl;
}

// ************************************************************************* //
