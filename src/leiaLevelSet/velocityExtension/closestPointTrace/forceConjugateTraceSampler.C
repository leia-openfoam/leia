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

#include "forceConjugateTraceSampler.H"
#include "fluxReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceFields.H"
#include "DynamicList.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(forceConjugateTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        forceConjugateTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::forceConjugateTraceSampler::forceConjugateTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    cellPointTraceSampler(mesh, dict),
    fluxName_(dict.getOrDefault<word>("flux", "phi")),
    fit_(mesh, dict),
    inSet_(false),
    haveSet_(false)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::forceConjugateTraceSampler::sample
(
    const volVectorField& U,
    const boolList& mask,
    const pointField& points,
    vectorField& values,
    boolList& found
)
{
    const bool first = !(inSet_ && haveSet_);
    boolList at(mesh_.nCells(), false);
    vectorField u;
    boolList have;
    label nLost = 0;

    vectorField N;
    if (first)
    {
        const auto& phi = mesh_.lookupObject<surfaceScalarField>(fluxName_);
        const wordList phases
        (
            mesh_.lookupObject<IOdictionary>("transportProperties")
           .get<wordList>("phases")
        );
        labelList cs;
        vectorField Ns;
        scalarField bs;
        tangentialInterfaceFit::support
        (
            mesh_.lookupObject<volScalarField>
            (
                IOobject::groupName("alpha", phases[0])
            ),
            &phi, cs, Ns, bs
        );
        // a support cell without an interface point has no place in the fit
        DynamicList<label> cl;
        DynamicList<vector> Nl, bl;
        forAll(cs, i)
        {
            if (!mask[cs[i]]) { ++nLost; continue; }
            cl.append(cs[i]);
            Nl.append(Ns[i]);
            bl.append((bs[i]/magSqr(Ns[i]))*Ns[i]);
        }
        cells_ = labelList(cl); N = vectorField(Nl); corr_ = vectorField(bl);
    }
    for (const label c : cells_) { at[c] = true; }

    if (first)
    {
        const auto& phi = mesh_.lookupObject<surfaceScalarField>(fluxName_);
        const volVectorField Uphi(leiaReconstruct(phi));
        cellPointTraceSampler::sample(Uphi, at, points, u, have);

        // a point behind a wall (locator ...BeyondPatch) lies in no cell: no
        // velocity there, and no data point of the fit
        label n0 = 0;
        forAll(cells_, i)
        {
            const label c = cells_[i];
            if (!have[c]) { at[c] = false; ++nLost; continue; }
            cells_[n0] = c; N[n0] = N[i]; corr_[n0] = corr_[i];
            ++n0;
        }
        cells_.setSize(n0); N.setSize(n0); corr_.setSize(n0);
        forAll(cells_, i)
        {
            corr_[i] -= ((N[i] & u[cells_[i]])/magSqr(N[i]))*N[i];
        }
        DynamicList<label> mc;
        forAll(mask, c) { if (mask[c]) { mc.append(c); } }
        maskCells_ = labelList(mc);
        fit_.build
        (
            pointField(points, maskCells_),
            tangentialInterfaceFit::gathered(pointField(points, cells_)),
            tangentialInterfaceFit::gathered(N)
        );
        haveSet_ = true;

        scalar s2 = sum(magSqr(corr_)), n = cells_.size();
        reduce(s2, sumOp<scalar>());
        reduce(n, sumOp<scalar>());
        reduce(nLost, sumOp<label>());
        Info<< "forceConjugate: " << label(n) << " support cells, " << nLost
            << " without a point; ";
        fit_.report(Info);
        Info<< "; rms correction " << Foam::sqrt(s2/max(n, scalar(1)))
            << " m/s" << endl;
    }

    cellPointTraceSampler::sample(U, at, points, u, have);
    vectorField mine(cells_.size());
    forAll(cells_, i) { mine[i] = u[cells_[i]] + corr_[i]; }
    const vectorField v(tangentialInterfaceFit::gathered(mine));

    values.setSize(mesh_.nCells());
    found.setSize(mesh_.nCells());
    found = false;
    for (label r = 0; r < fit_.nRows(); ++r)
    {
        const label c = maskCells_[fit_.target(r)];
        values[c] = fit_.value(r, v);
        found[c] = true;
    }
}

// ************************************************************************* //
