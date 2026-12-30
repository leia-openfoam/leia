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

#include "movingClosestPointTraceJumpReport.H"
#include "interfaceCellLayers.H"
#include "processorPolyPatch.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(movingClosestPointTraceJumpReport, 0);
    addToRunTimeSelectionTable
    (
        velocityExtension,
        movingClosestPointTraceJumpReport,
        Mesh
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingClosestPointTraceJumpReport::movingClosestPointTraceJumpReport
(
    const fvMesh& mesh
)
:
    movingClosestPointTrace(mesh),
    jumpLayers_(velExtDict_.getOrDefault<label>("jumpLayers", 6))
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movingClosestPointTraceJumpReport::extendTrace
(
    const volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    tmp<volVectorField>& tUnew,
    tmp<volVectorField>& tUold
)
{
    movingClosestPointTrace::extendTrace(psi, Unew, Uold, tUnew, tUold);

    const fvMesh& mesh = psi.mesh();
    const labelList layer(interfaceCellLayers(psi, jumpLayers_));
    const boolList& withPoint = locator_->inBand();
    const vectorField& ue = tUnew().primitiveField();
    const vectorField& up = Unew.primitiveField();

    const label nC = mesh.nCells();
    labelList has(nC);
    forAll(has, c) { has[c] = withPoint[c] ? 1 : 0; }

    label nCells = 0, nNoPoint = 0;
    forAll(layer, c)
    {
        if (layer[c] >= 0) { ++nCells; if (!has[c]) { ++nNoPoint; } }
    }

    label nFaces = 0, nMixed = 0;
    scalar sumE = 0, sumP = 0, maxE = 0, maxP = 0, sumEm = 0, sumPm = 0;
    auto add = [&](const scalar dE, const scalar dP, const bool mixed)
    {
        ++nFaces; sumE += dE; sumP += dP;
        maxE = max(maxE, dE); maxP = max(maxP, dP);
        if (mixed) { ++nMixed; sumEm += dE; sumPm += dP; }
    };

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, f)
    {
        const label o = own[f], n = nei[f];
        if (layer[o] < 0 || layer[n] < 0) { continue; }
        add(mag(ue[n] - ue[o]), mag(up[n] - up[o]), has[o] != has[n]);
    }

    labelList neiLayer, neiHas;
    vectorField neiE, neiP;
    syncTools::swapBoundaryCellList(mesh, layer, neiLayer);
    syncTools::swapBoundaryCellList(mesh, has, neiHas);
    syncTools::swapBoundaryCellList(mesh, ue, neiE);
    syncTools::swapBoundaryCellList(mesh, up, neiP);
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const label nI = mesh.nInternalFaces();
    forAll(pbm, pi)
    {
        const polyPatch& pp = pbm[pi];
        const auto* ppp = isA<processorPolyPatch>(pp);
        if (!ppp || !ppp->owner()) { continue; }
        const labelUList& fc = pp.faceCells();
        forAll(fc, i)
        {
            const label c = fc[i], bf = pp.start() - nI + i;
            if (layer[c] < 0 || neiLayer[bf] < 0) { continue; }
            add(mag(neiE[bf] - ue[c]), mag(neiP[bf] - up[c]), has[c] != neiHas[bf]);
        }
    }

    reduce(nCells, sumOp<label>());
    reduce(nNoPoint, sumOp<label>());
    reduce(nFaces, sumOp<label>());
    reduce(nMixed, sumOp<label>());
    reduce(sumE, sumOp<scalar>());
    reduce(sumP, sumOp<scalar>());
    reduce(sumEm, sumOp<scalar>());
    reduce(sumPm, sumOp<scalar>());
    reduce(maxE, maxOp<scalar>());
    reduce(maxP, maxOp<scalar>());

    Info<< "closestPointTrace jump: band of " << jumpLayers_ << " layers: "
        << nCells << " cells, " << nNoPoint << " without a point; "
        << nFaces << " faces, mean |du| extended "
        << sumE/max(nFaces, label(1)) << ", physical "
        << sumP/max(nFaces, label(1)) << ", largest " << maxE << ", " << maxP
        << "; " << nMixed
        << " faces between a cell with a point and a cell without, mean |du|"
        << " there extended " << sumEm/max(nMixed, label(1)) << ", physical "
        << sumPm/max(nMixed, label(1)) << endl;
}

// ************************************************************************* //
