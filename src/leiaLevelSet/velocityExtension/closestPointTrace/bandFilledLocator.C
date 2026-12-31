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

#include "bandFilledLocator.H"
#include "nestedTraceLocator.H"
#include "Enum.H"
#include "interfaceCellLayers.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(bandFilledLocator, 0);
    addToRunTimeSelectionTable(tracePointLocator, bandFilledLocator, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bandFilledLocator::bandFilledLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointLocator(mesh, dict),
    inner_(tracePointLocator::New(mesh, nestedTraceLocatorDict(dict))),
    bandLayers_(dict.getOrDefault<label>("bandLayers", 6)),
    outsidePhysical_
    (
        Enum<bool>({{false, "inner"}, {true, "physical"}})
            .getOrDefault("outside", dict, false)
    ),
    nBand_(0), nWithout_(0), nGeom_(0), nMissing_(0), nFilled_(0), nLeft_(0),
    nSweeps_(0), nRemoved_(0)
{
    Info<< "interfaceBandFilled: locator " << inner_->type() << ", band of "
        << bandLayers_ << " layers of point neighbours, outside "
        << (outsidePhysical_ ? "physical" : "inner") << endl;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::bandFilledLocator::locateCells
(
    const volScalarField& psi,
    const labelUList& cells
)
{
    inner_->locateCells(psi, cells);
    inBand_ = inner_->inBand();
    points_ = inner_->points();
    normals_ = inner_->normals();
}


void Foam::bandFilledLocator::locate(const volScalarField& psi)
{
    inner_->locate(psi);
    inBand_ = inner_->inBand();
    points_ = inner_->points();
    normals_ = inner_->normals();

    const labelList layer(interfaceCellLayers(psi, bandLayers_));

    const label nC = mesh_.nCells();
    const vectorField& C = mesh_.cellCentres();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nI = mesh_.nInternalFaces();

    nGeom_ = 0; nMissing_ = 0;
    forAll(layer, c)
    {
        if (layer[c] >= 0)
        {
            ++nGeom_;
            if (!inBand_[c]) { ++nMissing_; }
        }
    }

    // of two points at one distance: the first in the order of x, y, z
    auto before = [](const point& a, const point& b)
    {
        for (direction d = 0; d < 3; ++d)
        {
            if (a[d] != b[d]) { return a[d] < b[d]; }
        }
        return false;
    };

    nFilled_ = 0; nSweeps_ = 0;
    labelList has(nC), neiHas;
    pointField neiP;
    vectorField neiN;
    boolList newHas;
    pointField newP;
    vectorField newN;
    scalarField best(nC);
    while (true)
    {
        forAll(has, c) { has[c] = inBand_[c] ? 1 : 0; }
        syncTools::swapBoundaryCellList(mesh_, has, neiHas);
        syncTools::swapBoundaryCellPositions(mesh_, points_, neiP);
        syncTools::swapBoundaryCellList(mesh_, normals_, neiN);

        newHas = inBand_; newP = points_; newN = normals_;
        best = GREAT;
        auto offer = [&](const label c, const point& p, const vector& n)
        {
            if (layer[c] < 0 || inBand_[c]) { return; }
            const scalar d = magSqr(C[c] - p);
            if (d < best[c] || (d == best[c] && before(p, newP[c])))
            {
                best[c] = d; newP[c] = p; newN[c] = n; newHas[c] = true;
            }
        };
        forAll(nei, f)
        {
            const label o = own[f], n = nei[f];
            if (inBand_[n]) { offer(o, points_[n], normals_[n]); }
            if (inBand_[o]) { offer(n, points_[o], normals_[o]); }
        }
        forAll(pbm, pi)
        {
            const polyPatch& pp = pbm[pi];
            if (!pp.coupled()) { continue; }
            const labelUList& fc = pp.faceCells();
            forAll(fc, i)
            {
                const label bf = pp.start() - nI + i;
                if (neiHas[bf]) { offer(fc[i], neiP[bf], neiN[bf]); }
            }
        }

        label n = 0;
        forAll(newHas, c) { if (newHas[c] && !inBand_[c]) { ++n; } }
        inBand_.transfer(newHas);
        points_.transfer(newP);
        normals_.transfer(newN);
        if (!returnReduce(n, sumOp<label>())) { break; }
        nFilled_ += n;
        ++nSweeps_;
    }

    nLeft_ = 0; nRemoved_ = 0; nBand_ = 0;
    forAll(layer, c)
    {
        if (layer[c] >= 0 && !inBand_[c]) { ++nLeft_; }
        if (outsidePhysical_ && layer[c] < 0 && inBand_[c])
        {
            inBand_[c] = false;
            ++nRemoved_;
        }
        if (inBand_[c]) { ++nBand_; }
    }
    nWithout_ = nC - nBand_;

    reduce(nGeom_, sumOp<label>());
    reduce(nMissing_, sumOp<label>());
    reduce(nFilled_, sumOp<label>());
    reduce(nLeft_, sumOp<label>());
    reduce(nRemoved_, sumOp<label>());
    reduce(nBand_, sumOp<label>());
    reduce(nWithout_, sumOp<label>());
}


void Foam::bandFilledLocator::report(Ostream& os) const
{
    inner_->report(os);
    os  << "; interfaceBandFilled: the band of " << bandLayers_
        << " layers has " << nGeom_ << " cells, " << nMissing_
        << " without a point of the inner locator, " << nFilled_
        << " filled in " << nSweeps_ << " sweeps, " << nLeft_ << " left";
    if (outsidePhysical_)
    {
        os  << "; " << nRemoved_ << " points outside the band removed";
    }
}

// ************************************************************************* //
