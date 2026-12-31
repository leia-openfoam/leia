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

#include "cellPointTraceSampler.H"
#include "addToRunTimeSelectionTable.H"
#include "interpolationCellPoint.H"
#include "globalIndex.H"
#include "DynamicList.H"
#include "indexedOctree.H"
#include "treeDataCell.H"
#include "treeBoundBox.H"
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cellPointTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        cellPointTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cellPointTraceSampler::cellPointTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointSampler(mesh, dict),
    nRemote_(0),
    nNotFound_(0),
    placed_(false)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

const Foam::List<Foam::treeBoundBox>& Foam::cellPointTraceSampler::boxes()
{
    // kept while the cell centres are the same bits (a rank decides for
    // itself: the boxes are local data)
    const fvMesh& mesh = mesh_;
    const vectorField& C = mesh.C().primitiveField();
    const bool same =
        box_.size() == C.size() && boxCentres_.size() == C.size()
     && (
            C.empty()
         || !std::memcmp(C.cdata_bytes(), boxCentres_.cdata_bytes(), C.size_bytes())
        );
    if (!same)
    {
        box_.setSize(C.size());
        const labelListList& cp = mesh.cellPoints();
        forAll(box_, c)
        {
            treeBoundBox& b = box_[c];
            b = treeBoundBox();
            for (const label p : cp[c]) { b.add(mesh.points()[p]); }
            b.grow(1e-6*b.mag());
        }
        boxCentres_ = C;
    }
    return box_;
}


void Foam::cellPointTraceSampler::place
(
    const boolList& mask,
    const pointField& points
)
{
    const fvMesh& mesh = mesh_;
    const vectorField& C = mesh.C().primitiveField();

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
        placed_ && sameBits(mask, lastMask_) && sameBits(points, lastPoints_)
     && sameBits(C, lastCentres_);
    if (returnReduceAnd(same)) { return; }

    // Every rank builds the base points of the cell tetrahedra here. The first
    // call after a change of the mesh communicates, and pointInCell makes that
    // call only on a rank that has a point: without this line a rank without
    // points hangs the run (STATUS 11.49 item 94, the deadlock of 2026-12-27).
    (void)mesh.tetBasePtIs();

    // The test of polyMesh::pointInCell builds the tetrahedra of the cell. The
    // box of the cell (with a margin for round-off) comes first: it rejects
    // almost all cells that do not hold the point.
    const List<treeBoundBox>& box = boxes();
    auto holds = [&](const point& x, const label c)
    {
        return box[c].contains(x) && mesh.pointInCell(x, c, polyMesh::CELL_TETS);
    };
    // polyMesh::findCell(x, CELL_TETS): the same leaf of the same tree in the
    // same order, with the test above
    auto find = [&](const point& x) -> label
    {
        if (!mesh.nCells()) { return -1; }
        for (const label i : mesh.cellTree().findIndices(x))
        {
            const label c = mesh.cellTree().shapes().objectIndex(i);
            if (holds(x, c)) { return c; }
        }
        return -1;
    };

    // 1. the points in the cells of this rank
    const labelListList& cc = mesh.cellCells();
    DynamicList<label> ownCell, missCell;
    DynamicList<point> missPt;
    ownPlace_.clear();
    forAll(C, c)
    {
        if (!mask[c]) { continue; }
        const point& x = points[c];
        label cur = c;
        bool here = false;
        for (label it = 0; it < 64; ++it)
        {
            if (holds(x, cur)) { here = true; break; }
            // step to the cell-cell neighbour whose centre is closest
            label best = -1;
            scalar dBest = magSqr(x - C[cur]);
            for (const label nb : cc[cur])
            {
                const scalar dn = magSqr(x - C[nb]);
                if (dn < dBest) { dBest = dn; best = nb; }
            }
            if (best < 0) { break; }
            cur = best;
        }
        if (!here)
        {
            cur = find(x);
            here = (cur >= 0);
        }
        if (here) { ownCell.append(c); ownPlace_.emplace_back(mesh, x, cur); }
        else { missCell.append(c); missPt.append(x); }
    }
    ownCell_.transfer(ownCell);

    // 2. the points that this rank does not hold: every rank looks them up,
    //    and a rank that holds one tells the rank that asks
    const label nProcs = UPstream::nProcs();
    const globalIndex gi(missPt.size());
    List<point> allP;
    gi.gather(missPt, allP);
    Pstream::broadcast(allP);
    servePlace_.clear();
    servePlace_.setSize(nProcs);
    List<DynamicList<label>> held(nProcs);
    forAll(allP, i)
    {
        const label hc = find(allP[i]);
        if (hc < 0) { continue; }
        const label asks = gi.whichProcID(i);
        servePlace_[asks].emplace_back(mesh, allP[i], hc);
        held[asks].append(gi.toLocal(asks, i));
    }
    labelListList send(nProcs);
    forAll(send, r) { send[r].transfer(held[r]); }
    askCell_.clear();
    Pstream::exchange<labelList, label>(send, askCell_);

    nHolders_.setSize(C.size());
    nHolders_ = 0;
    askSize_.setSize(nProcs);
    forAll(askCell_, r)
    {
        askSize_[r] = askCell_[r].size();
        for (label& k : askCell_[r]) { k = missCell[k]; ++nHolders_[k]; }
    }
    nRemote_ = 0; nNotFound_ = 0;
    for (const label c : missCell)
    {
        if (nHolders_[c] > 0) { ++nRemote_; } else { ++nNotFound_; }
    }
    reduce(nRemote_, sumOp<label>());
    reduce(nNotFound_, sumOp<label>());

    lastMask_ = mask;
    lastPoints_ = points;
    lastCentres_ = C;
    placed_ = true;
}


void Foam::cellPointTraceSampler::sample
(
    const volVectorField& U,
    const boolList& mask,
    const pointField& points,
    vectorField& values,
    boolList& found
)
{
    values.setSize(mesh_.nCells());
    found.setSize(mesh_.nCells());
    found = false;

    place(mask, points);

    const interpolationCellPoint<vector> Uint(U);
    forAll(ownCell_, i)
    {
        values[ownCell_[i]] = Uint.interpolate(ownPlace_[i]);
        found[ownCell_[i]] = true;
    }

    // the values for the other ranks, and those from the other ranks
    const label nProcs = UPstream::nProcs();
    List<vectorField> send(nProcs), recv(nProcs);
    forAll(send, r)
    {
        const std::vector<cellPointWeight>& places = servePlace_[r];
        send[r].setSize(label(places.size()));
        forAll(send[r], i) { send[r][i] = Uint.interpolate(places[i]); }
    }
    Pstream::exchange<vectorField, vector>(send, askSize_, recv);

    forAll(askCell_, r)
    {
        for (const label c : askCell_[r]) { values[c] = Zero; found[c] = true; }
    }
    forAll(askCell_, r)
    {
        forAll(askCell_[r], i) { values[askCell_[r][i]] += recv[r][i]; }
    }
    forAll(nHolders_, c)
    {
        if (nHolders_[c] > 0) { values[c] /= scalar(nHolders_[c]); }
    }
}

// ************************************************************************* //
