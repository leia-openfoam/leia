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

#include "cellPointHintedTraceSampler.H"
#include "globalIndex.H"
#include "indexedOctree.H"
#include "treeDataCell.H"
#include "addToRunTimeSelectionTable.H"
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cellPointHintedTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        cellPointHintedTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cellPointHintedTraceSampler::cellPointHintedTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    cellPointTraceSampler(mesh, dict),
    hintRank_(), hintCell_(),
    nHintOwn_(0), nHintRemote_(0), nHintFailed_(0)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cellPointHintedTraceSampler::setHints
(
    const labelUList& rank,
    const labelUList& cell
)
{
    hintRank_ = rank;
    hintCell_ = cell;
}


void Foam::cellPointHintedTraceSampler::place
(
    const boolList& mask,
    const pointField& points
)
{
    const fvMesh& mesh = mesh_;
    const label nC = mesh.nCells();
    // one decision for all ranks: without hints this is cellPoint
    if
    (
        !returnReduceAnd(hintRank_.size() == nC && hintCell_.size() == nC)
    )
    {
        cellPointTraceSampler::place(mask, points);
        return;
    }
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

    // as cellPoint: the base points of the tetrahedra on every rank
    (void)mesh.tetBasePtIs();
    const List<treeBoundBox>& box = boxes();
    auto holds = [&](const point& x, const label c)
    {
        return box[c].contains(x) && mesh.pointInCell(x, c, polyMesh::CELL_TETS);
    };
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
    // the walk of cellPoint from the cell `cur`, then its tree search
    const labelListList& cc = mesh.cellCells();
    auto walk = [&](const point& x, label cur) -> label
    {
        for (label it = 0; it < 64; ++it)
        {
            if (holds(x, cur)) { return cur; }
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
        return find(x);
    };

    const label nProcs = UPstream::nProcs();
    const label me = UPstream::myProcNo();
    DynamicList<label> ownCell, missCell;
    DynamicList<point> missPt;
    List<DynamicList<label>> askC(nProcs), askH(nProcs);
    List<DynamicList<point>> askP(nProcs);
    label nHintOwn = 0, nHintRemote = 0, nHintFailed = 0;
    ownPlace_.clear();
    // 1. the points with a hint on this rank, and those without a hint
    forAll(C, c)
    {
        if (!mask[c]) { continue; }
        const point& x = points[c];
        const label hr = hintRank_[c], hc = hintCell_[c];
        if (hr >= 0 && hr < nProcs && hr != me && hc >= 0)
        {
            askC[hr].append(c); askP[hr].append(x); askH[hr].append(hc);
            ++nHintRemote;
            continue;
        }
        const bool hinted = (hr == me && hc >= 0 && hc < nC);
        if (hinted) { ++nHintOwn; }
        const label cur = walk(x, hinted ? hc : c);
        if (cur >= 0) { ownCell.append(c); ownPlace_.emplace_back(mesh, x, cur); }
        else
        {
            if (hinted) { ++nHintFailed; }
            missCell.append(c); missPt.append(x);
        }
    }
    ownCell_.transfer(ownCell);

    // 2. the points with a hint on another rank: to that rank only
    servePlace_.clear();
    servePlace_.setSize(nProcs);
    labelListList targeted(nProcs);
    {
        List<List<point>> sendP(nProcs), recvP;
        labelListList sendH(nProcs), recvH;
        forAll(sendP, r) { sendP[r].transfer(askP[r]); sendH[r].transfer(askH[r]); }
        Pstream::exchange<List<point>, point>(sendP, recvP);
        Pstream::exchange<labelList, label>(sendH, recvH);
        labelListList sendFound(nProcs), recvFound;
        forAll(recvP, r)
        {
            sendFound[r].setSize(recvP[r].size());
            forAll(recvP[r], i)
            {
                const label hc = recvH[r][i];
                const label cur =
                    (hc >= 0 && hc < nC) ? walk(recvP[r][i], hc) : find(recvP[r][i]);
                sendFound[r][i] = (cur >= 0 ? 1 : 0);
                if (cur >= 0) { servePlace_[r].emplace_back(mesh, recvP[r][i], cur); }
            }
        }
        Pstream::exchange<labelList, label>(sendFound, recvFound);
        forAll(askC, r)
        {
            DynamicList<label> t;
            forAll(askC[r], i)
            {
                if (recvFound[r][i]) { t.append(askC[r][i]); }
                else
                {
                    // the point left the rank of the hint: the search of all ranks
                    ++nHintFailed;
                    missCell.append(askC[r][i]); missPt.append(sendP[r][i]);
                }
            }
            targeted[r].transfer(t);
        }
    }

    // 3. the points that are left: every rank looks them up (as cellPoint)
    const globalIndex gi(missPt.size());
    List<point> allP;
    gi.gather(missPt, allP);
    Pstream::broadcast(allP);
    List<DynamicList<label>> held(nProcs);
    forAll(allP, i)
    {
        const label hc = find(allP[i]);
        if (hc < 0) { continue; }
        const label asks = gi.whichProcID(i);
        servePlace_[asks].emplace_back(mesh, allP[i], hc);
        held[asks].append(gi.toLocal(asks, i));
    }
    labelListList send(nProcs), recvHeld;
    forAll(send, r) { send[r].transfer(held[r]); }
    Pstream::exchange<labelList, label>(send, recvHeld);

    // the order of the values that arrive from the rank r: the targeted
    // points first, then those of the search of all ranks
    nHolders_.setSize(C.size());
    nHolders_ = 0;
    askCell_.clear();
    askCell_.setSize(nProcs);
    askSize_.setSize(nProcs);
    forAll(askCell_, r)
    {
        labelList& a = askCell_[r];
        a.setSize(targeted[r].size() + recvHeld[r].size());
        label k = 0;
        for (const label c : targeted[r]) { a[k++] = c; ++nHolders_[c]; }
        for (const label j : recvHeld[r])
        {
            const label c = missCell[j];
            a[k++] = c; ++nHolders_[c];
        }
        askSize_[r] = a.size();
    }
    nRemote_ = 0; nNotFound_ = 0;
    forAll(targeted, r) { nRemote_ += targeted[r].size(); }
    for (const label c : missCell)
    {
        if (nHolders_[c] > 0) { ++nRemote_; } else { ++nNotFound_; }
    }
    reduce(nRemote_, sumOp<label>());
    reduce(nNotFound_, sumOp<label>());
    reduce(nHintOwn, sumOp<label>());
    reduce(nHintRemote, sumOp<label>());
    reduce(nHintFailed, sumOp<label>());
    nHintOwn_ = nHintOwn; nHintRemote_ = nHintRemote; nHintFailed_ = nHintFailed;
    lastMask_ = mask;
    lastPoints_ = points;
    lastCentres_ = C;
    placed_ = true;
}

// ************************************************************************* //
