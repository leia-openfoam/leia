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

#include "footPointNewtonCarriedLocator.H"
#include "fvMesh.H"
#include "volFields.H"
#include "syncTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(footPointNewtonCarriedLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        footPointNewtonCarriedLocator,
        dictionary
    );
    defineTypeNameAndDebug(footPointNewtonCarriedLeanLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        footPointNewtonCarriedLeanLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::footPointNewtonCarriedLocator::footPointNewtonCarriedLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    footPointNewtonLocator(mesh, dict),
    rankOf_(), cellOf_(),
    nCarried_(0), nKept_(0), nNeighbour_(0), nSweeps_(0), nNew_(0), nCold_(0),
    cold_(true)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::footPointLocator::result Foam::footPointNewtonCarriedLocator::carriedFootOf
(
    const label c,
    const point& start,
    const label rank,
    const label cell,
    point& foot,
    vector& normal,
    bool& onSurface,
    point& surf,
    vector& surfNormal,
    label& endRank,
    label& endCell,
    counts& n
) const
{
    const point& p = mesh_.cellCentres()[c];
    onSurface = false;
    place s;
    const label at = (cell >= 0 && rank >= 0) ? group_.indexOf(rank) : -1;
    if (at >= 0)
    {
        // the carried start: the point in the cell that held it
        s.at = at; s.cell = cell; s.x = start;
    }
    else
    {
        // the way of footPointLocator::footOf
        s.at = group_.me(); s.cell = c; s.x = p;
        if (!move(s, start)) { return STOPPED; }
    }
    // (SP2): onto the zero set of the present psi
    if (!surfacePoint(s, n)) { return STOPPED; }
    scalar f;
    vector grad;
    if (!value(s, f, grad)) { return STOPPED; }
    onSurface = true;
    surf = s.x;
    surfNormal = grad/mag(grad);
    endRank = group_.rankOf(s.at);
    endCell = s.cell;
    const scalar startDistance = mag(s.x - p);
    // step (2) of Section 4.5.2, the Newton iteration with the Hessian
    if (!newton(p, s, n)) { return NOT_CONVERGED; }
    // the distance guard of the base class
    if (!nearer(p, s.x, startDistance)) { return FARTHER; }
    if (!value(s, f, grad)) { return STOPPED; }
    foot = s.x;
    normal = grad/mag(grad);
    endRank = group_.rankOf(s.at);
    endCell = s.cell;
    return CONVERGED;
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::footPointNewtonCarriedLocator::reportMethod
(
    Ostream& os,
    const counts& n,
    const label nCells
) const
{
    footPointNewtonLocator::reportMethod(os, n, nCells);
    if (cold_)
    {
        os  << "; cold start of every cell";
    }
    else
    {
        os  << "; carried starts taken " << nCarried_ << ", " << nKept_
            << " cells keep the carried point, " << nNeighbour_
            << " changes by the neighbour test in " << nSweeps_ << " sweeps, "
            << nNew_ << " cells got their first point, " << nCold_
            << " cold starts with a line of grad(psi)";
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::footPointNewtonCarriedLocator::locate(const volScalarField& psi)
{
    const label nC = mesh_.nCells();
    // one decision for all ranks
    const bool first =
        (foot_.size() != nC || points_.size() != nC || inBand_.size() != nC);
    cold_ = returnReduceOr(first);
    if (cold_)
    {
        footPointNewtonLocator::locate(psi);
        rankOf_.setSize(nC);
        rankOf_ = -1;
        cellOf_.setSize(nC);
        cellOf_ = -1;
        return;
    }
    const Time& runTime = mesh_.time();
    const scalar t0 = runTime.elapsedCpuTime();
    prepare(psi);
    const vectorField& C = mesh_.cellCentres();
    counts n;
    labelList nResult(5, Zero);
    scalar sumShift = 0, maxShift = 0;

    // -- 1. the carried start of every cell with a point
    label nCarried = 0;
    boolList onSurf(nC, false);
    forAll(C, c)
    {
        if (!inBand_[c]) { foot_[c] = false; continue; }
        point foot, surf;
        vector normal, surfNormal;
        label er = -1, ec = -1;
        const result r = carriedFootOf
        (
            c, points_[c], rankOf_[c], cellOf_[c],
            foot, normal, onSurf[c], surf, surfNormal, er, ec, n
        );
        if (r == CONVERGED)
        {
            const scalar shift = mag(foot - points_[c])/h_;
            sumShift += shift;
            maxShift = max(maxShift, shift);
            points_[c] = foot;
            normals_[c] = normal;
            rankOf_[c] = er; cellOf_[c] = ec;
            foot_[c] = true;
            ++nCarried;
        }
        else
        {
            foot_[c] = false;
            if (onSurf[c])
            {
                // rule 3: the carried point on the present zero set
                points_[c] = surf;
                normals_[c] = surfNormal;
                rankOf_[c] = er; cellOf_[c] = ec;
            }
        }
    }

    // -- 2. the neighbour test, in sweeps (Newton iteration alone)
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nI = mesh_.nInternalFaces();
    label nNeighbour = 0, nSweeps = 0, nNew = 0;
    labelList has(nC), neiHas, neiRank, neiCell;
    pointField neiP;
    scalarField best(nC);
    pointField cand(nC), tried(nC, Zero);
    boolList hasTried(nC, false);
    labelList candRank(nC), candCell(nC);
    while (nSweeps < 1000)
    {
        forAll(has, c) { has[c] = foot_[c] ? 1 : 0; }
        syncTools::swapBoundaryCellList(mesh_, has, neiHas);
        syncTools::swapBoundaryCellList(mesh_, rankOf_, neiRank);
        syncTools::swapBoundaryCellList(mesh_, cellOf_, neiCell);
        syncTools::swapBoundaryCellPositions(mesh_, points_, neiP);
        // the nearest foot point of a face neighbour
        best = GREAT;
        auto offer = [&]
        (
            const label c, const point& q, const label rank, const label cell
        )
        {
            const scalar d = mag(q - C[c]);
            if (d < best[c])
            {
                best[c] = d; cand[c] = q; candRank[c] = rank; candCell[c] = cell;
            }
        };
        forAll(nei, f)
        {
            const label o = own[f], m = nei[f];
            if (foot_[m]) { offer(o, points_[m], rankOf_[m], cellOf_[m]); }
            if (foot_[o]) { offer(m, points_[o], rankOf_[o], cellOf_[o]); }
        }
        forAll(pbm, pi)
        {
            const polyPatch& pp = pbm[pi];
            if (!pp.coupled()) { continue; }
            const labelUList& fc = pp.faceCells();
            forAll(fc, i)
            {
                const label bf = pp.start() - nI + i;
                if (neiHas[bf])
                {
                    offer(fc[i], neiP[bf], neiRank[bf], neiCell[bf]);
                }
            }
        }
        // each sweep reads the state of the sweep before
        boolList newFoot(foot_);
        pointField newP(points_);
        vectorField newN(normals_);
        labelList newRank(rankOf_), newCell(cellOf_);
        label nChanged = 0;
        forAll(C, c)
        {
            if (!(best[c] < GREAT)) { continue; }
            const scalar mine = foot_[c] ? mag(points_[c] - C[c]) : GREAT;
            if (!(best[c] < mine - 1e-6*h_)) { continue; }
            // a start that failed is not tried again in this search
            if (hasTried[c] && mag(cand[c] - tried[c]) < 1e-6*h_) { continue; }
            point foot, surf;
            vector normal, surfNormal;
            bool on = false;
            label er = -1, ec = -1;
            const result r = carriedFootOf
            (
                c, cand[c], candRank[c], candCell[c],
                foot, normal, on, surf, surfNormal, er, ec, n
            );
            if (r == CONVERGED && mag(foot - C[c]) < mine - 1e-6*h_)
            {
                if (!inBand_[c]) { ++nNew; }
                newFoot[c] = true; newP[c] = foot; newN[c] = normal;
                newRank[c] = er; newCell[c] = ec;
                ++nChanged;
            }
            else
            {
                tried[c] = cand[c]; hasTried[c] = true;
            }
        }
        foot_.transfer(newFoot);
        points_.transfer(newP);
        normals_.transfer(newN);
        rankOf_.transfer(newRank);
        cellOf_.transfer(newCell);
        forAll(foot_, c) { if (foot_[c]) { inBand_[c] = true; } }
        if (!returnReduce(nChanged, sumOp<label>())) { break; }
        nNeighbour += nChanged;
        ++nSweeps;
    }

    scalar dFoot = runTime.elapsedCpuTime() - t0;

    // -- 3. the cells that are left: the cold start of footPointNewton, with
    //    the lines of grad(psi) of THESE cells only
    DynamicList<label> left;
    forAll(inBand_, c) { if (inBand_[c] && !foot_[c]) { left.append(c); } }
    scalar dStart = 0;
    label nCold = 0;
    if (returnReduce(left.size(), sumOp<label>()))
    {
        scalar t1 = runTime.elapsedCpuTime();
        inner_->locateCells(psi, left);
        dStart = runTime.elapsedCpuTime() - t1;
        t1 = runTime.elapsedCpuTime();
        for (const label c : left)
        {
            if (!inner_->inBand()[c]) { continue; }     // rule 3b: carried point
            ++nCold;
            const point start(inner_->points()[c]);
            point foot;
            vector normal;
            result r;
            if (coldFallback())
            {
                r = footOf(c, start, foot, normal, n);
            }
            else
            {
                bool on = false;
                point surf;
                vector surfNormal;
                label er = -1, ec = -1;
                r = carriedFootOf
                (
                    c, start, -1, -1,
                    foot, normal, on, surf, surfNormal, er, ec, n
                );
            }
            if (r <= STALLED)
            {
                points_[c] = foot; normals_[c] = normal;
                foot_[c] = true;
            }
            else
            {
                // as footPointNewton: the start point is kept
                points_[c] = start; normals_[c] = inner_->normals()[c];
            }
            rankOf_[c] = -1; cellOf_[c] = -1;
        }
        dFoot += runTime.elapsedCpuTime() - t1;
    }

    // -- 4. the counts
    label nStart = 0, nKept = 0;
    forAll(inBand_, c)
    {
        if (!inBand_[c]) { continue; }
        ++nStart;
        if (foot_[c]) { ++nResult[CONVERGED]; }
        else { ++nKept; ++nResult[onSurf[c] ? NOT_CONVERGED : STOPPED]; }
    }
    reduce(nCold, sumOp<label>());
    nCold_ = nCold;
    reduce(dStart, sumOp<scalar>());
    secondsStart_ += dStart;
    reduce(nCarried, sumOp<label>());
    reduce(nKept, sumOp<label>());
    reduce(nNeighbour, sumOp<label>());
    reduce(nNew, sumOp<label>());
    nCarried_ = nCarried; nKept_ = nKept; nNeighbour_ = nNeighbour;
    nSweeps_ = nSweeps; nNew_ = nNew;
    finish(n, nResult, nStart, sumShift, maxShift);
    reduce(dFoot, sumOp<scalar>());
    secondsFoot_ += dFoot;
}

// ************************************************************************* //
