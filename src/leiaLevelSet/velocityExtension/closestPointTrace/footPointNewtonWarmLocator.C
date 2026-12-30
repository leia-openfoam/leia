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

#include "footPointNewtonWarmLocator.H"
#include "syncTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(footPointNewtonWarmLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        footPointNewtonWarmLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::footPointNewtonWarmLocator::footPointNewtonWarmLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    footPointNewtonLocator(mesh, dict),
    nWarm_(0), nRefused_(0), nNeighbour_(0), nSweeps_(0), nCold_(0),
    cold_(true)
{}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::footPointNewtonWarmLocator::reportMethod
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
        os  << "; warm starts taken " << nWarm_ << ", refused " << nRefused_
            << ", " << nNeighbour_ << " changes by the neighbour test in "
            << nSweeps_ << " sweeps, " << nCold_ << " cold starts";
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::footPointNewtonWarmLocator::locate(const volScalarField& psi)
{
    const label nC = mesh_.nCells();
    // one decision for all ranks
    const bool first = (foot_.size() != nC || points_.size() != nC);
    cold_ = returnReduceOr(first);
    if (cold_)
    {
        footPointNewtonLocator::locate(psi);
        return;
    }

    const Time& runTime = mesh_.time();
    scalar t0 = runTime.elapsedCpuTime();
    prepare(psi);

    const vectorField& C = mesh_.cellCentres();
    counts n;
    labelList nResult(5, Zero);
    scalar sumShift = 0, maxShift = 0;

    // -- 1. the warm start from the foot point of the last search
    label nWarm = 0, nRefused = 0;
    forAll(C, c)
    {
        if (!foot_[c]) { continue; }
        point foot;
        vector normal;
        const result r = footOf(c, points_[c], foot, normal, n);
        if (r <= STALLED)
        {
            const scalar shift = mag(foot - points_[c])/h_;
            sumShift += shift;
            maxShift = max(maxShift, shift);
            points_[c] = foot;
            normals_[c] = normal;
            ++nWarm;
        }
        else
        {
            foot_[c] = false;
            ++nRefused;
        }
    }

    // -- 2. the neighbour test, in sweeps
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nI = mesh_.nInternalFaces();
    label nNeighbour = 0, nSweeps = 0;
    labelList has(nC), neiHas;
    pointField neiP;
    scalarField best(nC);
    pointField cand(nC);
    while (nSweeps < 1000)
    {
        forAll(has, c) { has[c] = foot_[c] ? 1 : 0; }
        syncTools::swapBoundaryCellList(mesh_, has, neiHas);
        syncTools::swapBoundaryCellPositions(mesh_, points_, neiP);

        // the nearest foot point of a face neighbour
        best = GREAT;
        auto offer = [&](const label c, const point& q)
        {
            const scalar d = mag(q - C[c]);
            if (d < best[c]) { best[c] = d; cand[c] = q; }
        };
        forAll(nei, f)
        {
            const label o = own[f], m = nei[f];
            if (foot_[m]) { offer(o, points_[m]); }
            if (foot_[o]) { offer(m, points_[o]); }
        }
        forAll(pbm, pi)
        {
            const polyPatch& pp = pbm[pi];
            if (!pp.coupled()) { continue; }
            const labelUList& fc = pp.faceCells();
            forAll(fc, i)
            {
                const label bf = pp.start() - nI + i;
                if (neiHas[bf]) { offer(fc[i], neiP[bf]); }
            }
        }

        // each sweep reads the state of the sweep before
        boolList newFoot(foot_);
        pointField newP(points_);
        vectorField newN(normals_);
        label nChanged = 0;
        forAll(C, c)
        {
            if (!(best[c] < GREAT)) { continue; }
            const scalar mine = foot_[c] ? mag(points_[c] - C[c]) : GREAT;
            if (!(best[c] < mine - 1e-6*h_)) { continue; }
            point foot;
            vector normal;
            const result r = footOf(c, cand[c], foot, normal, n);
            if (r <= STALLED && mag(foot - C[c]) < mine - 1e-6*h_)
            {
                newFoot[c] = true; newP[c] = foot; newN[c] = normal;
                ++nChanged;
            }
        }
        foot_.transfer(newFoot);
        points_.transfer(newP);
        normals_.transfer(newN);
        if (!returnReduce(nChanged, sumOp<label>())) { break; }
        nNeighbour += nChanged;
        ++nSweeps;
    }
    scalar dFoot = runTime.elapsedCpuTime() - t0;

    // -- 3. the cold start of the cells that are still without a foot point
    label nLeft = 0;
    forAll(foot_, c) { if (!foot_[c]) { ++nLeft; } }
    scalar dStart = 0;
    label nCold = 0;
    inBand_.setSize(nC);
    inBand_ = true;
    if (returnReduce(nLeft, sumOp<label>()))
    {
        t0 = runTime.elapsedCpuTime();
        inner_->locate(psi);
        dStart = runTime.elapsedCpuTime() - t0;
        t0 = runTime.elapsedCpuTime();
        forAll(C, c)
        {
            if (foot_[c]) { continue; }
            inBand_[c] = inner_->inBand()[c];
            if (!inBand_[c]) { continue; }
            ++nCold;
            points_[c] = inner_->points()[c];
            normals_[c] = inner_->normals()[c];
            point foot;
            vector normal;
            const result r = footOf(c, points_[c], foot, normal, n);
            if (r <= STALLED)
            {
                points_[c] = foot;
                normals_[c] = normal;
                foot_[c] = true;
            }
            ++nResult[r];
        }
        dFoot += runTime.elapsedCpuTime() - t0;
    }

    label nStart = 0;
    forAll(inBand_, c) { if (inBand_[c]) { ++nStart; } }
    nResult[CONVERGED] += nWarm;
    reduce(nWarm, sumOp<label>());
    reduce(nRefused, sumOp<label>());
    reduce(nNeighbour, sumOp<label>());
    reduce(nCold, sumOp<label>());
    nWarm_ = nWarm; nRefused_ = nRefused; nNeighbour_ = nNeighbour;
    nSweeps_ = nSweeps; nCold_ = nCold;
    finish(n, nResult, nStart, sumShift, maxShift);
    reduce(dStart, sumOp<scalar>());
    reduce(dFoot, sumOp<scalar>());
    secondsStart_ += dStart;
    secondsFoot_ += dFoot;
}

// ************************************************************************* //
