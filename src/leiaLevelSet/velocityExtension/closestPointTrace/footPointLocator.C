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

#include "footPointLocator.H"
#include "nestedTraceLocator.H"
#include "emptyPolyPatch.H"
#include "Enum.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(footPointLocator, 0);
    addToRunTimeSelectionTable(tracePointLocator, footPointLocator, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::footPointLocator::footPointLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointLocator(mesh, dict),
    eps_(1e-6),
    alphaMax_(20),
    trust_(2),
    stalled_(1e-2),
    maxSurface_(20),
    maxFoot_(50),
    h_(0),
    group_
    (
        mesh,
        Enum<bool>({{false, "rank"}, {true, "machine"}})
            .getOrDefault("group", dict, false)
    ),
    inner_(tracePointLocator::New(mesh, nestedTraceLocatorDict(dict))),
    foot_(),
    secondsStart_(0), secondsFoot_(0),
    fit_
    (
        slReconstruction::New
        (
            mesh,
            dict.getOrDefault<word>
            (
                "fit",
                "cubicLatticeQuadraticWeightedLeastSquares"
            )
        )
    ),
    nBand_(0), nWithout_(0),
    nResult_(5, Zero),
    meanShift_(0), maxShift_(0)
{}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::footPointLocator::move(place& s, const point& to) const
{
    // from face to face along the straight way, as the lines of grad(psi)
    // do (gradientLineLocator::walk); the cap ends a loop at warped faces
    for (label it = 0; it < 100000; ++it)
    {
        const lineCells& v = group_[s.at];
        const vector d(to - s.x);
        scalar best = 1;
        const lineCellGroup::face* found = nullptr;
        scalar bestDist = GREAT;
        for (label i = v.first[s.cell]; i < v.first[s.cell + 1]; ++i)
        {
            const lineCellGroup::face& f = v.faces[i];
            const scalar out = d & f.S;
            if (!(out > 1e-14*mag(d)*mag(f.S))) { continue; }
            const scalar lambda = max(scalar(0), ((f.c - s.x) & f.S)/out);
            if (lambda >= 1) { continue; }
            const scalar dist = magSqr(s.x + lambda*d - f.c);
            if (lambda < best - 1e-9 || (lambda < best + 1e-9 && dist < bestDist))
            {
                best = min(best, lambda); found = &f; bestDist = dist;
            }
        }
        if (!found) { break; }
        s.x += best*d;
        if (found->rank < 0) { return false; }
        const label at = group_.indexOf(found->rank);
        if (at < 0) { return false; }
        s.at = at;
        s.cell = found->cell;
    }
    s.x = to;
    return true;
}


bool Foam::footPointLocator::value
(
    const place& s,
    scalar& f,
    vector& grad
) const
{
    const lineCells& v = group_[s.at];
    const label k = s.cell;
    if (v.order[k] < 2) { return false; }
    const vector d(s.x - v.C[k]);
    const vector Hd(v.H[k] & d);
    f = v.psi[k] + (v.g[k] & d) + 0.5*(d & Hd);
    grad = v.g[k] + Hd;
    // the size that the gradient has in this cell (gradientLineLocator::slope)
    const scalar ref = mag(v.g[k]) + mag(v.H[k])*v.size[k];
    const scalar g2 = magSqr(grad);
    return (g2 > 1e-20*sqr(ref)) && (g2 > VSMALL);
}


bool Foam::footPointLocator::surfacePoint(place& s, counts& n) const
{
    label beforeAt = -1, beforeCell = -1;
    bool pinned = false;
    for (label it = 0; it < maxSurface_; ++it)
    {
        scalar f;
        vector grad;
        if (!value(s, f, grad)) { return false; }
        // (SP2) q_{i+1} = q_i - f(q_i)/(grad f(q_i))^2 grad f(q_i)
        vector step(-(f/magSqr(grad))*grad);
        const scalar len = mag(step);
        if (len > trust_*h_) { step *= trust_*h_/len; }
        ++n.surface;
        if (pinned)
        {
            s.x += step;
        }
        else
        {
            const label at0 = s.at, cell0 = s.cell;
            if (!move(s, s.x + step)) { return false; }
            if (s.at != at0 || s.cell != cell0)
            {
                // back to the cell before: keep its quadratic
                pinned = (s.at == beforeAt && s.cell == beforeCell);
                beforeAt = at0; beforeCell = cell0;
            }
        }
        if (len < eps_*h_) { return true; }
    }
    return false;
}


Foam::footPointLocator::result Foam::footPointLocator::firstOrder
(
    const point& p,
    place& s,
    const label maxIter,
    scalar& change,
    counts& n
) const
{
    change = GREAT;
    for (label it = 0; it < maxIter; ++it)
    {
        scalar f;
        vector grad;
        if (!value(s, f, grad)) { return STOPPED; }
        const point pi(s.x);
        const vector pp(p - pi);
        // (FP1) q_i = p - ((p - p_i).grad f)/(grad f)^2 grad f, the foot
        // point on the tangent plane; f1 = q_i - p_i
        vector f1(pp - ((pp & grad)/magSqr(grad))*grad);
        const scalar l1 = mag(f1);
        const bool limited = (l1 > trust_*h_);
        if (limited) { f1 *= trust_*h_/l1; }
        // (FP1) p_{i+1} = surfacepoint(q_i)
        place t(s);
        if (!move(t, pi + f1) || !surfacePoint(t, n)) { return STOPPED; }
        ++n.foot;
        if (!limited && l1 > eps_*h_)
        {
            // (FP1) one Newton step for the foot point on the tangent
            // parabola x = p_i + alpha f1 + alpha^2 f2, f2 = p_{i+1} - q_i
            const vector f2(t.x - (pi + f1));
            const scalar a0 = pp & f1;
            const scalar a1 = 2*(f2 & pp) - (f1 & f1);
            const scalar a2 = -3*(f1 & f2);
            const scalar a3 = -2*(f2 & f2);
            const scalar den = a1 + 2*a2 + 3*a3;
            bool taken = false;
            if (mag(den) > VSMALL)
            {
                const scalar alpha = 1 - (a0 + a1 + a2 + a3)/den;
                const vector way(alpha*f1 + sqr(alpha)*f2);
                // 0 < alpha < alpha_max (prevent extreme cases)
                if (alpha > 0 && alpha < alphaMax_ && mag(way) <= trust_*h_)
                {
                    place u(s);
                    if (move(u, pi + way) && surfacePoint(u, n))
                    {
                        t = u;
                        taken = true;
                    }
                }
            }
            ++(taken ? n.parabola : n.refused);
        }
        // until |p_i - p_{i+1}| < eps
        change = mag(t.x - pi);
        s = t;
        if (change < eps_*h_) { return CONVERGED; }
    }
    return (change < stalled_*h_) ? STALLED : NOT_CONVERGED;
}


Foam::footPointLocator::result Foam::footPointLocator::footPoint
(
    const point& p,
    place& s,
    counts& n
) const
{
    scalar change;
    return firstOrder(p, s, maxFoot_, change, n);
}


void Foam::footPointLocator::reportMethod
(
    Ostream& os,
    const counts& n,
    const label nCells
) const
{}

void Foam::footPointLocator::prepare(const volScalarField& psi)
{
    // the quadratics and the cell sizes, as gradientLineLocator::prepare
    const label nC = mesh_.nCells();
    fit_->update(psi);
    g_.setSize(nC); H_.setSize(nC); order_.setSize(nC);
    forAll(order_, c) { order_[c] = fit_->fitDerivatives(c, g_[c], H_[c]); }
    size_.setSize(nC);
    size_ = GREAT;
    {
        const vectorField& C = mesh_.cellCentres();
        const vectorField& Cf = mesh_.faceCentres();
        const vectorField& Sf = mesh_.faceAreas();
        const labelList& own = mesh_.faceOwner();
        const labelList& nei = mesh_.faceNeighbour();
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
        forAll(own, f)
        {
            if (f >= nei.size() && isA<emptyPolyPatch>(pbm[pbm.whichPatch(f)]))
            {
                continue;
            }
            const vector n(Sf[f]/max(mag(Sf[f]), VSMALL));
            size_[own[f]] = min(size_[own[f]], 2*mag((Cf[f] - C[own[f]]) & n));
            if (f < nei.size())
            {
                size_[nei[f]] = min(size_[nei[f]], 2*mag((Cf[f] - C[nei[f]]) & n));
            }
        }
    }
    h_ = gMin(size_);
    group_.setMesh();
    group_.publish(psi.primitiveField(), g_, H_, order_, size_);
    group_.publishSinks(labelList(nC, label(-1)), List<lineCellGroup::sink>());
    group_.start(labelList());
}


Foam::footPointLocator::result Foam::footPointLocator::footOf
(
    const label c,
    const point& start,
    point& foot,
    vector& normal,
    counts& n
) const
{
    const point& p = mesh_.cellCentres()[c];
    place s;
    s.at = group_.me(); s.cell = c; s.x = p;
    result r = STOPPED;
    scalar startDistance = GREAT;
    if (move(s, start) && surfacePoint(s, n))
    {
        startDistance = mag(s.x - p);
        r = footPoint(p, s, n);
    }
    // difference 8a: the distance guard
    if (r <= STALLED && !nearer(p, s.x, startDistance)) { r = FARTHER; }
    scalar f;
    vector grad;
    if (r <= STALLED)
    {
        if (value(s, f, grad)) { foot = s.x; normal = grad/mag(grad); }
        else { r = STOPPED; }
    }
    return r;
}


void Foam::footPointLocator::finish
(
    counts n,
    labelList nResult,
    label nStart,
    scalar sumShift,
    scalar maxShift
)
{
    reduce(nStart, sumOp<label>());
    forAll(nResult, i) { reduce(nResult[i], sumOp<label>()); }
    reduce(n.foot, sumOp<label>());
    reduce(n.parabola, sumOp<label>());
    reduce(n.refused, sumOp<label>());
    reduce(n.surface, sumOp<label>());
    reduce(n.newton, sumOp<label>());
    reduce(n.fallback, sumOp<label>());
    reduce(sumShift, sumOp<scalar>());
    reduce(maxShift, maxOp<scalar>());
    n_ = n;
    nResult_ = nResult;
    nBand_ = nStart;
    nWithout_ = returnReduce(mesh_.nCells(), sumOp<label>()) - nStart;
    const label nFoot = nResult[CONVERGED] + nResult[STALLED];
    meanShift_ = sumShift/max(nFoot, label(1));
    maxShift_ = maxShift;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::footPointLocator::locate(const volScalarField& psi)
{
    const Time& runTime = mesh_.time();
    scalar t0 = runTime.elapsedCpuTime();

    // (FP0), difference 2: the start is the point of the locator inside
    inner_->locate(psi);
    inBand_ = inner_->inBand();
    points_ = inner_->points();
    normals_ = inner_->normals();
    scalar dStart = runTime.elapsedCpuTime() - t0;

    t0 = runTime.elapsedCpuTime();
    prepare(psi);

    // the foot point of every cell with a start
    counts n;
    labelList nResult(5, Zero);
    scalar sumShift = 0, maxShift = 0;
    label nStart = 0;
    foot_.setSize(mesh_.nCells());
    foot_ = false;
    forAll(inBand_, c)
    {
        if (!inBand_[c]) { continue; }
        ++nStart;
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
            foot_[c] = true;
        }
        ++nResult[r];
    }
    scalar dFoot = runTime.elapsedCpuTime() - t0;

    finish(n, nResult, nStart, sumShift, maxShift);
    reduce(dStart, sumOp<scalar>());
    reduce(dFoot, sumOp<scalar>());
    secondsStart_ += dStart;
    secondsFoot_ += dFoot;
}


void Foam::footPointLocator::report(Ostream& os) const
{
    inner_->report(os);
    const scalar cells = max(nBand_, label(1));
    os  << "; " << type() << ": " << nBand_ << " cells with a start, "
        << nResult_[CONVERGED] << " converged, " << nResult_[STALLED]
        << " stalled below " << stalled_ << " h, " << nResult_[NOT_CONVERGED]
        << " not converged, " << nResult_[STOPPED]
        << " stopped, " << nResult_[FARTHER]
        << " farther than the start (start kept); for one cell " << n_.foot/cells
        << " steps of (FP1), " << n_.surface/cells << " of (SP2), "
        << n_.parabola/cells << " parabola steps taken, " << n_.refused/cells
        << " refused";
    reportMethod(os, n_, nBand_);
    os  << "; shift from the start to the foot point: mean " << meanShift_
        << " h, largest " << maxShift_ << " h; CPU seconds of all ranks so"
        << " far: start points " << secondsStart_ << ", foot points "
        << secondsFoot_;
}

// ************************************************************************* //
