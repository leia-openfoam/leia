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

#include "gradientLineLocator.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "Pstream.H"
#include "Enum.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(gradientLineLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        gradientLineLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::gradientLineLocator::gradientLineLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointLocator(mesh, dict),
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
    layers_(dict.getOrDefault<scalar>("layers", 1000)),
    group_
    (
        mesh,
        Enum<bool>({{false, "rank"}, {true, "machine"}})
            .getOrDefault("group", dict, false)
    ),
    nBand_(0), nWithout_(0), nRounds_(0),
    count_(nStates, Zero),
    meanSteps_(0), meanLength_(0), maxLength_(0), allSteps_(0), nSinks_(0), nSinksAll_(0)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::gradientLineLocator::prepare(const volScalarField& psi)
{
    const label nC = mesh_.nCells();
    fit_->update(psi);
    g_.setSize(nC); H_.setSize(nC); order_.setSize(nC);
    forAll(order_, c) { order_[c] = fit_->fitDerivatives(c, g_[c], H_[c]); }

    // twice the smallest distance of the centre to a face plane
    size_.setSize(nC);
    size_ = GREAT;
    const vectorField& C = mesh_.cellCentres();
    const vectorField& Cf = mesh_.faceCentres();
    const vectorField& Sf = mesh_.faceAreas();
    const labelList& own = mesh_.faceOwner();
    const labelList& nei = mesh_.faceNeighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    forAll(own, f)
    {
        if (f >= nei.size() && isA<emptyPolyPatch>(pbm[pbm.whichPatch(f)])) { continue; }
        const vector n(Sf[f]/max(mag(Sf[f]), VSMALL));
        size_[own[f]] = min(size_[own[f]], 2*mag((Cf[f] - C[own[f]]) & n));
        if (f < nei.size())
        {
            size_[nei[f]] = min(size_[nei[f]], 2*mag((Cf[f] - C[nei[f]]) & n));
        }
    }
    group_.setMesh();
    group_.publish(psi.primitiveField(), g_, H_, order_, size_);
    findSinks(psi.primitiveField());
}


void Foam::gradientLineLocator::findSinks(const scalarField& psi)
{
    const vectorField& C = mesh_.cellCentres();
    const Vector<label>& sD = mesh_.solutionD();
    labelList sinkOf(C.size(), -1);
    DynamicList<sink> found;
    forAll(sinkOf, k)
    {
        if (order_[k] < 2) { continue; }
        // A = sign(psi_k) H, positive definite (an empty direction is closed)
        const scalar s = sign(psi[k]);
        symmTensor A(s*H_[k]);
        const scalar a = tr(A);
        if (!(a > 0)) { continue; }
        if (sD.x() < 0) { A.xx() += a; }
        if (sD.y() < 0) { A.yy() += a; }
        if (sD.z() < 0) { A.zz() += a; }
        const scalar m2 = A.xx()*A.yy() - sqr(A.xy());
        const scalar m3 = det(A);
        if (!(A.xx() > 0 && m2 > 0 && m3 > 1e-12*pow3(a))) { continue; }
        const vector d(-(inv(A) & (s*g_[k])));
        const scalar P0 = s*psi[k] + 0.5*s*(g_[k] & d);     // |P| at x*
        if (!(P0 > 1e-10*mag(psi[k])) || mag(d) > 2*size_[k]) { continue; }

        sink q;
        q.x = C[k] + d;
        if (!boxInside(group_.own(), k, q, Zero)) { continue; }
        const vector l(eigenValues(A));
        q.e = eigenVectors(A, l);
        // orthonormal vectors that give A again, or no stop in this cell
        if
        (
            mag((q.e & q.e.T()) - tensor::I) > 1e-6
         || mag(tensor(A) - (q.e.T() & (diagTensor(l.x(), l.y(), l.z()) & q.e)))
          > 1e-6*a
        )
        {
            continue;
        }
        sinkOf[k] = found.size();
        found.append(q);
    }
    nSinks_ = found.size();
    group_.publishSinks(sinkOf, found);
}


bool Foam::gradientLineLocator::boxInside
(
    const lineCells& v,
    const label k,
    const sink& s,
    const vector& y
)
{
    // the largest n.x over the corners x* + sum_i {0 or 1} (y.e_i) e_i
    vector b[3] = {Zero, Zero, Zero};
    if (y != vector::zero)
    {
        b[0] = (y & s.e.x())*s.e.x();
        b[1] = (y & s.e.y())*s.e.y();
        b[2] = (y & s.e.z())*s.e.z();
    }
    for (label i = v.first[k]; i < v.first[k+1]; ++i)
    {
        const lineCellGroup::face& f = v.faces[i];
        const vector n(f.S/max(mag(f.S), VSMALL));
        scalar r = (s.x - f.c) & n;
        for (const vector& side : b) { r += max(side & n, scalar(0)); }
        if (r > -1e-6*v.size[k]) { return false; }
    }
    return true;
}


bool Foam::gradientLineLocator::slope
(
    const lineCells& v,
    const label k,
    const point& x,
    vector& dir
)
{
    const vector gr(v.g[k] + (v.H[k] & (x - v.C[k])));
    const scalar gr2 = magSqr(gr);
    // the size that the gradient has in this cell: below 1e-10 of it the
    // direction has no meaning
    const scalar ref = mag(v.g[k]) + mag(v.H[k])*v.size[k];
    if (!(gr2 > 1e-20*sqr(ref)) || !(gr2 > VSMALL)) { return false; }
    dir = gr/gr2;
    return true;
}


Foam::gradientLineLocator::lineState Foam::gradientLineLocator::nextSegment
(
    tracer& t,
    const scalar maxLength
) const
{
    const lineCells& v = group_[t.at];
    const label k = t.cell;
    if (v.order[k] < 1) { return NO_FIT; }
    if (++t.steps > 100000) { return TOO_LONG; }

    vector k1;
    if (!slope(v, k, t.x, k1)) { return CRITICAL; }
    const vector d(t.x - v.C[k]);
    const scalar P = v.psi[k] + (v.g[k] & d) + 0.5*(d & (v.H[k] & d));

    // back into the direction it came from: see "A line that turns back"
    const vector way(-sign(P)*k1/mag(k1));
    if ((way & t.way) < 0)
    {
        if (P*t.P <= 0) { return FOUND; }
        if (mag(P) >= t.turn) { return TRAPPED; }
        t.turn = mag(P);
    }
    // see "A line into a minimum of |psi|"
    const label q = v.sinkOf[k];
    if (q >= 0 && P*v.psi[k] > 0 && boxInside(v, k, v.sinks[q], t.x - v.sinks[q].x))
    {
        return CRITICAL;
    }
    t.way = way;
    t.P = P;

    vector step;
    if (!advance(v, k, t.x, P, k1, step, t.last)) { return CRITICAL; }
    t.to = t.x + step;
    t.length += mag(step);
    if (t.length > maxLength) { return BEYOND; }
    t.moving = true;
    return ON_WAY;
}


bool Foam::gradientLineLocator::advance
(
    const lineCells& v,
    const label k,
    const point& x,
    const scalar P,
    const vector& k1,
    vector& step,
    bool& last
) const
{
    vector k2, k3, k4;
    // |k1| = 1/|grad P|: the length of the step is |ds| |k1|
    const scalar mk = mag(k1);
    const scalar longest =
        min(0.5*v.size[k], 0.25/max(mk*mag(v.H[k]), VSMALL));
    scalar ds = -P;
    last = (mag(ds)*mk <= longest);
    if (!last) { ds = -sign(P)*longest/mk; }

    if
    (
        !slope(v, k, x + 0.5*ds*k1, k2)
     || !slope(v, k, x + 0.5*ds*k2, k3)
     || !slope(v, k, x + ds*k3, k4)
    )
    {
        return false;
    }
    step = ds*(k1 + 2*k2 + 2*k3 + k4)/6;
    return true;
}


bool Foam::gradientLineLocator::continueBeyondPatch
(
    tracer& t,
    const scalar maxLength
) const
{
    const lineCells& v = group_[t.at];
    const label k = t.cell;
    if (v.order[k] < 2) { return false; }

    // a safety cap: a step is half a cell, and a value is read from the
    // interface at most a few cells behind the patch
    for (label i = 0; i < 200; ++i)
    {
        t.x = t.to;
        if (t.last) { return true; }
        ++t.steps;
        vector k1, step;
        if (!slope(v, k, t.x, k1)) { return false; }
        const vector d(t.x - v.C[k]);
        const scalar P = v.psi[k] + (v.g[k] & d) + 0.5*(d & (v.H[k] & d));
        if (!advance(v, k, t.x, P, k1, step, t.last)) { return false; }
        // next to a minimum of |psi| the steps vanish: no interface there
        if (!t.last && mag(step) < 1e-3*v.size[k]) { return false; }
        t.to = t.x + step;
        t.length += mag(step);
        if (t.length > maxLength) { return false; }
    }
    return false;
}


Foam::gradientLineLocator::walkEnd Foam::gradientLineLocator::walk
(
    tracer& t,
    const bool oneRank,
    label& rank,
    label& cell
) const
{
    // A segment is not longer than half a cell, so it meets a few faces only.
    // The cap ends a loop between cells with warped faces; the point is then
    // taken as inside its present cell.
    for (label it = 0; it < 50; ++it)
    {
        const lineCells& v = group_[t.at];
        const vector s(t.to - t.x);
        scalar best = 1;
        const lineCellGroup::face* found = nullptr;
        scalar bestDist = GREAT;
        for (label i = v.first[t.cell]; i < v.first[t.cell + 1]; ++i)
        {
            const lineCellGroup::face& f = v.faces[i];
            const scalar out = s & f.S;
            if (!(out > 1e-14*mag(s)*mag(f.S))) { continue; }
            const scalar lambda = max(scalar(0), ((f.c - t.x) & f.S)/out);
            if (lambda >= 1) { continue; }
            // faces in one plane (a coarse cell next to fine cells): the face
            // whose centre is nearest to the point of intersection
            const scalar dist = magSqr(t.x + lambda*s - f.c);
            if (lambda < best - 1e-9 || (lambda < best + 1e-9 && dist < bestDist))
            {
                best = min(best, lambda); found = &f; bestDist = dist;
            }
        }
        if (!found) { break; }
        t.x += best*s;
        if (found->rank < 0) { return PATCH; }
        const label at = group_.indexOf(found->rank);
        if (at < 0 || (oneRank && at != t.at))
        {
            rank = found->rank; cell = found->cell;
            return LEFT;
        }
        t.at = at;
        t.cell = found->cell;
    }
    t.x = t.to;
    return AT_END;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::gradientLineLocator::locate(const volScalarField& psi)
{
    prepare(psi);
    const label nC = mesh_.nCells();
    points_.setSize(nC); points_ = Zero;
    normals_.setSize(nC); normals_ = Zero;
    inBand_.setSize(nC); inBand_ = false;
    state_.setSize(nC); state_ = label(ON_WAY);
    trace(psi, identity(nC));
}


void Foam::gradientLineLocator::locateCells
(
    const volScalarField& psi,
    const labelUList& cells
)
{
    prepare(psi);
    const label nC = mesh_.nCells();
    points_.setSize(nC); points_ = Zero;
    normals_.setSize(nC); normals_ = Zero;
    inBand_.setSize(nC); inBand_ = false;
    state_.setSize(nC); state_ = label(ON_WAY);
    trace(psi, cells);
}


void Foam::gradientLineLocator::finish
(
    const tracer& t,
    lineState st,
    List<DynamicList<scalar>>& answers,
    List<DynamicList<scalar>>& ends
)
{
    const lineCells& v = group_[t.at];
    allSteps_ += t.steps;
    point x(Zero);
    vector n(Zero);
    if (st == FOUND)
    {
        // onto P = 0 of the cell that holds the point, along grad(P)
        const label k = t.cell;
        if (v.order[k] < 2) { st = NO_FIT; }
        vector d(t.x - v.C[k]), dir;
        for (label it = 0; it < 4 && st == FOUND; ++it)
        {
            if (!slope(v, k, v.C[k] + d, dir)) { st = CRITICAL; break; }
            d -= (v.psi[k] + (v.g[k] & d) + 0.5*(d & (v.H[k] & d)))*dir;
        }
        // the correction is the difference of two fits: far below a cell
        if (st == FOUND && !(mag(v.C[k] + d - t.x) < v.size[k])) { st = CRITICAL; }
        if (st == FOUND && !slope(v, k, v.C[k] + d, dir)) { st = CRITICAL; }
        if (st == FOUND) { x = v.C[k] + d; n = dir/mag(dir); }
    }
    if (st == FOUND)
    {
        meanSteps_ += t.steps; meanLength_ += t.length; maxLength_ = max(maxLength_, t.length);
    }
    DynamicList<scalar>& a = answers[t.proc];
    a.append(t.origin); a.append(scalar(st));
    for (direction i = 0; i < 3; ++i) { a.append(x[i]); }
    for (direction i = 0; i < 3; ++i) { a.append(n[i]); }
    if (!needsEnds()) { return; }
    if (t.at == group_.me()) { ended(t, st, x); return; }
    DynamicList<scalar>& e = ends[group_.rankOf(t.at)];
    e.append(t.proc); e.append(t.origin); e.append(t.cell);
    e.append(scalar(st)); e.append(t.length);
    for (direction i = 0; i < 3; ++i) { e.append(x[i]); }
}


void Foam::gradientLineLocator::trace
(
    const volScalarField& psi,
    const labelUList& cells
)
{
    const label nProcs = UPstream::nProcs();
    const scalar hMin = gMin(size_);
    const scalar maxLength = layers_*hMin;

    // what goes back to the rank of the cell: cell, state, point, normal; and
    // the ends of the lines in the cells of other ranks of the group
    List<DynamicList<scalar>> answers(nProcs), ends(nProcs);
    List<DynamicList<scalar>> out(nProcs);
    meanSteps_ = meanLength_ = maxLength_ = allSteps_ = 0;     // local sums until the end

    // to the end of the line, or to a rank outside the group
    auto follow = [&](tracer& t)
    {
        while (true)
        {
            if (!t.moving)
            {
                const lineState st = nextSegment(t, maxLength);
                if (st != ON_WAY) { finish(t, st, answers, ends); return; }
            }
            label rank = -1, cell = -1;
            const walkEnd w = walk(t, false, rank, cell);
            if (w == PATCH)
            {
                finish
                (
                    t, beyondPatch(t, maxLength) ? FOUND : AT_PATCH, answers, ends
                );
                return;
            }
            if (w == LEFT)
            {
                DynamicList<scalar>& o = out[rank];
                for (direction i = 0; i < 3; ++i) { o.append(t.x[i]); }
                for (direction i = 0; i < 3; ++i) { o.append(t.to[i]); }
                o.append(t.proc); o.append(t.origin); o.append(cell);
                o.append(t.steps); o.append(t.length);
                o.append(t.last ? 1 : 0);
                for (direction i = 0; i < 3; ++i) { o.append(t.way[i]); }
                o.append(t.P); o.append(t.turn);
                return;
            }
            t.moving = false;
            if (t.last) { finish(t, FOUND, answers, ends); return; }
        }
    };

    // first the cells of this rank, then those that other ranks of the group
    // have not started
    group_.start(cells);
    for (label i = 0; i < group_.size(); ++i)
    {
        const label r = (group_.me() + i) % group_.size();
        const lineCells& v = group_[r];
        label begin, end;
        while (group_.take(r, begin, end))
        {
            for (label j = begin; j < end; ++j)
            {
                const label c = v.starts[j];
                tracer t;
                t.x = v.C[c]; t.to = v.C[c]; t.proc = group_.rankOf(r); t.origin = c;
                t.at = r; t.cell = c;
                t.steps = 0; t.length = 0; t.moving = false; t.last = false;
                t.way = Zero; t.P = 0; t.turn = GREAT;
                follow(t);
            }
        }
    }

    // then rounds: exchange the lines that left the group, and go on
    nRounds_ = 1;
    while (true)
    {
        label nOut = 0;
        scalarListList send(nProcs), recv;
        forAll(out, r) { nOut += out[r].size(); send[r].transfer(out[r]); }
        // also the end of all reading in the shared data
        if (returnReduce(nOut, sumOp<label>()) == 0) { break; }
        Pstream::exchange<scalarList, scalar>(send, recv);
        for (const scalarList& m : recv)
        {
            for (label i = 0; i + nPack <= m.size(); i += nPack)
            {
                tracer t;
                t.x = point(m[i], m[i+1], m[i+2]);
                t.to = point(m[i+3], m[i+4], m[i+5]);
                t.proc = label(m[i+6]); t.origin = label(m[i+7]);
                t.at = group_.me(); t.cell = label(m[i+8]);
                t.steps = label(m[i+9]); t.length = m[i+10];
                t.last = (m[i+11] > 0.5); t.moving = true;
                t.way = vector(m[i+12], m[i+13], m[i+14]);
                t.P = m[i+15]; t.turn = m[i+16];
                follow(t);
            }
        }
        ++nRounds_;
    }

    if (needsEnds() && group_.size() > 1)
    {
        scalarListList send(nProcs), recv;
        forAll(ends, r) { send[r].transfer(ends[r]); }
        Pstream::exchange<scalarList, scalar>(send, recv);
        for (const scalarList& m : recv)
        {
            for (label i = 0; i + 8 <= m.size(); i += 8)
            {
                tracer t;
                t.proc = label(m[i]); t.origin = label(m[i+1]);
                t.at = group_.me(); t.cell = label(m[i+2]);
                t.length = m[i+4];
                ended(t, lineState(label(m[i+3])), point(m[i+5], m[i+6], m[i+7]));
            }
        }
    }

    scalarListList send(nProcs), recv;
    forAll(answers, r) { send[r].transfer(answers[r]); }
    Pstream::exchange<scalarList, scalar>(send, recv);
    for (const scalarList& m : recv)
    {
        for (label i = 0; i + 8 <= m.size(); i += 8)
        {
            const label c = label(m[i]);
            state_[c] = label(m[i+1]);
            if (state_[c] != FOUND) { continue; }
            inBand_[c] = true;
            points_[c] = point(m[i+2], m[i+3], m[i+4]);
            normals_[c] = vector(m[i+5], m[i+6], m[i+7]);
        }
    }

    count_ = 0;
    for (const label s : state_) { ++count_[s]; }
    Pstream::listCombineReduce(count_, plusEqOp<label>());
    nBand_ = count_[FOUND];
    nWithout_ = sum(count_) - count_[FOUND] - count_[BEYOND];
    scalar traced = 0;
    for (const label c : cells) { if (state_[c] == FOUND) { traced += 1; } }
    reduce(traced, sumOp<scalar>());
    vector sums(meanSteps_, meanLength_, allSteps_);
    reduce(sums, sumOp<vector>());
    allSteps_ = sums.z();
    nSinksAll_ = returnReduce(nSinks_, sumOp<scalar>());
    reduce(maxLength_, maxOp<scalar>());
    meanSteps_ = sums.x()/max(traced, scalar(1));
    meanLength_ = sums.y()/max(traced, scalar(1))/hMin;
    maxLength_ /= hMin;
}


void Foam::gradientLineLocator::report(Ostream& os) const
{
    os  << "gradient lines: cells without a point: " << count_[AT_PATCH]
        << " at a patch, " << count_[CRITICAL] << " at a critical point, "
        << count_[NO_FIT] << " without a quadratic, "
        << count_[TRAPPED] << " trapped in a valley of |psi|, "
        << count_[TOO_LONG] + count_[ON_WAY] << " at the limit of the steps; "
        << count_[BEYOND] << " beyond the layers; length mean " << meanLength_
        << " h, largest " << maxLength_ << " h; " << meanSteps_
        << " steps per line, " << nRounds_ << " rounds of the exchange; "
        << allSteps_ << " steps of all lines, " << nSinksAll_
        << " minima of |psi| that stop a line; " << group_.size()
        << (group_.size() == 1 ? " rank" : " ranks") << " share the lines";
}

// ************************************************************************* //
