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

#include "movedPointGradientLineLocator.H"
#include "addToRunTimeSelectionTable.H"
#include "processorPolyPatch.H"
#include "Pstream.H"
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(movedPointGradientLineLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        movedPointGradientLineLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movedPointGradientLineLocator::movedPointGradientLineLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    stiffExactGradientLineLocator(mesh, dict),
    travel_(0), collect_(false), shortLine_(0),
    bendLimit_(dict.getOrDefault<scalar>("bend", 0.1)),
    followLost_(dict.getOrDefault<word>("lost", "follow") == "follow"),
    nBend_(0),
    full_(false), nFull_(0), nMoved_(0), nGivenUp_(0), nFollowed_(0),
    driftRms_(-1), driftMax_(-1), driftFar_(0)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::vector Foam::movedPointGradientLineLocator::bend(const label c) const
{
    return g_[c]/max(mag(g_[c]), VSMALL) - normals_[c];
}


void Foam::movedPointGradientLineLocator::ended
(
    const tracer& t,
    const lineState st,
    const point& x
)
{
    if (!collect_ || t.length <= shortLine_) { return; }
    if (st != FOUND && followLost_) { return; }
    // finish() of the base class can turn FOUND into another state: x is then 0
    // and st is the state after it
    long_.append(FixedList<label, 3>{t.proc, t.origin, label(st == FOUND)});
    if (st != FOUND) { return; }
    record r;
    r.proc = t.proc; r.origin = t.origin; r.cell = t.cell;
    r.p = x; r.x = Zero; r.o = Zero; r.n = Zero; r.ok = true;
    records_.append(r);
}


bool Foam::movedPointGradientLineLocator::solve
(
    const volScalarField& psi,
    record& r
) const
{
    const label k = r.cell;
    if (order_[k] < 2) { return false; }
    const point& C = mesh_.cellCentres()[k];
    const point start(r.p);
    for (label it = 0; it < 20; ++it)
    {
        vector dir;
        if (!slope(k, r.p, dir)) { return false; }
        const vector y(r.p - C);
        const scalar P = psi[k] + (g_[k] & y) + 0.5*(y & (H_[k] & y));
        const scalar gInv = mag(dir);
        const vector n(dir/gInv);
        const symmTensor T(I - sqr(n));
        const vector w(r.x - r.p);
        const scalar d = w & n;
        const symmTensor A(I + (d*gInv)*symm(T & H_[k] & T));
        // eigenvalues of A: 1 along n, and the two tangential ones
        const scalar tr2 = tr(A) - 1, det2 = det(A);
        const scalar low = 0.5*tr2 - Foam::sqrt(max(0.25*sqr(tr2) - det2, scalar(0)));
        if (!(low >= 0.5)) { return false; }
        const vector a(T & (inv(A) & (T & (w - r.o))));
        const vector step(a - (P*gInv)*n);
        r.p += step;
        r.n = n;
        if (!(mag(r.p - start) < size_[k])) { return false; }
        // quadratic convergence: the normal belongs to a point 1e-9 cells away
        if (mag(step) <= 1e-9*size_[k])
        {
            if (!slope(k, r.p, dir)) { return false; }
            r.n = dir/mag(dir);
            return true;
        }
    }
    return false;
}


void Foam::movedPointGradientLineLocator::moveRecords(const volScalarField& psi)
{
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const labelList patchOf(patchOfRank());
    const label nProcs = UPstream::nProcs();

    auto pack = [](DynamicList<scalar>& o, const record& r, const point& to, const label face)
    {
        o.append(r.proc); o.append(r.origin); o.append(face);
        o.append(r.ok ? 1 : 0);
        for (direction i = 0; i < 3; ++i) { o.append(r.p[i]); }
        for (direction i = 0; i < 3; ++i) { o.append(to[i]); }
        for (direction i = 0; i < 3; ++i) { o.append(r.x[i]); }
        for (direction i = 0; i < 3; ++i) { o.append(r.o[i]); }
        for (direction i = 0; i < 3; ++i) { o.append(r.n[i]); }
    };

    DynamicList<record> stay(records_.size());
    List<DynamicList<scalar>> out(nProcs);
    // from r.p to `to`; a point that ends in another cell is put on P = 0 there
    auto carry = [&](record& r, const point& to)
    {
        tracer t;
        t.x = r.p; t.to = to; t.cell = r.cell;
        const label f = walk(t);
        if (f == -2) { r.ok = false; stay.append(r); return; }
        if (f >= 0)
        {
            const label p = pbm.whichPatch(f);
            const auto& pp = refCast<const processorPolyPatch>(pbm[p]);
            r.p = t.x;
            pack(out[pp.neighbProcNo()], r, to, f - pp.start());
            return;
        }
        r.p = to;
        if (t.cell != r.cell) { r.cell = t.cell; r.ok = solve(psi, r); }
        stay.append(r);
    };

    for (record& r : records_)
    {
        const point old(r.p);
        r.ok = solve(psi, r);
        if (!r.ok) { stay.append(r); continue; }
        const point to(r.p);
        r.p = old;
        carry(r, to);
    }
    while (true)
    {
        label nOut = 0;
        scalarListList send(nProcs), recv;
        forAll(out, q) { nOut += out[q].size(); send[q].transfer(out[q]); }
        if (returnReduce(nOut, sumOp<label>()) == 0) { break; }
        Pstream::exchange<scalarList, scalar>(send, recv);
        forAll(out, q) { out[q].clear(); }
        forAll(recv, q)
        {
            const scalarList& m = recv[q];
            for (label i = 0; i + nPackRecord <= m.size(); i += nPackRecord)
            {
                record r;
                r.proc = label(m[i]); r.origin = label(m[i+1]);
                r.cell = pbm[patchOf[q]].faceCells()[label(m[i+2])];
                r.ok = true;
                r.p = point(m[i+4], m[i+5], m[i+6]);
                const point to(m[i+7], m[i+8], m[i+9]);
                r.x = point(m[i+10], m[i+11], m[i+12]);
                r.o = vector(m[i+13], m[i+14], m[i+15]);
                r.n = vector(m[i+16], m[i+17], m[i+18]);
                tracer t;
                t.x = r.p; t.to = to; t.cell = r.cell;
                const label f = walk(t);
                if (f == -2) { r.ok = false; stay.append(r); continue; }
                if (f >= 0)
                {
                    const label p = pbm.whichPatch(f);
                    const auto& pp = refCast<const processorPolyPatch>(pbm[p]);
                    r.p = t.x;
                    pack(out[pp.neighbProcNo()], r, to, f - pp.start());
                    continue;
                }
                r.p = to; r.cell = t.cell;
                r.ok = solve(psi, r);
                stay.append(r);
            }
        }
    }
    records_.transfer(stay);
}


Foam::labelList Foam::movedPointGradientLineLocator::answer()
{
    const label nProcs = UPstream::nProcs();
    const scalar hMin = gMin(size_);
    nBend_ = 0;
    List<DynamicList<scalar>> out(nProcs);
    DynamicList<record> kept(records_.size());
    for (const record& r : records_)
    {
        DynamicList<scalar>& o = out[r.proc];
        o.append(r.origin); o.append(r.ok ? 1 : 0);
        for (direction i = 0; i < 3; ++i) { o.append(r.p[i]); }
        for (direction i = 0; i < 3; ++i) { o.append(r.n[i]); }
        if (r.ok) { kept.append(r); }
    }
    records_.transfer(kept);
    scalarListList send(nProcs), recv;
    forAll(out, q) { send[q].transfer(out[q]); }
    Pstream::exchange<scalarList, scalar>(send, recv);
    DynamicList<label> lost;
    for (const scalarList& m : recv)
    {
        for (label i = 0; i + 8 <= m.size(); i += 8)
        {
            const label c = label(m[i]);
            if (isFollowed_[c]) { continue; }       // given up before
            if (m[i+1] < 0.5) { lost.append(c); isFollowed_[c] = true; continue; }
            points_[c] = point(m[i+2], m[i+3], m[i+4]);
            normals_[c] = vector(m[i+5], m[i+6], m[i+7]);
            const scalar e = 0.5*mag(mesh_.cellCentres()[c] - points_[c])*mag(bend(c) - bend_[c]);
            if (e > bendLimit_*hMin) { lost.append(c); isFollowed_[c] = true; ++nBend_; }
        }
    }
    reduce(nBend_, sumOp<label>());
    return labelList(lost);
}


void Foam::movedPointGradientLineLocator::fullSearch(const volScalarField& psi)
{
    const label nProcs = UPstream::nProcs();
    records_.clear(); long_.clear(); followed_.clear();
    collect_ = true;
    stiffExactGradientLineLocator::locate(psi);
    collect_ = false;
    travel_ = 0;
    centres_ = mesh_.cellCentres();
    ++nFull_;

    // the ranks of the long lines tell the owners, and get the cell centres
    // of the found ones back, in the order of the question
    labelListList ask(nProcs), asked;
    {
        List<DynamicList<label>> a(nProcs);
        for (const auto& l : long_) { a[l[0]].append(l[1]); a[l[0]].append(l[2]); }
        forAll(a, q) { ask[q].transfer(a[q]); }
    }
    Pstream::exchange<labelList, label>(ask, asked);
    boolList isLong(mesh_.nCells(), false);
    List<DynamicList<scalar>> reply(nProcs);
    forAll(asked, q)
    {
        const labelList& m = asked[q];
        for (label i = 0; i + 2 <= m.size(); i += 2)
        {
            isLong[m[i]] = true;
            if (!m[i+1]) { continue; }
            const point& x = mesh_.cellCentres()[m[i]];
            for (direction j = 0; j < 3; ++j) { reply[q].append(x[j]); }
        }
    }
    scalarListList send(nProcs), centres;
    forAll(reply, q) { send[q].transfer(reply[q]); }
    Pstream::exchange<scalarList, scalar>(send, centres);
    labelList next(nProcs, Zero);
    for (record& r : records_)
    {
        const scalarList& m = centres[r.proc];
        label& i = next[r.proc];
        r.x = point(m[i], m[i+1], m[i+2]);
        i += 3;
        vector dir;
        r.ok = slope(r.cell, r.p, dir);
        r.n = dir/max(mag(dir), VSMALL);
        const vector w(r.x - r.p);
        r.o = w - (w & r.n)*r.n;
    }
    isFollowed_.setSize(isLong.size());
    bend_.setSize(isLong.size());
    forAll(isLong, c)
    {
        isFollowed_[c] = !isLong[c];
        bend_[c] = bend(c);
        if (!isLong[c]) { followed_.append(c); }
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movedPointGradientLineLocator::locate(const volScalarField& psi)
{
    const vectorField& C = mesh_.cellCentres();
    const bool sameMesh = returnReduceAnd
    (
        nFull_ > 0 && C.size() == centres_.size()
     && (C.empty() || !std::memcmp(C.cdata_bytes(), centres_.cdata_bytes(), C.size_bytes()))
    );
    driftRms_ = driftMax_ = -1;
    nMoved_ = nGivenUp_ = nBend_ = 0;
    full_ = !sameMesh;
    if (sameMesh)
    {
        prepare(psi);
        const scalar hMin = gMin(size_);
        // the motion of the interface in this step, at the kept points
        scalar most = 0;
        for (const record& r : records_)
        {
            vector dir;
            if (!slope(r.cell, r.p, dir)) { continue; }
            const vector y(r.p - C[r.cell]);
            most = max
            (
                most,
                mag(psi[r.cell] + (g_[r.cell] & y) + 0.5*(y & (H_[r.cell] & y)))*mag(dir)
            );
        }
        travel_ += returnReduce(most, maxOp<scalar>())/hMin;
        full_ = (travel_ > 1);

        const label before = returnReduce(records_.size(), sumOp<label>());
        moveRecords(psi);
        const labelList lost(answer());
        nMoved_ = returnReduce(records_.size(), sumOp<label>());
        nGivenUp_ = before - nMoved_;
        if (!full_)
        {
            followed_.append(lost);
            for (const label c : followed_)
            {
                state_[c] = ON_WAY; inBand_[c] = false;
                points_[c] = Zero; normals_[c] = Zero;
            }
            trace(psi, followed_);
        }
        else
        {
            // what the moved points missed since the last full search
            boolList moved(C.size(), true);
            for (const label c : followed_) { moved[c] = false; }
            for (const label c : lost) { moved[c] = false; }
            forAll(moved, c) { if (state_[c] != FOUND) { moved[c] = false; } }
            const pointField kept(points_);
            shortLine_ = 4*Foam::sqrt(scalar(3))*hMin;
            fullSearch(psi);
            scalar s = 0, m = 0, n = 0, far = 0;
            forAll(moved, c)
            {
                if (!moved[c] || state_[c] != FOUND) { continue; }
                const scalar e = mag(points_[c] - kept[c])/hMin;
                m = max(m, e); n += 1;
                if (e > 1) { far += 1; } else { s += sqr(e); }
            }
            reduce(s, sumOp<scalar>()); reduce(n, sumOp<scalar>()); reduce(m, maxOp<scalar>());
            reduce(far, sumOp<scalar>());
            driftFar_ = far;
            driftRms_ = Foam::sqrt(s/max(n - far, scalar(1))); driftMax_ = m;
        }
    }
    else
    {
        prepare(psi);                       // the cell size of this mesh
        shortLine_ = 4*Foam::sqrt(scalar(3))*gMin(size_);
        fullSearch(psi);
    }
    nFollowed_ = returnReduce(followed_.size(), sumOp<label>());
}


void Foam::movedPointGradientLineLocator::report(Ostream& os) const
{
    stiffExactGradientLineLocator::report(os);
    os  << "; " << (full_ ? "full search" : "moved points") << ", number "
        << nFull_ << ": " << nMoved_ << " points moved, " << nGivenUp_
        << " given up, " << nBend_ << " by the bend, " << nFollowed_ << " lines followed in every step, interface moved "
        << travel_ << " h since";
    if (driftRms_ >= 0)
    {
        os  << "; moved against searched points: rms " << driftRms_
            << " h, largest " << driftMax_ << " h, " << driftFar_
            << " points by more than 1 h (not in the rms)";
    }
}

// ************************************************************************* //
