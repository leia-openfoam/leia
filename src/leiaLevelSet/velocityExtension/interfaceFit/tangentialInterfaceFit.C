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

#include "tangentialInterfaceFit.H"
#include "DynamicList.H"
#include "FixedList.H"
#include "HashTable.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tangentialInterfaceFit::tangentialInterfaceFit
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    degree_(dict.getOrDefault<label>("degree", 2)),
    reach_(dict.getOrDefault<scalar>("reach", 3)),
    sameSheet_(false),
    rowStart_(1, Zero),
    nQuadratic_(0), nLinear_(0), nMean_(0), nNone_(0), nOtherSheet_(0)
{
    const word sheet(dict.getOrDefault<word>("sheet", "all"));
    if (sheet != "all" && sheet != "same")
    {
        FatalIOErrorInFunction(dict)
            << "sheet " << sheet << " is not all or same"
            << exit(FatalIOError);
    }
    sameSheet_ = (sheet == "same");
    if (degree_ < 0 || degree_ > 2)
    {
        FatalIOErrorInFunction(dict)
            << "degree " << degree_ << " of the fit along the interface is not 0, 1 or 2"
            << exit(FatalIOError);
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::tangentialInterfaceFit::support
(
    const volScalarField& alpha,
    const surfaceScalarField* phi,
    labelList& cells,
    vectorField& N,
    scalarField& b
)
{
    const fvMesh& mesh = alpha.mesh();
    vectorField Nc(mesh.nCells(), Zero);
    scalarField bAll(mesh.nCells(), Zero);
    auto phiIn = [&](const label f) { return phi ? phi->primitiveField()[f] : scalar(0); };
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();
    forAll(nei, f)
    {
        const scalar dA = alpha[nei[f]] - alpha[own[f]];
        if (dA == 0) { continue; }
        Nc[own[f]] += w[f]*dA*Sf[f];
        bAll[own[f]] += w[f]*dA*phiIn(f);
        Nc[nei[f]] += (1 - w[f])*dA*Sf[f];
        bAll[nei[f]] += (1 - w[f])*dA*phiIn(f);
    }
    forAll(mesh.boundary(), p)
    {
        // no capillary force on a boundary face that is not coupled
        if (!alpha.boundaryField()[p].coupled()) { continue; }
        const labelUList& fc = mesh.boundary()[p].faceCells();
        const vectorField& Sp = mesh.boundary()[p].Sf();
        const scalarField& wp = mesh.weights().boundaryField()[p];
        const scalarField aN(alpha.boundaryField()[p].patchNeighbourField());
        forAll(fc, i)
        {
            const scalar dA = wp[i]*(aN[i] - alpha[fc[i]]);
            Nc[fc[i]] += dA*Sp[i];
            if (phi) { bAll[fc[i]] += dA*phi->boundaryField()[p][i]; }
        }
    }

    const scalarField& V = mesh.V();
    DynamicList<label> cl;
    forAll(Nc, c)
    {
        if (mag(Nc[c]) >= 1e-9*Foam::cbrt(sqr(V[c]))) { cl.append(c); }
    }
    cells.transfer(cl);
    N = vectorField(Nc, cells);
    b = scalarField(bAll, cells);
}


void Foam::tangentialInterfaceFit::build
(
    const pointField& targets,
    const pointField& x,
    const vectorField& N
)
{
    const scalar rho = reach_/gMax(mesh_.deltaCoeffs().primitiveField());
    typedef FixedList<label, 3> box;
    auto boxOf = [&](const point& p)
    {
        box k;
        for (direction j = 0; j < 3; ++j) { k[j] = label(std::floor(p[j]/rho)); }
        return k;
    };
    HashTable<DynamicList<label>, box, box::hasher> boxes(2*x.size() + 1);
    forAll(x, j) { boxes(boxOf(x[j])).append(j); }

    // The data points of the 27 boxes about a box, in the order of the boxes
    // and of the points in them. Neighbouring targets share a box, so the
    // list is made once for each box that holds a target. The order of every
    // sum below is that of a loop over the 27 boxes for each target.
    struct candidates { labelList id; scalarField x, y, z; };
    PtrList<candidates> lists;
    HashTable<label, box, box::hasher> listOf(2*x.size() + 1);
    auto around = [&](const box& k0) -> const candidates&
    {
        const auto old = listOf.cfind(k0);
        if (old.good()) { return lists[old.val()]; }
        DynamicList<label> all;
        for (label a = -1; a <= 1; ++a)
        for (label e = -1; e <= 1; ++e)
        for (label g = -1; g <= 1; ++g)
        {
            box k(k0);
            k[0] += a; k[1] += e; k[2] += g;
            const auto it = boxes.cfind(k);
            if (it.good()) { all.append(it.val()); }
        }
        auto* c = new candidates;
        c->id = labelList(all);
        c->x.setSize(all.size()); c->y.setSize(all.size()); c->z.setSize(all.size());
        forAll(all, i)
        {
            c->x[i] = x[all[i]].x(); c->y[i] = x[all[i]].y(); c->z[i] = x[all[i]].z();
        }
        listOf.insert(k0, lists.size());
        lists.append(c);
        return *c;
    };

    DynamicList<label> rc, rs, ri;
    DynamicList<scalar> rw;
    nQuadratic_ = nLinear_ = nMean_ = nNone_ = nOtherSheet_ = 0;
    DynamicList<label> near;
    DynamicList<scalar> om;
    DynamicList<FixedList<scalar, 6>> B;
    scalarField dist2;

    forAll(targets, c)
    {
        const point& p = targets[c];
        const candidates& cd = around(boxOf(p));
        const label nCd = cd.id.size();
        near.clear(); om.clear(); B.clear();
        vector Nm(Zero);
        vector N0(Zero);                 // the sheet of p: the closest point
        if (dist2.size() < nCd) { dist2.setSize(nCd); }
        {
            const scalar px = p.x(), py = p.y(), pz = p.z(), rho2 = sqr(rho);
            const scalar* __restrict__ X = cd.x.cdata();
            const scalar* __restrict__ Y = cd.y.cdata();
            const scalar* __restrict__ Z = cd.z.cdata();
            scalar* __restrict__ D = dist2.data();
            for (label i = 0; i < nCd; ++i)
            {
                const scalar dx = X[i] - px, dy = Y[i] - py, dz = Z[i] - pz;
                D[i] = (dx*dx + dy*dy + dz*dz)/rho2;
            }
        }
        if (sameSheet_)
        {
            scalar qMin = 1;
            for (label i = 0; i < nCd; ++i)
            {
                if (dist2[i] < qMin) { qMin = dist2[i]; N0 = N[cd.id[i]]; }
            }
        }
        for (label i = 0; i < nCd; ++i)
        {
            const scalar q = dist2[i];
            if (q >= 1) { continue; }
            const label j = cd.id[i];
            if (sameSheet_ && (N[j] & N0) <= 0) { ++nOtherSheet_; continue; }
            near.append(j);
            om.append(mag(N[j])*sqr(1 - q));
            Nm += sqr(1 - q)*N[j];
        }
        if (near.empty() || mag(Nm) < VSMALL) { ++nNone_; continue; }
        const vector n(Nm/mag(Nm));

        // two tangential directions; in 2D the empty one drops out of the fit
        vector t1(Zero);
        {
            direction k = 0;
            for (direction m = 1; m < 3; ++m) { if (mag(n[m]) < mag(n[k])) { k = m; } }
            t1[k] = 1;
            t1 -= (t1 & n)*n;
            t1 /= mag(t1);
        }
        const vector t2(n ^ t1);
        const Vector<label>& gd = mesh_.geometricD();
        direction dead = 3;                       // the empty direction
        for (direction m = 0; m < 3; ++m) { if (gd[m] == -1) { dead = m; } }
        vector s1(t1), s2(t2);
        if (dead < 3)
        {
            vector e(Zero); e[dead] = 1;
            s1 = n ^ e; s1 /= mag(s1);
            s2 = Zero;
        }
        scalar sumOm = 0;
        forAll(near, i)
        {
            const vector y((x[near[i]] - p)/rho);
            const scalar s = y & s1, t = y & s2;
            B.append(FixedList<scalar, 6>{1, s, t, s*s, s*t, t*t});
            sumOm += om[i];
        }

        // the weights of the value at y = 0: om_i B_i . M^-1 e_0, M = sum om B B^T
        static const label use3D[3][6] = {{0}, {0, 1, 2}, {0, 1, 2, 3, 4, 5}};
        static const label use2D[3][6] = {{0}, {0, 1}, {0, 1, 3}};
        static const label n3D[3] = {1, 3, 6};
        static const label n2D[3] = {1, 2, 3};
        scalar z[6] = {0, 0, 0, 0, 0, 0};
        // all sums om B_i B_j in one pass, each in the order of the points
        scalar M[6][6] = {};
        forAll(near, q)
        {
            const scalar* b = B[q].cdata();
            for (label i = 0; i < 6; ++i)
            {
                const scalar w = om[q]*b[i];
                for (label j = 0; j <= i; ++j) { M[i][j] += w*b[j]; }
            }
        }
        label deg = degree_;
        for (; deg >= 0; --deg)
        {
            const label* id = (dead < 3 ? use2D[deg] : use3D[deg]);
            const label nb = (dead < 3 ? n2D[deg] : n3D[deg]);
            if (near.size() < nb) { continue; }
            // Cholesky with a test of the pivot against the diagonal: the
            // share of a column that the columns before it do not hold
            scalar L[6][6];
            bool ok = true;
            for (label i = 0; i < nb && ok; ++i)
            {
                for (label j = 0; j <= i; ++j)
                {
                    scalar m = M[id[i]][id[j]];
                    const scalar diag = m;
                    for (label k = 0; k < j; ++k) { m -= L[i][k]*L[j][k]; }
                    if (i == j)
                    {
                        if (!(m > 1e-3*diag) || !(diag > 1e-6*sumOm)) { ok = false; break; }
                        L[i][i] = Foam::sqrt(m);
                    }
                    else { L[i][j] = m/L[j][j]; }
                }
            }
            if (!ok) { continue; }
            scalar y[6], a[6];
            for (label i = 0; i < nb; ++i)
            {
                y[i] = (i == 0 ? 1 : 0);
                for (label k = 0; k < i; ++k) { y[i] -= L[i][k]*y[k]; }
                y[i] /= L[i][i];
            }
            for (label i = nb - 1; i >= 0; --i)
            {
                a[i] = y[i];
                for (label k = i + 1; k < nb; ++k) { a[i] -= L[k][i]*a[k]; }
                a[i] /= L[i][i];
            }
            for (label i = 0; i < nb; ++i) { z[id[i]] = a[i]; }
            break;
        }
        if (deg < 0) { ++nNone_; continue; }
        (deg == 2 ? nQuadratic_ : deg == 1 ? nLinear_ : nMean_)++;

        rc.append(c);
        rs.append(ri.size());
        forAll(near, q)
        {
            scalar v = 0;
            for (label i = 0; i < 6; ++i) { v += z[i]*B[q][i]; }
            ri.append(near[q]);
            rw.append(om[q]*v);
        }
    }
    rs.append(ri.size());
    rowTarget_.transfer(rc); rowStart_.transfer(rs);
    rowIndex_.transfer(ri); rowWeight_ = scalarField(rw);
    reduce(nQuadratic_, sumOp<label>()); reduce(nLinear_, sumOp<label>());
    reduce(nMean_, sumOp<label>()); reduce(nNone_, sumOp<label>());
    reduce(nOtherSheet_, sumOp<label>());
}


void Foam::tangentialInterfaceFit::report(Ostream& os) const
{
    os  << "fits of degree 2, 1, 0, none: " << nQuadratic_ << ' ' << nLinear_
        << ' ' << nMean_ << ' ' << nNone_;
    if (sameSheet_) { os << ", other sheet: " << nOtherSheet_ << " points"; }
}

// ************************************************************************* //
