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

#include "forceConjugateTraceSampler.H"
#include "fluxReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceFields.H"
#include "globalIndex.H"
#include "DynamicList.H"
#include "FixedList.H"
#include "HashTable.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(forceConjugateTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        forceConjugateTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::forceConjugateTraceSampler::forceConjugateTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    cellPointTraceSampler(mesh, dict),
    fluxName_(dict.getOrDefault<word>("flux", "phi")),
    reach_(dict.getOrDefault<scalar>("reach", 2)),
    degree_(dict.getOrDefault<label>("degree", 2)),
    inSet_(false),
    haveSet_(false),
    nQuadratic_(0), nLinear_(0), nMean_(0), nNone_(0)
{
    if (degree_ < 0 || degree_ > 2)
    {
        FatalIOErrorInFunction(dict)
            << "degree " << degree_ << " of forceConjugate is not 0, 1 or 2"
            << exit(FatalIOError);
    }
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
Foam::Field<Type> Foam::forceConjugateTraceSampler::gathered
(
    const UList<Type>& mine
)
{
    const globalIndex gi(mine.size());
    List<Type> all;
    gi.gather(mine, all);
    Pstream::broadcast(all);
    return Field<Type>(std::move(all));
}


void Foam::forceConjugateTraceSampler::support()
{
    const fvMesh& mesh = mesh_;
    const wordList phases
    (
        mesh.lookupObject<IOdictionary>("transportProperties")
       .get<wordList>("phases")
    );
    const auto& alpha =
        mesh.lookupObject<volScalarField>
        (
            IOobject::groupName("alpha", phases[0])
        );
    const auto& phi = mesh.lookupObject<surfaceScalarField>(fluxName_);

    vectorField N(mesh.nCells(), Zero);
    scalarField b(mesh.nCells(), Zero);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();
    forAll(nei, f)
    {
        const scalar dA = alpha[nei[f]] - alpha[own[f]];
        if (dA == 0) { continue; }
        N[own[f]] += w[f]*dA*Sf[f];
        b[own[f]] += w[f]*dA*phi[f];
        N[nei[f]] += (1 - w[f])*dA*Sf[f];
        b[nei[f]] += (1 - w[f])*dA*phi[f];
    }
    forAll(mesh.boundary(), p)
    {
        // no capillary force on a boundary face that is not coupled
        if (!alpha.boundaryField()[p].coupled()) { continue; }
        const labelUList& fc = mesh.boundary()[p].faceCells();
        const vectorField& Sp = mesh.boundary()[p].Sf();
        const scalarField& wp = mesh.weights().boundaryField()[p];
        const scalarField& pp = phi.boundaryField()[p];
        const scalarField aN(alpha.boundaryField()[p].patchNeighbourField());
        forAll(fc, i)
        {
            const scalar dA = wp[i]*(aN[i] - alpha[fc[i]]);
            N[fc[i]] += dA*Sp[i];
            b[fc[i]] += dA*pp[i];
        }
    }

    const scalarField& V = mesh.V();
    DynamicList<label> cl; DynamicList<vector> Nl; DynamicList<vector> bl;
    forAll(N, c)
    {
        const scalar A2 = magSqr(N[c]);
        if (Foam::sqrt(A2) < 1e-9*Foam::cbrt(sqr(V[c]))) { continue; }
        cl.append(c);
        Nl.append(N[c]);
        bl.append((b[c]/A2)*N[c]);
    }
    cells_ = labelList(cl); N_ = vectorField(Nl); corr_ = vectorField(bl);
}


void Foam::forceConjugateTraceSampler::rows
(
    const boolList& mask,
    const pointField& points,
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

    DynamicList<label> rc, rs, ri;
    DynamicList<scalar> rw;
    nQuadratic_ = nLinear_ = nMean_ = nNone_ = 0;
    DynamicList<label> near;
    DynamicList<scalar> om;
    DynamicList<FixedList<scalar, 6>> B;

    forAll(mask, c)
    {
        if (!mask[c]) { continue; }
        const point& p = points[c];
        const box k0(boxOf(p));
        near.clear(); om.clear(); B.clear();
        vector Nm(Zero);
        for (label a = -1; a <= 1; ++a)
        for (label e = -1; e <= 1; ++e)
        for (label g = -1; g <= 1; ++g)
        {
            box k(k0);
            k[0] += a; k[1] += e; k[2] += g;
            const auto it = boxes.cfind(k);
            if (!it.good()) { continue; }
            for (const label j : it.val())
            {
                const scalar q = magSqr(x[j] - p)/sqr(rho);
                if (q >= 1) { continue; }
                near.append(j);
                om.append(mag(N[j])*sqr(1 - q));
                Nm += sqr(1 - q)*N[j];
            }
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
                    scalar m = 0;
                    forAll(near, q) { m += om[q]*B[q][id[i]]*B[q][id[j]]; }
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
    rowCell_.transfer(rc); rowStart_.transfer(rs);
    rowIndex_.transfer(ri); rowWeight_ = scalarField(rw);
    reduce(nQuadratic_, sumOp<label>()); reduce(nLinear_, sumOp<label>());
    reduce(nMean_, sumOp<label>()); reduce(nNone_, sumOp<label>());
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::forceConjugateTraceSampler::sample
(
    const volVectorField& U,
    const boolList& mask,
    const pointField& points,
    vectorField& values,
    boolList& found
)
{
    const bool first = !(inSet_ && haveSet_);
    boolList at(mesh_.nCells(), false);
    vectorField u;
    boolList have;
    label nLost = 0;

    if (first)
    {
        support();
        // a support cell without an interface point has no place in the fit
        DynamicList<label> cl; DynamicList<vector> Nl, bl;
        forAll(cells_, i)
        {
            if (!mask[cells_[i]]) { ++nLost; continue; }
            cl.append(cells_[i]); Nl.append(N_[i]); bl.append(corr_[i]);
        }
        cells_ = labelList(cl); N_ = vectorField(Nl); corr_ = vectorField(bl);
    }
    for (const label c : cells_) { at[c] = true; }

    if (first)
    {
        const auto& phi = mesh_.lookupObject<surfaceScalarField>(fluxName_);
        const volVectorField Uphi(leiaReconstruct(phi));
        cellPointTraceSampler::sample(Uphi, at, points, u, have);
        forAll(cells_, i)
        {
            const label c = cells_[i];
            corr_[i] -= ((N_[i] & u[c])/magSqr(N_[i]))*N_[i];
        }
        rows
        (
            mask, points,
            gathered(pointField(points, cells_)),
            gathered(N_)
        );
        haveSet_ = true;

        scalar s2 = sum(magSqr(corr_)), n = cells_.size();
        reduce(s2, sumOp<scalar>());
        reduce(n, sumOp<scalar>());
        reduce(nLost, sumOp<label>());
        Info<< "forceConjugate: " << label(n) << " support cells, " << nLost
            << " without a point; fits of degree 2, 1, 0, none: "
            << nQuadratic_ << ' ' << nLinear_ << ' ' << nMean_ << ' ' << nNone_
            << "; rms correction " << Foam::sqrt(s2/max(n, scalar(1)))
            << " m/s" << endl;
    }

    cellPointTraceSampler::sample(U, at, points, u, have);
    vectorField mine(cells_.size());
    forAll(cells_, i) { mine[i] = u[cells_[i]] + corr_[i]; }
    const vectorField v(gathered(mine));

    values.setSize(mesh_.nCells());
    found.setSize(mesh_.nCells());
    found = false;
    forAll(rowCell_, r)
    {
        vector s(Zero);
        for (label q = rowStart_[r]; q < rowStart_[r+1]; ++q)
        {
            s += rowWeight_[q]*v[rowIndex_[q]];
        }
        values[rowCell_[r]] = s;
        found[rowCell_[r]] = true;
    }
}

// ************************************************************************* //
