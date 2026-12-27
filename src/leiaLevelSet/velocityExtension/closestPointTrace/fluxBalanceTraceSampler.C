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

#include "fluxReconstruction.H"
#include "fluxBalanceTraceSampler.H"
#include "addToRunTimeSelectionTable.H"
#include "interpolationCellPoint.H"
#include "levelSetPlaneReconstruction.H"
#include "surfaceFields.H"
#include "globalIndex.H"
#include "DynamicList.H"
#include "FixedList.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fluxBalanceTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        fluxBalanceTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluxBalanceTraceSampler::fluxBalanceTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    cellPointTraceSampler(mesh, dict),
    fluxName_(dict.getOrDefault<word>("flux", "phi")),
    fractionName_(dict.getOrDefault<word>("faceFraction", "alphaf")),
    levelSetName_(dict.getOrDefault<word>("levelSet", "psi")),
    reach_(dict.getOrDefault<scalar>("reach", 2)),
    inSet_(false),
    haveCorrection_(false),
    psiPtr_(nullptr)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fluxBalanceTraceSampler::cutCells()
{
    const fvMesh& mesh = mesh_;
    const auto& phi = mesh.lookupObject<surfaceScalarField>(fluxName_);
    const auto& alphaf = mesh.lookupObject<surfaceScalarField>(fractionName_);
    const auto& psi =
        psiPtr_ ? *psiPtr_ : mesh.lookupObject<volScalarField>(levelSetName_);

    // N_j and b_j = -sum_f alpha_f phi_f
    vectorField N(mesh.nCells(), Zero);
    scalarField b(mesh.nCells(), Zero);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    forAll(nei, f)
    {
        const vector aS(alphaf[f]*Sf[f]);
        const scalar aPhi = alphaf[f]*phi[f];
        N[own[f]] -= aS; b[own[f]] -= aPhi;
        N[nei[f]] += aS; b[nei[f]] += aPhi;
    }
    forAll(mesh.boundary(), p)
    {
        const labelUList& fc = mesh.boundary()[p].faceCells();
        const vectorField& Sp = mesh.boundary()[p].Sf();
        const scalarField& ap = alphaf.boundaryField()[p];
        const scalarField& pp = phi.boundaryField()[p];
        forAll(fc, i) { N[fc[i]] -= ap[i]*Sp[i]; b[fc[i]] -= ap[i]*pp[i]; }
    }

    const coupledFaceNeighbours coupledNei(mesh, psi);
    const volVectorField Urec(leiaReconstruct(phi));
    const interpolationCellPoint<vector> Uint(Urec);
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const scalarField& V = mesh.V();

    DynamicList<point> xl; DynamicList<vector> Nl; DynamicList<scalar> dl;
    forAll(N, c)
    {
        const scalar A = mag(N[c]);
        if (A < 1e-9*Foam::cbrt(sqr(V[c]))) { continue; }

        // the centroid of the plane of the cell: one segment per cut face
        const scalarList pc(leastSquaresPlaneCoeffs(mesh, psi, c, coupledNei));
        const vector np(pc[0], pc[1], pc[2]);
        DynamicList<point> seg;
        point c0(Zero);
        for (const label fi : mesh.cells()[c])
        {
            const face& fa = faces[fi];
            FixedList<point, 2> s;
            label ns = 0;
            forAll(fa, i)
            {
                const point& p0 = pts[fa[i]];
                const point& p1 = pts[fa.nextLabel(i)];
                const scalar v0 = (np & p0) + pc[3];
                const scalar v1 = (np & p1) + pc[3];
                if ((v0 > 0) != (v1 > 0) && ns < 2)
                {
                    s[ns++] = p0 + (v0/(v0 - v1))*(p1 - p0);
                }
            }
            if (ns == 2)
            {
                seg.append(s[0]); seg.append(s[1]);
                c0 += s[0] + s[1];
            }
        }
        if (seg.size() < 6) { continue; }
        c0 /= scalar(seg.size());
        scalar area = 0;
        point xc(Zero);
        for (label i = 0; i < seg.size(); i += 2)
        {
            const scalar a = 0.5*mag((seg[i] - c0) ^ (seg[i+1] - c0));
            area += a;
            xc += a*(c0 + seg[i] + seg[i+1])/3.0;
        }
        if (area < VSMALL) { continue; }
        xc /= area;

        xl.append(xc);
        Nl.append(N[c]);
        dl.append((b[c] - (N[c] & Uint.interpolate(xc, c)))/A);
    }

    // every rank gets the cut cells of all ranks
    const globalIndex gi(xl.size());
    List<point> xg; List<vector> Ng; List<scalar> dg;
    gi.gather(xl, xg); gi.gather(Nl, Ng); gi.gather(dl, dg);
    Pstream::broadcast(xg); Pstream::broadcast(Ng); Pstream::broadcast(dg);
    x_ = pointField(xg); N_ = vectorField(Ng); d_ = scalarField(dg);
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fluxBalanceTraceSampler::sample
(
    const volVectorField& U,
    const boolList& mask,
    const pointField& points,
    vectorField& values,
    boolList& found
)
{
    cellPointTraceSampler::sample(U, mask, points, values, found);

    // the correction depends on the points, the flux and the level set, and
    // not on U: the second velocity of a set takes that of the first
    if (inSet_ && haveCorrection_)
    {
        forAll(values, c)
        {
            if (mask[c] && found[c] && corrected_[c]) { values[c] += correction_[c]; }
        }
        return;
    }
    correction_.setSize(values.size());
    correction_ = Zero;
    corrected_.setSize(values.size());
    corrected_ = false;
    cutCells();

    const Vector<label> gd(mesh_.geometricD());
    const scalar rho = reach_/gMax(mesh_.deltaCoeffs().primitiveField());

    // the cut cells in boxes of the size of the reach
    typedef FixedList<label, 3> box;
    auto boxOf = [&](const point& x)
    {
        box k;
        for (direction j = 0; j < 3; ++j) { k[j] = label(std::floor(x[j]/rho)); }
        return k;
    };
    HashTable<DynamicList<label>, box, box::hasher> boxes(2*x_.size());
    forAll(x_, j) { boxes(boxOf(x_[j])).append(j); }

    scalar sum2 = 0;
    label nCorr = 0;
    forAll(values, c)
    {
        if (!mask[c] || !found[c]) { continue; }
        const point& x = points[c];
        const box k0(boxOf(x));
        DynamicList<label> near;
        DynamicList<scalar> w;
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
                const scalar q = magSqr(x_[j] - x)/sqr(rho);
                if (q >= 1) { continue; }
                near.append(j);
                w.append(mag(N_[j])*sqr(1 - q));
                Nm += sqr(1 - q)*N_[j];
            }
        }
        if (near.empty() || mag(Nm) < VSMALL) { continue; }
        const vector n(Nm/mag(Nm));

        // weighted linear fit along the tangent plane; the normal direction
        // of the 3 x 3 moment matrix is closed with its trace
        scalar w0 = 0, wd = 0;
        vector m1(Zero), r1(Zero);
        symmTensor M(Zero);
        forAll(near, i)
        {
            vector y((x_[near[i]] - x)/rho);
            y -= (y & n)*n;
            const scalar dj = d_[near[i]];
            w0 += w[i]; wd += w[i]*dj;
            m1 += w[i]*y; r1 += w[i]*dj*y; M += w[i]*sqr(y);
        }
        const vector yb(m1/w0);
        const scalar db = wd/w0;
        const symmTensor Mc(M/w0 - sqr(yb));
        const vector rc(r1/w0 - db*yb);
        // the empty direction of a 2D case is closed in the same way
        symmTensor Mt(Mc + tr(Mc)*sqr(n));
        for (direction k = 0; k < 3; ++k)
        {
            if (gd[k] == -1)
            {
                vector e(Zero);
                e[k] = 1;
                Mt += tr(Mc)*sqr(e);
            }
        }
        scalar corr = db;
        // every tangential direction must be covered, else the mean
        if (near.size() > mesh_.nGeometricD() && det(Mt) > 1e-3*pow3(tr(Mc)))
        {
            corr -= (inv(Mt) & rc) & yb;
        }
        correction_[c] = corr*n;
        corrected_[c] = true;
        values[c] += correction_[c];
        sum2 += sqr(corr);
        ++nCorr;
    }
    haveCorrection_ = true;
    reduce(sum2, sumOp<scalar>());
    reduce(nCorr, sumOp<label>());
    Info<< "fluxBalance: " << x_.size() << " cut cells, " << nCorr
        << " points corrected, rms correction "
        << Foam::sqrt(sum2/max(nCorr, 1)) << " m/s" << endl;
}

// ************************************************************************* //
