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

#include "interfaceCellQuadricLocator.H"
#include "addToRunTimeSelectionTable.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(interfaceCellQuadricLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        interfaceCellQuadricLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfaceCellQuadricLocator::interfaceCellQuadricLocator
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
    layers_(dict.getOrDefault<scalar>("layers", 6)),
    trust_(dict.getOrDefault<scalar>("trust", 2)),
    h_(1.0/gMax(mesh.deltaCoeffs().primitiveField())),
    nBand_(0), nNoConv_(0), nTrust_(0), nSrc_(0), nSrcBad_(0), nSweeps_(0),
    mMean_(0), mMax_(0)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::interfaceCellQuadricLocator::footOn
(
    const vector& a,
    const scalar ps,
    const vector& g,
    const symmTensor& H,
    vector& d
) const
{
    // The projection onto P = 0 along grad P, then the alignment of d - a
    // with grad P at the new point (the closest-point condition).
    d = a;
    for (label it = 0; it < 200; ++it)
    {
        const vector gr = g + (H & d);
        const scalar P = ps + (g & d) + 0.5*(d & (H & d));
        const scalar gr2 = magSqr(gr);
        if (gr2 < VSMALL) { return false; }
        vector dNew = d - P*gr/gr2;
        const vector grN = g + (H & dNew);
        dNew = a + (((dNew - a) & grN)/max(magSqr(grN), VSMALL))*grN;
        const scalar step = mag(dNew - d);
        d = dNew;
        if (step < 1e-14*h_) { break; }
    }
    const vector gr = g + (H & d);
    const scalar P = ps + (g & d) + 0.5*(d & (H & d));
    const bool onSurface = mag(P) < 1e-10*h_*mag(g);
    const bool normal =
        mag(d - a) < 1e-12*h_
     || mag((d - a) ^ gr) < 1e-8*mag(d - a)*mag(gr);
    return onSurface && normal;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::interfaceCellQuadricLocator::locate(const volScalarField& psiF)
{
    const fvMesh& mesh = mesh_;
    const scalar hExt = h_;
    fit_->update(psiF);
    const vectorField& C = mesh.C().primitiveField();
    const label nC = mesh.nCells();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    auto mk = [&](const word& nm)
    {
        return IOobject(nm, mesh.time().timeName(), mesh, IOobject::NO_READ,
                        IOobject::NO_WRITE, IOobject::NO_REGISTER);
    };
    // the quadratic that a cell uses, as cell fields (the patch exchange
    // carries them over processor boundaries)
    volScalarField has(mk("extHas"), mesh, dimensionedScalar(dimless, Zero));
    volScalarField sP(mk("extSP"), mesh, dimensionedScalar(dimless, Zero));
    volVectorField sX(mk("extSX"), mesh, dimensionedVector(dimless, Zero));
    volVectorField sG(mk("extSG"), mesh, dimensionedVector(dimless, Zero));
    volSymmTensorField sH(mk("extSH"), mesh, dimensionedSymmTensor(dimless, Zero));
    List<point> xP(nC, Zero);          // the accepted closest point
    scalarField curM(nC, GREAT);       // its distance to the centre of the interface cell
    labelList status(nC, Zero);        // 1 accepted, 2 beyond the band, 3 not converged only, 4 outside the trust radius
    List<DynamicList<point>> tested(nC);

    normals_.setSize(nC); normals_ = Zero;
    vectorField& locN = normals_;

    // 1. the interface cells and their own quadratics
    boolList isSrc(nC, false);
    forAll(nei, f)
    {
        if (psiF[own[f]]*psiF[nei[f]] <= 0) { isSrc[own[f]] = true; isSrc[nei[f]] = true; }
    }
    forAll(psiF.boundaryField(), p)
    {
        if (!psiF.boundaryField()[p].coupled()) { continue; }
        const scalarField pn(psiF.boundaryField()[p].patchNeighbourField());
        const labelUList& fc = mesh.boundary()[p].faceCells();
        forAll(fc, i) { if (psiF[fc[i]]*pn[i] <= 0) { isSrc[fc[i]] = true; } }
    }
    label locSrc = 0, locSrcBad = 0;
    auto tryCand =
        [&]
        (
            const label c, const point& xs, const scalar ps,
            const vector& g, const symmTensor& H
        ) -> bool
    {
        for (const point& t : tested[c]) { if (mag(t - xs) < 1e-9*hExt) { return false; } }
        tested[c].append(xs);
        const vector a(C[c] - xs);
        vector d;
        if (!footOn(a, ps, g, H, d))
        {
            if (status[c] == 0) { status[c] = 3; }
            return false;
        }
        const scalar m = mag(d);
        if (mag(d - a) >= layers_*hExt) { if (status[c] != 1) { status[c] = 2; } return false; }
        if (m >= trust_*hExt)
        {
            if (status[c] == 0 || status[c] == 3) { status[c] = 4; }
            return false;
        }
        // equal distances (cells on a symmetry plane of the mesh): the
        // centre that is first in (x, y, z) wins, on every decomposition
        const bool tie = mag(m - curM[c]) <= 1e-12*hExt && status[c] == 1;
        const bool first =
            tie
         && (
                xs.x() < sX[c].x() - 1e-9*hExt
             || (mag(xs.x() - sX[c].x()) <= 1e-9*hExt && xs.y() < sX[c].y() - 1e-9*hExt)
             || (mag(xs.x() - sX[c].x()) <= 1e-9*hExt && mag(xs.y() - sX[c].y()) <= 1e-9*hExt
                 && xs.z() < sX[c].z() - 1e-9*hExt)
            );
        if (m < curM[c] - 1e-12*hExt || first)
        {
            curM[c] = m; xP[c] = xs + d; status[c] = 1;
            has[c] = 1; sX[c] = xs; sP[c] = ps; sG[c] = g; sH[c] = H;
            locN[c] = (g + (H & d))/max(mag(g + (H & d)), VSMALL);
            return true;
        }
        return false;
    };
    // the own quadratic of an interface cell is its first candidate
    List<vector> srcG(nC, Zero);
    List<symmTensor> srcH(nC, Zero);
    forAll(C, c)
    {
        if (!isSrc[c]) { continue; }
        vector g; symmTensor H;
        if (fit_->fitDerivatives(c, g, H) < 2 || magSqr(g) < VSMALL) { ++locSrcBad; isSrc[c] = false; continue; }
        srcG[c] = g; srcH[c] = H; ++locSrc;
    }
    // 2. sweeps: a cell tests the quadratics that its face neighbours use
    //    (first sweep: the interface cells themselves offer their own)
    //    Only the cells whose quadratic changed in the sweep before offer it.
    //    A cell without a change offered the same quadratic one sweep earlier,
    //    and tryCand returns at once for a tested one, so the result is the
    //    same to the last bit as with every cell (STATUS 11.49 item 93).
    nSweeps_ = 0;
    scalarField sPO(nC, Zero);         // the quadratics at the start of the sweep
    vectorField sXO(nC, Zero), sGO(nC, Zero);
    symmTensorField sHO(nC, Zero);
    boolList isNew(nC, false), isListed(nC, false), onList(nei.size(), false);
    DynamicList<label> newCells, faces;
    for (label sweep = 0; sweep < 100; ++sweep)
    {
        has.correctBoundaryConditions(); sP.correctBoundaryConditions();
        sX.correctBoundaryConditions(); sG.correctBoundaryConditions();
        sH.correctBoundaryConditions();
        // the internal faces of the cells with a change, in ascending order
        faces.clear();
        for (const label c : newCells)
        {
            isNew[c] = true;
            sPO[c] = sP[c]; sXO[c] = sX[c]; sGO[c] = sG[c]; sHO[c] = sH[c];
            for (const label f : mesh.cells()[c])
            {
                if (f < nei.size() && !onList[f]) { onList[f] = true; faces.append(f); }
            }
        }
        Foam::sort(faces);
        const labelList offering(newCells);
        newCells.clear();
        auto changed = [&](const label c)
        {
            if (!isListed[c]) { isListed[c] = true; newCells.append(c); }
        };
        if (sweep == 0)
        {
            forAll(C, c)
            {
                if (isSrc[c] && tryCand(c, C[c], psiF[c], srcG[c], srcH[c])) { changed(c); }
            }
        }
        else
        {
            for (const label f : faces)
            {
                const label o = own[f], n = nei[f];
                if (isNew[n] && tryCand(o, sXO[n], sPO[n], sGO[n], sHO[n])) { changed(o); }
                if (isNew[o] && tryCand(n, sXO[o], sPO[o], sGO[o], sHO[o])) { changed(n); }
            }
            forAll(has.boundaryField(), p)
            {
                if (!has.boundaryField()[p].coupled()) { continue; }
                const scalarField hN(has.boundaryField()[p].patchNeighbourField());
                const scalarField pN(sP.boundaryField()[p].patchNeighbourField());
                const vectorField xN(sX.boundaryField()[p].patchNeighbourField());
                const vectorField gN(sG.boundaryField()[p].patchNeighbourField());
                const symmTensorField HN(sH.boundaryField()[p].patchNeighbourField());
                const labelUList& fc = mesh.boundary()[p].faceCells();
                forAll(fc, i)
                {
                    if (hN[i] > 0.5 && tryCand(fc[i], xN[i], pN[i], gN[i], HN[i])) { changed(fc[i]); }
                }
            }
        }
        for (const label c : offering) { isNew[c] = false; }
        for (const label c : newCells) { isListed[c] = false; }
        for (const label f : faces) { onList[f] = false; }
        const label nChanged = returnReduce(newCells.size(), sumOp<label>());
        ++nSweeps_;
        if (nChanged == 0 && sweep > 0) { break; }
    }
    // 3. the result
    points_.setSize(nC); points_ = Zero;
    inBand_.setSize(nC); inBand_ = false;
    nBand_ = 0; nNoConv_ = 0; nTrust_ = 0;
    scalar mSum = 0, mMax = 0;
    forAll(C, c)
    {
        if (status[c] == 1)
        {
            // the point as cell centre + offset, the form that the sampler
            // of item 71 used (bit identity with the replay)
            const vector delta(xP[c] - C[c]);
            points_[c] = C[c] + delta; inBand_[c] = true; ++nBand_;
            mSum += curM[c]; mMax = max(mMax, curM[c]);
        }
        else if (status[c] == 3) { ++nNoConv_; }
        else if (status[c] == 4) { ++nTrust_; }
    }
    reduce(nBand_, sumOp<label>()); reduce(nNoConv_, sumOp<label>());
    reduce(nTrust_, sumOp<label>()); reduce(locSrc, sumOp<label>());
    reduce(locSrcBad, sumOp<label>());
    reduce(mSum, sumOp<scalar>()); reduce(mMax, maxOp<scalar>());
    nSrc_ = locSrc; nSrcBad_ = locSrcBad;
    mMean_ = mSum/max(nBand_, 1)/hExt; mMax_ = mMax/hExt;
}


void Foam::interfaceCellQuadricLocator::report(Ostream& os) const
{
    os  << "foot interface: " << nSrc_ << " interface cells ("
        << nSrcBad_ << " without a quadratic), " << nSweeps_ << " sweeps, band cells without a closest point: "
        << nNoConv_ << " not converged, " << nTrust_ << " outside the trust radius; distance of the closest point"
        << " to the centre of its interface cell: mean " << mMean_ << " h, largest " << mMax_ << " h";
}

// ************************************************************************* //
