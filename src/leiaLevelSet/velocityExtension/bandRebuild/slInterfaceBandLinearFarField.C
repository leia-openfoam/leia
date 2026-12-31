/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceBandLinearFarField.H"
#include "interfaceCellLayers.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "cpuTime.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceBandLinearFarField, 0);
    addToRunTimeSelectionTable
    (
        slFarField,
        slInterfaceBandLinearFarField,
        Mesh
    );

    //- True if the centre a is first in (x, y, z)
    static inline bool linearFirstInXYZ(const point& a, const point& b)
    {
        if (a.x() != b.x()) { return a.x() < b.x(); }
        if (a.y() != b.y()) { return a.y() < b.y(); }
        return a.z() < b.z();
    }
}


Foam::slInterfaceBandLinearFarField::slInterfaceBandLinearFarField
(
    const fvMesh& mesh
)
:
    slFarField(mesh),
    bandLayers_(6),
    order_(1),
    fit_(),
    lastLayer_(),
    cpuSum_(0),
    nCalls_(0)
{
    const dictionary sl
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
    );
    bandLayers_ = sl.getOrDefault<label>("farFieldBandLayers", 6);
    order_ = sl.getOrDefault<label>("farFieldOrder", 1);
    if (bandLayers_ < 1 || (order_ != 1 && order_ != 2))
    {
        FatalIOErrorInFunction(sl)
            << "farFieldBandLayers must be at least 1 and farFieldOrder 1 or 2"
            << exit(FatalIOError);
    }
    if (mesh.dynamic())
    {
        FatalIOErrorInFunction(sl)
            << "farField interfaceBandLinear is for a static mesh with cells"
            << " of one size (the layers are counted in cells)."
            << exit(FatalIOError);
    }
    fit_.reset
    (
        slReconstruction::New
        (
            mesh,
            sl.getOrDefault<word>
            (
                "farFieldFit",
                "cubicLatticeQuadraticWeightedLeastSquares"
            )
        ).ptr()
    );
    if (!fit_->providesFitDerivatives())
    {
        FatalIOErrorInFunction(sl)
            << "farFieldFit must give the gradient and the Hessian of the fit"
            << exit(FatalIOError);
    }
    Info<< "slFarField interfaceBandLinear: band of " << bandLayers_
        << " layers; psi outside continues the nearest cell of the layer "
        << bandLayers_ - 1 << " with its slope, order " << order_
        << ", and is never nearer to zero than that cell" << endl;
}


void Foam::slInterfaceBandLinearFarField::apply(volScalarField& psiF)
{
    const fvMesh& mesh = mesh_;
    scalarField& psi = psiF.primitiveFieldRef();
    const vectorField& C = mesh.C().primitiveField();
    const label nCells = mesh.nCells();
    const label ownerLayer = bandLayers_ - 1;
    cpuTime timer;

    // every cell outside the band has a layer (the count ends when no cell
    // is left)
    const labelList layer(interfaceCellLayers(psiF, labelMax/2));

    label nBorn = 0;
    const bool hasLast = (lastLayer_.size() == nCells);
    forAll(layer, c)
    {
        if (layer[c] == 0 && hasLast && lastLayer_[c] > bandLayers_) { ++nBorn; }
    }
    lastLayer_ = layer;

    // The quadratics of the owners. Collective.
    fit_->update(psiF);

    auto newField = [&](const word& name)
    {
        return tmp<volVectorField>::New
        (
            IOobject
            (
                name, mesh.time().timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh,
            dimensionedVector(dimless, Zero),
            zeroGradientFvPatchVectorField::typeName
        );
    };
    // per cell: the owner's centre, (has owner, psi_o, unused), g_o, and H_o
    // in two vectors; they travel over the processor faces as cell fields
    tmp<volVectorField> tXo(newField("bandLinearXo"));
    tmp<volVectorField> tSo(newField("bandLinearSo"));
    tmp<volVectorField> tGo(newField("bandLinearGo"));
    tmp<volVectorField> tHd(newField("bandLinearHd"));
    tmp<volVectorField> tHo(newField("bandLinearHo"));
    volVectorField& Xo = tXo.ref();
    volVectorField& So = tSo.ref();
    volVectorField& Go = tGo.ref();
    volVectorField& Hd = tHd.ref();
    volVectorField& Ho = tHo.ref();

    label nOwner = 0, nOwnerBad = 0;
    scalar gMinOwner = GREAT;
    forAll(layer, c)
    {
        if (layer[c] != ownerLayer) { continue; }
        vector g(Zero);
        symmTensor H(Zero);
        if (fit_->fitDerivatives(c, g, H) < 2) { ++nOwnerBad; continue; }
        Xo[c] = C[c];
        So[c] = vector(1, psi[c], 0);
        Go[c] = g;
        Hd[c] = vector(H.xx(), H.yy(), H.zz());
        Ho[c] = vector(H.xy(), H.xz(), H.yz());
        gMinOwner = min(gMinOwner, mag(g));
        ++nOwner;
    }

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // A cell of the layers bandLayers and beyond takes the nearest owner of
    // its face neighbours (the sweep of slInterfaceBandRebuildFarField).
    auto takes = [&](const label c) -> bool
    {
        return layer[c] >= bandLayers_;
    };
    auto better = [&]
    (
        const label c, const vector& xo, const bool has, const vector& xoOld
    ) -> bool
    {
        const scalar dNew = magSqr(xo - C[c]);
        if (!has) { return true; }
        const scalar dOld = magSqr(xoOld - C[c]);
        if (dNew < dOld*(1 - 1e-12)) { return true; }
        if (dNew > dOld*(1 + 1e-12)) { return false; }
        return linearFirstInXYZ(xo, xoOld) && xo != xoOld;
    };
    vectorField& xo = Xo.primitiveFieldRef();
    vectorField& so = So.primitiveFieldRef();
    vectorField& go = Go.primitiveFieldRef();
    vectorField& hd = Hd.primitiveFieldRef();
    vectorField& ho = Ho.primitiveFieldRef();
    label nChanged = 0;
    auto offer = [&]
    (
        const label c,
        const vector& x, const vector& s, const vector& g,
        const vector& d, const vector& o
    )
    {
        if (s.x() < 0.5 || !takes(c)) { return; }
        if (better(c, x, so[c].x() > 0.5, xo[c]))
        {
            xo[c] = x; so[c] = s; go[c] = g; hd[c] = d; ho[c] = o;
            ++nChanged;
        }
    };
    auto pair = [&](const label f)
    {
        const label a = own[f], b = nei[f];
        // copies: an offer may overwrite the giver in the same call
        const vector xa(xo[a]), sa(so[a]), ga(go[a]), da(hd[a]), oa(ho[a]);
        offer(a, xo[b], so[b], go[b], hd[b], ho[b]);
        offer(b, xa, sa, ga, da, oa);
    };

    label nSweeps = 0;
    const label maxSweeps = 10000;
    while (nSweeps < maxSweeps)
    {
        ++nSweeps;
        Xo.correctBoundaryConditions();
        So.correctBoundaryConditions();
        Go.correctBoundaryConditions();
        Hd.correctBoundaryConditions();
        Ho.correctBoundaryConditions();

        label nRound = 0;
        nChanged = 0;
        forAll(Xo.boundaryField(), pi)
        {
            const fvPatchVectorField& px = Xo.boundaryField()[pi];
            if (!px.coupled()) { continue; }
            const vectorField nx(px.patchNeighbourField());
            const vectorField ns(So.boundaryField()[pi].patchNeighbourField());
            const vectorField ng(Go.boundaryField()[pi].patchNeighbourField());
            const vectorField nd(Hd.boundaryField()[pi].patchNeighbourField());
            const vectorField no(Ho.boundaryField()[pi].patchNeighbourField());
            const labelUList& fc = px.patch().faceCells();
            forAll(fc, i) { offer(fc[i], nx[i], ns[i], ng[i], nd[i], no[i]); }
        }
        nRound += nChanged;
        for (label pass = 0; pass < 1000; ++pass)
        {
            nChanged = 0;
            forAll(nei, f) { pair(f); }
            forAllReverse(nei, f) { pair(f); }
            nRound += nChanged;
            if (!nChanged) { break; }
        }
        if (!returnReduce(nRound, sumOp<label>())) { break; }
    }

    // The values outside the band.
    label nBand = 0, nOut = 0, nNoOwner = 0, nFallback = 0, nBroken = 0;
    label nSign = 0, nFirst = 0, nEdge = 0, nInner = 0;
    scalar dMax = 0, sumFirst = 0, sumEdge = 0, sumInner = 0;
    scalar outAbsMinBefore = GREAT, outAbsMinAfter = GREAT;
    forAll(layer, c)
    {
        if (layer[c] <= bandLayers_)
        {
            ++nBand;
            if (layer[c] == bandLayers_) { sumEdge += mag(psi[c]); ++nEdge; }
            if (layer[c] == ownerLayer) { sumInner += mag(psi[c]); ++nInner; }
            continue;
        }
        ++nOut;
        outAbsMinBefore = min(outAbsMinBefore, mag(psi[c]));
        const vector& sv = so[c];
        if (sv.x() < 0.5) { ++nNoOwner; continue; }
        const scalar po = sv.y();
        const scalar s = (po > 0) ? 1 : -1;
        const vector r(C[c] - xo[c]);
        const scalar d = mag(r);
        const vector& g = go[c];
        const vector& a = hd[c];
        const vector& b = ho[c];
        // H r and r.H.r
        const vector Hr
        (
            a.x()*r.x() + b.x()*r.y() + b.y()*r.z(),
            b.x()*r.x() + a.y()*r.y() + b.z()*r.z(),
            b.y()*r.x() + b.z()*r.y() + a.z()*r.z()
        );
        const scalar lin1 = s*mag(g)*d;
        scalar v = po + lin1;
        if (order_ == 2)
        {
            const scalar inc = (g & r) + 0.5*(Hr & r);
            if (s*((g + Hr) & r) >= 0 && s*inc >= 0) { v = po + inc; }
            else { ++nFallback; }
        }
        if (mag(v) < mag(po) || (v > 0) != (po > 0)) { ++nBroken; v = po; }
        if ((v > 0) != (psi[c] > 0)) { ++nSign; }
        if (layer[c] == bandLayers_ + 1)
        {
            sumFirst += mag(v - psi[c]);
            ++nFirst;
        }
        dMax = max(dMax, d);
        outAbsMinAfter = min(outAbsMinAfter, mag(v));
        psi[c] = v;
    }
    psiF.correctBoundaryConditions();

    reduce(nBand, sumOp<label>());
    reduce(nOut, sumOp<label>());
    reduce(nNoOwner, sumOp<label>());
    reduce(nFallback, sumOp<label>());
    reduce(nBroken, sumOp<label>());
    reduce(nSign, sumOp<label>());
    reduce(nFirst, sumOp<label>());
    reduce(nEdge, sumOp<label>());
    reduce(nInner, sumOp<label>());
    reduce(nOwner, sumOp<label>());
    reduce(nOwnerBad, sumOp<label>());
    reduce(nBorn, sumOp<label>());
    reduce(dMax, maxOp<scalar>());
    reduce(gMinOwner, minOp<scalar>());
    reduce(sumFirst, sumOp<scalar>());
    reduce(sumEdge, sumOp<scalar>());
    reduce(sumInner, sumOp<scalar>());
    reduce(outAbsMinBefore, minOp<scalar>());
    reduce(outAbsMinAfter, minOp<scalar>());
    scalar cpu = timer.cpuTimeIncrement();
    reduce(cpu, sumOp<scalar>());
    cpuSum_ += cpu;
    ++nCalls_;
    const scalar perLayer =
        mag(sumEdge/max(nEdge, 1) - sumInner/max(nInner, 1));

    Info<< "interfaceBandLinear: " << nBand << " band cells, " << nOut
        << " cells outside continued from " << nOwner << " owners in "
        << nSweeps << " sweeps, order " << order_ << ": " << nFallback
        << " back to order 1, " << nBroken << " cells against the bound, "
        << nNoOwner << " cells without an owner, " << nOwnerBad
        << " owners without a quadratic, " << nSign
        << " cells changed their sign; smallest |g_o| " << gMinOwner
        << ", largest d " << dMax << "; smallest |psi| outside before "
        << outAbsMinBefore << " after " << outAbsMinAfter
        << "; mismatch in the first layer outside "
        << (sumFirst/max(nFirst, 1))/max(perLayer, VSMALL) << " layers ("
        << nFirst << " cells); " << nBorn
        << " cells of layer 0 born outside the last band; CPU " << cpu
        << " s, sum " << cpuSum_ << " s in " << nCalls_ << " calls" << endl;
}

// ************************************************************************* //
