/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceBandRebuildFarField.H"
#include "interfaceCellLayers.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceBandRebuildFarField, 0);
    addToRunTimeSelectionTable
    (
        slFarField,
        slInterfaceBandRebuildFarField,
        Mesh
    );

    //- True if the centre a is first in (x, y, z)
    static inline bool firstInXYZ(const point& a, const point& b)
    {
        if (a.x() != b.x()) { return a.x() < b.x(); }
        if (a.y() != b.y()) { return a.y() < b.y(); }
        return a.z() < b.z();
    }
}


Foam::slInterfaceBandRebuildFarField::slInterfaceBandRebuildFarField
(
    const fvMesh& mesh
)
:
    slFarField(mesh),
    bandLayers_(6),
    shellLayers_(3),
    keepFar_(false),
    signOnly_(false),
    birthOnly_(false),
    fit_(),
    lastLayer_(),
    last_()
{
    const dictionary sl
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
    );
    bandLayers_ = sl.getOrDefault<label>("farFieldBandLayers", 6);
    shellLayers_ = sl.getOrDefault<label>("farFieldShellLayers", 3);
    const word outside(sl.getOrDefault<word>("farFieldOutside", "rebuilt"));
    if
    (
        outside != "rebuilt" && outside != "kept" && outside != "signGuard"
     && outside != "birthGuard"
    )
    {
        FatalIOErrorInFunction(sl)
            << "farFieldOutside must be rebuilt, kept, signGuard or"
            << " birthGuard, not " << outside << exit(FatalIOError);
    }
    birthOnly_ = (outside == "birthGuard");
    keepFar_ = (outside == "kept");
    signOnly_ = (outside == "signGuard");
    if (bandLayers_ < 1 || shellLayers_ < 1)
    {
        FatalIOErrorInFunction(sl)
            << "farFieldBandLayers and farFieldShellLayers must be at least 1"
            << exit(FatalIOError);
    }
    if (mesh.dynamic())
    {
        FatalIOErrorInFunction(sl)
            << "farField interfaceBandRebuild is for a static mesh with cells"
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
    Info<< "slFarField interfaceBandRebuild: band of " << bandLayers_
        << " layers; psi outside is the quadratic of the nearest cell of the"
        << " layer " << bandLayers_ - 1
        << (keepFar_ ? word(" in a shell of ") + Foam::name(shellLayers_)
              + " layers, psi beyond it kept" : word(" in every cell"))
        << (signOnly_ ? " (signGuard: only where the transported psi has"
              " the other sign than its owner)" : "")
        << endl;
}


void Foam::slInterfaceBandRebuildFarField::apply(volScalarField& psiF)
{
    const fvMesh& mesh = mesh_;
    scalarField& psi = psiF.primitiveFieldRef();

    if (birthOnly_)
    {
        // A cell that was outside the band BEFORE the transport of this step
        // and has changed its sign in the step takes its psi back: an
        // interface moves by less than one cell in a step, so this sign
        // change is the birth of a piece away from every interface.
        label nBirth = 0, nOut = 0;
        if (lastLayer_.size() == mesh.nCells())
        {
            forAll(psi, c)
            {
                if (lastLayer_[c] >= 0) { continue; }
                ++nOut;
                if ((psi[c] > 0) != (last_[c] > 0)) { psi[c] = last_[c]; ++nBirth; }
            }
            psiF.correctBoundaryConditions();
        }
        lastLayer_ = interfaceCellLayers(psiF, bandLayers_);
        last_ = psi;
        reduce(nBirth, sumOp<label>());
        reduce(nOut, sumOp<label>());
        Info<< "interfaceBandRebuild birthGuard: " << nOut
            << " cells outside the band of the last step, " << nBirth
            << " of them changed their sign in this step and took their psi"
            << " back" << endl;
        return;
    }
    const vectorField& C = mesh.C().primitiveField();
    const label nCells = mesh.nCells();
    const label ownerLayer = bandLayers_ - 1;
    // `rebuilt`: every cell outside the band has a layer (the count of the
    // layers ends when no cell is left)
    const label lastLayer =
        keepFar_ ? bandLayers_ + shellLayers_ : labelMax/2;

    const labelList layer(interfaceCellLayers(psiF, lastLayer));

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
    tmp<volVectorField> tXo(newField("bandRebuildXo"));
    tmp<volVectorField> tSo(newField("bandRebuildSo"));
    tmp<volVectorField> tGo(newField("bandRebuildGo"));
    tmp<volVectorField> tHd(newField("bandRebuildHd"));
    tmp<volVectorField> tHo(newField("bandRebuildHo"));
    volVectorField& Xo = tXo.ref();
    volVectorField& So = tSo.ref();
    volVectorField& Go = tGo.ref();
    volVectorField& Hd = tHd.ref();
    volVectorField& Ho = tHo.ref();

    label nOwner = 0, nOwnerBad = 0;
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
        ++nOwner;
    }

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // A cell of the layers bandLayers .. lastLayer takes the nearest owner of
    // its face neighbours. Jacobi: a sweep reads the state of the sweep before.
    auto takes = [&](const label c) -> bool
    {
        return layer[c] >= bandLayers_ && layer[c] <= lastLayer;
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
        return firstInXYZ(xo, xoOld) && xo != xoOld;
    };

    // In place (Gauss-Seidel), forward and backward over the internal faces,
    // then one exchange over the processor faces; repeated until no rank
    // changes a cell. A cell only ever takes a nearer owner (ties by
    // (x, y, z)), so the result is the fixed point of the rule and does not
    // depend on the order of the cells or on the decomposition.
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

    // The values: shell cells from their owner, far cells from the last step.
    label nBand = 0, nShell = 0, nNoOwner = 0, nGuard = 0, nFar = 0;
    const bool hasLast = (last_.size() == nCells);
    forAll(layer, c)
    {
        if (layer[c] >= 0 && layer[c] <= bandLayers_) { ++nBand; continue; }
        if (layer[c] > bandLayers_)
        {
            const vector& s = So[c];
            if (s.x() < 0.5) { ++nNoOwner; continue; }
            const vector d(C[c] - Xo[c]);
            const vector& g = Go[c];
            const vector& hd = Hd[c];
            const vector& ho = Ho[c];
            const scalar quad =
                hd.x()*d.x()*d.x() + hd.y()*d.y()*d.y() + hd.z()*d.z()*d.z()
              + 2*(ho.x()*d.x()*d.y() + ho.y()*d.x()*d.z() + ho.z()*d.y()*d.z());
            if (signOnly_)
            {
                // the transported psi stays, unless it has the other sign
                // than the psi of its owner: a zero crossing outside the band
                if ((psi[c] > 0) != (s.y() > 0)) { psi[c] = s.y(); ++nGuard; }
                ++nShell;
                continue;
            }
            scalar v = s.y() + (g & d) + 0.5*quad;
            if ((v > 0) != (s.y() > 0)) { v = s.y(); ++nGuard; }
            psi[c] = v;
            ++nShell;
            continue;
        }
        ++nFar;
        if (hasLast) { psi[c] = last_[c]; }
    }
    psiF.correctBoundaryConditions();
    if (keepFar_) { last_ = psi; }

    reduce(nBand, sumOp<label>());
    reduce(nShell, sumOp<label>());
    reduce(nNoOwner, sumOp<label>());
    reduce(nGuard, sumOp<label>());
    reduce(nFar, sumOp<label>());
    reduce(nOwner, sumOp<label>());
    reduce(nOwnerBad, sumOp<label>());
    Info<< "interfaceBandRebuild: " << nBand << " band cells, " << nShell
        << " cells outside rebuilt from " << nOwner << " owners in " << nSweeps
        << " sweeps, " << nGuard << " with the sign guard, " << nNoOwner
        << " cells outside without an owner, " << nOwnerBad
        << " owners without a quadratic, " << nFar << " cells kept" << endl;
}

// ************************************************************************* //
