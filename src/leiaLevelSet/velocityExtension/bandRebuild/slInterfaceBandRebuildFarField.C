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
    fit_(),
    last_()
{
    const dictionary sl
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
    );
    bandLayers_ = sl.getOrDefault<label>("farFieldBandLayers", 6);
    shellLayers_ = sl.getOrDefault<label>("farFieldShellLayers", 3);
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
        << " layers, shell of " << shellLayers_
        << " layers rebuilt from the quadratics of the layer "
        << bandLayers_ - 1 << ", psi outside kept" << endl;
}


void Foam::slInterfaceBandRebuildFarField::apply(volScalarField& psiF)
{
    const fvMesh& mesh = mesh_;
    scalarField& psi = psiF.primitiveFieldRef();
    const vectorField& C = mesh.C().primitiveField();
    const label nCells = mesh.nCells();
    const label ownerLayer = bandLayers_ - 1;
    const label lastLayer = bandLayers_ + shellLayers_;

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

    label nSweeps = 0;
    const label maxSweeps = 3*(shellLayers_ + 2) + 4;
    while (nSweeps < maxSweeps)
    {
        ++nSweeps;
        Xo.correctBoundaryConditions();
        So.correctBoundaryConditions();
        Go.correctBoundaryConditions();
        Hd.correctBoundaryConditions();
        Ho.correctBoundaryConditions();

        const vectorField xo0(Xo.primitiveField());
        const vectorField so0(So.primitiveField());
        const vectorField go0(Go.primitiveField());
        const vectorField hd0(Hd.primitiveField());
        const vectorField ho0(Ho.primitiveField());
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
        forAll(nei, f)
        {
            const label a = own[f], b = nei[f];
            offer(a, xo0[b], so0[b], go0[b], hd0[b], ho0[b]);
            offer(b, xo0[a], so0[a], go0[a], hd0[a], ho0[a]);
        }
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
        if (!returnReduce(nChanged, sumOp<label>())) { break; }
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
    last_ = psi;

    reduce(nBand, sumOp<label>());
    reduce(nShell, sumOp<label>());
    reduce(nNoOwner, sumOp<label>());
    reduce(nGuard, sumOp<label>());
    reduce(nFar, sumOp<label>());
    reduce(nOwner, sumOp<label>());
    reduce(nOwnerBad, sumOp<label>());
    Info<< "interfaceBandRebuild: " << nBand << " band cells, " << nShell
        << " shell cells rebuilt from " << nOwner << " owners in " << nSweeps
        << " sweeps, " << nGuard << " with the sign guard, " << nNoOwner
        << " shell cells without an owner, " << nOwnerBad
        << " owners without a quadratic, " << nFar << " cells kept" << endl;
}

// ************************************************************************* //
