/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeHessianConvexReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "PstreamBuffers.H"

#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeHessianConvexReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeHessianConvexReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeHessianConvexReconstruction::
cubicLatticeHessianConvexReconstruction(const fvMesh& mesh)
:
    cubicLatticeHessianTrilinearReconstruction(mesh),
    stProc_(),
    stCell_(),
    haveOwner_(false),
    hStar_(),
    sStar_(),
    haveStar_(),
    nUse_(0),
    nParent_(0),
    nCand_(0),
    nLocalK_(0),
    nRemoteK_(0),
    nMissing_(0)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeHessianConvexReconstruction::interpolateAtCell
(
    const label k,
    const point& x0,
    const tensor& L,
    const vector& u,
    symmTensor& H
) const
{
    H = Zero;
    if (stHessOk_.size() != mesh_.nCells()) { return false; }
    const label n = stencilSize(k);
    const label Lk = cellLevelOf(k);
    const scalar hk = latticeSize(cellLattice(k));
    if (n < 1 || hk < VSMALL) { return false; }

    scalar wSum = 0;
    for (label ia = 0; ia < 2; ++ia)
    for (label ib = 0; ib < 2; ++ib)
    for (label id = 0; id < 2; ++id)
    {
        const scalar w =
            (ia ? u.x() : 1 - u.x())
           *(ib ? u.y() : 1 - u.y())
           *(id ? u.z() : 1 - u.z());
        if (w == 0) { continue; }
        const point corner(x0 + (vector(ia, ib, id) & L));
        bool found = false;
        for (label i = 0; i < n && !found; ++i)
        {
            if (i > 0 && stencilIsBoundaryFace(k, i)) { continue; }
            if (i > 0 && label(stencilLevel(k, i) + 0.5) != Lk) { continue; }
            if (mag(stencilC(k, i) - corner) > 0.05*hk) { continue; }
            const label r = rawEntry(k, i);
            if (stHessOk_[k][r] < 0.5) { return false; }
            H += w*stHess_[k][r];
            wSum += w;
            found = true;
        }
        if (!found) { return false; }
    }
    return mag(wSum - 1) < 1e-10;
}


Foam::scalar Foam::cubicLatticeHessianConvexReconstruction::latticeSize
(
    const tensor& L
) const
{
    for (direction j = 0; j < 3; ++j)
    {
        if (latticeDirSolved(L, j)) { return mag(L.row(j)); }
    }
    return 0;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeHessianConvexReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeHessianTrilinearReconstruction::update(psiOld);

    // Report the previous update. Every rank calls every reduction.
    {
        const label nU = returnReduce(nUse_, sumOp<label>());
        const label nP = returnReduce(nParent_, sumOp<label>());
        const label nC = returnReduce(nCand_, sumOp<label>());
        const label nL = returnReduce(nLocalK_, sumOp<label>());
        const label nR = returnReduce(nRemoteK_, sumOp<label>());
        const label nM = returnReduce(nMissing_, sumOp<label>());
        if (nU + nP > 0)
        {
            Info<< "cubicLatticeHessianConvex: " << nU << " of " << (nU + nP)
                << " foot-point curvatures from the convex cache, " << nP
                << " from the parent; cache of the last update: " << nC
                << " candidate cells, " << nL << " with a local and " << nR
                << " with a remote evaluating cell, " << nM << " without H*"
                << endl;
        }
    }
    nUse_ = nParent_ = nCand_ = nLocalK_ = nRemoteK_ = nMissing_ = 0;

    // Owner rank and local label of every stencil entry (one collect each).
    // They belong to the mesh, as the centres of the stencil do (haveCentres_).
    if (!haveOwner_)
    {
        haveOwner_ = true;
        volScalarField procF
        (
            IOobject("slHessianConvexProc", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_,
            dimensionedScalar(dimless, scalar(Pstream::myProcNo())),
            zeroGradientFvPatchScalarField::typeName
        );
        volScalarField cellF
        (
            IOobject("slHessianConvexCell", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_,
            dimensionedScalar(dimless, Zero),
            zeroGradientFvPatchScalarField::typeName
        );
        scalarField& cIn = cellF.primitiveFieldRef();
        forAll(cIn, c) { cIn[c] = scalar(c); }
        procF.correctBoundaryConditions();
        cellF.correctBoundaryConditions();
        stencil_.collectData(procF, stProc_);
        stencil_.collectData(cellF, stCell_);
    }

    const label nC = mesh_.nCells();
    hStar_.setSize(nC);
    sStar_.setSize(nC);
    haveStar_.setSize(nC);
    haveStar_ = false;

    const label nProcs = Pstream::nProcs();
    const label myProc = Pstream::myProcNo();
    List<DynamicList<label>> sendK(nProcs), sendC(nProcs);
    List<DynamicList<point>> sendX0(nProcs);
    List<DynamicList<tensor>> sendL(nProcs);
    List<DynamicList<vector>> sendU(nProcs);

    const vectorField& C = mesh_.C().primitiveField();

    for (label c = 0; c < nC; ++c)
    {
        if (hessOk_[c] < 0.5) { continue; }
        vector g;
        symmTensor Hc;
        if (fitDerivatives(c, g, Hc) != 2) { continue; }
        const tensor& L = cellLattice(c);
        const scalar h = latticeSize(L);
        const scalar psiC = stencilPsi_[c][0];
        if (mag(psiC) > 3*h*mag(g)) { continue; }

        vector s(Zero), gF(Zero);
        symmTensor Hf(Zero);
        if (!footPoint(c, vector::zero, 0.0, s, gF, Hf)) { continue; }
        ++nCand_;
        sStar_[c] = s;

        const tensor invL(inv(L));
        vector xs(s & invL);
        for (direction j = 0; j < 3; ++j)
        {
            if (!latticeDirSolved(L, j)) { xs[j] = 0; }
        }
        vector lo(Zero), u(Zero), kk(Zero);
        bool inRange = true;
        for (direction j = 0; j < 3; ++j)
        {
            const scalar f = std::floor(xs[j]);
            if (f < -2 || f > 1) { inRange = false; }
            lo[j] = f;
            u[j] = xs[j] - f;
            kk[j] = (f >= 0) ? f : f + 1;   // the corner closest to c
        }
        if (!inRange) { ++nMissing_; continue; }

        // the stencil entry of c at the offset kk
        const point xk(C[c] + (kk & L));
        const label Lc = cellLevelOf(c);
        const label n = stencilSize(c);
        label iK = -1;
        for (label i = 0; i < n; ++i)
        {
            if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
            if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
            if (mag(stencilC(c, i) - xk) < 0.05*h) { iK = i; break; }
        }
        if (iK < 0) { ++nMissing_; continue; }

        const point x0(C[c] + (lo & L));
        const label r = rawEntry(c, iK);
        const label g0 = stencil_.stencil()[c][r];
        if (g0 < nC)
        {
            ++nLocalK_;
            symmTensor Hs;
            if (interpolateAtCell(g0, x0, L, u, Hs))
            {
                hStar_[c] = Hs;
                haveStar_[c] = true;
            }
            else
            {
                ++nMissing_;
            }
        }
        else
        {
            const label proci = label(stProc_[c][r] + 0.5);
            const label kl = label(stCell_[c][r] + 0.5);
            if (proci == myProc || proci < 0 || proci >= nProcs)
            {
                ++nMissing_;
                continue;
            }
            ++nRemoteK_;
            sendK[proci].append(kl);
            sendC[proci].append(c);
            sendX0[proci].append(x0);
            sendL[proci].append(L);
            sendU[proci].append(u);
        }
    }

    if (!Pstream::parRun()) { return; }

    // Exchange 1: the queries to the owners of k. Every rank calls
    // finishedSends, also without queries.
    PstreamBuffers qBufs(UPstream::commsTypes::nonBlocking);
    for (label proci = 0; proci < nProcs; ++proci)
    {
        if (proci == myProc || sendK[proci].empty()) { continue; }
        UOPstream os(proci, qBufs);
        os << labelList(sendK[proci]) << List<point>(sendX0[proci])
           << List<tensor>(sendL[proci]) << List<vector>(sendU[proci]);
    }
    qBufs.finishedSends();

    List<List<symmTensor>> repH(nProcs);
    List<List<scalar>> repOk(nProcs);
    for (label proci = 0; proci < nProcs; ++proci)
    {
        if (proci == myProc || !qBufs.recvDataCount(proci)) { continue; }
        UIPstream is(proci, qBufs);
        labelList k;
        List<point> x0;
        List<tensor> L;
        List<vector> u;
        is >> k >> x0 >> L >> u;
        repH[proci].setSize(k.size());
        repOk[proci].setSize(k.size());
        forAll(k, q)
        {
            symmTensor Hs(Zero);
            const bool okq =
                k[q] >= 0 && k[q] < nC
             && interpolateAtCell(k[q], x0[q], L[q], u[q], Hs);
            repH[proci][q] = Hs;
            repOk[proci][q] = okq ? 1 : 0;
        }
    }

    // Exchange 2: the interpolated Hessians back to the asking ranks.
    PstreamBuffers rBufs(UPstream::commsTypes::nonBlocking);
    for (label proci = 0; proci < nProcs; ++proci)
    {
        if (proci == myProc || repH[proci].empty()) { continue; }
        UOPstream os(proci, rBufs);
        os << repH[proci] << repOk[proci];
    }
    rBufs.finishedSends();

    for (label proci = 0; proci < nProcs; ++proci)
    {
        if (proci == myProc || !rBufs.recvDataCount(proci)) { continue; }
        UIPstream is(proci, rBufs);
        List<symmTensor> H;
        List<scalar> okL;
        is >> H >> okL;
        const DynamicList<label>& cs = sendC[proci];
        if (H.size() != cs.size())
        {
            FatalErrorInFunction
                << "reply of rank " << proci << " has " << H.size()
                << " entries for " << cs.size() << " queries"
                << abort(FatalError);
        }
        forAll(cs, q)
        {
            if (okL[q] > 0.5)
            {
                hStar_[cs[q]] = H[q];
                haveStar_[cs[q]] = true;
            }
            else
            {
                ++nMissing_;
            }
        }
    }
}


Foam::scalar
Foam::cubicLatticeHessianConvexReconstruction::curvatureAtFootPoint
(
    const label c,
    const point& p,
    bool& ok
) const
{
    const point& xc = mesh_.C()[c];
    const scalar h = latticeSize(cellLattice(c));
    if
    (
        haveStar_.size() != mesh_.nCells()
     || !haveStar_[c]
     || mag(p - xc) > 1e-12*max(h, VSMALL)
    )
    {
        ++nParent_;
        return cubicLatticeHessianTrilinearReconstruction::curvatureAtFootPoint
        (
            c, p, ok
        );
    }

    vector s(Zero), gF(Zero);
    symmTensor Hf(Zero);
    ok = footPoint(c, p - xc, 0.0, s, gF, Hf);
    if (!ok) { return 0; }
    if (mag(s - sStar_[c]) > 1e-9*h)
    {
        ++nParent_;
        return cubicLatticeHessianTrilinearReconstruction::curvatureAtFootPoint
        (
            c, p, ok
        );
    }
    ++nUse_;
    return kappaOf(gF, hStar_[c]);
}

// ************************************************************************* //
