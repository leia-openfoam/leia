/*---------------------------------------------------------------------------*\
    leia :: davof :: isoAdvectorScheme (see isoAdvectorScheme.H)
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
-------------------------------------------------------------------------------
License
    This file is part of leia, which is free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    leia is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with leia.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "isoAdvectorScheme.H"
#include "davof.H"
#include "cutFacePLIC.H"
#include "syncTools.H"
#include "profiling.H"
#include "bitSet.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(isoAdvectorScheme, 0);
    addToRunTimeSelectionTable
    (
        davofAdvectionScheme,
        isoAdvectorScheme,
        components
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::isoAdvectorScheme::isoAdvectorScheme
(
    volScalarField& alpha1,
    const surfaceScalarField& phi,
    const volVectorField& U
)
:
    davofAdvectionScheme(typeName, alpha1, phi, U),
    iso_(alpha1, phi, U),
    davofPtr_(nullptr),
    predictor_(modelDict().getOrDefault<word>("faceFractionPredictor", "planes"))
{
    if (predictor_ != "planes" && predictor_ != "interpolate")
    {
        FatalErrorInFunction
            << "faceFractionPredictor " << predictor_ << ": planes | interpolate"
            << exit(FatalError);
    }
    Info<< "isoAdvector: OpenFOAM's isoAdvection (libgeometricVoF) with the"
        << " reconstruction scheme " << iso_.surf().type() << endl;
    advectDiag_ = modelDict().getOrDefault<bool>("advectDiag", false);
    if (advectDiag_)
    {
        Info<< "isoAdvector: advectDiag on" << endl;
    }
    const word fluxIntegration
    (
        modelDict().getOrDefault<word>("isoFluxIntegration", "openfoam")
    );
    if (fluxIntegration == "corrected")
    {
        correctedFace_.reset(new davofCutFaceAdvect(alpha1.mesh(), alpha1));
        Info<< "isoAdvector: isoFluxIntegration corrected (lines 287, 452"
            << " and 464 of OpenFOAM v2606's cutFaceAdvect.C, the triangle"
            << " path of non-planar faces)" << endl;
    }
    else if (fluxIntegration != "openfoam")
    {
        FatalErrorInFunction
            << "isoFluxIntegration " << fluxIntegration
            << ": openfoam | corrected" << exit(FatalError);
    }
    if (isA<reconstruction::davof>(iso_.surf()))
    {
        davofPtr_ = &refCast<reconstruction::davof>(iso_.surf());
        Info<< "isoAdvector: the DAVOF state's face fractions "
            << davofPtr_->alphaf().name()
            << " are set after every step from the translated planes of the"
            << " step's reconstruction (the upwind cell's plane; the"
            << " face-fraction corrector " << davofPtr_->faceFractionCorrector()
            << ")" << endl;
        if (predictor_ == "interpolate")
        {
            Info<< "isoAdvector: faceFractionPredictor interpolate (alpha_f from the new alpha on every face)" << endl;
        }
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::isoAdvectorScheme::predictFaceFractions()
{
    addProfilingInFunction(geometricVoF);
    const fvMesh& mesh = alpha1_.mesh();
    reconstruction::davof& dv = *davofPtr_;
    surfaceScalarField& af = dv.alphaf();
    // the planes and the interface cells of the step's reconstruction
    // (isoAdvection reconstructs at the start of advect; nothing has
    // reconstructed since)
    const vectorField& nrm = dv.normal().primitiveField();
    const vectorField& ctr = dv.centre().primitiveField();
    const boolList& ic = dv.interfaceCell();
    const vectorField& Uc = U_.primitiveField();
    const scalarField& aIn = alpha1_.primitiveField();
    const scalarField& phiIn = phi_.primitiveField();
    const vectorField& Sf = mesh.faceAreas();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const label nInt = mesh.nInternalFaces();
    const label nBnd = mesh.nBoundaryFaces();
    const scalar dt = mesh.time().deltaTValue();
    if (ic.size() != mesh.nCells()) return;
    if (predictor_ == "interpolate")
    {
        scalarField& afI = af.primitiveFieldRef();
        for (label facei = 0; facei < nInt; ++facei)
        {
            afI[facei] =
                min(max(0.5*(aIn[own[facei]] + aIn[nei[facei]]), scalar(0)), scalar(1));
        }
        scalarField aOwn(nBnd);
        for (label bfi = 0; bfi < nBnd; ++bfi)
        {
            aOwn[bfi] = aIn[own[nInt + bfi]];
        }
        scalarField aOther(aOwn);
        syncTools::swapBoundaryFaceList(mesh, aOther);
        const polyBoundaryMesh& pbmI = mesh.boundaryMesh();
        forAll(pbmI, patchi)
        {
            const polyPatch& pp = pbmI[patchi];
            fvsPatchScalarField& pf = af.boundaryFieldRef()[patchi];
            if (pf.size() != pp.size()) continue;
            forAll(pp, i)
            {
                const label bfi = pp.start() + i - nInt;
                const scalar v =
                    pp.coupled() ? 0.5*(aOwn[bfi] + aOther[bfi]) : aOwn[bfi];
                pf[i] = min(max(v, scalar(0)), scalar(1));
            }
        }
        return;
    }

    // the clip of a face by a plane translated by u dt (cutFacePLIC,
    // H. Scheufler, J. Roenby, J. Comput. Phys. 383 (2019) 1-23,
    // doi:10.1016/j.jcp.2019.01.009; the normal points into the liquid)
    cutFacePLIC cutF(mesh);
    // the UNIT normal (calcSubFace snaps |(x - base).n| < SMALL to zero,
    // davof.C inducedFaceFractions, 2026-11-10)
    auto clip = [&](const label facei, const vector& n, const point& c, const vector& u) -> scalar
    {
        cutF.calcSubFace(facei, n/mag(n), c + u*dt);
        return min(max(mag(cutF.subFaceArea())/mag(Sf[facei]), scalar(0)), scalar(1));
    };
    // the value of a face from the two cells (u the upwind one): u's
    // translated plane, else d's, else u's new alpha
    auto value = [&]
    (
        const label facei,
        const bool icU, const vector& nU, const point& cU, const vector& uU, const scalar aU,
        const bool icD, const vector& nD, const point& cD, const vector& uD
    ) -> scalar
    {
        if (icU && mag(nU) > 0) return clip(facei, nU, cU, uU);
        if (icD && mag(nD) > 0) return clip(facei, nD, cD, uD);
        return min(max(aU, scalar(0)), scalar(1));
    };

    label nPlane = 0, nAlpha = 0;
    scalarField& afIn = af.primitiveFieldRef();
    const DynamicField<label>& icLabels = dv.interfaceLabels();
    const cellList& cellFaces = mesh.cells();
    bitSet faceDone(mesh.nFaces());
    profilingTrigger pP1("predictFaceFractions::internal faces");
    for (const label celli : icLabels)
    {
        for (const label facei : cellFaces[celli])
        {
            if (facei >= nInt || !faceDone.set(facei)) continue;
            const label o = own[facei], n = nei[facei];
            const bool oUp = (phiIn[facei] >= 0);
            const label u = oUp ? o : n, d = oUp ? n : o;
            afIn[facei] = value(facei, ic[u], nrm[u], ctr[u], Uc[u], aIn[u], ic[d], nrm[d], ctr[d], Uc[d]);
            if ((ic[u] && mag(nrm[u]) > 0) || (ic[d] && mag(nrm[d]) > 0)) ++nPlane; else ++nAlpha;
        }
    }

    // the boundary faces: the remote cell's plane, velocity, alpha and flag
    // on the coupled patches by a swap of the owner-side values
    pP1.stop(); profilingTrigger pP2("predictFaceFractions::swaps");
    vectorField nB(nBnd), cB(nBnd), uB(nBnd);
    scalarField aB(nBnd), fB(nBnd);
    for (label bfi = 0; bfi < nBnd; ++bfi)
    {
        const label o = own[nInt + bfi];
        nB[bfi] = nrm[o]; cB[bfi] = ctr[o]; uB[bfi] = Uc[o]; aB[bfi] = aIn[o];
        fB[bfi] = ic[o] ? 1 : 0;
    }
    syncTools::swapBoundaryFaceList(mesh, nB);
    syncTools::swapBoundaryFaceList(mesh, cB);
    syncTools::swapBoundaryFaceList(mesh, uB);
    syncTools::swapBoundaryFaceList(mesh, aB);
    syncTools::swapBoundaryFaceList(mesh, fB);

    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    pP2.stop(); profilingTrigger pP3("predictFaceFractions::boundary faces and sync");
    scalarField both(nBnd, Zero);
    bitSet coupledSet(nBnd);
    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];
        fvsPatchScalarField& pf = af.boundaryFieldRef()[patchi];
        if (pf.size() != pp.size()) continue;
        const fvsPatchScalarField& pphi = phi_.boundaryField()[patchi];
        forAll(pp, i)
        {
            const label facei = pp.start() + i;
            const label bfi = facei - nInt;
            const label o = own[facei];
            if (pp.coupled())
            {
                const bool icR = (fB[bfi] > 0.5);
                if (!(ic[o] || icR)) continue;
                const bool oUp = (pphi[i] >= 0);
                const scalar v = oUp
                  ? value(facei, ic[o], nrm[o], ctr[o], Uc[o], aIn[o], icR, nB[bfi], cB[bfi], uB[bfi])
                  : value(facei, icR, nB[bfi], cB[bfi], uB[bfi], aB[bfi], ic[o], nrm[o], ctr[o], Uc[o]);
                both[bfi] = v;
                coupledSet.set(bfi);
            }
            else
            {
                if (!ic[o]) continue;
                pf[i] = (mag(nrm[o]) > 0)
                  ? clip(facei, nrm[o], ctr[o], Uc[o])
                  : min(max(aIn[o], scalar(0)), scalar(1));
            }
        }
    }
    if (Pstream::parRun() || coupledSet.any())
    {
        // one value per coupled face: the half-sum of the two sides (the
        // same plane clipped on both sides differs at round-off only)
        syncTools::syncBoundaryFaceList(mesh, both, plusEqOp<scalar>());
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (!pp.coupled()) continue;
            fvsPatchScalarField& pf = af.boundaryFieldRef()[patchi];
            if (pf.size() != pp.size()) continue;
            forAll(pp, i)
            {
                const label bfi = pp.start() + i - nInt;
                if (coupledSet.test(bfi)) pf[i] = 0.5*both[bfi];
            }
        }
    }
    Info<< "isoAdvector: face fractions from the translated planes on "
        << returnReduce(nPlane, sumOp<label>()) << " faces, from alpha on "
        << returnReduce(nAlpha, sumOp<label>()) << " faces of the interface cells"
        << endl;
}


void Foam::isoAdvectorScheme::advectDiagnostics()
{
    // inv-warpedcut 2026-12-15 (key advectDiag, print only). The balance of
    // the step, the faces whose transported volume exceeds |phi| dt times
    // the upwind cell's old alpha (at least 1), and the cells above 1.
    const fvMesh& mesh = alpha1_.mesh();
    const scalar dt = mesh.time().deltaTValue();
    const scalarField& V = mesh.V();
    const scalarField& aNew = alpha1_.primitiveField();
    const scalarField& aOld = alpha1_.oldTime().primitiveField();
    const scalarField& phiIn = phi_.primitiveField();
    const surfaceScalarField& aPhi = iso_.alphaPhi();
    const scalarField& aPhiIn = aPhi.primitiveField();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const label nInt = mesh.nInternalFaces();

    // sum_f phi_f per cell (outward) and the inflow excess per cell
    scalarField sumPhi(mesh.nCells(), Zero);
    scalarField excessIn(mesh.nCells(), Zero);
    label nExcess = 0;
    scalar excessRelMax = 0, excessVol = 0;
    const scalar tolX = 1e-10;
    for (label facei = 0; facei < nInt; ++facei)
    {
        const scalar p = phiIn[facei];
        sumPhi[own[facei]] += p;
        sumPhi[nei[facei]] -= p;
        const label u = (p >= 0) ? own[facei] : nei[facei];
        const label d = (p >= 0) ? nei[facei] : own[facei];
        const scalar cap = mag(p)*max(aOld[u], scalar(1));
        const scalar x = mag(aPhiIn[facei]) - cap;
        if (cap > 0 && x > tolX*cap)
        {
            ++nExcess;
            excessRelMax = max(excessRelMax, x/cap);
            excessVol += x*dt;
            excessIn[d] += x*dt;
        }
    }
    scalar bndFlux = 0;
    forAll(phi_.boundaryField(), patchi)
    {
        const fvsPatchScalarField& pp = phi_.boundaryField()[patchi];
        const fvsPatchScalarField& ap = aPhi.boundaryField()[patchi];
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        const bool coupled = pp.coupled();
        forAll(pp, i)
        {
            sumPhi[fc[i]] += pp[i];
            if (!coupled) bndFlux += ap[i]*dt;
        }
    }

    scalar dM = 0, src = 0, divMaxLiq = 0;
    label nOver = 0, nOverRes = 0, nOverNbrRes = 0, nOverExcess = 0;
    label nOverOldFull = 0;
    label nRise = 0, nRiseExcess = 0, nRiseConv = 0, nRiseRes = 0, nRiseNbrRes = 0;
    scalar overMax = 0, overVol = 0, overVolExcess = 0;
    const scalar tolO = 1e-9;
    const volScalarField* resPtr =
        davofPtr_ ? &davofPtr_->positioningResidual() : nullptr;
    forAll(aNew, celli)
    {
        dM += (aNew[celli] - aOld[celli])*V[celli];
        src += dt*sumPhi[celli]*min(aOld[celli], scalar(1));
        if (aOld[celli] > 1e-8)
        {
            divMaxLiq = max(divMaxLiq, mag(sumPhi[celli])/V[celli]);
        }
        const scalar o = aNew[celli] - 1;
        if (o > tolO)
        {
            ++nOver;
            overMax = max(overMax, o);
            overVol += o*V[celli];
            if (aOld[celli] > 1 - 1e-8) ++nOverOldFull;
            // the cells that rise in this step (not the ones that stay
            // above 1 from an earlier step)
            const bool rises = (aNew[celli] > aOld[celli] + tolO);
            if (rises) ++nRise;
            if (excessIn[celli] > 0)
            {
                ++nOverExcess;
                overVolExcess += min(o*V[celli], excessIn[celli]);
                if (rises) ++nRiseExcess;
            }
            if (rises && sumPhi[celli] < 0) ++nRiseConv;
            if (resPtr)
            {
                const scalarField& res = resPtr->primitiveField();
                bool nb = false;
                for (const label cj : mesh.cellCells()[celli])
                {
                    if (mag(res[cj]) > 1e-10) nb = true;
                }
                if (mag(res[celli]) > 1e-10) { ++nOverRes; if (rises) ++nRiseRes; }
                if (nb) { ++nOverNbrRes; if (rises) ++nRiseNbrRes; }
            }
        }
    }
    reduce(nRise, sumOp<label>()); reduce(nRiseExcess, sumOp<label>());
    reduce(nRiseConv, sumOp<label>()); reduce(nRiseRes, sumOp<label>());
    reduce(nRiseNbrRes, sumOp<label>());
    reduce(dM, sumOp<scalar>()); reduce(src, sumOp<scalar>());
    reduce(bndFlux, sumOp<scalar>()); reduce(divMaxLiq, maxOp<scalar>());
    reduce(nExcess, sumOp<label>()); reduce(excessRelMax, maxOp<scalar>());
    reduce(excessVol, sumOp<scalar>());
    reduce(nOver, sumOp<label>()); reduce(nOverRes, sumOp<label>());
    reduce(nOverNbrRes, sumOp<label>()); reduce(nOverExcess, sumOp<label>());
    reduce(nOverOldFull, sumOp<label>());
    reduce(overMax, maxOp<scalar>()); reduce(overVol, sumOp<scalar>());
    reduce(overVolExcess, sumOp<scalar>());
    const auto prec0 = Info.stream().precision();
    Info.stream().precision(10);
    Info<< "ADVDIAG dM " << dM << " divSource " << src << " boundaryOut "
        << bndFlux << " dM-divSource+boundaryOut " << dM - src + bndFlux
        << " max|divPhi|liquid " << divMaxLiq
        << " | facesAbovePhi " << nExcess << " maxRel " << excessRelMax
        << " volume " << excessVol
        << " | cellsAbove1 " << nOver << " max " << overMax << " volume "
        << overVol << " oldFull " << nOverOldFull << " withExcessInflow "
        << nOverExcess << " (volume covered " << overVolExcess
        << ") ownPositioningResidual " << nOverRes << " neighbourResidual "
        << nOverNbrRes
        << " | risingAbove1 " << nRise << " withExcessInflow " << nRiseExcess
        << " sumPhiNegative " << nRiseConv << " ownPositioningResidual "
        << nRiseRes << " neighbourResidual " << nRiseNbrRes << endl;
    Info.stream().precision(prec0);
    if (correctedFace_)
    {
        // the faces integrated on the triangle path since the start of the
        // run (zero on a mesh with planar faces)
        Info<< "FLUXINT triangleFaces "
            << returnReduce(correctedFace_->nTriangleFaces(), sumOp<label>())
            << endl;
    }
}


void Foam::isoAdvectorScheme::afterAdvect()
{
    if (advectDiag_) advectDiagnostics();
    if (!davofPtr_) return;
    predictFaceFractions();
    davofPtr_->correctFaceFractions();
}


// ************************************************************************* //
