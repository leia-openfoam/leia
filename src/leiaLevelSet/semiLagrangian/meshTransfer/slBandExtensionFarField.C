/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slBandExtensionFarField.H"
#include "slReconstruction.H"
#include "labelIOList.H"
#include "syncTools.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slBandExtensionFarField, 0);
    addToRunTimeSelectionTable(slFarField, slBandExtensionFarField, Mesh);
}


Foam::slBandExtensionFarField::slBandExtensionFarField(const fvMesh& mesh)
:
    slFarField(mesh),
    order_
    (
        mesh.solutionDict().subDict("levelSet").subDict("semiLagrangian")
            .get<label>("farFieldOrder")
    ),
    interval_
    (
        mesh.solutionDict().subDict("levelSet").subDict("semiLagrangian")
            .get<label>("farFieldInterval")
    )
{
    if ((order_ != 1 && order_ != 2) || interval_ < 1)
    {
        FatalErrorInFunction
            << "farFieldOrder " << order_ << " (1 | 2), farFieldInterval "
            << interval_ << " (>= 1)" << exit(FatalError);
    }
    Info<< "slBandExtensionFarField: order " << order_ << ", every " << interval_
        << " step(s)" << endl;
}


void Foam::slBandExtensionFarField::apply(volScalarField& psi)
{
    if (mesh_.time().timeIndex() % interval_ != 0) { return; }

    const labelIOList* clPtr = mesh_.findObject<labelIOList>("cellLevel");
    if (!clPtr) { return; }
    const labelList& cl = *clPtr;
    const label finest =
        returnReduce(cl.size() ? max(cl) : label(0), maxOp<label>());

    const label nCells = mesh_.nCells();
    const label nPoints = mesh_.nPoints();
    const labelListList& cp = mesh_.cellPoints();
    const pointField& pts = mesh_.points();
    const vectorField& C = mesh_.C();
    scalarField& p = psi.primitiveFieldRef();

    boolList isSet(nCells);
    label nBelow = 0;
    forAll(isSet, c)
    {
        isSet[c] = (cl[c] == finest);
        if (!isSet[c]) { ++nBelow; }
    }
    if (returnReduce(nBelow, sumOp<label>()) == 0) { return; }

    // The fit of psi on the present mesh: built and updated on EVERY rank.
    autoPtr<slReconstruction> fit(slReconstruction::New(mesh_));
    fit->update(psi);

    // The points that a cell without a value touches (synchronised).
    labelList pointUnset(nPoints);
    auto markUnset = [&]()
    {
        pointUnset = 0;
        forAll(cp, c)
        {
            if (!isSet[c]) { for (const label q : cp[c]) { pointUnset[q] = 1; } }
        }
        syncTools::syncPointList(mesh_, pointUnset, maxEqOp<label>(), label(0));
    };
    markUnset();

    vectorField g(nCells, Zero);
    symmTensorField H(nCells, Zero);

    // Layer 0: the finest cells that touch a point of a cell without a value.
    DynamicList<label> frontier;
    forAll(cp, c)
    {
        if (!isSet[c]) { continue; }
        for (const label q : cp[c])
        {
            if (pointUnset[q])
            {
                fit->fitDerivatives(c, g[c], H[c]);
                if (order_ == 1) { H[c] = Zero; }
                frontier.append(c);
                break;
            }
        }
    }

    scalarField W(nPoints), V(nPoints);
    vectorField G(nPoints);
    symmTensorField HH(nPoints);
    label nExtended = 0, nGuard = 0, nLayers = 0;

    while (true)
    {
        W = 0; V = 0; G = Zero; HH = Zero;
        for (const label j : frontier)
        {
            for (const label q : cp[j])
            {
                if (!pointUnset[q]) { continue; }
                const vector r(pts[q] - C[j]);
                const vector Hr(H[j] & r);
                W[q] += 1;
                V[q] += p[j] + (g[j] & r) + 0.5*(r & Hr);
                G[q] += g[j] + Hr;
                HH[q] += H[j];
            }
        }
        syncTools::syncPointList(mesh_, W, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh_, V, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh_, G, plusEqOp<vector>(), vector::zero);
        syncTools::syncPointList(mesh_, HH, plusEqOp<symmTensor>(), symmTensor::zero);

        DynamicList<label> next;
        forAll(cp, x)
        {
            if (isSet[x]) { continue; }
            label n = 0;
            scalar val = 0, srcSum = 0, srcMin = GREAT, srcMax = -GREAT;
            vector gg(Zero);
            for (const label q : cp[x])
            {
                if (W[q] < 0.5) { continue; }
                const scalar vq = V[q]/W[q];
                const vector gq(G[q]/W[q]);
                const symmTensor hq(HH[q]/W[q]);
                const vector s(C[x] - pts[q]);
                const vector hs(hq & s);
                val += vq + (gq & s) + 0.5*(s & hs);
                gg += gq + hs;
                srcSum += vq;
                srcMin = min(srcMin, vq);
                srcMax = max(srcMax, vq);
                ++n;
            }
            if (n == 0) { continue; }
            val /= n;
            gg /= n;
            if ((srcMin > 0 && val <= 0) || (srcMax < 0 && val >= 0))
            {
                val = srcSum/n;
                gg = Zero;
                ++nGuard;
            }
            p[x] = val;
            g[x] = gg;
            H[x] = Zero;        // from the second layer on the extension is linear
            next.append(x);
        }
        for (const label x : next) { isSet[x] = true; }
        nExtended += next.size();
        const label nNext = returnReduce(label(next.size()), sumOp<label>());
        if (nNext == 0) { break; }
        ++nLayers;
        frontier.transfer(next);
        markUnset();
    }
    psi.correctBoundaryConditions();

    reduce(nExtended, sumOp<label>());
    reduce(nGuard, sumOp<label>());
    Info<< "farField bandExtension: " << nExtended << " cells in " << nLayers
        << " layers, " << nGuard << " sign guards" << endl;
}
