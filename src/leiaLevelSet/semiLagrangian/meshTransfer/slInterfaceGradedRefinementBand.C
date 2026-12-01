/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceGradedRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "labelIOList.H"
#include "syncTools.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceGradedRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceGradedRefinementBand,
        Mesh
    );
}


Foam::slInterfaceGradedRefinementBand::slInterfaceGradedRefinementBand
(
    const fvMesh& mesh
)
:
    slRefinementBand(mesh),
    maxLevel_
    (
        IOdictionary
        (
            IOobject
            (
                "dynamicMeshDict",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        ).get<label>("maxRefinement")
    )
{
    Info<< "slInterfaceGradedRefinementBand: " << nLayers_
        << " cell layers of every level, " << maxLevel_
        << " refinement level(s)" << endl;
}


void Foam::slInterfaceGradedRefinementBand::calc(const volScalarField& psi)
{
    const labelListList& cp = mesh_.cellPoints();
    const label nPoints = mesh_.nPoints();
    const label nCells = mesh_.nCells();
    scalarField& b = band_.primitiveFieldRef();

    // -- the level of every cell, and half its size in finest cell sizes
    const labelIOList* levelPtr = mesh_.findObject<labelIOList>("cellLevel");
    labelList level(nCells, Zero);
    if (levelPtr && levelPtr->size() == nCells)
    {
        level = *levelPtr;
    }
    scalarField r(nCells);
    forAll(r, c)
    {
        r[c] = 0.5*scalar(label(1) << max(label(0), maxLevel_ - level[c]));
    }

    // -- start layer, as in the base class: a sign change among the
    //    cell-point-cell neighbours
    scalarField pMin(nPoints, GREAT), pMax(nPoints, -GREAT);
    forAll(cp, c)
    {
        forAll(cp[c], i)
        {
            const label p = cp[c][i];
            pMin[p] = min(pMin[p], psi[c]);
            pMax[p] = max(pMax[p], psi[c]);
        }
    }
    syncTools::syncPointList(mesh_, pMin, minEqOp<scalar>(), scalar(GREAT));
    syncTools::syncPointList(mesh_, pMax, maxEqOp<scalar>(), scalar(-GREAT));
    scalarField d(nCells, GREAT);
    forAll(cp, c)
    {
        scalar lo = GREAT, hi = -GREAT;
        forAll(cp[c], i)
        {
            lo = min(lo, pMin[cp[c][i]]);
            hi = max(hi, pMax[cp[c][i]]);
        }
        if (lo <= 0 && hi >= 0) { d[c] = 0; }
    }

    // -- the bounds D_k of the levels maxLevel - k, k = 0 .. maxLevel - 1
    scalarList D(max(label(1), maxLevel_));
    D[0] = nLayers_ - 1;
    for (label k = 1; k < D.size(); ++k)
    {
        D[k] = D[k - 1] + scalar(nLayers_)*scalar(label(1) << k);
    }
    const scalar dMax = D.last();

    // -- the distance, d_c = min_n (d_n + r_n + r_c). One sweep carries it at
    //    least one finest cell size, so dMax + 1 sweeps cover every level.
    scalarField pD(nPoints);
    const label nSweeps = label(dMax) + 1;
    for (label sweep = 0; sweep < nSweeps; ++sweep)
    {
        pD = GREAT;
        forAll(cp, c)
        {
            if (d[c] > dMax) { continue; }
            const scalar v = d[c] + r[c];
            forAll(cp[c], i)
            {
                pD[cp[c][i]] = min(pD[cp[c][i]], v);
            }
        }
        syncTools::syncPointList(mesh_, pD, minEqOp<scalar>(), scalar(GREAT));
        label nChanged = 0;
        forAll(cp, c)
        {
            scalar v = GREAT;
            forAll(cp[c], i) { v = min(v, pD[cp[c][i]]); }
            v += r[c];
            if (v < d[c] - SMALL) { d[c] = v; ++nChanged; }
        }
        if (returnReduce(nChanged, sumOp<label>()) == 0) { break; }
    }

    // -- diagnostic (2026-12-01): is the interface inside the region of finest
    //    cells? The count of start-layer cells below the finest level, and the
    //    distance of the nearest cell below the finest level from the start
    //    layer. psi is the field after the step, on the mesh that the step used.
    {
        label nStartCoarse = 0;
        scalar dCoarse = GREAT;
        forAll(d, c)
        {
            if (level[c] < maxLevel_)
            {
                if (d[c] <= SMALL) { ++nStartCoarse; }
                dCoarse = min(dCoarse, d[c]);
            }
        }
        reduce(nStartCoarse, sumOp<label>());
        reduce(dCoarse, minOp<scalar>());
        Info<< "slInterfaceGradedRefinementBand: start-layer cells below the finest"
            << " level " << nStartCoarse << ", nearest cell below the finest level at d = "
            << dCoarse << " finest cell sizes" << endl;
    }

    // -- the target level of every cell
    labelList target(nCells, Zero);
    if (maxLevel_ > 0)
    {
        forAll(target, c)
        {
            forAll(D, k)
            {
                if (d[c] <= D[k] + SMALL) { target[c] = maxLevel_ - k; break; }
            }
        }
    }
    raiseTargets(target, level, r);

    // -- the indicator
    forAll(b, c)
    {
        b[c] = (level[c] < target[c]) ? 1.0 : (level[c] == target[c]) ? 0.5 : 0.0;
    }
    band_.correctBoundaryConditions();
}

// ************************************************************************* //
