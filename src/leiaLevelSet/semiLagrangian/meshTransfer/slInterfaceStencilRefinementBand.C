/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "labelIOList.H"
#include "syncTools.H"
#include "globalMeshData.H"
#include "DynamicList.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilRefinementBand::slInterfaceStencilRefinementBand
(
    const fvMesh& mesh
)
:
    slInterfaceGradedRefinementBand(mesh),
    curvatureLayers_(3),
    fitLayers_(1),
    guardLayers_
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<label>("refinementBandGuardLayers", 1)
    ),
    travelLayers_(1),
    nNeighbourLayers_(0)
{
    const label interval = max
    (
        label(1),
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
        ).getOrDefault<label>("refineInterval", 1)
    );
    const dictionary& cd = mesh.time().controlDict();
    scalar maxCo = 1.0;
    if (cd.getOrDefault<Switch>("adjustTimeStep", false))
    {
        maxCo = min(scalar(1), cd.getOrDefault<scalar>("maxCo", 1.0));
    }
    travelLayers_ = max(label(1), label(std::ceil(interval*maxCo - 1e-9)));
    nNeighbourLayers_ =
        curvatureLayers_ + fitLayers_ + guardLayers_ + travelLayers_;

    Info<< "slInterfaceStencilRefinementBand: " << nNeighbourLayers_
        << " finest layers of neighbours around the cells with a sign change"
        << " across a face = " << curvatureLayers_ << " (curvature of the force) + "
        << fitLayers_ << " (complete stencils) + " << guardLayers_ << " (guard) + "
        << travelLayers_ << " (travel: refineInterval " << interval << ", maxCo "
        << maxCo << ")" << endl;
}


void Foam::slInterfaceStencilRefinementBand::calc(const volScalarField& psiF)
{
    const scalarField& psi = psiF.primitiveField();
    const labelListList& cp = mesh_.cellPoints();
    const labelListList& pc = mesh_.pointCells();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nI = mesh_.nInternalFaces();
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

    // -- seed: the cells with a sign change of psi across one of their faces
    scalarField d(nCells, GREAT);
    DynamicList<label> front(nCells/8 + 16);
    auto seed = [&](const label c)
    {
        if (d[c] > 0) { d[c] = 0; front.append(c); }
    };
    forAll(nei, f)
    {
        if ((psi[own[f]] > 0) != (psi[nei[f]] > 0))
        {
            seed(own[f]);
            seed(nei[f]);
        }
    }
    {
        scalarField neiPsi;
        syncTools::swapBoundaryCellList(mesh_, psi, neiPsi);
        forAll(pbm, pi)
        {
            const polyPatch& pp = pbm[pi];
            if (!pp.coupled()) { continue; }
            const labelUList& fc = pp.faceCells();
            forAll(fc, i)
            {
                if ((psi[fc[i]] > 0) != (neiPsi[pp.start() - nI + i] > 0))
                {
                    seed(fc[i]);
                }
            }
        }
    }

    // -- the bounds of the levels: the finest level holds the seed and
    //    nNeighbourLayers_ layers; each coarser level the same count of its cells
    scalarList D(max(label(1), maxLevel_));
    D[0] = nNeighbourLayers_;
    for (label k = 1; k < D.size(); ++k)
    {
        D[k] = D[k - 1] + scalar(nNeighbourLayers_ + 1)*scalar(label(1) << k);
    }
    const scalar dMax = D.last() + 4.0;

    // -- the distance in finest cell sizes, d_c = min_n (d_n + r_n + r_c), by a
    //    front: the cells of the front mark their points, one exchange of the
    //    point values carries the front across processor boundaries, and only
    //    the cells at the points that changed are visited.
    scalarField pD(nPoints, GREAT);
    const labelList& coupledPoints =
        mesh_.globalData().coupledPatch().meshPoints();
    scalarField pDcoupled(coupledPoints.size());
    DynamicList<label> changedPoints(8*front.size() + 16);
    DynamicList<label> newFront(front.size() + 16);
    boolList inFront(nCells, false);
    label nPass = 0;
    while (returnReduce(front.size(), sumOp<label>()) > 0)
    {
        ++nPass;
        changedPoints.clear();
        forAll(front, i)
        {
            const label c = front[i];
            const scalar v = d[c] + r[c];
            forAll(cp[c], j)
            {
                const label p = cp[c][j];
                if (v < pD[p] - SMALL) { pD[p] = v; changedPoints.append(p); }
            }
        }
        forAll(coupledPoints, i) { pDcoupled[i] = pD[coupledPoints[i]]; }
        syncTools::syncPointList(mesh_, pD, minEqOp<scalar>(), scalar(GREAT));
        forAll(coupledPoints, i)
        {
            if (pD[coupledPoints[i]] < pDcoupled[i] - SMALL)
            {
                changedPoints.append(coupledPoints[i]);
            }
        }
        newFront.clear();
        forAll(changedPoints, i)
        {
            const label p = changedPoints[i];
            forAll(pc[p], j)
            {
                const label c = pc[p][j];
                const scalar v = pD[p] + r[c];
                if (v < d[c] - SMALL && v <= dMax)
                {
                    if (!inFront[c]) { inFront[c] = true; newFront.append(c); }
                    d[c] = v;
                }
            }
        }
        forAll(newFront, i) { inFront[newFront[i]] = false; }
        front.transfer(newFront);
    }

    // -- the near side of a cell, in finest layers: a cell is refined if any
    //    part of it lies inside the zone of a finer level
    labelList target(nCells, Zero);
    label nSeedCoarse = 0;
    scalar gap = GREAT;
    // where the seed cells below the finest level are (diagnostic: a sign
    // change far from the interface is a defect of the transport, not of the band)
    const vectorField& cc = mesh_.cellCentres();
    vector seedMin(GREAT, GREAT, GREAT);
    vector seedMax(-GREAT, -GREAT, -GREAT);
    forAll(target, c)
    {
        const scalar dNear = d[c] - (r[c] - 0.5);
        if (maxLevel_ > 0)
        {
            forAll(D, k)
            {
                if (dNear <= D[k] + SMALL) { target[c] = maxLevel_ - k; break; }
            }
        }
        if (level[c] < maxLevel_)
        {
            if (dNear <= SMALL)
            {
                ++nSeedCoarse;
                seedMin = min(seedMin, cc[c]);
                seedMax = max(seedMax, cc[c]);
            }
            gap = min(gap, dNear);
        }
    }
    raiseTargets(target, level, r);

    reduce(nSeedCoarse, sumOp<label>());
    reduce(gap, minOp<scalar>());
    Info<< "slInterfaceStencilRefinementBand: seed cells below the finest level "
        << nSeedCoarse << ", complete finest layers of neighbours around the seed "
        << (gap >= GREAT ? scalar(-1) : gap - 1) << " (" << nPass << " passes)" << endl;
    reduce(seedMin, minOp<vector>());
    reduce(seedMax, maxOp<vector>());
    if (nSeedCoarse > 0)
    {
        Info<< "slInterfaceStencilRefinementBand: the seed cells below the finest"
            << " level have their centres in the box " << seedMin << " " << seedMax
            << "; psi in the internal field from " << gMin(psi)
            << " to " << gMax(psi) << endl;
    }

    forAll(b, c)
    {
        b[c] = (level[c] < target[c]) ? 1.0 : (level[c] == target[c]) ? 0.5 : 0.0;
    }
    band_.correctBoundaryConditions();
}

// ************************************************************************* //
