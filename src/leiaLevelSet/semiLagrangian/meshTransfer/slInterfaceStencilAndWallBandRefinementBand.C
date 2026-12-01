/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilAndWallBandRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "syncTools.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilAndWallBandRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilAndWallBandRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilAndWallBandRefinementBand::
slInterfaceStencilAndWallBandRefinementBand(const fvMesh& mesh)
:
    slInterfaceStencilAndWallsRefinementBand(mesh)
{
    Info<< "slInterfaceStencilAndWallBandRefinementBand: in the wall zone a level"
        << " grows along the wall by " << nNeighbourLayers() << " cells of that"
        << " level around the zone cells that the bulk band brings to it" << endl;
}


void Foam::slInterfaceStencilAndWallBandRefinementBand::raiseTargets
(
    labelList& target,
    const labelList& level,
    const scalarField& r
) const
{
    const scalar width = zoneWidth();
    const scalarField g(wallDistance(r, width));
    const labelListList& cp = mesh_.cellPoints();

    DynamicList<label> zoneList(mesh_.nCells()/8 + 1);
    forAll(g, c)
    {
        if (g[c] < width - SMALL) { zoneList.append(c); }
    }
    const labelList zone(std::move(zoneList));

    const label n = nNeighbourLayers();
    scalarField d(mesh_.nCells(), GREAT);
    scalarField pD(mesh_.nPoints());
    labelList nRaised(maxLevel_ + 1, Zero);

    // From the finest level down: the seed of level L is every zone cell with a
    // target of L or more (it includes the cells raised for a finer level).
    for (label L = maxLevel_; L >= 1; --L)
    {
        // Growth width: n cells of level L, in finest cell sizes.
        const scalar W = scalar(n*(label(1) << (maxLevel_ - L)));

        d = GREAT;
        for (const label c : zone)
        {
            if (target[c] >= L) { d[c] = 0; }
        }

        // Distance along the zone between cell centres in finest sizes: one
        // point-neighbour step from n to c costs r_n + r_c, as in the bulk band.
        // A step is at least one finest size, so W + 2 sweeps suffice.
        const label nSweeps = label(W) + 2;
        for (label sweep = 0; sweep < nSweeps; ++sweep)
        {
            pD = GREAT;
            for (const label c : zone)
            {
                if (d[c] > W) { continue; }
                const scalar v = d[c] + r[c];
                forAll(cp[c], i) { pD[cp[c][i]] = min(pD[cp[c][i]], v); }
            }
            syncTools::syncPointList(mesh_, pD, minEqOp<scalar>(), scalar(GREAT));
            for (const label c : zone)
            {
                scalar v = GREAT;
                forAll(cp[c], i) { v = min(v, pD[cp[c][i]]); }
                d[c] = min(d[c], v + r[c]);
            }
        }

        // The near side of a zone cell, as in the bulk band.
        for (const label c : zone)
        {
            if (target[c] < L && d[c] - (r[c] - 0.5) <= W + SMALL)
            {
                target[c] = L;
                ++nRaised[L];
            }
        }
    }

    label nZone = zone.size();
    reduce(nZone, sumOp<label>());
    Pstream::listReduce(nRaised, sumOp<label>());
    Info<< "slInterfaceStencilAndWallBandRefinementBand: wall zone " << nZone
        << " cells; raised per level " << nRaised << endl;
}

// ************************************************************************* //
