/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceGradedAndWallsRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "syncTools.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceGradedAndWallsRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceGradedAndWallsRefinementBand,
        Mesh
    );
}


Foam::slInterfaceGradedAndWallsRefinementBand::
slInterfaceGradedAndWallsRefinementBand
(
    const fvMesh& mesh
)
:
    slInterfaceGradedRefinementBand(mesh),
    wallLayers_
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<label>("refinementBandWallLayers", 2)
    )
{
    Info<< "slInterfaceGradedAndWallsRefinementBand: " << wallLayers_
        << " finest cell layers at the domain boundary" << endl;
}


void Foam::slInterfaceGradedAndWallsRefinementBand::raiseTargets
(
    labelList& target,
    const labelList& level,
    const scalarField& r
) const
{
    const labelListList& cp = mesh_.cellPoints();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nPoints = mesh_.nPoints();

    // gap 0: the cells with a face on a boundary patch (not coupled, not empty)
    scalarField g(mesh_.nCells(), GREAT);
    forAll(pbm, pi)
    {
        const polyPatch& pp = pbm[pi];
        if (pp.coupled() || isA<emptyPolyPatch>(pp)) { continue; }
        const labelUList& fc = pp.faceCells();
        forAll(fc, i) { g[fc[i]] = 0; }
    }

    // g_c = min_n (g_n + 2 r_n): one sweep carries the gap at least one finest
    // cell size, so wallLayers sweeps reach every cell with g < wallLayers.
    scalarField pG(nPoints);
    for (label sweep = 0; sweep < wallLayers_; ++sweep)
    {
        pG = GREAT;
        forAll(cp, c)
        {
            if (g[c] >= wallLayers_) { continue; }
            const scalar v = g[c] + 2.0*r[c];
            forAll(cp[c], i)
            {
                pG[cp[c][i]] = min(pG[cp[c][i]], v);
            }
        }
        syncTools::syncPointList(mesh_, pG, minEqOp<scalar>(), scalar(GREAT));
        forAll(cp, c)
        {
            scalar v = GREAT;
            forAll(cp[c], i) { v = min(v, pG[cp[c][i]]); }
            g[c] = min(g[c], v);
        }
    }

    forAll(target, c)
    {
        if (g[c] < wallLayers_ - SMALL) { target[c] = maxLevel_; }
    }
}

// ************************************************************************* //
