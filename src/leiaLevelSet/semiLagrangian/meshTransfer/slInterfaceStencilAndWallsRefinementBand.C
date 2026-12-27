/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilAndWallsRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "syncTools.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilAndWallsRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilAndWallsRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilAndWallsRefinementBand::
slInterfaceStencilAndWallsRefinementBand(const fvMesh& mesh)
:
    slInterfaceStencilRefinementBand(mesh)
{
    Info<< "slInterfaceStencilAndWallsRefinementBand: wall zone of "
        << wallZoneBaseCells_ << " base-cell sizes at every domain boundary, one"
        << " level in the zone" << endl;
}


void Foam::slInterfaceStencilAndWallsRefinementBand::raiseTargets
(
    labelList& target,
    const labelList& level,
    const scalarField& r
) const
{
    const scalar width = zoneWidth();
    const scalarField g(wallDistance(r, width));

    // One level in the zone: the highest target (or present level, so that the
    // zone is not coarsened under a part that is still refined) of any zone cell.
    label zoneLevel = 0;
    label nZone = 0;
    forAll(target, c)
    {
        if (g[c] < width - SMALL)
        {
            zoneLevel = max(zoneLevel, max(target[c], 0));
            ++nZone;
        }
    }
    reduce(zoneLevel, maxOp<label>());
    label nRaised = 0;
    forAll(target, c)
    {
        if (g[c] < width - SMALL && target[c] < zoneLevel)
        {
            target[c] = zoneLevel;
            ++nRaised;
        }
    }
    reduce(nZone, sumOp<label>());
    reduce(nRaised, sumOp<label>());
    Info<< "slInterfaceStencilAndWallsRefinementBand: wall zone " << nZone
        << " cells at level " << zoneLevel << " (" << nRaised << " raised)" << endl;
}

Foam::tmp<Foam::scalarField>
Foam::slInterfaceStencilAndWallsRefinementBand::wallDistance
(
    const scalarField& r,
    const scalar width
) const
{
    return wallDistance(r, width, domainPatches());
}


Foam::labelList
Foam::slInterfaceStencilAndWallsRefinementBand::domainPatches() const
{
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    DynamicList<label> patches(pbm.size());
    forAll(pbm, pi)
    {
        if (!pbm[pi].coupled() && !isA<emptyPolyPatch>(pbm[pi]))
        {
            patches.append(pi);
        }
    }
    return labelList(std::move(patches));
}


Foam::tmp<Foam::scalarField>
Foam::slInterfaceStencilAndWallsRefinementBand::wallDistance
(
    const scalarField& r,
    const scalar width,
    const labelUList& patches
) const
{
    const labelListList& cp = mesh_.cellPoints();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

    // g_c = min_n (g_n + 2 r_n), the wall cells at 0; a sweep advances at least one
    // finest size, so width + 1 sweeps make g exact below width.
    tmp<scalarField> tg(new scalarField(mesh_.nCells(), GREAT));
    scalarField& g = tg.ref();
    for (const label pi : patches)
    {
        const labelUList& fc = pbm[pi].faceCells();
        forAll(fc, i) { g[fc[i]] = 0; }
    }
    scalarField pG(mesh_.nPoints());
    const label nSweeps = label(width) + 1;
    for (label sweep = 0; sweep < nSweeps; ++sweep)
    {
        pG = GREAT;
        forAll(cp, c)
        {
            if (g[c] >= width) { continue; }
            const scalar v = g[c] + 2.0*r[c];
            forAll(cp[c], i) { pG[cp[c][i]] = min(pG[cp[c][i]], v); }
        }
        syncTools::syncPointList(mesh_, pG, minEqOp<scalar>(), scalar(GREAT));
        forAll(cp, c)
        {
            scalar v = GREAT;
            forAll(cp[c], i) { v = min(v, pG[cp[c][i]]); }
            g[c] = min(g[c], v);
        }
    }
    return tg;
}


// ************************************************************************* //
