/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceAndWallsRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "syncTools.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceAndWallsRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceAndWallsRefinementBand,
        Mesh
    );
}


Foam::slInterfaceAndWallsRefinementBand::slInterfaceAndWallsRefinementBand
(
    const fvMesh& mesh
)
:
    slRefinementBand(mesh),
    wallLayers_
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<label>("refinementBandWallLayers", 2)
    )
{
    Info<< "slInterfaceAndWallsRefinementBand: " << wallLayers_
        << " cell layers at the domain boundary" << endl;
}


void Foam::slInterfaceAndWallsRefinementBand::calc(const volScalarField& psi)
{
    slRefinementBand::calc(psi);

    const labelListList& cp = mesh_.cellPoints();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    scalarField& b = band_.primitiveFieldRef();

    // layer 0: the cells with a face on a boundary patch (not coupled, not empty)
    boolList wall(mesh_.nCells(), false);
    forAll(pbm, pi)
    {
        const polyPatch& pp = pbm[pi];
        if (pp.coupled() || isA<emptyPolyPatch>(pp)) { continue; }
        const labelUList& fc = pp.faceCells();
        forAll(fc, i) { wall[fc[i]] = true; }
    }

    // the further layers: the cell-point-cell neighbours, as in the base class
    scalarField pMark(mesh_.nPoints());
    for (label layer = 1; layer < wallLayers_; ++layer)
    {
        pMark = 0;
        forAll(cp, c)
        {
            if (wall[c])
            {
                forAll(cp[c], i) { pMark[cp[c][i]] = 1.0; }
            }
        }
        syncTools::syncPointList(mesh_, pMark, maxEqOp<scalar>(), scalar(0));
        forAll(cp, c)
        {
            if (wall[c]) { continue; }
            forAll(cp[c], i)
            {
                if (pMark[cp[c][i]] > 0.5) { wall[c] = true; break; }
            }
        }
    }

    forAll(wall, c)
    {
        if (wall[c]) { b[c] = 1.0; }
    }
    band_.correctBoundaryConditions();
}

// ************************************************************************* //
