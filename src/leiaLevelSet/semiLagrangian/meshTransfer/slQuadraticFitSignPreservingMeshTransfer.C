/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slQuadraticFitSignPreservingMeshTransfer.H"
#include "syncTools.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slQuadraticFitSignPreservingMeshTransfer, 0);
    addToRunTimeSelectionTable
    (
        slMeshTransfer,
        slQuadraticFitSignPreservingMeshTransfer,
        Mesh
    );
}


Foam::slQuadraticFitSignPreservingMeshTransfer::
slQuadraticFitSignPreservingMeshTransfer(const fvMesh& mesh)
:
    slQuadraticFitMeshTransfer(mesh),
    oneSigned_
    (
        IOobject
        (
            "slTransferOneSigned",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            true
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        "zeroGradient"
    )
{}


void Foam::slQuadraticFitSignPreservingMeshTransfer::store
(
    const volScalarField& psi
)
{
    slQuadraticFitMeshTransfer::store(psi);

    const fvMesh& mesh = psi.mesh();
    const labelListList& cp = mesh.cellPoints();
    scalarField pMin(mesh.nPoints(), GREAT), pMax(mesh.nPoints(), -GREAT);
    forAll(cp, c)
    {
        for (const label q : cp[c])
        {
            pMin[q] = min(pMin[q], psi[c]);
            pMax[q] = max(pMax[q], psi[c]);
        }
    }
    syncTools::syncPointList(mesh, pMin, minEqOp<scalar>(), scalar(GREAT));
    syncTools::syncPointList(mesh, pMax, maxEqOp<scalar>(), scalar(-GREAT));
    scalarField& f = oneSigned_.primitiveFieldRef();
    forAll(cp, c)
    {
        scalar lo = GREAT, hi = -GREAT;
        for (const label q : cp[c])
        {
            lo = min(lo, pMin[q]);
            hi = max(hi, pMax[q]);
        }
        f[c] = (lo > 0 || hi < 0) ? 1.0 : 0.0;
    }
}


Foam::label Foam::slQuadraticFitSignPreservingMeshTransfer::apply
(
    volScalarField& psi
)
{
    // The values that the mesh mapped: the parent for a child, the volume mean
    // of the children for a merged cell.
    const scalarField mapped(psi.primitiveField());

    const label n = slQuadraticFitMeshTransfer::apply(psi);

    scalarField& p = psi.primitiveFieldRef();
    const scalarField& f = oneSigned_.primitiveField();
    label nGuard = 0;
    forAll(p, c)
    {
        if
        (
            p[c] != mapped[c]
         && f[c] > 0.999
         && mapped[c] != 0
         && sign(p[c]) != sign(mapped[c])
        )
        {
            p[c] = mapped[c];
            ++nGuard;
        }
    }
    // The sum over the ranks (until 2026-12-08 the line below printed the count of
    // the master rank only: 0 in runs whose results differed from the control).
    reduce(nGuard, sumOp<label>());
    if (nGuard > 0)
    {
        psi.correctBoundaryConditions();
    }
    Info<< "slMeshTransfer quadraticFitSignPreserving: " << nGuard
        << " cells kept the sign of their mapped value" << endl;
    return n;
}
