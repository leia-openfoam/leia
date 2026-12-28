/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slQuadraticFitInteriorExtendedMeshTransfer.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slQuadraticFitInteriorExtendedMeshTransfer, 0);
    addToRunTimeSelectionTable
    (
        slMeshTransfer,
        slQuadraticFitInteriorExtendedMeshTransfer,
        Mesh
    );
}


Foam::slQuadraticFitInteriorExtendedMeshTransfer::
slQuadraticFitInteriorExtendedMeshTransfer(const fvMesh& mesh)
:
    slQuadraticFitMeshTransfer(mesh)
{}


void Foam::slQuadraticFitInteriorExtendedMeshTransfer::store
(
    const volScalarField& psi
)
{
    slQuadraticFitMeshTransfer::store(psi);

    const fvMesh& mesh = psi.mesh();
    grad_.correctBoundaryConditions();
    hess_.correctBoundaryConditions();
    centre_.correctBoundaryConditions();
    vectorField& g = grad_.primitiveFieldRef();
    symmTensorField& H = hess_.primitiveFieldRef();
    const vectorField& x = centre_.primitiveField();

    boolList linear(mesh.nCells(), false);
    label nLinear = 0, nKept = 0;
    forAll(H, c) { if (mag(H[c]) == 0) { linear[c] = true; ++nLinear; } }

    // sums over the neighbours with a quadratic fit
    vectorField gs(mesh.nCells(), Zero);
    symmTensorField Hs(mesh.nCells(), Zero);
    labelList n(mesh.nCells(), Zero);
    auto add = [&]
    (
        const label c, const vector& gn, const symmTensor& Hn, const vector& xn
    )
    {
        if (!linear[c] || mag(Hn) == 0) { return; }
        gs[c] += gn + (Hn & (x[c] - xn));
        Hs[c] += Hn;
        ++n[c];
    };
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, f)
    {
        add(own[f], g[nei[f]], H[nei[f]], x[nei[f]]);
        add(nei[f], g[own[f]], H[own[f]], x[own[f]]);
    }
    forAll(mesh.boundary(), p)
    {
        if (!grad_.boundaryField()[p].coupled()) { continue; }
        const vectorField gn(grad_.boundaryField()[p].patchNeighbourField());
        const symmTensorField Hn(hess_.boundaryField()[p].patchNeighbourField());
        const vectorField xn(centre_.boundaryField()[p].patchNeighbourField());
        const labelUList& fc = mesh.boundary()[p].faceCells();
        forAll(fc, i) { add(fc[i], gn[i], Hn[i], xn[i]); }
    }
    forAll(linear, c)
    {
        if (!linear[c]) { continue; }
        if (n[c] == 0) { ++nKept; continue; }
        g[c] = gs[c]/n[c];
        H[c] = Hs[c]/scalar(n[c]);
    }
    reduce(nLinear, sumOp<label>());
    reduce(nKept, sumOp<label>());
    if (nLinear > 0)
    {
        Info<< "slQuadraticFitInteriorExtendedMeshTransfer: " << nLinear
            << " cells with a linear fit, " << nLinear - nKept
            << " with the polynomial of their neighbours" << endl;
    }
}

// ************************************************************************* //
