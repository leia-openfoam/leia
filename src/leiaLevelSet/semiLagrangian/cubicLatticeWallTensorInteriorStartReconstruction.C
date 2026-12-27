/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeWallTensorInteriorStartReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "calculatedFvPatchFields.H"

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeWallTensorInteriorStartReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeWallTensorInteriorStartReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::cubicLatticeWallTensorInteriorStartReconstruction::prepareInitialFaceValues
(
    const volScalarField& psi
)
{
    volScalarField pc
    (
        IOobject("wallTensorPsi", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
        mesh_, dimensionedScalar(psi.dimensions(), Zero),
        calculatedFvPatchScalarField::typeName
    );
    pc.primitiveFieldRef() = psi.primitiveField();
    pc.correctBoundaryConditions();

    volVectorField d2
    (
        IOobject("wallTensorSecondDiff", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
        mesh_, dimensionedVector(psi.dimensions(), Zero),
        calculatedFvPatchVectorField::typeName
    );
    vectorField& s = d2.primitiveFieldRef();
    List<FixedList<label, 3>> n(mesh_.nCells(), FixedList<label, 3>(0));
    const scalarField& p = pc.primitiveField();
    const scalarField& V = mesh_.V();

    // the neighbour at the distance d of cell c: counted if it is one cell size
    // away along one axis (a cell of another level is not)
    auto add = [&](const label c, const vector& d, const scalar pn)
    {
        const scalar h = Foam::cbrt(V[c]);
        for (label a = 0; a < 3; ++a)
        {
            vector r(d);
            r[a] = mag(r[a]) - h;
            if (mag(r) < 1e-4*h) { s[c][a] += pn - p[c]; ++n[c][a]; }
        }
    };

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& C = mesh_.C().primitiveField();
    forAll(nei, f)
    {
        const vector d(C[nei[f]] - C[own[f]]);
        add(own[f], d, p[nei[f]]);
        add(nei[f], -d, p[own[f]]);
    }
    forAll(pc.boundaryField(), pi)
    {
        const fvPatchScalarField& pf = pc.boundaryField()[pi];
        if (!pf.coupled()) { continue; }
        const scalarField pn(pf.patchNeighbourField());
        const vectorField d(pf.patch().delta());
        const labelUList& fc = pf.patch().faceCells();
        forAll(pn, i) { add(fc[i], d[i], pn[i]); }
    }
    forAll(s, c)
    {
        for (label a = 0; a < 3; ++a) { if (n[c][a] != 2) { s[c][a] = GREAT; } }
    }
    d2.correctBoundaryConditions();
    collectFor(wallCells_, d2, stSecondDiff_);

    label nFaces = 0, nLinear = 0;
    for (const label c : wallCells_)
    {
        for (label a = 0; a < 3; ++a)
        {
            if (side_[c][a] == 0 || wallFace_[c][a] < 0) { continue; }
            label id[3] = {1, 1, 1};
            id[a] = 2;
            const label t = 9*id[0] + 3*id[1] + id[2];
            ++nFaces;
            if (stSecondDiff_[c][tRaw_[c][t]][a] > 0.5*GREAT) { ++nLinear; }
        }
    }
    reduce(nFaces, sumOp<label>());
    reduce(nLinear, sumOp<label>());
    Info<< "cubicLatticeWallTensorInteriorStart: first values of " << nFaces
        << " boundary faces available from the interior, " << nLinear
        << " of them linear" << endl;
}


Foam::scalar Foam::cubicLatticeWallTensorInteriorStartReconstruction::initialFaceValue
(
    const label c,
    const label a,
    const volScalarField& psi
) const
{
    // the inward cell: node 2 on the axis a, node 1 on the other axes
    label id[3] = {1, 1, 1};
    id[a] = 2;
    const label t = 9*id[0] + 3*id[1] + id[2];
    if (tKind_[c][t] != 0)
    {
        FatalErrorInFunction
            << "the inward tensor point of cell " << c << " on axis " << a
            << " is not a cell" << exit(FatalError);
    }
    const label r = tRaw_[c][t];
    const scalar d2 = stSecondDiff_[c][r][a];
    return 1.5*psi[c] - 0.5*stPsi_[c][r] + (d2 > 0.5*GREAT ? 0.0 : 0.375*d2);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeWallTensorInteriorStartReconstruction::
cubicLatticeWallTensorInteriorStartReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorKeptInflowReconstruction(mesh)
{}

// ************************************************************************* //
