/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "symmetryPlaneLevelSetFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        symmetryPlaneLevelSetFvPatchScalarField
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::symmetryPlaneLevelSetFvPatchScalarField::symmetryPlaneLevelSetFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


Foam::symmetryPlaneLevelSetFvPatchScalarField::symmetryPlaneLevelSetFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{}


Foam::symmetryPlaneLevelSetFvPatchScalarField::symmetryPlaneLevelSetFvPatchScalarField
(
    const symmetryPlaneLevelSetFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::symmetryPlaneLevelSetFvPatchScalarField::symmetryPlaneLevelSetFvPatchScalarField
(
    const symmetryPlaneLevelSetFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::symmetryPlaneLevelSetFvPatchScalarField::updateCoeffs()
{
    if (updated()) { return; }

    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& psi = this->primitiveField();
    const labelUList& fc = patch().faceCells();
    const vectorField inward(-patch().nf());

    // the cell values with the values behind the coupled patches
    volScalarField cells
    (
        IOobject
        (
            "symmetryPlanePsi", mesh.time().timeName(), mesh.thisDb(),
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        mesh, dimensionedScalar(dimless, Zero),
        calculatedFvPatchScalarField::typeName
    );
    cells.primitiveFieldRef() = psi;
    cells.correctBoundaryConditions();

    // for every face: the neighbour that is most nearly straight behind P
    scalarField best(size(), 0.0), dN(size(), 0.0), psiN(size(), 0.0);
    labelList face(mesh.nCells(), -1);
    forAll(fc, i) { face[fc[i]] = i; }
    auto offer = [&](const label c, const vector& d, const scalar value)
    {
        const label i = face[c];
        if (i < 0) { return; }
        const scalar along = d & inward[i];
        if (along > best[i]*mag(d))
        {
            best[i] = along/mag(d); dN[i] = along; psiN[i] = value;
        }
    };
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, f)
    {
        const vector d(C[nei[f]] - C[own[f]]);
        offer(own[f], d, psi[nei[f]]);
        offer(nei[f], vector(-d), psi[own[f]]);
    }
    forAll(mesh.boundary(), pi)
    {
        const fvPatch& pp = mesh.boundary()[pi];
        if (!pp.coupled()) { continue; }
        const vectorField d(pp.delta());
        const scalarField other(cells.boundaryField()[pi].patchNeighbourField());
        forAll(d, i) { offer(pp.faceCells()[i], d[i], other[i]); }
    }

    scalarField wall(size());
    forAll(wall, i)
    {
        const scalar p = psi[fc[i]];
        const scalar d0 = (C[fc[i]] - patch().Cf()[i]) & inward[i];
        const scalar d1 = d0 + dN[i];
        // no neighbour behind P: a mesh of one layer, zero gradient
        wall[i] = best[i] > 0 ? p - (psiN[i] - p)*sqr(d0)/(sqr(d1) - sqr(d0)) : p;
    }
    operator==(wall);
    fixedValueFvPatchScalarField::updateCoeffs();
}

// ************************************************************************* //
