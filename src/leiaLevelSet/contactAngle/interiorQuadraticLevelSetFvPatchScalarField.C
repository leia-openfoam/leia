/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "interiorQuadraticLevelSetFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "wallContactLine.H"

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        interiorQuadraticLevelSetFvPatchScalarField
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interiorQuadraticLevelSetFvPatchScalarField::interiorQuadraticLevelSetFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


Foam::interiorQuadraticLevelSetFvPatchScalarField::interiorQuadraticLevelSetFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{}


Foam::interiorQuadraticLevelSetFvPatchScalarField::interiorQuadraticLevelSetFvPatchScalarField
(
    const interiorQuadraticLevelSetFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::interiorQuadraticLevelSetFvPatchScalarField::interiorQuadraticLevelSetFvPatchScalarField
(
    const interiorQuadraticLevelSetFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf)
{}


Foam::interiorQuadraticLevelSetFvPatchScalarField::interiorQuadraticLevelSetFvPatchScalarField
(
    const interiorQuadraticLevelSetFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::interiorQuadraticLevelSetFvPatchScalarField::updateCoeffs()
{
    if (updated()) { return; }
    operator==(wallContactLine(patch(), this->primitiveField()).wallValue());
    fixedValueFvPatchScalarField::updateCoeffs();
}

// ************************************************************************* //
