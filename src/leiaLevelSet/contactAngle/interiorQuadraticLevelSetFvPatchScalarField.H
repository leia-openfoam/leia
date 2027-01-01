/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::interiorQuadraticLevelSetFvPatchScalarField

Description
    The value of the level set psi on a wall from the quadratic through the
    first three cells along the wall normal (wallContactLine). No contact angle
    is prescribed. It serves the curvature fit, which takes the value of a wall
    face as data; zeroGradient gives that fit the value of the cell centre.

Usage
    \verbatim
    bottom
    {
        type    interiorQuadraticLevelSet;
        value   uniform 0;
    }
    \endverbatim

SourceFiles
    interiorQuadraticLevelSetFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef interiorQuadraticLevelSetFvPatchScalarField_H
#define interiorQuadraticLevelSetFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{

class interiorQuadraticLevelSetFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
public:

    TypeName("interiorQuadraticLevelSet");

    interiorQuadraticLevelSetFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    interiorQuadraticLevelSetFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    interiorQuadraticLevelSetFvPatchScalarField
    (
        const interiorQuadraticLevelSetFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    interiorQuadraticLevelSetFvPatchScalarField
    (
        const interiorQuadraticLevelSetFvPatchScalarField&
    );

    interiorQuadraticLevelSetFvPatchScalarField
    (
        const interiorQuadraticLevelSetFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    virtual tmp<fvPatchField<scalar>> clone() const
    {
        return fvPatchField<scalar>::Clone(*this);
    }

    virtual tmp<fvPatchField<scalar>> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return fvPatchField<scalar>::Clone(*this, iF);
    }

    //- Collective.
    virtual void updateCoeffs();

};

} // End namespace Foam

#endif
