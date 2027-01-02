/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::symmetryPlaneLevelSetFvPatchScalarField

Description
    The value of the level set psi on a plane of symmetry that the mesh has as
    a slip wall: the parabola that is even about the plane, through the cell P
    at the wall and its neighbour N across the face opposite to the wall,
        psi_w = psi_P - (psi_N - psi_P) d_P^2/(d_N^2 - d_P^2),
    d_P and d_N the distances of the two cell centres from the plane. On cubes
    psi_w = (9 psi_P - psi_N)/8. Exact for a quadratic psi with a zero normal
    derivative on the plane; second order in the tangential offset of N on a
    mesh where N is not straight behind P.

    WHY. The curvature fit takes the value of a wall face as data. zeroGradient
    gives it the value of the cell centre: the normal second derivative is then
    a third too high. interiorQuadraticLevelSet extrapolates from the interior:
    exact at the start, but nothing says that the interface is normal to the
    plane, so a kink at the plane has no curvature and grows (MEASURED
    2027-01-02, capillaryJet3D, N = 32: the slope of the jet at x = +-1/2 left
    zero and the radii grew 69 % faster than the linear theory).

    Collective: the neighbour can be on another rank.

Usage
    \verbatim
    xMin
    {
        type    symmetryPlaneLevelSet;
        value   uniform 0;
    }
    \endverbatim

SourceFiles
    symmetryPlaneLevelSetFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef symmetryPlaneLevelSetFvPatchScalarField_H
#define symmetryPlaneLevelSetFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{

class symmetryPlaneLevelSetFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
public:

    TypeName("symmetryPlaneLevelSet");

    symmetryPlaneLevelSetFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    symmetryPlaneLevelSetFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    symmetryPlaneLevelSetFvPatchScalarField
    (
        const symmetryPlaneLevelSetFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    symmetryPlaneLevelSetFvPatchScalarField
    (
        const symmetryPlaneLevelSetFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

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
