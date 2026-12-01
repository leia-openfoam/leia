/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::characteristicProfileFvPatchScalarField

Description
    The EXACT level-set function of a prescribed flow as the value of a patch:
    psi(x_f, t) = psi_0(X), with X the point that the flow carries to the face
    centre x_f in the time t (the level-set function is constant along the
    characteristics). It generalises rigidMotionProfile to every velocity model
    that has velocityModel::velocity(x): the prescribed velocity is v0(x) f(t),
    f = cos(pi t/tau) (oscillating) or 1, so that X solves dX/ds = -v0(X),
    X(0) = x_f, up to s(t) = (tau/pi) sin(pi t/tau) or t.

    WHY (2026-12-01, STATUS 11.47). The wall treatment cubicLatticeWallTensor
    needs a datum where the flow enters. The 3D shear flow enters through z = 0
    and z = 1, and its case had none (zeroGradient): the wall treatment was
    verified in rigid motions only. With this patch value the datum of a
    deforming prescribed flow is exact.

    The flow in s is steady, so that X(s + d) is X(s) carried back by d. The
    points are advanced by the increment of s of each time step (classical RK4,
    steps of at most 0.005 in s) and are traced from x_f again only when the
    patch changes its size. 0.005 is a setting of the reference data, one value
    for every case, and not a setting of the method.

    Static meshes: on a dynamic mesh every change of the patch traces all
    points again from s = 0, which is slow.

Usage
    \verbatim
    left
    {
        type      characteristicProfile;
    }
    \endverbatim

SourceFiles
    characteristicProfileFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef characteristicProfileFvPatchScalarField_H
#define characteristicProfileFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "levelSetImplicitSurfaces.H"
#include "profile.H"
#include "velocityModel.H"

namespace Foam
{

class characteristicProfileFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    //- Built at the first use.
    mutable autoPtr<implicitSurface> surface_;
    mutable autoPtr<profile> profile_;
    mutable autoPtr<velocityModel> velocityModel_;

    //- The feet of the characteristics through the face centres, and the
    //  pseudo-time s to which they belong.
    mutable vectorField feet_;
    //- The face centres from which feet_ were traced.
    mutable vectorField Cf0_;
    mutable scalar sFeet_;

    //- Carry the points back along the steady flow v0 by the pseudo-time ds.
    void carryBack(vectorField& X, const scalar ds) const;

    tmp<scalarField> exact() const;

public:

    TypeName("characteristicProfile");

    characteristicProfileFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    characteristicProfileFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    characteristicProfileFvPatchScalarField
    (
        const characteristicProfileFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    characteristicProfileFvPatchScalarField
    (
        const characteristicProfileFvPatchScalarField&
    );

    characteristicProfileFvPatchScalarField
    (
        const characteristicProfileFvPatchScalarField&,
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

    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
