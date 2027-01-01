/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::contactRegionGNBCFvPatchVectorField

Description
    The contact region Generalised Navier Boundary Condition (CR-GNBC) for the
    velocity on a wall: Fullana, Kulkarni, Fricke, Popinet, Afkhami, Bothe,
    Zaleski, J. Fluid Mech. 1033 (2026) A2, doi 10.1017/jfm.2026.11332,
    equations (3.6) and (3.7):

        v_t + lambda d(v_t)/dn = U_w + G n_Gamma,     v.n = 0,
        G = (lambda/eta) sigma f(x/eps) (cos(theta_e) - cos(theta_d)),
        f(x/eps) = (1 - tanh^2(x/eps))/eps,

    n the normal out of the domain, x the distance to the contact line along the
    wall, n_Gamma the contact line normal out of the liquid, theta_d the FREE
    angle of the level set (wallContactLine). The equilibrium angle theta_e
    enters here and nowhere else: not in psi and not in the curvature.

    DISCRETE. With the cell value v_c at the distance 1/D from the wall
        v_t = (U_w + G n_Gamma + lambda D v_c,t)/(1 + lambda D).

    NOTES ON THE MODEL
      - f is taken as printed: f(0) = 1/eps, which gives the law (2.32),
        eta U_cl/sigma = (lambda/eps)(cos(theta_e) - cos(theta_d)). Its integral
        is 2, where (2.25) asks for 1.
      - lambda is the same in both phases (Fricke et al. 2019, equation (4.6));
        eta in G is the viscosity of the liquid.
      - lambda and eps are physical lengths of the problem, not settings of the
        method. The paper uses eps = lambda and at least 5 cells for eps.

    sigma, and eta = rho nu of the first phase, come from transportProperties,
    or from the entry sigmaByEta if it is given.

    Without a contact line, or without psi, the condition is Navier slip.

Usage
    \verbatim
    bottom
    {
        type            contactRegionGNBC;
        theta           50;         // equilibrium angle, degrees, in psi < 0
        slipLength      2e-4;       // lambda
        contactWidth    2e-4;       // eps
        wallVelocity    (0 0 0);    // optional
        psi             psi;        // optional
        sigmaByEta      2.117;      // optional
        value           uniform (0 0 0);
    }
    \endverbatim

SourceFiles
    contactRegionGNBCFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef contactRegionGNBCFvPatchVectorField_H
#define contactRegionGNBCFvPatchVectorField_H

#include "directionMixedFvPatchFields.H"

namespace Foam
{

class contactRegionGNBCFvPatchVectorField
:
    public directionMixedFvPatchVectorField
{
    scalar theta_;
    scalar lambda_;
    scalar eps_;
    vector Uw_;
    word psiName_;
    //- Negative: from transportProperties.
    scalar sigmaByEta_;

    //- Time index of the last line in the log.
    label reported_;

    scalar capillaryVelocity() const;

public:

    TypeName("contactRegionGNBC");

    contactRegionGNBCFvPatchVectorField
    (
        const fvPatch&,
        const DimensionedField<vector, volMesh>&
    );

    contactRegionGNBCFvPatchVectorField
    (
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const dictionary&
    );

    contactRegionGNBCFvPatchVectorField
    (
        const contactRegionGNBCFvPatchVectorField&,
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const fvPatchFieldMapper&
    );

    contactRegionGNBCFvPatchVectorField
    (
        const contactRegionGNBCFvPatchVectorField&
    );

    contactRegionGNBCFvPatchVectorField
    (
        const contactRegionGNBCFvPatchVectorField&,
        const DimensionedField<vector, volMesh>&
    );

    virtual tmp<fvPatchField<vector>> clone() const
    {
        return fvPatchField<vector>::Clone(*this);
    }

    virtual tmp<fvPatchField<vector>> clone
    (
        const DimensionedField<vector, volMesh>& iF
    ) const
    {
        return fvPatchField<vector>::Clone(*this, iF);
    }

    //- Collective.
    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
