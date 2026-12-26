/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.
Class
    Foam::meanDensityFaceCoefficient

Description
    The face coefficient of the pressure equation from the MEAN of the cell
    coefficients A, the form of Basilisk (STATUS 11.49 items 75 and 76):

        rAUf = 1/linearInterpolate(A)   (A = 1/rAU; the ARITHMETIC mean of the
                                         two cell densities: on a uniform mesh
                                         the density of the mean volume
                                         fraction, Basilisk's
                                         alpha_f = 1/rho((f_P + f_N)/2))
        U    = HbyA + reconstruct(rAUf (G_f - snGrad(p) |S_f|))
                                        (the cell velocity from the face
                                         accelerations, as Basilisk's centred
                                         gradient from the face values)

    WHY. The CSF force has the weight alpha_N - alpha_P on every face where
    the volume fractions differ, also on a face next to the gas that the
    interface does not touch. With the default coefficient such a face has
    about twice the density of the gas; with this one it has the density of
    the mean volume fraction, so the force and the inertia are spread over the
    same faces. Where the force and the pressure gradient balance, the two
    forms give the same result.

    The functions belong together: this rAUf with the cell velocity of the
    default model DIVERGED at step 5 (item 75), because the gas cells answered
    a face residual with the coefficient of the gas while their fluxes
    answered with the coefficient of the mean density.

    The same pairing in the other places that hold the face value of 1/A
    (item 77, 2026-12-26; in item 76 they still had the default form):

        ddtCorrCoeff = rAUf linearInterpolate(rho)
                                        (the time-derivative correction of
                                         the predicted flux; A_f is the mean
                                         of A, so its time term holds the mean
                                         of rho)
        cellForce    = A reconstruct(rAUf (G_f - snGrad(p)) |S_f|)
                                        (the momentum predictor)

    and the solver calls rAUf() for the flux correction after a change of the
    mesh and cellVelocityCorrection() for its residual diagnostics.

    MEASURED on the oscillating droplet, uniform N = 80 (item 75, as a
    diagnostic switch): the parasitic velocity of the gas falls 3 to 6 times,
    the viscous work of the interface cells from 5.6 to 2.0 1/s; the capillary
    sink and the total damping rate of the per-cell curvature do not change.

    fvSolution:
        levelSet { pressureFaceCoefficient { type meanDensity; } }

SourceFiles
    meanDensityFaceCoefficient.C

\*---------------------------------------------------------------------------*/

#ifndef meanDensityFaceCoefficient_H
#define meanDensityFaceCoefficient_H

#include "pressureFaceCoefficient.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class meanDensityFaceCoefficient
:
    public pressureFaceCoefficient
{
public:

    TypeName("meanDensity");

    meanDensityFaceCoefficient(const fvMesh& mesh);

    virtual ~meanDensityFaceCoefficient() = default;

    virtual tmp<surfaceScalarField> rAUf(const volScalarField& rAU) const;

    virtual tmp<volVectorField> cellVelocityCorrection
    (
        const volScalarField& rAU,
        const surfaceScalarField& rAUf,
        const surfaceScalarField& faceFlux
    ) const;

    //- rAUf linearInterpolate(rho): the face density of the time term of
    //  A_f = linearInterpolate(A) is the linear interpolate of rho
    virtual tmp<surfaceScalarField> ddtCorrCoeff
    (
        const volScalarField& rho,
        const volScalarField& rAU,
        const surfaceScalarField& rAUf
    ) const;

    //- A reconstruct(rAUf faceForce): the predictor gives the cell the
    //  mean of the face accelerations, as the corrector does
    virtual tmp<volVectorField> cellForce
    (
        const fvVectorMatrix& UEqn,
        const surfaceScalarField& faceForce
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
