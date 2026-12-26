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
    Foam::pressureFaceCoefficient

Description
    Run-time selectable family for the FACE COEFFICIENT of the pressure
    equation of the two-phase solvers (STATUS 11.49 item 76, 2026-12-26).

    The face flux of the pressure equation is
        phi_f = (HbyA)_f . S_f + rAUf (G_f - snGrad(p_rgh) |S_f|),
    with G_f the face force (surface tension, buoyancy) and rAUf the face
    value of 1/A, A the diagonal coefficient of the momentum matrix (about
    1.5 rho/deltaT for the backward scheme). rAUf decides how much flux a
    force that the pressure does not balance makes, so it is the inertia of
    the face. The family owns EVERY use of the face value of 1/A in the
    solver, because they must fit together (supervisor, 2026-12-26):

        rAUf(rAU)                 the face coefficient from the cell field 1/A
                                  (force flux, pressure boundary condition,
                                  Laplacian, flux correction after a change
                                  of the mesh)
        cellVelocityCorrection()  the cell velocity that belongs to the face
                                  flux correction rAUf (G_f - snGrad(p) |S_f|)
                                  (corrector, residual diagnostics)
        ddtCorrCoeff()            rho_f/A_f, the coefficient of the
                                  time-derivative correction of the predicted
                                  flux (the Rhie-Chow term of the old flux)
        cellForce()               the cell force of the momentum predictor
                                  that belongs to the face force

    This base class is the inert default, type interpolatedCellCoefficient,
    the form of interFoam and of the solver before item 76:
        rAUf = fvc::interpolate(1/A)        (linear: the HARMONIC mean of the
                                             two cell densities; on a face
                                             next to the gas, about twice the
                                             density of the gas)
        U    = HbyA + (1/A) reconstruct(G_f - snGrad(p) |S_f|).

    Selected by
        levelSet { pressureFaceCoefficient { type ...; } }
    in fvSolution; an absent entry selects this class. A solver constructs
    the family once (createPressureFaceCoefficient.H) and calls the two
    functions in pEqn.H; it does not test the type.

SourceFiles
    pressureFaceCoefficient.C

\*---------------------------------------------------------------------------*/

#ifndef pressureFaceCoefficient_H
#define pressureFaceCoefficient_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvMatrices.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class pressureFaceCoefficient
{
protected:

    const fvMesh& mesh_;


public:

    TypeName("interpolatedCellCoefficient");

    declareRunTimeSelectionTable
    (
        autoPtr,
        pressureFaceCoefficient,
        Mesh,
        (const fvMesh& mesh),
        (mesh)
    );

    pressureFaceCoefficient(const fvMesh& mesh);

    //- Select from fvSolution levelSet.pressureFaceCoefficient.type
    static autoPtr<pressureFaceCoefficient> New(const fvMesh& mesh);

    virtual ~pressureFaceCoefficient() = default;

    //- The face coefficient from the cell field rAU = 1/A
    virtual tmp<surfaceScalarField> rAUf(const volScalarField& rAU) const;

    //- The cell velocity correction that belongs to the face flux correction
    //  faceFlux = rAUf (G_f - snGrad(p) |S_f|)
    virtual tmp<volVectorField> cellVelocityCorrection
    (
        const volScalarField& rAU,
        const surfaceScalarField& rAUf,
        const surfaceScalarField& faceFlux
    ) const;

    //- The coefficient of the time-derivative correction of the predicted
    //  flux, phiHbyA = flux(HbyA) + ddtCorrCoeff ddtCorr(U, phi, Uf). It is
    //  rho_f/A_f of the face momentum equation: the face coefficient times
    //  the face density of its time term. Default: fvc::interpolate(rho/A).
    virtual tmp<surfaceScalarField> ddtCorrCoeff
    (
        const volScalarField& rho,
        const volScalarField& rAU,
        const surfaceScalarField& rAUf
    ) const;

    //- The cell force of the momentum predictor that belongs to the face
    //  force faceForce = (G_f - snGrad(p)) |S_f|: the predictor must give
    //  the cell the force that cellVelocityCorrection gives it in the
    //  corrector, A U = H + cellForce. Default: fvc::reconstruct(faceForce).
    virtual tmp<volVectorField> cellForce
    (
        const fvVectorMatrix& UEqn,
        const surfaceScalarField& faceForce
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
