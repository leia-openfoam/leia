/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2022 Tomislav Maric, TU Darmstadt 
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

Application
    leiaLevelSetTwoPhaseFoam  

Group
    grpMultiphaseSolvers

Description
    A solver for two incompressible, isothermal immiscible fluids using the
    Linear Least-Squares 0-Level Set (LLS0LS) method.  

    Reference:
    \verbatim

    \endverbatim

    Implementation based off the interIsoFoam solver. 

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "isoAdvection.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "incompressibleInterPhaseTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "CorrectPhi.H"
#include "fvcSmooth.H"
#include "dynamicRefineFvMesh.H"

// Leia Level Set Method
#include "phaseIndicator.H"
#include "redistancer.H"
#include "sdplsSource.H"
#include "surfaceTensionForce.H"
#include "fluxReconstruction.H"   // updateFaceDensity.H
#include "narrowBand.H"
#include "volumeCorrection.H"
#include "velocityExtension.H"
#include "pressureFaceCoefficient.H"
// Production curvature: the SL reconstruction machinery reused READ-ONLY as a
// spatial kappa evaluator (see reconstructedCurvatureFields.H).
#include "slReconstruction.H"
#include "stabilizedFootPointFaceCurvature.H"
// Geometric face area fractions for the two-phase mass flux (shared with the
// semi-Lagrangian two-phase solver).
#include "faceAreaFraction.H"

#include "advectionErrors.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "leiaVersionRegistry.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "A solver for two incompressible, isothermal immiscible fluids using the Least-Squares 0-Level Set (LLS0LS) method."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    Foam::leia::reportVersions(Info);   // which leia libraries, from which commit
    Foam::leia::writeVersions(runTime); // the same lines in <case>/leia.version
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "volumeCorrectionFields.H"
    #include "velocityExtensionFieldsEuler.H"

    // THE TWO-PHASE MASS FLUX (2026-09-27): the same models, dictionary and
    // defaults as the semi-Lagrangian two-phase solver (levelSet.massFlux:
    // interpolatedDensity | geometricFaceDensity | rhoLENT). Before this, rho,
    // rhoPhi and muf kept their t = 0 values for the whole run (rho was
    // reassigned only on a dynamic mesh refinement), so a moving interface
    // carried the initial density and viscosity fields.
    #include "createMassFluxFields.H"
    #include "createPressureFaceCoefficient.H"

    // PIMPLE.psiOuterCorrectors (default no): rebuild the interface -- band,
    // phase indicator, mixture, face density -- on EVERY outer corrector from
    // the current psi iterate, instead of once on the final corrector. psi
    // itself is re-solved on every corrector in both settings (alphaEqn.H).
    // The same switch in the semi-Lagrangian solver re-advects psi and
    // rebuilds the interface on every corrector.
    const Switch psiOuterCorrectors
    (
        static_cast<const fvSolution&>(mesh).subOrEmptyDict("PIMPLE")
            .getOrDefault<Switch>("psiOuterCorrectors", false)
    );
    Info<< "PIMPLE.psiOuterCorrectors "
        << (psiOuterCorrectors ? "yes: the interface is rebuilt on every"
                                 " outer corrector"
                               : "no: the interface is rebuilt on the final"
                                 " outer corrector")
        << nl << endl;

    // The face density and the face viscosity start from the initial
    // interface, so the first outer corrector of the first step does not use
    // the construction values (rhof = interpolate(rho), alphaf = 0).
    // alpha2 first: createFields.H recomputes alpha1 from psi after the
    // mixture set alpha2 = 1 - alpha1 from the alpha file.
    alpha2 = 1.0 - alpha1;
    #include "updateFaceDensity.H"

    #include "initCorrectPhi.H"
    #include "createUfIfPresent.H"

    // #include "CourantNo.H"
    const volScalarField& alpha = alpha1;
    #include "errorCalculation.H"
    
    #include "setInitialDeltaT.H"

    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;
    
    #include "YoungLaplaceEqn.H"
    p_rgh.write();

    while (runTime.run())
    {
        #include "readDyMControls.H"
        #include "CourantNo.H"
        #include "alphaCourantNo.H"
        #include "setDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                if (isA<dynamicRefineFvMesh>(mesh))
                {
                    // TODO(TM): recover the fluid interface on refined mesh. 
                }

                mesh.update();

                if (mesh.changing())
                {
                    gh = (g & mesh.C()) - ghRef;
                    ghf = (g & mesh.Cf()) - ghRef;

                    if (isA<dynamicRefineFvMesh>(mesh))
                    {
                        // TODO(TM)
                        // Map the phase indicator.
                        // advector.surf().mapAlphaField();
                        alpha2 = 1.0 - alpha1;
                        alpha2.correctBoundaryConditions();
                        // Compute cell-centered density.
                        rho == alpha1*rho1 + alpha2*rho2;
                        rho.correctBoundaryConditions();
                        rho.oldTime() = rho;
                        alpha2.oldTime() = alpha2;
                    }

                    MRF.update();

                    if (correctPhi)
                    {
                        // Calculate absolute flux
                        // from the mapped surface velocity
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        // Make the flux relative to the mesh motion
                        fvc::makeRelative(phi, U);

                        mixture.correct();
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            // TODO(TM): enable time-step sub-cycling. 
            // #include "alphaControls.H"
            // #include "alphaEqnSubcycle.H"
            // Solve for the phase indicator.
            #include "alphaEqn.H"
            // Production curvature refresh: psi is current, the momentum
            // predictor below reads the force built from kappa.
            #include "reconstructedCurvatureUpdate.H"

            // Update viscosity. 
            mixture.correct();

            if (pimple.frozenFlow())
            {
                continue;
            }

            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
            }
        }

        // rhoLENT: the auxiliary density served the pressure-velocity
        // coupling; reset rho to the geometric mixture for the output and the
        // next time level (rhoLENT Algorithm 1, step 13). No-op otherwise.
        #include "resetRhoLENT.H"

        reportErrors(
            errorFile, 
            psi, 
            psi0, 
            alpha, 
            alpha0, 
            phi,
            CoNum
        );

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
