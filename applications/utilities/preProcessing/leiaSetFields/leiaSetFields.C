/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021 Tomislav Maric, TU Darmstadt 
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
    leiaSetFields

Description
    Initialization of signed-distance fields.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "levelSetImplicitSurfaces.H"
#include "phaseIndicator.H"
#include "profile.H"
#include "narrowBand.H"
#include "processorFvPatchField.H"
#include <math.h>


void setField
(
    volScalarField& psi, 
    autoPtr<profile> LSprofile_ptr
)
{
    const auto& mesh = psi.mesh();
    const auto& cellCenters = mesh.C();

    forAll(psi, cellI)
        psi[cellI] = LSprofile_ptr->value(cellCenters[cellI]);
    
    const auto& Cf = mesh.Cf();
    const auto& CfBoundaryField = Cf.boundaryField(); 
    auto& psiBoundaryField = psi.boundaryFieldRef();  
    const auto& meshBoundary = mesh.boundary(); 

    // Prescribe values at coupled boundary patches.
    forAll(meshBoundary, patchI)
    {
        // const fvPatch& patch = meshBoundary[patchI]; 
        // if (isA<coupledFvPatch>(patch))
        // {
            const auto& CfPatchField = CfBoundaryField[patchI];
            auto& psiPatchField = psiBoundaryField[patchI]; 
            forAll(psiPatchField, faceI)
            {
                psiPatchField[faceI] = LSprofile_ptr->value(CfPatchField[faceI]);
            }
        // }
    }
    
    psi.correctBoundaryConditions();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption("alphaName", "word", "Name of the volume fraction field.");
    
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    
    const auto alphaName = args.getOrDefault<word>("alphaName", "alpha");

    #include "createFields.H"

    setField(psi, LSprofile_ptr);
    // The narrow band of the NEW psi, before the phase indicator reads it. createFields.H
    // computes the band from the psi FILE that it finds: on a first call (0/psi from
    // 0.org) every cell is in the band, so a cell that the interface cuts only at a
    // corner got a volume fraction between 0 and 1 that the solver, with its own band,
    // does not keep. MEASURED 2026-12-01: the translating droplet 3D (R/h = 10) then has
    // a velocity disturbance of 1.64e-2 m/s at step 2, against 3.77e-4 m/s with this
    // order (config/slAmr/twoPhaseTranslatingStartAlpha3D.yaml).
    narrowBand->calc();
    phaseInd->calcPhaseIndicator(alpha, psi);

    psi.write();
    alpha.write();


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Checking the marker field convergence.
    OFstream initFile("leiaSetFields.csv"); 
    // Discretization length
    scalar h = Foam::max(Foam::pow(mesh.deltaCoeffs(),-1)).value();
    // |\Omega^-(t=0)|
    scalar V0 = gSum((alpha * mesh.V())());
    initFile << "H,VOL_ALPHA_0\n";
    initFile << h << "," << V0 << "\n";

    Info<< nl;
    runTime.printExecutionTime(Info);

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
