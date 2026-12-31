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
\*---------------------------------------------------------------------------*/

#include "movingClosestPointTraceTwoPass.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(movingClosestPointTraceTwoPass, 0);
    addToRunTimeSelectionTable
    (
        velocityExtension,
        movingClosestPointTraceTwoPass,
        Mesh
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingClosestPointTraceTwoPass::movingClosestPointTraceTwoPass
(
    const fvMesh& mesh
)
:
    movingClosestPointTrace(mesh)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movingClosestPointTraceTwoPass::extendTrace
(
    const volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    tmp<volVectorField>& tUnew,
    tmp<volVectorField>& tUold
)
{
    if (!psiNew_)
    {
        // pass 1, the predictor: the base class
        movingClosestPointTrace::extendTrace(psi, Unew, Uold, tUnew, tUold);
        return;
    }
    if (!UoldExt_)
    {
        FatalErrorInFunction
            << "newLevelSet() was called before the first pass of the step"
            << exit(FatalError);
    }
    // pass 2, the corrector: the interface points of the predicted level
    // set, and the velocity of the new time level there
    locate(psiNew_());
    sampler_->setLevelSet(psiNew_.get());
    boolList newFound;
    tUnew = extendAt("UtraceNewExt", Unew, locator_->points(), newFound);
    const label lost = sampler_->nNotFound();
    sampler_->setLevelSet(nullptr);
    psiNew_.reset(nullptr);

    // a cell takes both velocities from the interface, or none
    vectorField& uN = tUnew.ref().primitiveFieldRef();
    vectorField& uO = UoldExt_().primitiveFieldRef();
    label nPart = 0;
    forAll(uN, c)
    {
        if (newFound[c] != oldFound_[c])
        {
            uN[c] = Unew[c]; uO[c] = Uold[c];
            ++nPart;
        }
    }
    reduce(nPart, sumOp<label>());
    if (nPart)
    {
        tUnew.ref().correctBoundaryConditions();
        UoldExt_().correctBoundaryConditions();
    }
    tUold.cref(UoldExt_());

    Info<< "closestPointTrace, pass 2 (points of the predicted interface): "
        << locator_->nBand() << " band cells, "
        << locator_->nWithoutPoint() << " without a point, "
        << lost << " points not found by the sampler ("
        << sampler_->nRemote() << " on another rank), " << nPart
        << " cells with one of the two points; ";
    locator_->report(Info);
    Info<< endl;
}

// ************************************************************************* //
