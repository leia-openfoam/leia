/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slTaylor3FootIntegrator.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"
#include "extrapolatedCalculatedFvPatchFields.H"

namespace Foam
{
    defineTypeNameAndDebug(slTaylor3FootIntegrator, 0);
    addToRunTimeSelectionTable(slFootIntegrator, slTaylor3FootIntegrator, Mesh);
}


Foam::slTaylor3FootIntegrator::slTaylor3FootIntegrator(const fvMesh& mesh)
:
    slFootIntegrator(mesh)
{}


void Foam::slTaylor3FootIntegrator::feet
(
    const volVectorField& uNew,
    const volVectorField& uOld,
    const scalar dt,
    pointField& feet
) const
{
    const volVectorField& C = mesh_.C();
    const volTensorField gradU(fvc::grad(uNew, "gradU"));

    // a = (u_new - u_old)/dt + (u_new . grad) u_new, cell values; the patch
    // values follow from correctBoundaryConditions (adjacent cell value on a
    // physical patch, the neighbour value on a processor patch).
    volVectorField a
    (
        IOobject
        (
            "footAccel",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh_,
        dimensionedVector(dimVelocity/dimTime, Zero),
        extrapolatedCalculatedFvPatchVectorField::typeName
    );
    vectorField& aI = a.primitiveFieldRef();
    forAll(aI, c)
    {
        aI[c] = (uNew[c] - uOld[c])/dt + (uNew[c] & gradU[c]);
    }
    a.correctBoundaryConditions();

    const volTensorField gradA(fvc::grad(a, "gradU"));

    forAll(C, c)
    {
        const vector& uN = uNew[c];
        const vector j = (uN & gradA[c]);
        feet[c] = C[c] - uN*dt + 0.5*aI[c]*dt*dt - (dt*dt*dt/6.0)*j;
    }
}

// ************************************************************************* //
