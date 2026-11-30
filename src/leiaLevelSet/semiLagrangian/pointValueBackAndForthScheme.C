/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "pointValueBackAndForthScheme.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(pointValueBackAndForthScheme, 0);
    addToRunTimeSelectionTable(slScheme, pointValueBackAndForthScheme, Mesh);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pointValueBackAndForthScheme::pointValueBackAndForthScheme
(
    const fvMesh& mesh
)
:
    pointValueScheme(mesh),
    boundaryCell_(mesh.nCells(), false)
{
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    forAll(pbm, pi)
    {
        const polyPatch& pp = pbm[pi];
        if (pp.coupled() || isA<emptyPolyPatch>(pp)) { continue; }
        const labelUList& fc = pp.faceCells();
        forAll(fc, i) { boundaryCell_[fc[i]] = true; }
    }
    label n = 0;
    forAll(boundaryCell_, c) { if (boundaryCell_[c]) { ++n; } }
    reduce(n, sumOp<label>());
    Info<< "pointValueBackAndForth: three steps per time step; " << n
        << " boundary cells are not corrected" << endl;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::pointValueBackAndForthScheme::advance
(
    volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    slReconstruction& recon,
    slCorrector& corrector
)
{
    // psi^n with its boundary values, which belong to the time level n
    const volScalarField psiNf("slBackAndForthPsiN", psi);
    const scalarField& psiN = psiNf.primitiveField();

    // forward and back, without a change of the boundary state
    advanceBoundary_ = false;
    pointValueScheme::advance(psi, Unew, Uold, recon, corrector);
    {
        // the reversed flow: its new time level is u^n, its old one u^{n+1}
        const volVectorField UrevNew("slBackAndForthUNew", -Uold);
        const volVectorField UrevOld("slBackAndForthUOld", -Unew);
        pointValueScheme::advance(psi, UrevNew, UrevOld, recon, corrector);
    }

    // psi^* = psi^n + (psi^n - psi_b)/2; a boundary cell keeps psi^n
    scalarField& p = psi.primitiveFieldRef();
    forAll(p, c)
    {
        p[c] = boundaryCell_[c] ? psiN[c] : 1.5*psiN[c] - 0.5*p[c];
    }
    // Coupled patches get the values of psi^*. Every other patch gets the
    // values of the time level n back: the step below must read the boundary
    // data that the plain step reads (a time-dependent patch value would be
    // at the level n + 1 here).
    psi.correctBoundaryConditions();
    forAll(psi.boundaryField(), pi)
    {
        if (!psi.boundaryField()[pi].coupled())
        {
            psi.boundaryFieldRef()[pi] == psiNf.boundaryField()[pi];
        }
    }

    // the step of the time level, with the boundary state
    advanceBoundary_ = true;
    pointValueScheme::advance(psi, Unew, Uold, recon, corrector);
}

// ************************************************************************* //
