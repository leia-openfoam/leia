/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeContinuedElementQuadricReconstruction.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeContinuedElementQuadricReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeContinuedElementQuadricReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeContinuedElementQuadricReconstruction::
cubicLatticeContinuedElementQuadricReconstruction(const fvMesh& mesh)
:
    cubicLatticeLiquidElementQuadricReconstruction(mesh)
{
    Info<< "cubicLatticeContinuedElementQuadric: two-sided elements" << endl;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeContinuedElementQuadricReconstruction::cellElement
(
    const label c,
    vector& y,
    vector& n
) const
{
    return cubicLatticeElementQuadricReconstruction::cellElement(c, y, n);
}


// ************************************************************************* //
