/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slQuadraticFitAverageRowsMeshTransfer.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slQuadraticFitAverageRowsMeshTransfer, 0);
    addToRunTimeSelectionTable
    (
        slMeshTransfer,
        slQuadraticFitAverageRowsMeshTransfer,
        Mesh
    );
}


Foam::slQuadraticFitAverageRowsMeshTransfer::
slQuadraticFitAverageRowsMeshTransfer(const fvMesh& mesh)
:
    slQuadraticFitMeshTransfer(mesh)
{}
