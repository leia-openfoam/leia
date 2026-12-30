/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slQuadraticFitInteriorExtendedAverageRowsMeshTransfer.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slQuadraticFitInteriorExtendedAverageRowsMeshTransfer, 0);
    addToRunTimeSelectionTable
    (
        slMeshTransfer,
        slQuadraticFitInteriorExtendedAverageRowsMeshTransfer,
        Mesh
    );
}


Foam::slQuadraticFitInteriorExtendedAverageRowsMeshTransfer::
slQuadraticFitInteriorExtendedAverageRowsMeshTransfer(const fvMesh& mesh)
:
    slQuadraticFitInteriorExtendedMeshTransfer(mesh)
{}
