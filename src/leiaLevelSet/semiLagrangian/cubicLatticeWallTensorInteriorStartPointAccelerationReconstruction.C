/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug
    (
        cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction,
        0
    );
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction,
        Mesh
    );
}

Foam::cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction::
cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorInteriorStartReconstruction(mesh)
{}
