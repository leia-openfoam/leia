/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug
    (
        cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction,
        0
    );
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction,
        Mesh
    );
}

Foam::cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction::
cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction(mesh)
{}
