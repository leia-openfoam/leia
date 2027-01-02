/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction

Description
    DIAGNOSTIC (2027-01-02, STATUS 11.59 item 42). As the base class, but a wall
    point whose departure point lies behind the wall takes the interpolant of its
    cell there, where the base class takes the boundary datum. An extended
    velocity is not parallel to the wall next to a contact line.

SourceFiles
    cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction_H
#define cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction_H

#include "cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction.H"

namespace Foam
{

class cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction
:
    public cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction
{
protected:

    virtual bool evaluatesBehindWall() const override
    {
        return true;
    }

public:

    TypeName("cubicLatticeWallTensorInteriorStartPointAccelerationBehindWall");

    explicit cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction
    (
        const fvMesh& mesh
    );

    virtual ~cubicLatticeWallTensorInteriorStartPointAccelerationBehindWallReconstruction() = default;
};

} // End namespace Foam

#endif
