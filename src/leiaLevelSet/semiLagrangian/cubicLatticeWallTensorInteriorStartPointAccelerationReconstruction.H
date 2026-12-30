/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction

Description
    cubicLatticeWallTensorInteriorStart with the acceleration of a boundary
    point taken AT THE POINT (2026-12-30, STATUS 11.50 item 1; found by the
    revision of the pre-print).

    The departure point of a boundary point x_b = x_c + dx is
        x_d = x_b - u_b dt + 0.5 a_b dt^2,   a_b = du_b/dt + u_b . grad u.
    The base classes take du/dt of the cell centre, (u_c^{n+1} - u_c^n)/dt.
    With u_b = u_c + dx . G the difference at the point has the further term
        dx . (G^{n+1} - G^n)/dt,
    which this class adds; G^n is the gradient of the old velocity level from
    the same stencil. The term is zero for a velocity gradient that does not
    change in time (steady rotation, translation).

    Selected with `reconstruction cubicLatticeWallTensorInteriorStartPointAcceleration`.
    Not the default: the supervisor decides after the measurement.

SourceFiles
    cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction_H
#define cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction_H

#include "cubicLatticeWallTensorInteriorStartReconstruction.H"

namespace Foam
{

class cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction
:
    public cubicLatticeWallTensorInteriorStartReconstruction
{
protected:

    virtual bool pointAcceleration() const override
    {
        return true;
    }

public:

    TypeName("cubicLatticeWallTensorInteriorStartPointAcceleration");

    explicit cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction
    (
        const fvMesh& mesh
    );

    virtual ~cubicLatticeWallTensorInteriorStartPointAccelerationReconstruction() = default;
};

} // End namespace Foam

#endif
