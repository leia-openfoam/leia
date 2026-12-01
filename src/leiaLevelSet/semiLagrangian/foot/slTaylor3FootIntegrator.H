/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slTaylor3FootIntegrator

Description
    The taylor foot with the third Taylor term of the convective part:

        a   = (u_new - u_old)/dt + (u_new . grad) u_new
        x_d = x_c - u_new dt + (dt^2/2) a - (dt^3/6) (u_new . grad) a

    The exact expansion is x_d = x_c - u dt + (dt^2/2) Du/Dt - (dt^3/6) D^2u/Dt^2
    + O(dt^4), with D^2u/Dt^2 = d_t a + (u . grad) a. With two velocity levels
    d_t a is not available, and (u_new - u_old)/dt is a first-order estimate of
    d_t u. So:
      - a steady velocity field (d_t u = 0): the per-step error is O(dt^4), the
        foot is third order (rigid rotation, steady vortex, steady shear);
      - an unsteady field: the per-step error stays O(dt^3), as for taylor.
    The extra cost is one cell gradient of the vector field a per step (scheme
    name gradU), compact and decomposed like grad(u). The patch values of a are
    the adjacent cell values (extrapolatedCalculated), processor patches are
    exchanged.
    Selected with footIntegrator taylor3.

SourceFiles
    slTaylor3FootIntegrator.C

\*---------------------------------------------------------------------------*/

#ifndef slTaylor3FootIntegrator_H
#define slTaylor3FootIntegrator_H

#include "slFootIntegrator.H"

namespace Foam
{

class slTaylor3FootIntegrator
:
    public slFootIntegrator
{
public:

    TypeName("taylor3");

    explicit slTaylor3FootIntegrator(const fvMesh& mesh);

    virtual ~slTaylor3FootIntegrator() = default;

    virtual void feet
    (
        const volVectorField& uNew,
        const volVectorField& uOld,
        const scalar dt,
        pointField& feet
    ) const;
};

} // End namespace Foam

#endif
