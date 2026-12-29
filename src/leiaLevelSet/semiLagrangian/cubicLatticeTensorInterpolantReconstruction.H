/*---------------------------------------------------------------------------*\
Class
    Foam::cubicLatticeTensorInterpolantReconstruction

Description
    cubicLatticeWallTensorInteriorStart with another value at the departure
    point: the cell reads the quadratic interpolant through its 27 lattice
    values (the tensor product of three parabolas) instead of the least-squares
    quadratic through its own value.

    WHY. For small displacements the least-squares fit replaces x^3 by h^2 x and
    x^2 y by 0.538 h^2 y; the interpolant has the first error only. The errors
    are dispersive: they displace the interface, they reverse in a reversed
    flow, and the back-and-forth step cannot remove them (deformation flow at
    T/2, docs/sl-amr/deformation-diagnosis).

    WHERE. A cell whose stencil is exactly the 26 cells of its own level. A cell
    at a wall keeps the wall tensor, a cell at a level transition and a cell
    that is not a cube keep the least-squares fit. The class counts them.

    ONLY evaluateRaw() changes, the value that the transport copies from the
    departure point. The derivatives, the curvature and the mesh transfer are
    those of the parent class. No parameter, no additional exchange.

    Symbol: |G| <= 1 for every wave and each displacement up to h/2 per
    direction (symbol_arms.py).

    Selected with `reconstruction cubicLatticeTensorInterpolant`.

SourceFiles
    cubicLatticeTensorInterpolantReconstruction.C
\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeTensorInterpolantReconstruction_H
#define cubicLatticeTensorInterpolantReconstruction_H

#include "cubicLatticeWallTensorInteriorStartReconstruction.H"

namespace Foam
{

class cubicLatticeTensorInterpolantReconstruction
:
    public cubicLatticeWallTensorInteriorStartReconstruction
{
    //- The inverse lattice of the cells, for the lattice coordinates.
    tensorField invLattice_;

    bool reported_;

public:

    TypeName("cubicLatticeTensorInterpolant");

    explicit cubicLatticeTensorInterpolantReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeTensorInterpolantReconstruction() = default;

    virtual void update(const volScalarField& psiOld);

    virtual scalar evaluateRaw(const label c, const point& x) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
