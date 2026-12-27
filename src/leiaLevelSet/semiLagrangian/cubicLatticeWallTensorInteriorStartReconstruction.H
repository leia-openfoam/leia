/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeWallTensorInteriorStartReconstruction

Description
    cubicLatticeWallTensorKeptInflow with another first value of a boundary
    face. The first value is needed at the start of a run and in every wall cell
    that a refinement or a merge makes.

    THE RULE. The first value is the quadratic through the cell centres 0, 1
    and 2 along the wall normal, evaluated at the wall:
        psi_w = 15/8 psi_0 - 10/8 psi_1 + 3/8 psi_2.
    It is exact for a quadratic psi and it belongs to the time level of the cell
    values. It is used with and without a datum on the patch; at an inflow point
    the transport reads the datum from the next time level on, as before.

    WHY. MEASURED 2026-12-28 (STATUS 11.49 item 118, omTransAmrN80): the wall
    cells of an adapted mesh changed their size and took the patch values of
    psi. The error of psi at the outflow rose from 2e-4 to 5e-2 cell sizes in
    this step and reached the band of the droplet. The linear extrapolation of
    the base class (no datum) has the error 3/8 h^2 psi''.

    If the inward cell has no two neighbours of its own size on the axis, the
    second difference is not available and the extrapolation is linear. The
    class reports the number of these faces.

    Selected with `reconstruction cubicLatticeWallTensorInteriorStart`.

SourceFiles
    cubicLatticeWallTensorInteriorStartReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeWallTensorInteriorStartReconstruction_H
#define cubicLatticeWallTensorInteriorStartReconstruction_H

#include "cubicLatticeWallTensorKeptInflowReconstruction.H"

namespace Foam
{

class cubicLatticeWallTensorInteriorStartReconstruction
:
    public cubicLatticeWallTensorKeptInflowReconstruction
{
    //- The second differences psi_- - 2 psi + psi_+ of a cell along the axes,
    //  for the raw stencil entries of the wall cells; GREAT: not available.
    List<List<vector>> stSecondDiff_;

protected:

    virtual void prepareInitialFaceValues(const volScalarField& psi) override;

    virtual scalar initialFaceValue
    (
        const label c,
        const label a,
        const volScalarField& psi
    ) const override;

public:

    TypeName("cubicLatticeWallTensorInteriorStart");

    explicit cubicLatticeWallTensorInteriorStartReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeWallTensorInteriorStartReconstruction() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
