/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "gasTroughReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(gasTroughReconstruction, 0);
    addToRunTimeSelectionTable(slReconstruction, gasTroughReconstruction, Mesh);
}

Foam::gasTroughReconstruction::gasTroughReconstruction(const fvMesh& mesh)
:
    gasResidualReconstruction(mesh)
{}


Foam::scalar Foam::gasTroughReconstruction::evaluateRaw
(
    const label c,
    const point& x
) const
{
    const scalar high =
        cubicLatticeTensorInterpolantReconstruction::evaluateRaw(c, x);
    const scalar trial = gasResidualReconstruction::evaluateRaw(c, x);

    // trial = high + b*(upwind - high), with b nonnegative and zero
    // wherever a liquid sample, wall tensor or reduced fit intervenes.
    return trial > high ? trial : high;
}
