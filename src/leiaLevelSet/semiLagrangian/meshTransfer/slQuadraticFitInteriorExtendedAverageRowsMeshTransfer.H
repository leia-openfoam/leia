/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slQuadraticFitInteriorExtendedAverageRowsMeshTransfer

Description
    quadraticFitInteriorExtended with the fit of the velocity (a field of cell
    averages) built from the rows of cell averages
    (slReconstruction::updateAverages; 2026-12-30, STATUS 11.50 item 2, found by
    the revision of the pre-print).

    The base classes fit each velocity component with the rows of point
    values. Those are exact for the cell averages of a quadratic field only
    if every cell of the stencil has one size: a refined parent then adds
    (h^2/32) tr(H) to its row, and a ghost value of a coarser cell misses
    (h_q^2 - h_c^2)/24 tr(H). The transfer of psi is not changed.

    Selected with `meshTransfer quadraticFitInteriorExtendedAverageRows`.
    Not the default: the supervisor decides after the measurement.

SourceFiles
    slQuadraticFitInteriorExtendedAverageRowsMeshTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef slQuadraticFitInteriorExtendedAverageRowsMeshTransfer_H
#define slQuadraticFitInteriorExtendedAverageRowsMeshTransfer_H

#include "slQuadraticFitInteriorExtendedMeshTransfer.H"

namespace Foam
{

class slQuadraticFitInteriorExtendedAverageRowsMeshTransfer
:
    public slQuadraticFitInteriorExtendedMeshTransfer
{
protected:

    virtual void updateFitOfAverages
    (
        slReconstruction& fit,
        const volScalarField& avg
    ) const override
    {
        fit.updateAverages(avg);
    }

public:

    TypeName("quadraticFitInteriorExtendedAverageRows");

    explicit slQuadraticFitInteriorExtendedAverageRowsMeshTransfer(const fvMesh& mesh);

    virtual ~slQuadraticFitInteriorExtendedAverageRowsMeshTransfer() = default;
};

} // End namespace Foam

#endif
