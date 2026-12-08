/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slQuadraticFitSignPreservingMeshTransfer

Description
    The transfer `quadraticFit` with a sign guard (2026-12-08, STATUS 11.47 U13; a
    candidate). A new child cell and a merged cell get the quadratic value of
    slQuadraticFitMeshTransfer. If the cell had NO sign change of psi among its
    cell-point-cell neighbours before the mesh change, and the quadratic value has
    the other sign than the value that the mesh mapped (the parent for a child,
    the volume mean of the children for a merged cell), the mapped value is kept.

    The quadratic correction uses the Hessian of the fit. Where psi is not
    resolved, that Hessian can move the value across zero: a false zero born in
    the transfer. A cell with a sign change in its neighbourhood is never
    guarded, because the interface may pass through it.

    store(psi) writes one more registered field, 1 where a cell and all its
    cell-point-cell neighbours (synchronised over the processors) have one sign.
    The mesh maps it: a child gets the flag of its parent, a merged cell the mean
    of its children (guarded only if all of them had the flag).
    The log counts the guarded cells at every mesh change. No setting.

    Selected with `meshTransfer quadraticFitSignPreserving`.

SourceFiles
    slQuadraticFitSignPreservingMeshTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef slQuadraticFitSignPreservingMeshTransfer_H
#define slQuadraticFitSignPreservingMeshTransfer_H

#include "slQuadraticFitMeshTransfer.H"

namespace Foam
{

class slQuadraticFitSignPreservingMeshTransfer
:
    public slQuadraticFitMeshTransfer
{
    //- 1 where the cell and its cell-point-cell neighbours have one sign.
    volScalarField oneSigned_;

public:

    TypeName("quadraticFitSignPreserving");

    explicit slQuadraticFitSignPreservingMeshTransfer(const fvMesh& mesh);

    virtual ~slQuadraticFitSignPreservingMeshTransfer() = default;

    virtual void store(const volScalarField& psi);

    virtual label apply(volScalarField& psi);
};

} // End namespace Foam

#endif
