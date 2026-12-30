/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slQuadraticFitMeshTransfer

Description
    Transfer of psi with the quadratic fit of the reconstruction, for hexahedral
    meshes with 2:1 refinement (blastAMR, dynamicRefineFvMesh).

    store(psi) fits psi on the present mesh and writes four REGISTERED fields:
    the gradient g and the Hessian H of the fit at the cell centre, the cell
    centre, and the refinement level with the cell size. The mesh maps
    registered fields: a new child cell gets the values of its parent, a merged
    cell gets the volume-weighted mean of its children.

    apply(psi) then corrects psi cell by cell, with d = (new centre) - (mapped
    centre):
        child of a refined cell   psi = psi_parent + g.d + d.H.d/2
        merged cell               psi = mean(psi_children) - (h_c^2/8) tr(H)
        every other cell          unchanged, bit for bit
    h_c is the size of the children. Both forms are exact for a quadratic psi:
    the eight children of a cube sit at +-h_c/2 in every direction, so the mean
    of a quadratic over them is its centre value plus (h_c^2/8) tr(H).
    A child and a merged cell are recognised by the level: the mapped level
    against the present level. One level per mesh update is assumed.

    The fit is the reconstruction of levelSet.semiLagrangian.reconstruction; it
    must provide fitDerivatives. The object is built for one mesh.

    Selected with `meshTransfer quadraticFit`.

    storeAverage(U) and applyAverage(U) (2026-12-01): the same fit, applied to
    every component of a field of CELL AVERAGES and of each of its old time
    levels (the velocity and its levels for BDF2). A child of a refined cell gets
        u_child = u_parent + g.d + d.H.d/2 - (h_c^2/8) tr(H)
    with h_c the size of the child. The mean of the eight children equals the
    parent value (momentum is conserved), and the form is exact for the cell
    averages of a quadratic field: the average over a cube of size h is the
    centre value plus (h^2/24) tr(H). A merged cell keeps the volume-weighted
    mean of its children, which is the exact average.

SourceFiles
    slQuadraticFitMeshTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef slQuadraticFitMeshTransfer_H
#define slQuadraticFitMeshTransfer_H

#include "slMeshTransfer.H"
#include "slReconstruction.H"

namespace Foam
{

class slQuadraticFitMeshTransfer
:
    public slMeshTransfer
{
    autoPtr<slReconstruction> fit_;

protected:

    //- Registered fields that the mesh maps (a derived class may complete them
    //  at the end of its store).
    volVectorField grad_;
    volSymmTensorField hess_;
    volVectorField centre_;
    volScalarField level_;
    volScalarField size_;

    //- The fit of one component of a field of cell averages (storeAverage).
    //  The default is fit.update(): the rows of point values, as in every
    //  run before 2026-12-30 (STATUS 11.50 item 2).
    virtual void updateFitOfAverages
    (
        slReconstruction& fit,
        const volScalarField& avg
    ) const
    {
        fit.update(avg);
    }

private:

    bool stored_;

    //- Per old time level k of the averaged field and per component i: the
    //  gradient (index 3k + i) and the Hessian of the fit. Registered: the mesh
    //  maps them.
    PtrList<volVectorField> avgGrad_;
    PtrList<volSymmTensorField> avgHess_;
    label nAvgLevels_;

    //- The fits of the averages exist (storeAverage with mayRefine true)
    bool haveAverageFits_;

    //- The children that the last applyAverage corrected.
    boolList changed_;

    //- Present refinement level of every cell (registered cellLevel, else 0).
    labelList presentLevel() const;

public:

    TypeName("quadraticFit");

    explicit slQuadraticFitMeshTransfer(const fvMesh& mesh);

    virtual ~slQuadraticFitMeshTransfer() = default;

    virtual void store(const volScalarField& psi);

    virtual label apply(volScalarField& psi);

    virtual void storeAverage(const volVectorField& U, const bool mayRefine = true);

    virtual label applyAverage(volVectorField& U);

    virtual const boolList& changedCells() const
    {
        return changed_;
    }
};

} // End namespace Foam

#endif
