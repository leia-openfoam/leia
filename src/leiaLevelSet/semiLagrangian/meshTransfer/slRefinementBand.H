/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slRefinementBand

Description
    The refinement indicator of the AMR line: the registered field `amrBand`,
    1 in the cells within nLayers cell layers of the interface and 0 elsewhere.
    A refining dynamic mesh reads it (blastAMR: errorEstimator fieldValue,
    fieldName amrBand; refine where the value is 1, unrefine where it is 0), so
    that the interface stays inside a uniform band of finest cells.

    Layers are counted through cell-point-cell neighbours on the present mesh,
    with point synchronisation across processor patches. The start layer is
    every cell that has a cell of the other sign of psi among its
    cell-point-cell neighbours, or psi = 0. A layer of a coarser cell counts as
    one layer, so the band is never narrower than nLayers finest cells.

    nLayers is a cell count that follows from the stencils (no tuning):
        3  the face curvature reads psi in the layers l <= 3,
      + 1  the quadratic fit of the last of those cells,
      + 1  so that no band cell reads a ghost value,
      + 1  travel of the interface between two adaptations at CFL <= 1,
      = 6  (levelSet.semiLagrangian.refinementBandLayers, default 6).
    The static curvature sweep of the banded meshes checks this count.

SourceFiles
    slRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slRefinementBand_H
#define slRefinementBand_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class slRefinementBand
{
protected:

    const fvMesh& mesh_;
    label nLayers_;
    volScalarField band_;

public:

    //- This class is the default of the family (since 2026-12-01): the band of
    //  the interface. Selected with `refinementBand interface`.
    TypeName("interface");

    declareRunTimeSelectionTable
    (
        autoPtr,
        slRefinementBand,
        Mesh,
        (const fvMesh& mesh),
        (mesh)
    );

    explicit slRefinementBand(const fvMesh& mesh);

    //- levelSet.semiLagrangian.refinementBand, default `interface`.
    static autoPtr<slRefinementBand> New(const fvMesh& mesh);

    virtual ~slRefinementBand() = default;

    //- The volumetric flux that moves the interface in the present step. Call before
    //  calc(). This class and most bands do not need it (added 2026-12-29).
    virtual void advance(const surfaceScalarField& phi) {}

    //- Set the indicator from psi. Call before mesh.update().
    virtual void calc(const volScalarField& psi);

    label nLayers() const { return nLayers_; }

    const volScalarField& band() const { return band_; }

    //- True if some cell of some rank is marked for refinement (indicator 1).
    //  Without one the mesh splits no cell: the 2:1 rule adds cells only around
    //  the marked ones. Call after calc() and the coarsening rule. Collective.
    bool mayRefine() const
    {
        bool any = false;
        for (const scalar b : band_.primitiveField())
        {
            if (b > 0.5) { any = true; break; }
        }
        return returnReduceOr(any);
    }

    //- The indicator for a coarsening rule (slCoarseningRule::apply), which may
    //  only raise 0 (coarsen) to 0.5 (keep). Added 2026-12-04 with the inert rule
    //  `always`, which does not touch it.
    volScalarField& bandRef() { return band_; }
};

} // End namespace Foam

#endif
