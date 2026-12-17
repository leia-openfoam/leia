/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeFootCentredReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point,
    with the fit CENTRED AT THE FOOT POINT. The fit of the transport and of
    every other geometry query is that of cubicLatticeQuadraticWeightedLeastSquares,
    unchanged. Only curvatureAtFootPoint differs.

    THE DEFECT (MEASURED 2026-12-15, STATUS 11.49 items 18 to 21). The base
    class evaluates the quadratic fit of cell c, centred at x_c, at the foot
    point of c, up to 1.6 h away. On the transported psi of the oscillating
    droplet that delivery loses capillary power against a fit-independent
    reference curvature (-0.4, -2.1, -6.9, -9.4 % of the initial power at 0.5,
    1, 2, 3 ms), and the drop damps four to five times more strongly than
    Lamb's drop. The same fit centred at the foot point, over the 27 cells
    around the cell that CONTAINS the foot point, keeps most of that power
    (+3.6, +5.5, +1.2, -3.3 %) and has a 1.1 to 1.6 times smaller curvature
    error (Python, workflow/scripts/foot_centred_fit_test.py, arm B2). A fit of
    the own 27 data, re-weighted to the foot point, does not (arm D): the DATA
    stencil must move to the foot point.

    THE ALGORITHM, per cell c and evaluation point p:
      1. x_f = the closest point of p on the zero set of the fit of c
         (footPoint of the base class, unchanged).
      2. x_0 = x_f. Four times: find the stencil entry of c (c itself or one of
         its 26 point neighbours) whose cell contains x_0 (lattice coordinates
         of x_0 - x_j within 1/2); fit its 27 lattice data with the full
         quadratic (10 coefficients, the constant included) in (x - x_0)/h,
         weights 1/|x_i - x_0| (in units of h, floor 1e-6); after the first
         three fits move x_0 to the zero set along the gradient of the fit.
      3. kappa = (tr(H)|g|^2 - g.H.g)/|g|^3 of the last fit at x_0.
    The 27 data of every regular cell are packed into three tensor fields and
    exchanged over the cell-point-cell stencil map once per update, so a cell
    reads the data of its neighbour, also across a processor boundary, with a
    compact stencil (the neighbour's own 26 neighbours are at most two layers
    away). The answer does not depend on the decomposition.

    For a quadratic psi every quadratic fit is exact, so the result equals the
    base class (the stationary and the t = 0 states). Fallback to the base
    class: 2D, a cell without a regular lattice stencil, a foot point outside
    the cells of the stencil, a neighbour at another level, or a singular fit;
    the counts are reported in the log.

    Selected with `geometryFit { type cubicLatticeFootCentred; }` (case token
    GEOMETRY_FIT). The transport reconstruction is not changed. No wall
    treatment: for interfaces whose force support does not reach a wall cell.

SourceFiles
    cubicLatticeFootCentredReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeFootCentredReconstruction_H
#define cubicLatticeFootCentredReconstruction_H

#include "cubicLatticeQuadraticWeightedLeastSquaresReconstruction.H"

namespace Foam
{

class cubicLatticeFootCentredReconstruction
:
    public cubicLatticeQuadraticWeightedLeastSquaresReconstruction
{
protected:

    // Protected since 2026-12-17 (access only, no change of behaviour): the
    // derived geometry fit cubicLatticeZeroSetParaboloid reads the exchanged
    // 27 data and lattices of the stencil entries.

    //- The 27 lattice data of every regular cell (slots 0..8, 9..17, 18..26).
    volTensorField pack0_, pack1_, pack2_;

    //- 1 where the cell has a regular lattice stencil, 0 elsewhere.
    volScalarField packOk_;

    //- The lattice vectors of every cell. The 27 data of a cell are in the
    //  lattice order of ITS OWN lattice, whose orientation follows the point
    //  numbering of the cell and is not the same in every cell (decomposition,
    //  refinement); the receiving cell places them with the sender's lattice.
    volTensorField latticeFld_;

    //- The same per stencil entry (raw stencil positions).
    List<List<tensor>> stPack0_, stPack1_, stPack2_, stLattice_;
    List<List<scalar>> stPackOk_;

    //- Counters of the evaluations since the last update.
    mutable label nEval_, nCentred_, nFallback_;

    //- The 27 data of the raw stencil entry r of cell c.
    void entryData(const label c, const label r, FixedList<scalar, 27>& v) const;

    //- Weighted full quadratic fit of 27 points about x0 in units of h:
    //  value, gradient and Hessian at x0. False if singular.
    bool fitAt
    (
        const point& x0,
        const scalar h,
        const FixedList<point, 27>& X,
        const FixedList<scalar, 27>& V,
        scalar& val,
        vector& g,
        symmTensor& H
    ) const;

public:

    TypeName("cubicLatticeFootCentred");

    explicit cubicLatticeFootCentredReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeFootCentredReconstruction() = default;

    virtual void update(const volScalarField& psiOld) override;

    virtual scalar curvatureAtFootPoint
    (
        const label c,
        const point& p,
        bool& ok
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
