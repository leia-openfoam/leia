/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeHessianTrilinearReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point.
    The fit is that of cubicLatticeQuadraticWeightedLeastSquares, unchanged.
    Only curvatureAtFootPoint differs.

    THE PROPOSAL (SLLS curvature note "Interpolate the Hessian at the
    interface", 2026-12-17). The base class evaluates the curvature of the
    fitted quadratic at the foot point x* = x_c + s with the Hessian H_c of the
    fit at the cell centre. H_c - H(x*) = -D3psi[s] + O(h^2): first order. This
    class replaces H_c by the trilinear interpolation of the fitted centre
    Hessians of the eight lattice centres that bracket x*:

        H* = sum_a w_a H_a,   w_a = prod_j b_{a_j}(u_j),  b_0 = 1 - t, b_1 = t,
        kappa = (tr(H*)|g*|^2 - g*.H*.g*)/|g*|^3,

    with g* the gradient of the cell's own fit at x* (the base class). The
    weights reproduce constants and linear functions, so the first-order term
    cancels and H* = H(x*) + O(h^2) for smooth data.

    THE BOX. The Hessians are those of the 27 lattice entries of the cell
    (offsets -1, 0, 1 per direction), exchanged over the stencil map, so the
    result does not depend on the decomposition. In a direction with
    -h <= s_j < h the box brackets x* and the weights are convex. In a
    direction with |s_j| >= h the box is the outermost one of the 27 entries
    and the weights extrapolate linearly (still exact for linear H, not
    convex); the log counts these evaluations. A missing corner (another
    refinement level, a boundary face, a fit below second order, a cell that
    is not a cube) gives the base curvature, also counted.

    DIFFERENCE TO cubicLatticeHessianFoot (negative log 2026-12-15): that
    class adds grad(H).s with central differences (signed weights) and also
    corrects the gradient by 1/2 (grad(H).s).s. This class uses convex weights
    where the box brackets x*, and keeps the gradient of the fit.

    Selected with `geometryFit { type cubicLatticeHessianTrilinear; }` (case
    token GEOMETRY_FIT). The transport reconstruction is not changed. The class
    has no wall treatment: it is for interfaces whose force support does not
    reach a wall cell.

SourceFiles
    cubicLatticeHessianTrilinearReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeHessianTrilinearReconstruction_H
#define cubicLatticeHessianTrilinearReconstruction_H

#include "cubicLatticeQuadraticWeightedLeastSquaresReconstruction.H"

namespace Foam
{

class cubicLatticeHessianTrilinearReconstruction
:
    public cubicLatticeQuadraticWeightedLeastSquaresReconstruction
{
protected:

    // Protected since 2026-12-17 (access only, no change of behaviour): the
    // derived geometry fit cubicLatticeHessianConvex reads the exchanged
    // Hessians of the stencil entries.

    //- Fitted Hessian of every cell, and 1 where it is valid (a second-order
    //  fit of a cube cell), 0 elsewhere. Exchanged over the stencil map.
    volSymmTensorField hessFld_;
    volScalarField hessOk_;

    //- The same per raw stencil entry.
    List<List<symmTensor>> stHess_;
    List<List<scalar>> stHessOk_;

    //- True if row j of a cell lattice is a direction that the case solves
    //  (all three in 3D; the direction of the empty patches of a 2D case is
    //  not one: the fit has no term there and the interpolation no weight)
    bool latticeDirSolved(const tensor& L, const direction j) const;

    //- Counters since the last update: evaluations, interpolated with convex
    //  weights, interpolated with an extrapolating direction, base fallback.
    mutable label nEval_, nConvex_, nExtrap_, nFallback_;


public:

    TypeName("cubicLatticeHessianTrilinear");

    explicit cubicLatticeHessianTrilinearReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeHessianTrilinearReconstruction() = default;

    //- The fits of the base class, then the exchange of the centre Hessians.
    virtual void update(const volScalarField& psiOld) override;

    //- The curvature at the foot point with the interpolated Hessian.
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
