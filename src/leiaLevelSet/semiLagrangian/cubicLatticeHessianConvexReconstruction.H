/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeHessianConvexReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point:
    cubicLatticeHessianTrilinear with CONVEX weights at every foot point.

    THE DEFECT OF THE PARENT (MEASURED 2026-12-17, STATUS 11.49 item 32). The
    parent interpolates the fitted centre Hessians from the 27 lattice entries
    of the cell c. A foot point x* = x_c + s with |s_j| >= h in one direction
    lies outside the box of those entries, and the weights extrapolate. On a
    lattice sphere this happens for 30 % of the full or empty support cells
    (none of the cut cells); the screens log 22 % of the evaluations.

    THE REMEDY. The box of x* has the corners floor(s_j/h) and floor(s_j/h)+1
    in every direction. For |s_j| < 2h one of the two is within one cell of c,
    so the corner k closest to c in every direction is a stencil entry of c,
    and every corner of the box is a lattice entry of k. The interpolation is
    done by the owner of k, from the exchanged Hessians of k's 27 entries:

      1. update(): for every cell with a second-order fit and
         |psi_c| <= 3 h |grad psi_c|, the foot point of the cell centre, its
         box (lower corner x0, local coordinates u in [0,1)^3) and the corner
         k.
      2. k local: H* from k's entries. k on another rank: the query
         (k, x0, lattice, u) goes to the owner (first exchange), the owner
         returns H* (second exchange). Every rank takes part in both
         exchanges, also without queries.
      3. curvatureAtFootPoint(c, x_c): kappa of the cell's own gradient at x*
         and the cached H*.

    The result does not depend on the decomposition: k's entries are the same
    on every decomposition. A query at another point than the cell centre, a
    cell without a cached value, or a box with a missing corner uses the
    parent (counted).

    Selected with `geometryFit { type cubicLatticeHessianConvex; }` (case
    token GEOMETRY_FIT). The transport reconstruction is not changed. No wall
    treatment, as the parent.

    2D (one cell between empty patches, 2026-12-27): the same code; the
    empty direction has no weight, the box has four corners.

SourceFiles
    cubicLatticeHessianConvexReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeHessianConvexReconstruction_H
#define cubicLatticeHessianConvexReconstruction_H

#include "cubicLatticeHessianTrilinearReconstruction.H"

namespace Foam
{

class cubicLatticeHessianConvexReconstruction
:
    public cubicLatticeHessianTrilinearReconstruction
{
    //- Owner rank and local cell label of every raw stencil entry.
    List<List<scalar>> stProc_, stCell_;
    bool haveOwner_;

    //- Edge length of a cell lattice in a solved direction
    scalar latticeSize(const tensor& L) const;

    //- Per cell: the interpolated Hessian at the foot point of the centre,
    //  the displacement of that foot point, and whether both are set.
    List<symmTensor> hStar_;
    List<vector> sStar_;
    boolList haveStar_;

    //- Counters since the last update.
    mutable label nUse_, nParent_;
    label nCand_, nLocalK_, nRemoteK_, nMissing_;

    //- H* = sum_a w_a H(x0 + a.L) from the lattice entries of the local
    //  cell k; false if a corner with non-zero weight is not a valid entry
    //  of k's level.
    bool interpolateAtCell
    (
        const label k,
        const point& x0,
        const tensor& L,
        const vector& u,
        symmTensor& H
    ) const;


public:

    TypeName("cubicLatticeHessianConvex");

    explicit cubicLatticeHessianConvexReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeHessianConvexReconstruction() = default;

    //- The update of the parent, then the cache of H* with two exchanges.
    virtual void update(const volScalarField& psiOld) override;

    //- The curvature at the foot point of the cell centre from the cache.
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
