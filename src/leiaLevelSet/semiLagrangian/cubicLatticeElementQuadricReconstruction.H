/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeElementQuadricReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point,
    from the INTERFACE ELEMENTS of the neighbouring cells only (STATUS 11.49
    item 67, 2026-12-24). The fit of the transport and of every other geometry
    query is that of cubicLatticeQuadraticWeightedLeastSquares, unchanged. Only
    curvatureAtFootPoint differs.

    WHY (MEASURED, item 67). The curvature of a cell's own quadric reads the
    level sets off the interface. After transport these do not move in phase
    with the interface: on the stored states of the oscillating droplet the
    liquid-side quadrics run 8.5 time steps ahead and the two-sided values of
    the cells at the interface lag 20 steps, although every fit has the same
    zero set (shape amplitude equal within 1 %). The stiffness error is +17 to
    +25 %. A quadric through the closest points and normals of the cells
    around has a stiffness error of 0 to 4 %, no grid-scale part in the power
    of the curvature error, and it stays exact on a quadric (python replica
    workflow/scripts/curvature_linear_response.py, fit_elemq2).

    THE ALGORITHM (3D, cells of one level):
      1. Element of a cell j: the closest point of the cell centre on the zero
         set of the cell's own fit, if it lies in the cell, y_e = (x_e - x_j)/h,
         and the unit normal n_e of the fit there. Exchanged over the stencil.
      2. Every cell j sums the normal equations of the elements of its
         3 x 3 x 3 block for the implicit quadric
         Q(y) = a + b.y + y.H.y/2 about its own centre (y in units of h):
         M1_j = sum_e w (r0^T r0 + (P_e G)^T (P_e G)), r0 the row of Q(y_e),
         G the rows of grad Q(y_e), P_e = I - n_e n_e^T, w = 1/(|xi|^2 + 1) with
         xi the lattice offset of the owner of the element. Exchanged.
      3. Every cell c sums the M1 of its block, moved to its own centre:
         M2_c = sum_j w(xi_j) T(xi_j)^T M1_j T(xi_j). The elements of the
         5 x 5 x 5 block enter.
      4. Q minimises q^T M2 q with b.n_ref = 1, n_ref the weighted mean normal
         of the elements in the sums (since 2026-12-25; before: the normal of
         the cell's own fit): q = M2^-1 c/(c^T M2^-1 c), with a ridge of
         1e-12 of the mean diagonal (for an exact quadric M2 is singular and
         the solution is its null vector).
      5. kappa of the zero set of Q at the closest point of the query point.
    Fallback to the base class: 2D, fewer than 12 element entries in the sum,
    a failed solve or closest point; the counts are reported in the log.
    No free parameter: the block follows from two stencil exchanges.

    Selected with `geometryFit { type cubicLatticeElementQuadric; }` (case
    token GEOMETRY_FIT). No wall treatment: for interfaces whose force support
    does not reach a wall cell.

SourceFiles
    cubicLatticeElementQuadricReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeElementQuadricReconstruction_H
#define cubicLatticeElementQuadricReconstruction_H

#include "cubicLatticeFootCentredReconstruction.H"
#include "PtrList.H"

namespace Foam
{

class cubicLatticeElementQuadricReconstruction
:
    public cubicLatticeFootCentredReconstruction
{
    //- The element of every cell: (y_e, n_e, flag 0 0).
    volTensorField elem_;

    //- The 55 entries of the symmetric M1, the number of elements (slot 55)
    //  and the weighted sum of the element normals (slots 56..58), in seven
    //  tensors.
    PtrList<volTensorField> m1_;

    //- The same per stencil entry (raw stencil positions).
    List<List<tensor>> stElem_;
    List<List<List<tensor>>> stM1_;

    //- Counters of the evaluations since the last update.
    mutable label nEqEval_, nEqFit_, nEqFallback_;

    //- The row of Q and the rows of grad Q at y.
    static void rows(const vector& y, scalar r0[10], scalar G[3][10]);

protected:

    //- The closest point y of yp on the zero set of a + b.y + y.H.y/2
    //  (alternating projection); false if it does not converge.
    static bool closestPoint
    (
        const scalar a0,
        const vector& b0,
        const symmTensor& Hq,
        const vector& yp,
        vector& y
    );

    //- psi on the 5 x 5 x 5 lattice of c, index (a+2)*25 + (b+2)*5 + (d+2),
    //  from the exchanged 27 data of the stencil entries. False if a
    //  position is not filled.
    bool block125(const label c, FixedList<scalar, 125>& F) const;

    //- The interface element of cell c: y_e = (x_e - x_c)/h and the unit
    //  normal n_e (towards larger psi). False if the cell has none. Here:
    //  the closest point of the cell centre on the zero set of the cell's
    //  own fit, if it lies in the cell.
    virtual bool cellElement(const label c, vector& y, vector& n) const;

public:

    TypeName("cubicLatticeElementQuadric");

    explicit cubicLatticeElementQuadricReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeElementQuadricReconstruction() = default;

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
