/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeZeroSetParaboloidReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point,
    from the ZERO SET of psi only. The fit of the transport and of every other
    geometry query is that of cubicLatticeQuadraticWeightedLeastSquares,
    unchanged. Only curvatureAtFootPoint differs.

    WHY (MEASURED 2026-12-16/17, STATUS 11.49 items 25 to 28). The per-cell
    delivery is the all-orders level-set map of the fitted quadric: its power
    deficit on the transported oscillating droplet comes from what the fit says
    about the level sets AWAY from psi = 0 (the tangential variation of
    |grad psi|). After transport that information degrades whichever way it is
    estimated (fit, transported V, exact characteristics). A paraboloid fitted
    to the zero crossings of psi keeps the capillary power within 1 % on the
    five transported states and has the smallest curvature error about the
    force-weighted mean of every arm after transport (Python,
    workflow/scripts/zero_set_fit_test.py).

    THE ALGORITHM, per cell c and evaluation point p:
      1. x_f, n: the closest point of p on the zero set of the fit of c and the
         unit normal of that fit there (footPoint of the base class).
      2. The psi values of c and of its 26 point neighbours, and the values of
         THEIR 26 neighbours (the exchanged 27 data of every stencil entry,
         placed with the sender's lattice), on the 5 x 5 x 5 lattice of c in
         the lattice coordinates of c. A cell's value is the same whoever sends
         it, so the block does not depend on the stencil order or on the
         decomposition.
      3. On every segment between lattice neighbours inside the block where psi
         changes sign: the root of the quadratic through three collinear values
         (the segment and the neighbour beyond the end with the smaller |psi|;
         the other end when that neighbour is outside the block); the linear
         root if the quadratic has no root in the segment. For a quadratic psi
         the root is exact.
      4. The crossings within 2.5 h of x_f in the tangent plane; the height
         zeta(xi, eta) = a + b xi + c eta + d xi^2/2 + e xi eta + f eta^2/2 along n
         (units of h, frame (t1, t2, n) at x_f), weights 1/(xi^2 + eta^2 + 1), at
         least 10 crossings.
      5. kappa = -[(1 + c^2) d - 2 b c e + (1 + b^2) f]/((1 + b^2 + c^2)^(3/2) h).
    Fallback to the base class: 2D, a stencil entry without a regular lattice
    stencil or at another level, an unfilled block position, fewer than 10
    crossings, a singular fit; the counts are reported in the log.

    Selected with `geometryFit { type cubicLatticeZeroSetParaboloid; }` (case
    token GEOMETRY_FIT). No wall treatment: for interfaces whose force support
    does not reach a wall cell.

SourceFiles
    cubicLatticeZeroSetParaboloidReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeZeroSetParaboloidReconstruction_H
#define cubicLatticeZeroSetParaboloidReconstruction_H

#include "cubicLatticeFootCentredReconstruction.H"

namespace Foam
{

class cubicLatticeZeroSetParaboloidReconstruction
:
    public cubicLatticeFootCentredReconstruction
{
    //- Counters of the evaluations since the last update.
    mutable label nZsEval_, nZsFit_, nZsFallback_;

public:

    TypeName("cubicLatticeZeroSetParaboloid");

    explicit cubicLatticeZeroSetParaboloidReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeZeroSetParaboloidReconstruction() = default;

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
