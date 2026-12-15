/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeHessianFootReconstruction

Description
    A GEOMETRY fit (levelSet.geometryFit) for the curvature at the foot point.
    The fit is that of cubicLatticeQuadraticWeightedLeastSquares, unchanged.
    Only curvatureAtFootPoint differs.

    THE DEFECT (MEASURED 2026-12-15, STATUS 11.49 items 13 and 14, the energy
    record of qvDropOscN80{Cell,SD,SDCell}E). The base class evaluates the
    curvature of the fitted quadratic at the foot point x_c + s with the
    Hessian H_c of the fit at the cell centre. The Hessian of psi at the foot
    point is H_c + T.s, where T = grad H. The error of the curvature is
    therefore of order |s||T|, first order in h for |s| up to 1.5 h. T is zero
    for a quadratic psi, but the flow creates it in the transported psi, and it
    depends on the history of the flow. On the oscillating droplet the delivery
    with this error damps the drop four to five times more strongly than the
    viscous theory, and the energy record places the loss in the capillary
    force.

    THE CORRECTION. T is the gradient of the six Hessian components of the
    cell fits (fvc::grad with the default gradient scheme, central differences
    on a uniform lattice, the halo swapped across processor boundaries). At the
    foot point of the fit:
        H(s) = H_c + T.s,       g(s) = g_fit(s) + 1/2 (T.s).s,
        kappa = (tr(H)|g|^2 - g.H.g)/|g|^3.
    The foot point itself stays the one of the quadratic fit; its position
    error is of order |T||s|^3. For a quadratic psi, T = 0 and the result is
    the one of the base class. For a signed distance, the error becomes second
    order without the parallel-surface inverse.

    Selected with `geometryFit { type cubicLatticeHessianFoot; }` (case token
    GEOMETRY_FIT). The transport reconstruction is not changed. The class has
    no wall treatment: it is for interfaces whose force support does not reach
    a wall cell.

SourceFiles
    cubicLatticeHessianFootReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeHessianFootReconstruction_H
#define cubicLatticeHessianFootReconstruction_H

#include "cubicLatticeQuadraticWeightedLeastSquaresReconstruction.H"

namespace Foam
{

class cubicLatticeHessianFootReconstruction
:
    public cubicLatticeQuadraticWeightedLeastSquaresReconstruction
{
    //- grad of the six Hessian components (xx xy xz yy yz zz) per cell.
    List<FixedList<vector, 6>> gradH_;

    //- Number of foot-point evaluations and of corrected ones (diagnostic).
    mutable label nEval_, nCorrected_;

public:

    TypeName("cubicLatticeHessianFoot");

    explicit cubicLatticeHessianFootReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeHessianFootReconstruction() = default;

    //- The fits of the base class, then grad H.
    virtual void update(const volScalarField& psiOld) override;

    //- The curvature at the foot point with the corrected Hessian.
    virtual scalar curvatureAtFootPoint
    (
        const label c,
        const point& p,
        bool& ok
    ) const override;
};

} // End namespace Foam

#endif
