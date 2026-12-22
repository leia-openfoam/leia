/*---------------------------------------------------------------------------*\
Class
    Foam::cubicLatticeSideScaledReconstruction

Description
    A RESEARCH reconstruction (2026-12-22, STATUS 11.49 items 53, 56, 57): the
    production data model cubicLatticeWallTensorKeptInflow with a SIDE-SCALED
    quadric in the cubic cells whose 27-point lattice holds both signs of psi.

    The zero set of psi does not change under psi -> F(psi), F monotone,
    F(0) = 0. A transported level set that is not redistanced gets a jump of
    |grad psi| at its zero set (the normal strain of the two phases differs),
    psi = F(q) with q smooth and F piecewise linear to leading order. The
    inverse map on the positive side is written with the data,

        q = psi + gamma psi+,      psi+ = max(psi, 0),

    which is linear in gamma, so the anchored quadric of q on the 26 lattice
    neighbours and gamma are ONE weighted least-squares problem (9 + 1
    unknowns, the weights of the unit operator). With P the 9 x 26 unit
    operator and Q = I - B P its residual projector,

        gamma = -(Q p+ , Q r)_w / (Q p+ , Q p+)_w,   coefficients = P (r + gamma p+),

    r the differences of psi to the centre and p+ those of psi+. The value at
    a point is q(x) mapped back: psi = q/(1 + gamma) for q > 0, else q.

    Exact for a quadric (gamma = 0) and for a quadric with a different scale
    on each side. No parameter of the problem. Guards, counted in the log:
    at least 3 lattice points on each side, 0.2 < 1 + gamma < 5; otherwise the
    cell keeps the production fit. Cells at walls (the tensor interpolant),
    cells without the 26-point lattice (level changes) and 2D cases keep the
    production fit.

    ONLY evaluateRaw() changes, the value that the transport copies from the
    departure point. The fit derivatives and every curvature function are the
    production ones (one variable: the transport).

SourceFiles
    cubicLatticeSideScaledReconstruction.C
\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeSideScaledReconstruction_H
#define cubicLatticeSideScaledReconstruction_H

#include "cubicLatticeWallTensorKeptInflowReconstruction.H"

namespace Foam
{

class cubicLatticeSideScaledReconstruction
:
    public cubicLatticeWallTensorKeptInflowReconstruction
{
    //- the 9 x 26 unit operator and the basis rows of the 26 lattice points
    scalar P_[9*26];
    scalar B_[26*9];
    scalar w_[26];

    //- per cell: active, gamma, the centre value of q and its coefficients
    //  (g_x g_y g_z H_xx H_yy H_zz H_xy H_xz H_yz, physical coordinates)
    boolList active_;
    scalarField gamma_;
    scalarField qc_;
    List<FixedList<scalar, 9>> coeff_;

    label nCalls_;

    void buildOperator();

public:

    TypeName("cubicLatticeSideScaled");

    explicit cubicLatticeSideScaledReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeSideScaledReconstruction() = default;

    virtual void update(const volScalarField& psiOld);

    virtual scalar evaluateRaw(const label c, const point& x) const;
};

} // End namespace Foam

#endif
