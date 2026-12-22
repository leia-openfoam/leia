/*---------------------------------------------------------------------------*\
    cubicLatticeSideScaledReconstruction: see the header.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeSideScaledReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "scalarMatrices.H"

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeSideScaledReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeSideScaledReconstruction,
        Mesh
    );
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::cubicLatticeSideScaledReconstruction::buildOperator()
{
    // B: basis (xi_a, xi_a^2/2, xi_a xi_b) at the 26 lattice points, weights
    // 1/|xi|^2: the unit operator of the production fit, P = (B^T W B)^-1 B^T W
    for (label k = 0; k < 26; ++k)
    {
        const vector xi(latticeCoord(k));
        scalar* b = B_ + k*9;
        b[0] = xi.x(); b[1] = xi.y(); b[2] = xi.z();
        b[3] = 0.5*xi.x()*xi.x(); b[4] = 0.5*xi.y()*xi.y(); b[5] = 0.5*xi.z()*xi.z();
        b[6] = xi.x()*xi.y(); b[7] = xi.x()*xi.z(); b[8] = xi.y()*xi.z();
        w_[k] = 1.0/magSqr(xi);
    }
    scalarSquareMatrix A(9, Zero);
    for (label a = 0; a < 9; ++a)
    {
        for (label b = 0; b < 9; ++b)
        {
            scalar s = 0;
            for (label k = 0; k < 26; ++k) { s += w_[k]*B_[k*9 + a]*B_[k*9 + b]; }
            A(a, b) = s;
        }
    }
    for (label j = 0; j < 26; ++j)
    {
        scalarField rhs(9);
        for (label a = 0; a < 9; ++a) { rhs[a] = w_[j]*B_[j*9 + a]; }
        scalarSquareMatrix Aj(A);
        LUsolve(Aj, rhs);
        for (label a = 0; a < 9; ++a) { P_[a*26 + j] = rhs[a]; }
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeSideScaledReconstruction::cubicLatticeSideScaledReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorKeptInflowReconstruction(mesh),
    nCalls_(0)
{
    buildOperator();
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::cubicLatticeSideScaledReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeWallTensorKeptInflowReconstruction::update(psiOld);

    const label nCells = mesh_.nCells();
    active_.setSize(nCells);
    active_ = false;
    gamma_.setSize(nCells, Zero);
    qc_.setSize(nCells, Zero);
    coeff_.setSize(nCells);

    label nBoth = 0, nActive = 0, nFewPoints = 0, nBound = 0;
    scalar gSum2 = 0, gMaxAbs = 0;

    if (mesh_.nSolutionD() == 3)
    {
        FixedList<scalar, 27> v;
        scalar r[26], pp[26], qb[9], qp[9];
        forAll(active_, c)
        {
            if (wallBuilt_ && tensor_.size() && tensor_[c]) { continue; }
            if (!latticeValues(c, v)) { continue; }
            const scalar vc = v[26];
            const scalar vcp = max(vc, scalar(0));
            label npos = (vc > 0) ? 1 : 0;
            for (label k = 0; k < 26; ++k)
            {
                r[k] = v[k] - vc;
                pp[k] = max(v[k], scalar(0)) - vcp;
                if (v[k] > 0) { ++npos; }
            }
            if (npos == 0 || npos == 27) { continue; }
            ++nBoth;
            if (npos < 3 || npos > 24) { ++nFewPoints; continue; }

            for (label a = 0; a < 9; ++a)
            {
                const scalar* Pa = P_ + a*26;
                scalar sb = 0, sp = 0;
                for (label k = 0; k < 26; ++k) { sb += Pa[k]*r[k]; sp += Pa[k]*pp[k]; }
                qb[a] = sb; qp[a] = sp;
            }
            scalar num = 0, den = 0;
            for (label k = 0; k < 26; ++k)
            {
                scalar fb = 0, fp = 0;
                const scalar* b = B_ + k*9;
                for (label a = 0; a < 9; ++a) { fb += b[a]*qb[a]; fp += b[a]*qp[a]; }
                const scalar rb = r[k] - fb, rp = pp[k] - fp;
                num += w_[k]*rp*rb; den += w_[k]*rp*rp;
            }
            if (den <= VSMALL) { continue; }
            const scalar gam = -num/den;
            if (1 + gam <= 0.2 || 1 + gam >= 5) { ++nBound; continue; }

            // coefficients of q in lattice coordinates, then physical, as
            // cubicLatticeQuadraticWeightedLeastSquaresReconstruction::fitUnit
            scalar q[9];
            for (label a = 0; a < 9; ++a) { q[a] = qb[a] + gam*qp[a]; }
            const tensor M = inv(cellLattice(c));
            const vector gxi(q[0], q[1], q[2]);
            const symmTensor Hxi(q[3], q[6], q[7], q[4], q[8], q[5]);
            const vector g = M & gxi;
            const tensor H = (M & Hxi) & M.T();
            FixedList<scalar, 9>& t = coeff_[c];
            t[0] = g.x(); t[1] = g.y(); t[2] = g.z();
            t[3] = H.xx(); t[4] = H.yy(); t[5] = H.zz();
            t[6] = 0.5*(H.xy() + H.yx());
            t[7] = 0.5*(H.xz() + H.zx());
            t[8] = 0.5*(H.yz() + H.zy());
            gamma_[c] = gam;
            qc_[c] = vc + gam*vcp;
            active_[c] = true;
            ++nActive;
            gSum2 += sqr(gam); gMaxAbs = max(gMaxAbs, mag(gam));
        }
    }

    ++nCalls_;
    if (nCalls_ <= 3 || (nCalls_ % 600) == 0)
    {
        reduce(nBoth, sumOp<label>()); reduce(nActive, sumOp<label>());
        reduce(nFewPoints, sumOp<label>()); reduce(nBound, sumOp<label>());
        reduce(gSum2, sumOp<scalar>()); reduce(gMaxAbs, maxOp<scalar>());
        Info<< "cubicLatticeSideScaled: update " << nCalls_ << ", cells with both signs "
            << nBoth << ", side-scaled " << nActive << ", fewer than 3 points on a side "
            << nFewPoints << ", gamma out of bounds " << nBound << ", rms gamma "
            << Foam::sqrt(gSum2/max(nActive, 1)) << ", max |gamma| " << gMaxAbs << endl;
    }
}


Foam::scalar Foam::cubicLatticeSideScaledReconstruction::evaluateRaw
(
    const label c,
    const point& x
) const
{
    if (!active_.size() || !active_[c])
    {
        return cubicLatticeWallTensorKeptInflowReconstruction::evaluateRaw(c, x);
    }
    const vector d(x - mesh_.C()[c]);
    const FixedList<scalar, 9>& t = coeff_[c];
    const scalar q =
        qc_[c] + t[0]*d.x() + t[1]*d.y() + t[2]*d.z()
      + 0.5*(t[3]*d.x()*d.x() + t[4]*d.y()*d.y() + t[5]*d.z()*d.z())
      + t[6]*d.x()*d.y() + t[7]*d.x()*d.z() + t[8]*d.y()*d.z();
    return (q > 0) ? q/(1 + gamma_[c]) : q;
}

// ************************************************************************* //
