/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeZeroSetParaboloidReconstruction.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeZeroSetParaboloidReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeZeroSetParaboloidReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeZeroSetParaboloidReconstruction::
cubicLatticeZeroSetParaboloidReconstruction(const fvMesh& mesh)
:
    cubicLatticeFootCentredReconstruction(mesh),
    nZsEval_(0),
    nZsFit_(0),
    nZsFallback_(0)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeZeroSetParaboloidReconstruction::update
(
    const volScalarField& psiOld
)
{
    // The base update fits the transport and exchanges the 27 data and the
    // lattices of every cell (its own counters stay zero: its
    // curvatureAtFootPoint is not called).
    cubicLatticeFootCentredReconstruction::update(psiOld);

    const label nE = returnReduce(nZsEval_, sumOp<label>());
    const label nF = returnReduce(nZsFit_, sumOp<label>());
    const label nB = returnReduce(nZsFallback_, sumOp<label>());
    if (nE > 0)
    {
        Info<< "cubicLatticeZeroSetParaboloid: " << nF << " of " << nE
            << " foot-point curvatures from the zero-set paraboloid, "
            << nB << " from the base fit" << endl;
    }
    nZsEval_ = nZsFit_ = nZsFallback_ = 0;
}


Foam::scalar
Foam::cubicLatticeZeroSetParaboloidReconstruction::curvatureAtFootPoint
(
    const label c,
    const point& p,
    bool& ok
) const
{
    const vector dp(p - mesh_.C()[c]);
    vector s(Zero), gFoot(Zero);
    symmTensor Hfoot(Zero);
    ok = footPoint(c, dp, 0.0, s, gFoot, Hfoot);
    if (!ok) { return 0; }
    ++nZsEval_;

    const scalar kBase = kappaOf(gFoot, Hfoot);
    const tensor& L = cellLattice(c);
    const scalar h = mag(L.x());
    const label n = stencilSize(c);
    if
    (
        mesh_.nGeometricD() != 3
     || h < VSMALL
     || stPackOk_.size() != mesh_.nCells()
     || n < 1
    )
    {
        ++nZsFallback_;
        return kBase;
    }
    const tensor invL(inv(L));
    const label Lc = cellLevelOf(c);
    const point xc = mesh_.C()[c];

    // psi on the 5 x 5 x 5 lattice of c, index (a+2)*25 + (b+2)*5 + (d+2)
    FixedList<scalar, 125> F;
    FixedList<bool, 125> filled(false);
    auto idx = [](label a, label b, label d) { return (a + 2)*25 + (b + 2)*5 + (d + 2); };

    FixedList<scalar, 27> V;
    label nEntries = 0;
    for (label i = 0; i < n; ++i)
    {
        if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
        const label r = rawEntry(c, i);
        if (stPackOk_[c][r] < 0.5) { continue; }
        if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
        ++nEntries;
        entryData(c, r, V);
        const point xj = stencilC(c, i);
        const tensor& Lj = stLattice_[c][r];
        for (label k = 0; k < 27; ++k)
        {
            const vector xi(((xj + (latticeCoord(k) & Lj)) - xc) & invL);
            const label a = label(std::round(xi.x()));
            const label b = label(std::round(xi.y()));
            const label d = label(std::round(xi.z()));
            if (mag(a) > 2 || mag(b) > 2 || mag(d) > 2) { continue; }
            const label m = idx(a, b, d);
            F[m] = V[k];
            filled[m] = true;
        }
    }
    for (label m = 0; m < 125; ++m)
    {
        if (!filled[m]) { ++nZsFallback_; return kBase; }
    }
    (void)nEntries;

    // frame at the foot point
    const point xf = xc + s;
    const vector nrm(gFoot/mag(gFoot));
    vector t1(nrm ^ (mag(nrm.x()) < 0.9 ? vector(1, 0, 0) : vector(0, 1, 0)));
    t1 /= mag(t1);
    const vector t2(nrm ^ t1);
    const scalar R2 = sqr(2.5);

    // normal equations of the weighted height fit, basis
    // (1, xi, eta, xi^2/2, xi eta, eta^2/2)
    constexpr label nb = 6;
    scalar A[nb*nb] = {0};
    scalar bv[nb] = {0};
    label nPts = 0;

    for (label a = -2; a <= 2; ++a)
    for (label b = -2; b <= 2; ++b)
    for (label d = -2; d <= 2; ++d)
    {
        const label lo[3] = {a, b, d};
        for (label ax = 0; ax < 3; ++ax)
        {
            label hi[3] = {a, b, d};
            hi[ax] += 1;
            if (hi[ax] > 2) { continue; }
            const scalar f0 = F[idx(lo[0], lo[1], lo[2])];
            const scalar f1 = F[idx(hi[0], hi[1], hi[2])];
            if (f0*f1 >= 0) { continue; }

            // the third collinear value: beyond the end with the smaller |psi|,
            // the other end if that neighbour is outside the block
            label beyondLo[3] = {a, b, d};  beyondLo[ax] -= 1;
            label beyondHi[3] = {hi[0], hi[1], hi[2]};  beyondHi[ax] += 1;
            const bool loIn = beyondLo[ax] >= -2;
            const bool hiIn = beyondHi[ax] <= 2;
            bool useLo = mag(f0) < mag(f1) ? loIn : !hiIn;
            if (!loIn && !hiIn) { useLo = false; }

            scalar sRoot = -1;
            scalar qa = 0, qb = 0, qc = 0, base = 0;
            bool quad = false;
            if (useLo && loIn)
            {
                // nodes s = -1, 0, 1 about lo
                const scalar fm = F[idx(beyondLo[0], beyondLo[1], beyondLo[2])];
                qa = 0.5*(fm - 2*f0 + f1); qb = 0.5*(f1 - fm); qc = f0; base = 0;
                quad = true;
            }
            else if (hiIn)
            {
                // nodes s' = -1, 0, 1 about hi (s = s' + 1)
                const scalar fp = F[idx(beyondHi[0], beyondHi[1], beyondHi[2])];
                qa = 0.5*(f0 - 2*f1 + fp); qb = 0.5*(fp - f0); qc = f1; base = 1;
                quad = true;
            }
            if (quad && mag(qa) > 1e-14*max(mag(qb), VSMALL))
            {
                const scalar disc = qb*qb - 4*qa*qc;
                if (disc >= 0)
                {
                    const scalar sq = std::sqrt(disc);
                    const scalar r1 = base + (-qb + sq)/(2*qa);
                    const scalar r2 = base + (-qb - sq)/(2*qa);
                    if (r1 >= 0 && r1 <= 1) { sRoot = r1; }
                    if (r2 >= 0 && r2 <= 1) { sRoot = r2; }
                }
            }
            if (sRoot < 0) { sRoot = f0/(f0 - f1); }

            vector xi(a, b, d);
            xi[ax] += sRoot;
            const point X(xc + (xi & L));
            const vector rel((X - xf)/h);
            const scalar u = rel & t1, w = rel & t2, z = rel & nrm;
            if (u*u + w*w > R2) { continue; }
            const scalar wt = 1.0/(u*u + w*w + 1.0);
            const scalar e[nb] = {1.0, u, w, 0.5*u*u, u*w, 0.5*w*w};
            for (label pI = 0; pI < nb; ++pI)
            {
                bv[pI] += wt*e[pI]*z;
                for (label q = 0; q < nb; ++q) { A[pI*nb + q] += wt*e[pI]*e[q]; }
            }
            ++nPts;
        }
    }
    if (nPts < 10) { ++nZsFallback_; return kBase; }

    // Gaussian elimination with partial pivoting
    for (label k = 0; k < nb; ++k)
    {
        label piv = k;
        for (label r = k + 1; r < nb; ++r)
        {
            if (mag(A[r*nb + k]) > mag(A[piv*nb + k])) { piv = r; }
        }
        if (mag(A[piv*nb + k]) < 1e-14*mag(A[0])) { ++nZsFallback_; return kBase; }
        if (piv != k)
        {
            for (label q = 0; q < nb; ++q) { std::swap(A[k*nb + q], A[piv*nb + q]); }
            std::swap(bv[k], bv[piv]);
        }
        for (label r = k + 1; r < nb; ++r)
        {
            const scalar f = A[r*nb + k]/A[k*nb + k];
            for (label q = k; q < nb; ++q) { A[r*nb + q] -= f*A[k*nb + q]; }
            bv[r] -= f*bv[k];
        }
    }
    scalar co[nb];
    for (label k = nb - 1; k >= 0; --k)
    {
        scalar sum = bv[k];
        for (label q = k + 1; q < nb; ++q) { sum -= A[k*nb + q]*co[q]; }
        co[k] = sum/A[k*nb + k];
    }
    const scalar b1 = co[1], c1 = co[2], d2 = co[3], e2 = co[4], f2 = co[5];
    ++nZsFit_;
    return
        -((1 + c1*c1)*d2 - 2*b1*c1*e2 + (1 + b1*b1)*f2)
       /(std::pow(1 + b1*b1 + c1*c1, 1.5)*h);
}

// ************************************************************************* //
