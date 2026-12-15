/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeFootCentredReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeFootCentredReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeFootCentredReconstruction,
        Mesh
    );
}

namespace
{

Foam::volTensorField makePack(const Foam::fvMesh& mesh, const Foam::word& name)
{
    using namespace Foam;
    return volTensorField
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedTensor(dimless, Zero),
        zeroGradientFvPatchTensorField::typeName
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeFootCentredReconstruction::
cubicLatticeFootCentredReconstruction(const fvMesh& mesh)
:
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction(mesh),
    pack0_(makePack(mesh, "slFootCentredPack0")),
    pack1_(makePack(mesh, "slFootCentredPack1")),
    pack2_(makePack(mesh, "slFootCentredPack2")),
    packOk_
    (
        IOobject
        (
            "slFootCentredPackOk",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    latticeFld_(makePack(mesh, "slFootCentredLattice")),
    stPack0_(),
    stPack1_(),
    stPack2_(),
    stLattice_(),
    stPackOk_(),
    nEval_(0),
    nCentred_(0),
    nFallback_(0)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::cubicLatticeFootCentredReconstruction::entryData
(
    const label c,
    const label r,
    FixedList<scalar, 27>& v
) const
{
    const tensor& a = stPack0_[c][r];
    const tensor& b = stPack1_[c][r];
    const tensor& d = stPack2_[c][r];
    for (direction k = 0; k < 9; ++k)
    {
        v[k] = a[k];
        v[9 + k] = b[k];
        v[18 + k] = d[k];
    }
}


bool Foam::cubicLatticeFootCentredReconstruction::fitAt
(
    const point& x0,
    const scalar h,
    const FixedList<point, 27>& X,
    const FixedList<scalar, 27>& V,
    scalar& val,
    vector& g,
    symmTensor& H
) const
{
    // Normal equations of the weighted least-squares problem, basis
    // (1, x, y, z, x^2, y^2, z^2, xy, xz, yz) in units of h about x0.
    constexpr label n = 10;
    scalar A[n*n] = {0};
    scalar b[n] = {0};
    for (label i = 0; i < 27; ++i)
    {
        const vector d((X[i] - x0)/h);
        const scalar w2 = 1.0/max(magSqr(d), 1e-12);   // weight 1/|d|, squared
        const scalar e[n] =
        {
            1.0, d.x(), d.y(), d.z(),
            d.x()*d.x(), d.y()*d.y(), d.z()*d.z(),
            d.x()*d.y(), d.x()*d.z(), d.y()*d.z()
        };
        for (label p = 0; p < n; ++p)
        {
            b[p] += w2*e[p]*V[i];
            for (label q = 0; q < n; ++q) { A[p*n + q] += w2*e[p]*e[q]; }
        }
    }

    // Gaussian elimination with partial pivoting.
    for (label k = 0; k < n; ++k)
    {
        label piv = k;
        for (label r = k + 1; r < n; ++r)
        {
            if (mag(A[r*n + k]) > mag(A[piv*n + k])) { piv = r; }
        }
        if (mag(A[piv*n + k]) < 1e-14*mag(A[0])) { return false; }
        if (piv != k)
        {
            for (label q = 0; q < n; ++q) { std::swap(A[k*n + q], A[piv*n + q]); }
            std::swap(b[k], b[piv]);
        }
        for (label r = k + 1; r < n; ++r)
        {
            const scalar f = A[r*n + k]/A[k*n + k];
            for (label q = k; q < n; ++q) { A[r*n + q] -= f*A[k*n + q]; }
            b[r] -= f*b[k];
        }
    }
    scalar c[n];
    for (label k = n - 1; k >= 0; --k)
    {
        scalar s = b[k];
        for (label q = k + 1; q < n; ++q) { s -= A[k*n + q]*c[q]; }
        c[k] = s/A[k*n + k];
    }

    val = c[0];
    g = vector(c[1], c[2], c[3])/h;
    // symmTensor order: xx xy xz yy yz zz
    H = symmTensor(2*c[4], c[7], c[8], 2*c[5], c[9], 2*c[6])/(h*h);
    return true;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeFootCentredReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction::update(psiOld);

    // Report the previous update's counts. Every rank calls every reduction.
    const label nE = returnReduce(nEval_, sumOp<label>());
    const label nC = returnReduce(nCentred_, sumOp<label>());
    const label nF = returnReduce(nFallback_, sumOp<label>());
    if (nE > 0)
    {
        Info<< "cubicLatticeFootCentred: " << nC << " of " << nE
            << " foot-point curvatures from the foot-centred fit, "
            << nF << " from the base fit" << endl;
    }
    nEval_ = nCentred_ = nFallback_ = 0;

    // Pack the 27 lattice data of every regular cell and exchange them over
    // the stencil map (one collect per field, on every rank).
    tensorField& p0 = pack0_.primitiveFieldRef();
    tensorField& p1 = pack1_.primitiveFieldRef();
    tensorField& p2 = pack2_.primitiveFieldRef();
    scalarField& ok = packOk_.primitiveFieldRef();
    tensorField& lat = latticeFld_.primitiveFieldRef();
    FixedList<scalar, 27> v;
    forAll(ok, c)
    {
        lat[c] = cellLattice(c);
        if (latticeValues(c, v))
        {
            for (direction k = 0; k < 9; ++k)
            {
                p0[c][k] = v[k];
                p1[c][k] = v[9 + k];
                p2[c][k] = v[18 + k];
            }
            ok[c] = 1;
        }
        else
        {
            p0[c] = Zero;
            p1[c] = Zero;
            p2[c] = Zero;
            ok[c] = 0;
        }
    }
    pack0_.correctBoundaryConditions();
    pack1_.correctBoundaryConditions();
    pack2_.correctBoundaryConditions();
    packOk_.correctBoundaryConditions();
    latticeFld_.correctBoundaryConditions();
    stencil_.collectData(pack0_, stPack0_);
    stencil_.collectData(pack1_, stPack1_);
    stencil_.collectData(pack2_, stPack2_);
    stencil_.collectData(packOk_, stPackOk_);
    stencil_.collectData(latticeFld_, stLattice_);
}


Foam::scalar
Foam::cubicLatticeFootCentredReconstruction::curvatureAtFootPoint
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
    ++nEval_;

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
        ++nFallback_;
        return kBase;
    }
    const tensor invL(inv(L));
    const label Lc = cellLevelOf(c);

    point x0 = mesh_.C()[c] + s;
    scalar val = 0;
    vector g(Zero);
    symmTensor H(Zero);
    FixedList<scalar, 27> V;
    FixedList<point, 27> X;

    for (label it = 0; it < 4; ++it)
    {
        // the stencil entry whose cell contains x0
        label best = -1;
        scalar bestM = GREAT;
        for (label i = 0; i < n; ++i)
        {
            if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
            const label r = rawEntry(c, i);
            if (stPackOk_[c][r] < 0.5) { continue; }
            if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
            const vector xi((x0 - stencilC(c, i)) & invL);
            const scalar m = max(mag(xi.x()), max(mag(xi.y()), mag(xi.z())));
            if (m < bestM) { bestM = m; best = i; }
        }
        if (best < 0 || bestM > 0.5 + 1e-6)
        {
            ++nFallback_;
            return kBase;
        }

        const label r = rawEntry(c, best);
        entryData(c, r, V);
        // positions of the 27 data in the lattice frame of the SENDING cell
        const point xj = stencilC(c, best);
        const tensor& Lj = stLattice_[c][r];
        for (label k = 0; k < 27; ++k)
        {
            X[k] = xj + (latticeCoord(k) & Lj);
        }
        if (!fitAt(x0, h, X, V, val, g, H) || magSqr(g) < VSMALL)
        {
            ++nFallback_;
            return kBase;
        }
        if (it < 3)
        {
            x0 -= val*g/magSqr(g);
        }
    }

    ++nCentred_;
    return kappaOf(g, H);
}

// ************************************************************************* //
