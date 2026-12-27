/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeHessianTrilinearReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeHessianTrilinearReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeHessianTrilinearReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeHessianTrilinearReconstruction::
cubicLatticeHessianTrilinearReconstruction(const fvMesh& mesh)
:
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction(mesh),
    hessFld_
    (
        IOobject
        (
            "slHessianTrilinearH",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedSymmTensor(dimless, Zero),
        zeroGradientFvPatchSymmTensorField::typeName
    ),
    hessOk_
    (
        IOobject
        (
            "slHessianTrilinearOk",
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
    stHess_(),
    stHessOk_(),
    nEval_(0),
    nConvex_(0),
    nExtrap_(0),
    nFallback_(0)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeHessianTrilinearReconstruction::latticeDirSolved
(
    const tensor& L,
    const direction j
) const
{
    const vector row(L.row(j));
    const Vector<label>& gd = mesh_.geometricD();
    for (direction k = 0; k < 3; ++k)
    {
        if (gd[k] == -1 && mag(row[k]) > 0.5*mag(row)) { return false; }
    }
    return true;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeHessianTrilinearReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction::update(psiOld);

    // Report the previous update's counts. Every rank calls every reduction.
    const label nE = returnReduce(nEval_, sumOp<label>());
    const label nC = returnReduce(nConvex_, sumOp<label>());
    const label nX = returnReduce(nExtrap_, sumOp<label>());
    const label nF = returnReduce(nFallback_, sumOp<label>());
    if (nE > 0)
    {
        Info<< "cubicLatticeHessianTrilinear: " << nC << " of " << nE
            << " foot-point curvatures with convex weights, " << nX
            << " with an extrapolating direction, " << nF
            << " from the base fit" << endl;
    }
    nEval_ = nConvex_ = nExtrap_ = nFallback_ = 0;

    // The fitted Hessian of every cell; valid for a second-order fit of a cube.
    symmTensorField& hIn = hessFld_.primitiveFieldRef();
    scalarField& okIn = hessOk_.primitiveFieldRef();
    forAll(hIn, c)
    {
        vector g;
        symmTensor H;
        const label order = fitDerivatives(c, g, H);
        const tensor& L = cellLattice(c);
        // a cube in 3D, a square prism in 2D: equal and orthogonal edges in
        // the solved directions
        scalar hx = 0;
        bool cube = true;
        for (direction j = 0; j < 3; ++j)
        {
            if (!latticeDirSolved(L, j)) { continue; }
            const vector ej(L.row(j));
            if (hx == 0) { hx = mag(ej); }
            const scalar tol = 1e-6*hx;
            cube = cube && hx > VSMALL && mag(mag(ej) - hx) < tol;
            for (direction k = 0; k < j; ++k)
            {
                cube = cube && mag(ej & L.row(k)) < tol*hx;
            }
        }
        if (order == 2 && cube)
        {
            hIn[c] = H;
            okIn[c] = 1;
        }
        else
        {
            hIn[c] = Zero;
            okIn[c] = 0;
        }
    }
    hessFld_.correctBoundaryConditions();
    hessOk_.correctBoundaryConditions();
    stencil_.collectData(hessFld_, stHess_);
    stencil_.collectData(hessOk_, stHessOk_);
}


Foam::scalar
Foam::cubicLatticeHessianTrilinearReconstruction::curvatureAtFootPoint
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
    const label n = stencilSize(c);
    if
    (
        mesh_.nGeometricD() != 3
     || stHessOk_.size() != mesh_.nCells()
     || n < 1
     || stHessOk_[c][rawEntry(c, 0)] < 0.5
    )
    {
        ++nFallback_;
        return kBase;
    }
    const tensor& L = cellLattice(c);
    const tensor invL(inv(L));
    const label Lc = cellLevelOf(c);
    const point xc = mesh_.C()[c];

    // The valid Hessians of the 27 lattice entries, index (a+1)*9+(b+1)*3+(d+1).
    FixedList<symmTensor, 27> Hl;
    FixedList<bool, 27> have(false);
    for (label i = 0; i < n; ++i)
    {
        if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
        const label r = rawEntry(c, i);
        if (stHessOk_[c][r] < 0.5) { continue; }
        if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
        const vector xi((stencilC(c, i) - xc) & invL);
        const label a = label(std::round(xi.x()));
        const label b = label(std::round(xi.y()));
        const label d = label(std::round(xi.z()));
        if (mag(a) > 1 || mag(b) > 1 || mag(d) > 1) { continue; }
        if (mag(xi - vector(a, b, d)) > 0.05) { continue; }
        const label m = (a + 1)*9 + (b + 1)*3 + (d + 1);
        Hl[m] = stHess_[c][r];
        have[m] = true;
    }

    // The box: lower corner lo_j in {-1, 0}, local coordinate u_j.
    const vector xs(s & invL);
    label lo[3];
    scalar u[3];
    bool extrap = false;
    for (direction j = 0; j < 3; ++j)
    {
        lo[j] = label(std::floor(xs[j]));
        if (lo[j] < -1) { lo[j] = -1; }
        if (lo[j] > 0) { lo[j] = 0; }
        u[j] = xs[j] - lo[j];
        if (u[j] < -1e-12 || u[j] > 1 + 1e-12) { extrap = true; }
    }

    symmTensor Hs(Zero);
    scalar wSum = 0;
    for (label ia = 0; ia < 2; ++ia)
    for (label ib = 0; ib < 2; ++ib)
    for (label id = 0; id < 2; ++id)
    {
        const scalar w =
            (ia ? u[0] : 1 - u[0])
           *(ib ? u[1] : 1 - u[1])
           *(id ? u[2] : 1 - u[2]);
        if (w == 0) { continue; }
        const label m = (lo[0] + ia + 1)*9 + (lo[1] + ib + 1)*3 + (lo[2] + id + 1);
        if (!have[m])
        {
            ++nFallback_;
            return kBase;
        }
        Hs += w*Hl[m];
        wSum += w;
    }
    if (mag(wSum - 1) > 1e-10)
    {
        ++nFallback_;
        return kBase;
    }

    if (extrap) { ++nExtrap_; } else { ++nConvex_; }
    return kappaOf(gFoot, Hs);
}

// ************************************************************************* //
