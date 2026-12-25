/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeLiquidElementQuadricReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "fvSolution.H"
#include "scalarMatrices.H"
#include "zeroGradientFvPatchFields.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeLiquidElementQuadricReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeLiquidElementQuadricReconstruction,
        Mesh
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeLiquidElementQuadricReconstruction::
cubicLatticeLiquidElementQuadricReconstruction(const fvMesh& mesh)
:
    cubicLatticeElementQuadricReconstruction(mesh),
    heavySign_(-1),
    perCellCurvature_
    (
        static_cast<const fvSolution&>(mesh).subOrEmptyDict("levelSet")
       .subOrEmptyDict("geometryFit").getOrDefault<bool>("perCellCurvature", false)
    )
{
    if (perCellCurvature_)
    {
        Info<< "cubicLatticeLiquidElementQuadric: perCellCurvature yes, the curvature "
            << "is the per-cell value of the production fit" << endl;
    }
    const IOdictionary* tp = mesh.findObject<IOdictionary>("transportProperties");
    if (tp && tp->found("phases"))
    {
        const wordList phases(tp->lookup("phases"));
        if (phases.size() == 2 && tp->isDict(phases[0]) && tp->isDict(phases[1]))
        {
            const dimensionedScalar rho1("rho", dimDensity, tp->subDict(phases[0]));
            const dimensionedScalar rho2("rho", dimDensity, tp->subDict(phases[1]));
            heavySign_ = (rho1.value() >= rho2.value() ? -1 : 1);
            Info<< "cubicLatticeLiquidElementQuadric: heavy phase "
                << (heavySign_ < 0 ? phases[0] : phases[1]) << ", elements from psi "
                << (heavySign_ < 0 ? "< 0" : "> 0") << endl;
            return;
        }
    }
    Info<< "cubicLatticeLiquidElementQuadric: transportProperties not found, "
        << "elements from psi < 0" << endl;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeLiquidElementQuadricReconstruction::heavyQuadric
(
    const label c,
    scalar& Fc,
    vector& b0,
    symmTensor& Hq
) const
{
    FixedList<scalar, 27> v;
    if (!latticeValues(c, v)) { return false; }
    scalar vMin = v[0], vMax = v[0];
    for (label k = 1; k < 27; ++k) { vMin = min(vMin, v[k]); vMax = max(vMax, v[k]); }
    if (vMin > 0 || vMax < 0) { return false; }

    FixedList<scalar, 125> F;
    if (!block125(c, F)) { return false; }
    Fc = F[62];
    if (heavySign_*Fc <= 0) { return false; }

    const tensor& L = cellLattice(c);
    const scalar h = mag(L.x());
    const tensor Lh(L/h);

    // Anchored weighted quadric through the same-side points of the block,
    // in the global axes, in units of h.
    scalar A[9][9], rhs[9];
    for (label a = 0; a < 9; ++a) { rhs[a] = 0; for (label b = 0; b < 9; ++b) { A[a][b] = 0; } }
    label nPts = 0;
    for (label ia = -2; ia <= 2; ++ia)
    for (label ib = -2; ib <= 2; ++ib)
    for (label id = -2; id <= 2; ++id)
    {
        if (ia == 0 && ib == 0 && id == 0) { continue; }
        const scalar Fm = F[(ia + 2)*25 + (ib + 2)*5 + (id + 2)];
        if (heavySign_*Fm <= 0) { continue; }
        const vector d(vector(ia, ib, id) & Lh);
        const scalar w = 1.0/scalar(ia*ia + ib*ib + id*id);
        const scalar B[9] =
        {
            d.x(), d.y(), d.z(),
            0.5*sqr(d.x()), 0.5*sqr(d.y()), 0.5*sqr(d.z()),
            d.x()*d.y(), d.x()*d.z(), d.y()*d.z()
        };
        for (label a = 0; a < 9; ++a)
        {
            rhs[a] += w*B[a]*(Fm - Fc);
            for (label b = 0; b < 9; ++b) { A[a][b] += w*B[a]*B[b]; }
        }
        ++nPts;
    }
    if (nPts < 12) { return false; }
    scalar trA = 0;
    for (label a = 0; a < 9; ++a) { trA += A[a][a]; }
    scalarSquareMatrix M(9, Zero);
    List<scalar> q(9, Zero);
    for (label a = 0; a < 9; ++a)
    {
        q[a] = rhs[a];
        for (label b = 0; b < 9; ++b) { M(a, b) = A[a][b]; }
        M(a, a) += 1e-12*trA/9;
    }
    LUsolve(M, q);
    b0 = vector(q[0], q[1], q[2]);
    Hq = symmTensor(q[3], q[6], q[7], q[4], q[8], q[5]);
    return mag(b0) > VSMALL;
}


bool Foam::cubicLatticeLiquidElementQuadricReconstruction::cellElement
(
    const label c,
    vector& y,
    vector& n
) const
{
    scalar Fc = 0;
    vector b0(Zero);
    symmTensor Hq(Zero);
    if (!heavyQuadric(c, Fc, b0, Hq)) { return false; }
    const tensor& L = cellLattice(c);
    const tensor Lh(L/mag(L.x()));
    vector yf(Zero);
    if (!closestPoint(Fc, b0, Hq, vector::zero, yf)) { return false; }
    const vector xi(yf & inv(Lh));
    if (max(mag(xi.x()), max(mag(xi.y()), mag(xi.z()))) > 0.5*(1 + 1e-9)) { return false; }
    const vector gf(b0 + (Hq & yf));
    if (!(mag(gf) > VSMALL)) { return false; }
    y = yf;
    n = gf/mag(gf);
    return true;
}


Foam::scalar
Foam::cubicLatticeLiquidElementQuadricReconstruction::curvatureAtFootPoint
(
    const label c,
    const point& p,
    bool& ok
) const
{
    if (perCellCurvature_)
    {
        return cubicLatticeQuadraticWeightedLeastSquaresReconstruction::curvatureAtFootPoint(c, p, ok);
    }
    return cubicLatticeElementQuadricReconstruction::curvatureAtFootPoint(c, p, ok);
}


Foam::label
Foam::cubicLatticeLiquidElementQuadricReconstruction::extendLightSide
(
    volScalarField& psi,
    const label nLayers,
    const bool blend
) const
{
    auto makeT = [&](const word& name)
    {
        return volTensorField
        (
            IOobject
            (
                name, mesh_.time().timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh_,
            dimensionedTensor(dimless, Zero),
            zeroGradientFvPatchTensorField::typeName
        );
    };
    // q0 = (a, bx, by, bz, Hxx, Hyy, Hzz, Hxy, Hxz), q1 = (Hyz, set, 0 ...)
    volTensorField q0(makeT("slHeavySideQ0")), q1(makeT("slHeavySideQ1"));
    tensorField& p0 = q0.primitiveFieldRef();
    tensorField& p1 = q1.primitiveFieldRef();
    scalarField& psiIn = psi.primitiveFieldRef();
    if (mesh_.nGeometricD() != 3) { return 0; }

    forAll(psiIn, c)
    {
        scalar Fc = 0;
        vector b0(Zero);
        symmTensor Hq(Zero);
        if (!heavyQuadric(c, Fc, b0, Hq)) { continue; }
        p0[c] = tensor(Fc, b0.x(), b0.y(), b0.z(), Hq.xx(), Hq.yy(), Hq.zz(), Hq.xy(), Hq.xz());
        p1[c] = tensor(Hq.yz(), 1, 0, 0, 0, 0, 0, 0, 0);
    }

    label nSet = 0;
    List<List<tensor>> st0, st1;
    for (label layer = 0; layer < nLayers; ++layer)
    {
        q0.correctBoundaryConditions();
        q1.correctBoundaryConditions();
        stencil_.collectData(q0, st0);
        stencil_.collectData(q1, st1);
        DynamicList<label> cells;
        DynamicList<tensor> n0, n1;
        forAll(psiIn, g)
        {
            if (heavySign_*psiIn[g] > 0 || p1[g].xy() > 0.5) { continue; }
            const tensor& L = cellLattice(g);
            const scalar h = mag(L.x());
            const label n = stencilSize(g);
            if (h < VSMALL || n < 2) { continue; }
            const label Lg = cellLevelOf(g);
            const point xg = mesh_.C()[g];
            scalar best = GREAT;
            label rBest = -1;
            vector DBest(Zero);
            scalar wSum = 0, hyzSum = 0;
            tensor cSum(Zero);
            for (label i = 1; i < n; ++i)
            {
                if (stencilIsBoundaryFace(g, i)) { continue; }
                if (label(stencilLevel(g, i) + 0.5) != Lg) { continue; }
                const label r = rawEntry(g, i);
                if (st1[g][r].xy() < 0.5) { continue; }
                const vector D((stencilC(g, i) - xg)/h);
                const scalar d2 = magSqr(D);
                if (d2 < best*(1 - 1e-9)) { best = d2; rBest = r; DBest = D; }
                if (blend && d2 > VSMALL)
                {
                    // the quadric of this cell, shifted to the centre of g
                    const tensor& c0 = st0[g][r];
                    const vector bD(c0.xy(), c0.xz(), c0.yx());
                    const symmTensor HD(c0.yy(), c0.zy(), c0.zz(), c0.yz(), st1[g][r].xx(), c0.zx());
                    const vector yD(-D);
                    const scalar aS = c0.xx() + (bD & yD) + 0.5*(yD & (HD & yD));
                    const vector bS(bD + (HD & yD));
                    const scalar w = 1.0/d2;
                    cSum += w*tensor(aS, bS.x(), bS.y(), bS.z(), HD.xx(), HD.yy(), HD.zz(), HD.xy(), HD.xz());
                    hyzSum += w*HD.yz();
                    wSum += w;
                }
            }
            if (rBest < 0) { continue; }
            if (blend && wSum > VSMALL)
            {
                cells.append(g);
                n0.append(cSum/wSum);
                n1.append(tensor(hyzSum/wSum, 1, 0, 0, 0, 0, 0, 0, 0));
                continue;
            }
            const tensor& a0t = st0[g][rBest];
            const tensor& a1t = st1[g][rBest];
            const vector b0(a0t.xy(), a0t.xz(), a0t.yx());
            const symmTensor Hq(a0t.yy(), a0t.zy(), a0t.zz(), a0t.yz(), a1t.xx(), a0t.zx());
            const vector y(-DBest);                 // the centre of g about the donor
            const scalar aNew = a0t.xx() + (b0 & y) + 0.5*(y & (Hq & y));
            const vector bNew(b0 + (Hq & y));
            cells.append(g);
            n0.append(tensor(aNew, bNew.x(), bNew.y(), bNew.z(), Hq.xx(), Hq.yy(), Hq.zz(), Hq.xy(), Hq.xz()));
            n1.append(tensor(Hq.yz(), 1, 0, 0, 0, 0, 0, 0, 0));
        }
        forAll(cells, k)
        {
            const label g = cells[k];
            p0[g] = n0[k]; p1[g] = n1[k];
            psiIn[g] = n0[k].xx();
        }
        nSet += cells.size();
    }
    psi.correctBoundaryConditions();
    return nSet;
}


// ************************************************************************* //
