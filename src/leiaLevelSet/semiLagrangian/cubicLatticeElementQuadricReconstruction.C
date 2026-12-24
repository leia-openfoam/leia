/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeElementQuadricReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "scalarMatrices.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeElementQuadricReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeElementQuadricReconstruction,
        Mesh
    );
}

namespace
{

Foam::volTensorField makeField(const Foam::fvMesh& mesh, const Foam::word& name)
{
    using namespace Foam;
    return volTensorField
    (
        IOobject
        (
            name, mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedTensor(dimless, Zero),
        zeroGradientFvPatchTensorField::typeName
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeElementQuadricReconstruction::
cubicLatticeElementQuadricReconstruction(const fvMesh& mesh)
:
    cubicLatticeFootCentredReconstruction(mesh),
    elem_(makeField(mesh, "slElementQuadricElement")),
    m1_(7),
    stElem_(),
    stM1_(7),
    nEqEval_(0),
    nEqFit_(0),
    nEqFallback_(0)
{
    forAll(m1_, k)
    {
        m1_.set(k, new volTensorField(makeField(mesh, "slElementQuadricM1_" + Foam::name(k))));
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::cubicLatticeElementQuadricReconstruction::rows
(
    const vector& y,
    scalar r0[10],
    scalar G[3][10]
)
{
    r0[0] = 1; r0[1] = y.x(); r0[2] = y.y(); r0[3] = y.z();
    r0[4] = 0.5*sqr(y.x()); r0[5] = 0.5*sqr(y.y()); r0[6] = 0.5*sqr(y.z());
    r0[7] = y.x()*y.y(); r0[8] = y.x()*y.z(); r0[9] = y.y()*y.z();
    for (label d = 0; d < 3; ++d) { for (label a = 0; a < 10; ++a) { G[d][a] = 0; } }
    G[0][1] = 1; G[0][4] = y.x(); G[0][7] = y.y(); G[0][8] = y.z();
    G[1][2] = 1; G[1][5] = y.y(); G[1][7] = y.x(); G[1][9] = y.z();
    G[2][3] = 1; G[2][6] = y.z(); G[2][8] = y.x(); G[2][9] = y.y();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeElementQuadricReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeFootCentredReconstruction::update(psiOld);

    const label nE = returnReduce(nEqEval_, sumOp<label>());
    const label nF = returnReduce(nEqFit_, sumOp<label>());
    const label nB = returnReduce(nEqFallback_, sumOp<label>());
    if (nE > 0)
    {
        Info<< "cubicLatticeElementQuadric: " << nF << " of " << nE
            << " foot-point curvatures from the element quadric, "
            << nB << " from the base fit" << endl;
    }
    nEqEval_ = nEqFit_ = nEqFallback_ = 0;

    const bool threeD = (mesh_.nGeometricD() == 3);

    // 1. The element of every cell whose 27 data change sign.
    tensorField& e = elem_.primitiveFieldRef();
    FixedList<scalar, 27> v;
    label nElem = 0;
    forAll(e, c)
    {
        e[c] = Zero;
        if (!threeD || !latticeValues(c, v)) { continue; }
        scalar vMin = v[0], vMax = v[0];
        for (label k = 1; k < 27; ++k) { vMin = min(vMin, v[k]); vMax = max(vMax, v[k]); }
        if (vMin > 0 || vMax < 0) { continue; }
        const tensor& L = cellLattice(c);
        const scalar h = mag(L.x());
        if (h < VSMALL) { continue; }
        vector s(Zero), gF(Zero);
        symmTensor Hf(Zero);
        if (!footPoint(c, vector::zero, 0.0, s, gF, Hf)) { continue; }
        const vector xi(s & inv(L));
        if (max(mag(xi.x()), max(mag(xi.y()), mag(xi.z()))) > 0.5*(1 + 1e-9)) { continue; }
        const scalar gm = mag(gF);
        if (gm < VSMALL) { continue; }
        const vector y(s/h), n(gF/gm);
        e[c] = tensor(y.x(), y.y(), y.z(), n.x(), n.y(), n.z(), 1, 0, 0);
        ++nElem;
    }
    elem_.correctBoundaryConditions();
    stencil_.collectData(elem_, stElem_);

    // 2. The normal equations of the elements of the block of every cell.
    scalar r0[10], G[3][10], PG[3][10];
    forAll(e, c)
    {
        FixedList<scalar, 63> m(Zero);
        label ne = 0;
        const tensor& L = cellLattice(c);
        const scalar h = mag(L.x());
        const label n = stencilSize(c);
        if (threeD && h > VSMALL && n > 0)
        {
            const label Lc = cellLevelOf(c);
            const point xc = mesh_.C()[c];
            for (label i = 0; i < n; ++i)
            {
                if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
                if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
                const tensor& ej = stElem_[c][rawEntry(c, i)];
                if (ej.zx() < 0.5) { continue; }
                const vector xiJ((stencilC(c, i) - xc)/h);
                const vector y(xiJ + vector(ej.xx(), ej.xy(), ej.xz()));
                const vector nn(ej.yx(), ej.yy(), ej.yz());
                const scalar w = 1.0/(magSqr(xiJ) + 1.0);
                rows(y, r0, G);
                for (label a = 0; a < 10; ++a)
                {
                    const scalar nG = nn.x()*G[0][a] + nn.y()*G[1][a] + nn.z()*G[2][a];
                    PG[0][a] = G[0][a] - nn.x()*nG;
                    PG[1][a] = G[1][a] - nn.y()*nG;
                    PG[2][a] = G[2][a] - nn.z()*nG;
                }
                label q = 0;
                for (label a = 0; a < 10; ++a)
                {
                    for (label b = a; b < 10; ++b)
                    {
                        m[q++] += w*(r0[a]*r0[b] + PG[0][a]*PG[0][b] + PG[1][a]*PG[1][b] + PG[2][a]*PG[2][b]);
                    }
                }
                ++ne;
            }
        }
        m[55] = ne;
        for (label k = 0; k < 7; ++k)
        {
            tensor& t = m1_[k].primitiveFieldRef()[c];
            for (direction d = 0; d < 9; ++d) { t[d] = m[9*k + d]; }
        }
    }
    forAll(m1_, k)
    {
        m1_[k].correctBoundaryConditions();
        stencil_.collectData(m1_[k], stM1_[k]);
    }

    Info<< "cubicLatticeElementQuadric: " << returnReduce(nElem, sumOp<label>())
        << " interface elements" << endl;
}


Foam::scalar
Foam::cubicLatticeElementQuadricReconstruction::curvatureAtFootPoint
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
    ++nEqEval_;

    const scalar kBase = kappaOf(gFoot, Hfoot);
    const tensor& L = cellLattice(c);
    const scalar h = mag(L.x());
    const label n = stencilSize(c);
    if
    (
        mesh_.nGeometricD() != 3
     || h < VSMALL
     || stElem_.size() != mesh_.nCells()
     || n < 1
     || mag(gFoot) < VSMALL
    )
    {
        ++nEqFallback_;
        return kBase;
    }
    const label Lc = cellLevelOf(c);
    const point xc = mesh_.C()[c];

    // 3. M2: the M1 of the block, moved to the centre of c.
    scalar M2[10][10];
    for (label a = 0; a < 10; ++a) { for (label b = 0; b < 10; ++b) { M2[a][b] = 0; } }
    scalar r0[10], G[3][10], M1[10][10], T[10][10], MT[10][10];
    scalar neTot = 0;
    for (label i = 0; i < n; ++i)
    {
        if (i > 0 && stencilIsBoundaryFace(c, i)) { continue; }
        if (i > 0 && label(stencilLevel(c, i) + 0.5) != Lc) { continue; }
        const label r = rawEntry(c, i);
        const scalar cnt = stM1_[6][c][r][1];          // slot 55 = tensor 6, component 1
        if (cnt < 0.5) { continue; }
        label q = 0;
        for (label a = 0; a < 10; ++a)
        {
            for (label b = a; b < 10; ++b)
            {
                const scalar val = stM1_[q/9][c][r][q % 9];
                M1[a][b] = val; M1[b][a] = val;
                ++q;
            }
        }
        const vector D((stencilC(c, i) - xc)/h);
        const scalar w = 1.0/(magSqr(D) + 1.0);
        rows(D, r0, G);
        for (label a = 0; a < 10; ++a)
        {
            for (label b = 0; b < 10; ++b) { T[a][b] = 0; }
        }
        for (label b = 0; b < 10; ++b)
        {
            T[0][b] = r0[b]; T[1][b] = G[0][b]; T[2][b] = G[1][b]; T[3][b] = G[2][b];
        }
        for (label a = 4; a < 10; ++a) { T[a][a] = 1; }
        for (label a = 0; a < 10; ++a)
        {
            for (label b = 0; b < 10; ++b)
            {
                scalar sum = 0;
                for (label k = 0; k < 10; ++k) { sum += M1[a][k]*T[k][b]; }
                MT[a][b] = sum;
            }
        }
        for (label a = 0; a < 10; ++a)
        {
            for (label b = 0; b < 10; ++b)
            {
                scalar sum = 0;
                for (label k = 0; k < 10; ++k) { sum += T[k][a]*MT[k][b]; }
                M2[a][b] += w*sum;
            }
        }
        neTot += cnt;
    }
    if (neTot < 11.5)
    {
        ++nEqFallback_;
        return kBase;
    }

    // 4. q = M2^-1 c/(c^T M2^-1 c), c = (0, n_ref, 0).
    const vector nRef(gFoot/mag(gFoot));
    scalar trM = 0;
    for (label a = 0; a < 10; ++a) { trM += M2[a][a]; }
    scalarSquareMatrix A(10, Zero);
    for (label a = 0; a < 10; ++a)
    {
        for (label b = 0; b < 10; ++b) { A(a, b) = M2[a][b]; }
        A(a, a) += 1e-12*trM/10;
    }
    List<scalar> qv(10, Zero);
    qv[1] = nRef.x(); qv[2] = nRef.y(); qv[3] = nRef.z();
    LUsolve(A, qv);
    const scalar den = nRef.x()*qv[1] + nRef.y()*qv[2] + nRef.z()*qv[3];
    if (!(mag(den) > VSMALL))
    {
        ++nEqFallback_;
        return kBase;
    }
    for (label a = 0; a < 10; ++a) { qv[a] /= den; }
    const scalar a0 = qv[0];
    const vector b0(qv[1], qv[2], qv[3]);
    const symmTensor Hq(qv[4], qv[7], qv[8], qv[5], qv[9], qv[6]);

    // 5. The closest point of the query point on the zero set of Q (units of h).
    const vector yp(dp/h);
    vector y(yp);
    bool conv = false;
    for (label it = 0; it < 100; ++it)
    {
        const vector gr(b0 + (Hq & y));
        const scalar P = a0 + (b0 & y) + 0.5*(y & (Hq & y));
        const scalar gr2 = magSqr(gr);
        if (gr2 < VSMALL) { break; }
        vector yN(y - P*gr/gr2);
        const vector grN(b0 + (Hq & yN));
        const scalar grN2 = magSqr(grN);
        if (grN2 < VSMALL) { break; }
        yN = yp + (((yN - yp) & grN)/grN2)*grN;
        const scalar step = mag(yN - y);
        y = yN;
        if (step < 1e-13) { conv = true; break; }
    }
    const vector gf(b0 + (Hq & y));
    const scalar Pf = a0 + (b0 & y) + 0.5*(y & (Hq & y));
    if (!conv || mag(Pf) > 1e-9*mag(gf) || mag(y - yp) > 3 || mag(gf) < VSMALL)
    {
        ++nEqFallback_;
        return kBase;
    }
    ++nEqFit_;
    return kappaOf(gf, Hq)/h;
}


// ************************************************************************* //
