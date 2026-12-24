/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeLiquidElementQuadricReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "scalarMatrices.H"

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
    heavySign_(-1)
{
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

bool Foam::cubicLatticeLiquidElementQuadricReconstruction::cellElement
(
    const label c,
    vector& y,
    vector& n
) const
{
    FixedList<scalar, 27> v;
    if (!latticeValues(c, v)) { return false; }
    scalar vMin = v[0], vMax = v[0];
    for (label k = 1; k < 27; ++k) { vMin = min(vMin, v[k]); vMax = max(vMax, v[k]); }
    if (vMin > 0 || vMax < 0) { return false; }

    FixedList<scalar, 125> F;
    if (!block125(c, F)) { return false; }
    const scalar Fc = F[62];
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
    const vector b0(q[0], q[1], q[2]);
    const symmTensor Hq(q[3], q[6], q[7], q[4], q[8], q[5]);
    if (!(mag(b0) > VSMALL)) { return false; }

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


// ************************************************************************* //
