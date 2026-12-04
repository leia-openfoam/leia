/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilResidualRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "syncTools.H"
#include "centredCPCCellToCellStencilObject.H"
#include "calculatedFvPatchFields.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilResidualRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilResidualRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilResidualRefinementBand::slInterfaceStencilResidualRefinementBand
(
    const fvMesh& mesh
)
:
    slInterfaceStencilRefinementBand(mesh),
    tol_
    (
        mesh.solutionDict().subDict("levelSet").subDict("semiLagrangian")
            .get<scalar>("refinementBandResidualTolerance")
    ),
    A_(9, 27, Zero),
    B_(27, 9, Zero),
    psiPtr_(nullptr),
    nRegular_(0),
    nAbove_(0)
{
    // The fit of the scheme on the unit lattice: minimise sum_m w_m (d_m - B_m a)^2,
    // w_m = 1/|x_m|^2, a = (B^T W B)^-1 B^T W d = A d.
    scalarSquareMatrix M(9, Zero);
    scalarRectangularMatrix BtW(9, 27, Zero);
    for (label i = -1; i <= 1; ++i)
    for (label j = -1; j <= 1; ++j)
    for (label k = -1; k <= 1; ++k)
    {
        const label m = 9*(i + 1) + 3*(j + 1) + (k + 1);
        if (m == 13) { continue; }
        const scalar x = i, y = j, z = k;
        const scalar b[9] = {x, y, z, 0.5*x*x, 0.5*y*y, 0.5*z*z, x*y, x*z, y*z};
        const scalar w = 1.0/(x*x + y*y + z*z);
        for (label p = 0; p < 9; ++p)
        {
            B_(m, p) = b[p];
            BtW(p, m) = w*b[p];
            for (label q = 0; q < 9; ++q) { M(p, q) += w*b[p]*b[q]; }
        }
    }
    for (label m = 0; m < 27; ++m)
    {
        if (m == 13) { continue; }
        scalarSquareMatrix Mc(M);
        List<scalar> rhs(9);
        for (label p = 0; p < 9; ++p) { rhs[p] = BtW(p, m); }
        LUsolve(Mc, rhs);
        for (label p = 0; p < 9; ++p) { A_(p, m) = rhs[p]; }
    }

    if (tol_ <= 0)
    {
        FatalErrorInFunction
            << "refinementBandResidualTolerance must be positive" << exit(FatalError);
    }
    Info<< "slInterfaceStencilResidualRefinementBand: tolerance " << tol_
        << " (residual of the quadratic fit, in finest cell sizes)"
        << endl;
}


void Foam::slInterfaceStencilResidualRefinementBand::calc(const volScalarField& psi)
{
    psiPtr_ = &psi;
    slInterfaceStencilRefinementBand::calc(psi);
    psiPtr_ = nullptr;
    Info<< "slInterfaceStencilResidualRefinementBand: regular cells "
        << returnReduce(nRegular_, sumOp<label>()) << ", above the tolerance "
        << returnReduce(nAbove_, sumOp<label>()) << endl;
}


void Foam::slInterfaceStencilResidualRefinementBand::raiseTargets
(
    labelList& target,
    const labelList& level,
    const scalarField& r
) const
{
    const volScalarField& psiF = *psiPtr_;
    const scalarField& psi = psiF.primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label nI = mesh_.nInternalFaces();
    const label nCells = mesh_.nCells();

    labelList neiLevel;
    syncTools::swapBoundaryCellList(mesh_, level, neiLevel);

    // -- the cell-point-cell stencil of the reconstruction (a mesh object: it
    //    exists already in this step), with the centres and half sizes
    const extendedCentredCellToCellStencil& stencil =
        centredCPCCellToCellStencilObject::New(mesh_);
    List<List<scalar>> stPsi;
    stencil.collectData(psiF, stPsi);
    List<List<vector>> stC;
    stencil.collectData(mesh_.C(), stC);
    volScalarField rFld
    (
        IOobject("slResidualBandR", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh_,
        dimensionedScalar(dimless, -1.0),
        fvPatchField<scalar>::calculatedType()
    );
    rFld.primitiveFieldRef() = r;
    {
        // a boundary face has no size: -1 marks it in the stencil
        volScalarField::Boundary& bf = rFld.boundaryFieldRef();
        forAll(bf, pi)
        {
            if (!bf[pi].coupled()) { bf[pi] == scalar(-1); }
        }
        rFld.correctBoundaryConditions();
    }
    List<List<scalar>> stR;
    stencil.collectData(rFld, stR);

    // -- eps of the regular cells
    boolList regular(nCells, false);
    scalarField eta(nCells, Zero);
    nRegular_ = 0;
    scalar d[27];
    forAll(eta, c)
    {
        const List<vector>& xc = stC[c];
        const List<scalar>& pc = stPsi[c];
        const List<scalar>& rc = stR[c];
        if (xc.size() != 27) { continue; }
        const scalar H = 2.0*r[c];
        const vector x0(mesh_.C()[c]);
        const scalar Hdim = Foam::cbrt(mesh_.V()[c]);
        bool ok = true;
        label nSet = 0;
        for (label m = 0; m < 27; ++m) { d[m] = GREAT; }
        forAll(xc, e)
        {
            const vector o((xc[e] - x0)/Hdim);
            label idx[3];
            for (direction a = 0; a < 3; ++a)
            {
                const scalar v = o[a];
                const label iv = label(std::lround(v));
                if (mag(v - iv) > 1e-3 || iv < -1 || iv > 1) { ok = false; break; }
                idx[a] = iv;
            }
            if (!ok) { break; }
            const label m = 9*(idx[0] + 1) + 3*(idx[1] + 1) + (idx[2] + 1);
            if (m == 13) { continue; }
            if (mag(rc[e] - r[c]) > 1e-6 || d[m] < GREAT) { ok = false; break; }
            d[m] = pc[e] - psi[c];
            ++nSet;
        }
        if (!ok || nSet != 26) { continue; }
        scalar a9[9];
        for (label p = 0; p < 9; ++p)
        {
            scalar s = 0;
            for (label m = 0; m < 27; ++m)
            {
                if (m != 13) { s += A_(p, m)*d[m]; }
            }
            a9[p] = s;
        }
        scalar res = 0;
        for (label m = 0; m < 27; ++m)
        {
            if (m == 13) { continue; }
            scalar q = 0;
            for (label p = 0; p < 9; ++p) { q += B_(m, p)*a9[p]; }
            res = max(res, mag(d[m] - q));
        }
        const scalar g = Foam::sqrt(sqr(a9[0]) + sqr(a9[1]) + sqr(a9[2]));
        regular[c] = true;
        eta[c] = H*res/max(g, VSMALL);
        ++nRegular_;
    }

    // -- the other cells take the largest eps of their regular face neighbours
    //    of the same level
    boolList neiRegular;
    syncTools::swapBoundaryCellList(mesh_, regular, neiRegular);
    scalarField neiEta;
    syncTools::swapBoundaryCellList(mesh_, eta, neiEta);
    scalarField etaIrr(nCells, Zero);
    forAll(nei, f)
    {
        const label o = own[f], n = nei[f];
        if (level[o] != level[n]) { continue; }
        if (!regular[o] && regular[n]) { etaIrr[o] = max(etaIrr[o], eta[n]); }
        if (!regular[n] && regular[o]) { etaIrr[n] = max(etaIrr[n], eta[o]); }
    }
    forAll(pbm, pi)
    {
        const polyPatch& pp = pbm[pi];
        if (!pp.coupled()) { continue; }
        const labelUList& fc = pp.faceCells();
        forAll(fc, i)
        {
            const label bf = pp.start() - nI + i;
            if (!regular[fc[i]] && neiRegular[bf] && neiLevel[bf] == level[fc[i]])
            {
                etaIrr[fc[i]] = max(etaIrr[fc[i]], neiEta[bf]);
            }
        }
    }

    // -- the target
    const scalar log8 = Foam::log(scalar(8));
    nAbove_ = 0;
    forAll(target, c)
    {
        const scalar e = regular[c] ? eta[c] : etaIrr[c];
        label t;
        if (e > tol_)
        {
            t = level[c] + max(label(1), label(std::ceil(Foam::log(e/tol_)/log8)));
            ++nAbove_;
        }
        else if (e > VSMALL)
        {
            t = level[c]
              - max(label(0), label(std::floor(Foam::log(tol_/(2.0*e))/log8)));
        }
        else
        {
            t = 0;
        }
        t = max(label(0), min(maxLevel_, t));
        target[c] = max(target[c], t);
    }
}

// ************************************************************************* //
