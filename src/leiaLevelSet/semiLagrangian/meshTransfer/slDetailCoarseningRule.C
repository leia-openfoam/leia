/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slDetailCoarseningRule.H"
#include "slReconstruction.H"
#include "labelIOList.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slDetailCoarseningRule, 0);
    addToRunTimeSelectionTable(slCoarseningRule, slDetailCoarseningRule, Mesh);
}


Foam::slDetailCoarseningRule::slDetailCoarseningRule(const fvMesh& mesh)
:
    slCoarseningRule(mesh),
    ratio_
    (
        mesh.solutionDict().subDict("levelSet").subDict("semiLagrangian")
            .get<scalar>("coarseningDetailRatio")
    )
{
    if (ratio_ <= 0)
    {
        FatalErrorInFunction
            << "coarseningDetailRatio " << ratio_ << " must be positive"
            << exit(FatalError);
    }
    Info<< "slDetailCoarseningRule: coarseningDetailRatio " << ratio_ << endl;
}


Foam::label Foam::slDetailCoarseningRule::apply
(
    const volScalarField& psi,
    volScalarField& band
)
{
    const labelIOList* clPtr = mesh_.findObject<labelIOList>("cellLevel");
    const labelIOList* plPtr = mesh_.findObject<labelIOList>("pointLevel");
    // The same answer on every rank: a refining mesh registers both on all ranks.
    if (!clPtr || !plPtr)
    {
        return 0;
    }
    const labelList& cl = *clPtr;
    const labelList& pl = *plPtr;

    // The fit of psi on the present mesh. Built and updated on EVERY rank (the
    // stencil collection is collective), also on a rank without a candidate.
    autoPtr<slReconstruction> fit(slReconstruction::New(mesh_));
    fit->update(psi);

    scalarField& b = band.primitiveFieldRef();
    const labelListList& pCells = mesh_.pointCells();
    const labelListList& cPoints = mesh_.cellPoints();
    const pointField& pts = mesh_.points();
    const vectorField& C = mesh_.C();
    const scalarField& V = mesh_.V();

    boolList onBoundary(mesh_.nPoints(), false);
    for (label facei = mesh_.nInternalFaces(); facei < mesh_.nFaces(); ++facei)
    {
        for (const label p : mesh_.faces()[facei]) { onBoundary[p] = true; }
    }

    // The point of cell c that is farthest from its anchor (its only point with a
    // level below the cell level); -1 if the cell has no unique anchor.
    auto oppositeCorner = [&](const label c) -> label
    {
        label anchor = -1;
        for (const label p : cPoints[c])
        {
            if (pl[p] < cl[c])
            {
                if (anchor >= 0) { return -1; }
                anchor = p;
            }
        }
        if (anchor < 0) { return -1; }
        label far = -1;
        scalar dMax = -1;
        for (const label p : cPoints[c])
        {
            const scalar d = magSqr(pts[p] - pts[anchor]);
            if (d > dMax) { dMax = d; far = p; }
        }
        return far;
    };

    label nTested = 0, nBlocked = 0;
    forAll(pCells, p)
    {
        const labelList& pc = pCells[p];
        if (onBoundary[p] || pc.size() != 8) { continue; }
        const label L = cl[pc[0]];
        if (L < 1) { continue; }
        bool candidate = true;
        for (const label c : pc)
        {
            if (cl[c] != L || b[c] > 0.25) { candidate = false; break; }
        }
        if (!candidate) { continue; }
        bool family = true;
        for (const label c : pc)
        {
            if (oppositeCorner(c) != p) { family = false; break; }
        }
        if (!family) { continue; }

        ++nTested;
        vector xP(Zero), gP(Zero);
        symmTensor HP(Zero);
        scalar psiMean = 0, hc = 0;
        FixedList<vector, 8> g;
        forAll(pc, i)
        {
            const label c = pc[i];
            symmTensor H(Zero);
            fit->fitDerivatives(c, g[i], H);
            xP += C[c];
            gP += g[i];
            HP += H;
            psiMean += psi[c];
            hc += cbrt(V[c]);
        }
        xP /= 8; gP /= 8; HP /= 8; psiMean /= 8; hc /= 8;
        const scalar psiP = psiMean - sqr(hc)/8*tr(HP);

        bool pass = true;
        const scalar s0 = sign(psi[pc[0]]);
        scalar minAbs = GREAT, maxD = 0;
        for (const label c : pc)
        {
            if (psi[c] == 0 || sign(psi[c]) != s0) { pass = false; break; }
            const vector r = C[c] - xP;
            const scalar d = psi[c] - (psiP + (gP & r) + 0.5*(r & HP & r));
            minAbs = min(minAbs, mag(psi[c]));
            maxD = max(maxD, mag(d));
        }
        if (pass && maxD > ratio_*minAbs) { pass = false; }
        if (!pass)
        {
            ++nBlocked;
            for (const label c : pc) { b[c] = 0.5; }
        }
    }
    band.correctBoundaryConditions();

    reduce(nTested, sumOp<label>());
    reduce(nBlocked, sumOp<label>());
    Info<< "coarseningRule detail: " << nTested << " groups tested, "
        << nBlocked << " blocked" << endl;
    return nBlocked;
}
