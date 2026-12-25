/*---------------------------------------------------------------------------*\
    CUT-CELL choice of the per-cell foot-point curvature (STATUS 11.49 item 66,
    2026-12-24). A screen delivery, inert unless
        levelSet { curvatureExtension { type cutCellFootPointEvaluatedFace; } }

    The per-cell delivery (cellFootPointEvaluatedFace) gives every support cell
    the curvature of its own quadric at its own closest point and a face the
    interpolate of its two cells. A support cell that the interface does not
    cut has its 27 data on one side of the interface and evaluates its quadric
    across the layer where the profile of psi bends. MEASURED (item 66, open
    loop): the values of the gas-side cells do a sink, the values of the
    liquid-side cells a source, and the mean a net sink.

    THIS DELIVERY keeps the per-cell values (so every CELL value is exact on a
    quadric, and the delivery equals the per-cell one on a sphere at rest; the
    FACE value is NOT exact on a quadric with a varying curvature: it is the
    value at the closest point of the cell, not of the face, a first-order
    error, MEASURED 2026-12-25, STATUS 11.49 item 69) and changes only the
    choice at a face: where exactly one of the two cells HOLDS ITS OWN CLOSEST
    POINT (the closest point of the cell centre on the zero set of the cell's
    quadric lies in the cell), the face takes that cell's value; otherwise the
    linear interpolate of the two. No free parameter; per cell and per face;
    coupled faces use the halo values of the flag and of the curvature.
\*---------------------------------------------------------------------------*/

#ifndef cutCellFootPointEvaluatedFaceCurvature_H
#define cutCellFootPointEvaluatedFaceCurvature_H

inline void computeCutCellFootPointEvaluatedFaceCurvature
(
    const fvMesh& mesh,
    const volScalarField& psi,
    const volScalarField& alpha,
    const volScalarField& kappa,
    const slReconstruction& recon,
    surfaceScalarField& kappaFace
)
{
    const Vector<label>& solD = mesh.solutionD();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const vectorField& Sf = mesh.faceAreas();
    const vectorField& Cf = mesh.faceCentres();

    const surfaceScalarField snA(fvc::snGrad(alpha));
    const scalarField& snIn = snA.primitiveField();
    const scalar snMax = max(gMax(mag(snIn)()), VSMALL);

    boolList supportCell(mesh.nCells(), false);
    scalarField hSum(mesh.nCells(), Zero), hCnt(mesh.nCells(), Zero);
    forAll(snIn, f)
    {
        const scalar dPN = mag(C[nei[f]] - C[own[f]]);
        hSum[own[f]] += dPN; hCnt[own[f]] += 1; hSum[nei[f]] += dPN; hCnt[nei[f]] += 1;
        if (mag(snIn[f]) <= 1e-8*snMax) { continue; }
        supportCell[own[f]] = true; supportCell[nei[f]] = true;
    }
    forAll(snA.boundaryField(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];
        if (!patch.coupled()) { continue; }
        const labelUList& fc = patch.faceCells();
        forAll(fc, i)
        {
            if (mag(snA.boundaryField()[patchI][i]) > 1e-8*snMax) { supportCell[fc[i]] = true; }
        }
    }

    volScalarField kappaCell(kappa);
    volScalarField holds
    (
        IOobject
        (
            "cutCellHoldsFoot", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        mesh, dimensionedScalar(dimless, Zero), zeroGradientFvPatchField<scalar>::typeName
    );
    scalarField& kcIn = kappaCell.primitiveFieldRef();
    scalarField& hIn = holds.primitiveFieldRef();

    label nSupport = 0, nSet = 0, nFail = 0, nHold = 0;
    forAll(kcIn, c)
    {
        if (!supportCell[c]) { continue; }
        ++nSupport;
        bool ok = false;
        const scalar kc = recon.curvatureAtFootPoint(c, C[c], ok);
        if (!ok) { ++nFail; continue; }
        kcIn[c] = kc; ++nSet;

        // The closest point: C - d n, n the gradient of the distance to the zero set of the cell's quadric.
        bool okD = false;
        const scalar d0 = recon.footPointDistance(c, C[c], 0.0, okD);
        if (!okD || hCnt[c] < 0.5) { continue; }
        const scalar del = 1e-4*hSum[c]/hCnt[c];
        vector n(Zero);
        bool okN = true;
        for (direction a = 0; a < 3; ++a)
        {
            if (solD[a] < 0) { continue; }
            vector e(Zero); e[a] = del;
            bool ok1 = false, ok2 = false;
            const scalar dp = recon.footPointDistance(c, C[c] + e, 0.0, ok1);
            const scalar dm = recon.footPointDistance(c, C[c] - e, 0.0, ok2);
            if (!ok1 || !ok2) { okN = false; break; }
            n[a] = (dp - dm)/(2*del);
        }
        if (!okN || mag(n) < 0.5 || mag(n) > 2) { continue; }
        n /= mag(n);
        // The closest point lies in the (convex) cell if it is behind every face plane. A local test:
        // mesh.pointInCell builds the tet base points with a parallel exchange on its first call, and a
        // rank without support cells would never make that call (MEASURED 2026-12-25: 18 ranks hung here).
        const point xF(C[c] - d0*n);
        bool inside = true;
        for (const label f : mesh.cells()[c])
        {
            const vector Sout((f < mesh.nInternalFaces() && nei[f] == c) ? vector(-Sf[f]) : Sf[f]);
            if (((xF - Cf[f]) & Sout) > 1e-9*mag(Sout)*del*1e4) { inside = false; break; }
        }
        if (inside) { hIn[c] = 1; ++nHold; }
    }
    kappaCell.correctBoundaryConditions();
    holds.correctBoundaryConditions();

    kappaFace = fvc::interpolate(kappaCell);
    scalarField& kfIn = kappaFace.primitiveFieldRef();
    label nChosen = 0;
    forAll(kfIn, f)
    {
        const bool hO = hIn[own[f]] > 0.5, hN = hIn[nei[f]] > 0.5;
        if (hO == hN) { continue; }
        kfIn[f] = (hO ? kcIn[own[f]] : kcIn[nei[f]]); ++nChosen;
    }
    forAll(kappaFace.boundaryField(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];
        if (!patch.coupled()) { continue; }
        const labelUList& fc = patch.faceCells();
        const scalarField hNei(holds.boundaryField()[patchI].patchNeighbourField());
        const scalarField kNei(kappaCell.boundaryField()[patchI].patchNeighbourField());
        fvsPatchScalarField& kfp = kappaFace.boundaryFieldRef()[patchI];
        forAll(fc, i)
        {
            const bool hO = hIn[fc[i]] > 0.5, hN = hNei[i] > 0.5;
            if (hO == hN) { continue; }
            kfp[i] = (hO ? kcIn[fc[i]] : kNei[i]);
        }
    }

    reduce(nSupport, sumOp<label>()); reduce(nSet, sumOp<label>()); reduce(nFail, sumOp<label>());
    reduce(nHold, sumOp<label>()); reduce(nChosen, sumOp<label>());
    Info<< "cutCellFootPointEvaluatedFace curvature: " << nSet << "/" << nSupport
        << " support cells foot-evaluated (" << nFail << " without a converged foot), " << nHold
        << " cells hold their closest point, " << nChosen << " internal faces take the value of one cell" << endl;
}

#endif
