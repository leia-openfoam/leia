/*---------------------------------------------------------------------------*\
    Curvature from a RECONSTRUCTED DISTANCE: the plane model of STATUS 11.49
    items 64 and 65 (2026-12-24). A screen delivery, inert unless
        levelSet { curvatureExtension { type reconstructedDistance; } }
    It follows the existing switch of this solver; a pass of the closed-loop
    screen gets it its own run-time-selectable class.

    IDEA. The per-cell delivery takes the curvature from the Hessian of each
    cell's own quadric. After transport the profile of psi normal to the
    interface is not quadratic, and the Hessian carries that (stiffness error
    +14 to +25 %, a gradient of the error across the interface). This model
    reads only the POSITION and the NORMAL of the zero set in every cut cell
    and takes the curvature by differentiating a distance across cells, as the
    RDF model of TwoPhaseFlow does with PLIC elements.

    ALGORITHM (per cell and per face, face neighbours and coupled patches only;
    no lattice, no dimension-specific path):
      1. Interface element of a cell c: the closest point x_e of the cell
         centre on the zero set of the cell's own fit and the unit normal n_e
         there (footPointDistance of the reconstruction; the normal is the
         gradient of that distance, central differences with a step of 1e-4
         of the cell size). The cell owns an element if the tangent plane at
         x_e cuts the cell.
      2. Every cell within five face-neighbour layers takes the element that
         is nearest to its centre among its own and the current elements of
         its face neighbours (five Jacobi sweeps, halo swap per sweep).
      3. d = (x_c - x_e) . n_e, the distance to the tangent plane of that
         element.
      4. n = grad(d)/|grad(d)| (Gauss, linear), kappa_c = div(interpolate(n)):
         the wide stencil of the RDF model. Its response to a displacement of
         a mesh-aligned plane is sin^2(k h)/h^2, never negative.
      5. To the interface with the parallel-surface relation of a sphere,
         kappa/(1 - d kappa/(D - 1)), D the number of solution directions.
      6. The face value is the interpolate of the cell field over the support
         cells (the cells of the faces with a jump of alpha).
    The five layers follow from the stencil: the curvature of a support cell
    (cut cell or its face neighbour) reads n in its face neighbours and d in
    theirs, three layers from the cut cells; two layers are margin for the
    propagation. No free parameter. No wall treatment: for interfaces whose
    force support does not reach a wall cell.
\*---------------------------------------------------------------------------*/

#ifndef reconstructedDistanceCurvature_H
#define reconstructedDistanceCurvature_H

inline void computeReconstructedDistanceFaceCurvature
(
    const fvMesh& mesh,
    const volScalarField& psi,
    const volScalarField& alpha,
    const volScalarField& kappa,
    const slReconstruction& recon,
    surfaceScalarField& kappaFace
)
{
    const label nD = mesh.nSolutionD();
    const Vector<label>& solD = mesh.solutionD();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const word zg(zeroGradientFvPatchField<scalar>::typeName);

    auto ioOf = [&](const word& name)
    {
        return IOobject
        (
            name, mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        );
    };

    // Support cells: the cells of the faces with a jump of alpha.
    const surfaceScalarField snA(fvc::snGrad(alpha));
    const scalarField& snIn = snA.primitiveField();
    const scalar snMax = max(gMax(mag(snIn)()), VSMALL);

    volScalarField mark(ioOf("rdMark"), mesh, dimensionedScalar(dimless, Zero), zg);
    boolList supportCell(mesh.nCells(), false);
    {
        scalarField& m = mark.primitiveFieldRef();
        forAll(snIn, f)
        {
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
        forAll(m, c) { if (supportCell[c]) { m[c] = 1; } }
    }

    // A cell length from the internal faces (no empty direction enters).
    scalarField hSum(mesh.nCells(), Zero), hCnt(mesh.nCells(), Zero);
    forAll(nei, f)
    {
        const scalar dPN = mag(C[nei[f]] - C[own[f]]);
        hSum[own[f]] += dPN; hCnt[own[f]] += 1; hSum[nei[f]] += dPN; hCnt[nei[f]] += 1;
    }

    // Two layers around the support cells: the cells that may own an element.
    for (label sweep = 0; sweep < 2; ++sweep)
    {
        mark.correctBoundaryConditions();
        const scalarField m0(mark.primitiveField());
        scalarField& m = mark.primitiveFieldRef();
        forAll(nei, f)
        {
            if (m0[own[f]] > 0.5) { m[nei[f]] = 1; }
            if (m0[nei[f]] > 0.5) { m[own[f]] = 1; }
        }
        forAll(mark.boundaryField(), patchI)
        {
            const fvPatchScalarField& pf = mark.boundaryField()[patchI];
            if (!pf.coupled()) { continue; }
            const scalarField pn(pf.patchNeighbourField());
            const labelUList& fc = pf.patch().faceCells();
            forAll(fc, i) { if (pn[i] > 0.5) { m[fc[i]] = 1; } }
        }
    }

    // 1. The elements.
    volVectorField xNear(ioOf("rdXNear"), mesh, dimensionedVector(dimLength, Zero), zg);
    volVectorField nNear(ioOf("rdNNear"), mesh, dimensionedVector(dimless, Zero), zg);
    volScalarField has(ioOf("rdHas"), mesh, dimensionedScalar(dimless, Zero), zg);
    scalarField best(mesh.nCells(), GREAT);
    label nElem = 0, nNoNormal = 0;
    {
        const labelListList& cPts = mesh.cellPoints();
        const pointField& pts = mesh.points();
        vectorField& xe = xNear.primitiveFieldRef();
        vectorField& ne = nNear.primitiveFieldRef();
        scalarField& hs = has.primitiveFieldRef();
        const scalarField& m = mark.primitiveField();
        forAll(C, c)
        {
            if (m[c] < 0.5 || hCnt[c] < 0.5) { continue; }
            bool ok = false;
            const scalar d0 = recon.footPointDistance(c, C[c], 0.0, ok);
            if (!ok) { continue; }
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
            if (!okN || mag(n) < 0.5 || mag(n) > 2) { ++nNoNormal; continue; }
            n /= mag(n);
            const point x(C[c] - d0*n);
            scalar sMin = GREAT, sMax = -GREAT;
            for (const label p : cPts[c])
            {
                const scalar s = ((pts[p] - x) & n);
                sMin = min(sMin, s); sMax = max(sMax, s);
            }
            if (sMin > 0 || sMax < 0) { continue; }
            xe[c] = x; ne[c] = n; hs[c] = 1; best[c] = sqr(d0); ++nElem;
        }
    }

    // 2. The nearest element of every cell within five layers.
    for (label sweep = 0; sweep < 5; ++sweep)
    {
        xNear.correctBoundaryConditions();
        nNear.correctBoundaryConditions();
        has.correctBoundaryConditions();
        const vectorField x0(xNear.primitiveField());
        const vectorField n0(nNear.primitiveField());
        const scalarField h0(has.primitiveField());
        vectorField& xe = xNear.primitiveFieldRef();
        vectorField& ne = nNear.primitiveFieldRef();
        scalarField& hs = has.primitiveFieldRef();
        auto consider = [&](const label c, const vector& x, const vector& n)
        {
            const scalar d2 = magSqr(C[c] - x);
            if (d2 < best[c]*(1 - 1e-12)) { best[c] = d2; xe[c] = x; ne[c] = n; hs[c] = 1; }
        };
        forAll(nei, f)
        {
            if (h0[own[f]] > 0.5) { consider(nei[f], x0[own[f]], n0[own[f]]); }
            if (h0[nei[f]] > 0.5) { consider(own[f], x0[nei[f]], n0[nei[f]]); }
        }
        forAll(has.boundaryField(), patchI)
        {
            const fvPatchScalarField& pf = has.boundaryField()[patchI];
            if (!pf.coupled()) { continue; }
            const scalarField hn(pf.patchNeighbourField());
            const vectorField xn(xNear.boundaryField()[patchI].patchNeighbourField());
            const vectorField nn(nNear.boundaryField()[patchI].patchNeighbourField());
            const labelUList& fc = pf.patch().faceCells();
            forAll(fc, i) { if (hn[i] > 0.5) { consider(fc[i], xn[i], nn[i]); } }
        }
    }
    has.correctBoundaryConditions();

    // 3. The distance to the tangent plane of the nearest element.
    volScalarField rdf(ioOf("rdDistance"), mesh, dimensionedScalar(dimLength, Zero), zg);
    {
        scalarField& d = rdf.primitiveFieldRef();
        const vectorField& xe = xNear.primitiveField();
        const vectorField& ne = nNear.primitiveField();
        const scalarField& hs = has.primitiveField();
        forAll(d, c) { if (hs[c] > 0.5) { d[c] = ((C[c] - xe[c]) & ne[c]); } }
    }
    rdf.correctBoundaryConditions();

    // 4. The curvature of the level set of d through the cell centre.
    volVectorField nHat(ioOf("rdNormal"), mesh, dimensionedVector(dimless, Zero), zg);
    {
        const volVectorField g(fvc::grad(linearInterpolate(rdf)));
        vectorField& n = nHat.primitiveFieldRef();
        forAll(n, c) { n[c] = g[c]/(mag(g[c]) + VSMALL); }
    }
    nHat.correctBoundaryConditions();
    const volScalarField kRd(fvc::div(linearInterpolate(nHat) & mesh.Sf()));

    // The sign convention of the solver's curvature, from the support cells.
    scalar sgSum = 0;
    forAll(C, c) { if (supportCell[c]) { sgSum += kappa[c]*kRd[c]; } }
    reduce(sgSum, sumOp<scalar>());
    const scalar sg = (sgSum < 0 ? -1.0 : 1.0);

    // 5. and 6. To the interface, then to the faces.
    volScalarField kappaCell(kappa);
    scalarField& kcIn = kappaCell.primitiveFieldRef();
    label nSupport = 0, nSet = 0, nKeep = 0;
    scalar kMin = GREAT, kMax = -GREAT;
    {
        const scalarField& hs = has.primitiveField();
        forAll(kcIn, c)
        {
            if (!supportCell[c]) { continue; }
            ++nSupport;
            const scalar den = 1 - rdf[c]*kRd[c]/scalar(max(nD - 1, 1));
            if (hs[c] < 0.5 || den < 0.2) { ++nKeep; continue; }
            kcIn[c] = sg*kRd[c]/den;
            kMin = min(kMin, kcIn[c]); kMax = max(kMax, kcIn[c]);
            ++nSet;
        }
    }
    kappaCell.correctBoundaryConditions();
    kappaFace = fvc::interpolate(kappaCell);

    reduce(nSupport, sumOp<label>()); reduce(nSet, sumOp<label>()); reduce(nKeep, sumOp<label>());
    reduce(nElem, sumOp<label>()); reduce(nNoNormal, sumOp<label>());
    reduce(kMin, minOp<scalar>()); reduce(kMax, maxOp<scalar>());
    Info<< "reconstructedDistance curvature: " << nElem << " elements, " << nSet << "/" << nSupport
        << " support cells set (" << nKeep << " keep the cell-centre value, " << nNoNormal
        << " cells without a normal), sign " << sg << ", kappa " << kMin << " to " << kMax << endl;
}

#endif
