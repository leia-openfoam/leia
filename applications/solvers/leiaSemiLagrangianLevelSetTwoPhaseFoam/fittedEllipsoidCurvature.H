/*---------------------------------------------------------------------------*\
    ORACLE DELIVERY, a diagnostic (2026-12-21, STATUS 11.49 item 54); inert
    unless  levelSet { curvatureExtension { type fittedEllipsoid; } }.

    The face curvature of the surface-tension force is the EXACT mean curvature
    of the ellipsoid that has the volume centroid and the second moments of the
    phase indicator alpha:

        x_c = int alpha x dV / V_w,   a_j^2 = 5 int alpha (x_j - x_c,j)^2 dV / V_w,

    in the frame of the coordinate axes (the oscillating-droplet case is
    symmetric about them; this is NOT a method and not general). Per support
    cell (the cells of the faces with snGrad(alpha) != 0, as in
    cellFootPointEvaluatedFace): the closest point of the cell centre on the
    ellipsoid and the sum of the principal curvatures there, with the sign of
    the cell curvature field; the face value is the linear interpolate.

    Purpose: one component of the coupled loop replaced by its exact value. No
    second derivative of psi enters the force. The oracle carries the l = 2
    shape only: a corrugation of the zero set gets no restoring force from it.
\*---------------------------------------------------------------------------*/

#ifndef fittedEllipsoidCurvature_H
#define fittedEllipsoidCurvature_H

inline void computeFittedEllipsoidFaceCurvature
(
    const fvMesh& mesh,
    const volScalarField& alpha,
    const volScalarField& kappa,
    surfaceScalarField& kappaFace
)
{
    if (mesh.nSolutionD() != 3)
    {
        FatalErrorInFunction
            << "curvatureExtension fittedEllipsoid is a 3D diagnostic." << exit(FatalError);
    }
    const scalarField& V = mesh.V();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& aIn = alpha.primitiveField();

    scalar Vw = 0; vector xw(Zero);
    forAll(V, c)
    {
        const scalar ac = min(max(aIn[c], scalar(0)), scalar(1));
        Vw += ac*V[c]; xw += ac*V[c]*C[c];
    }
    reduce(Vw, sumOp<scalar>()); reduce(xw, sumOp<vector>());
    const vector xc(xw/Vw);
    vector m2(Zero);
    forAll(V, c)
    {
        const scalar ac = min(max(aIn[c], scalar(0)), scalar(1));
        const vector r(C[c] - xc);
        m2 += ac*V[c]*cmptMultiply(r, r);
    }
    reduce(m2, sumOp<vector>());
    const vector a2(5*m2/Vw);

    // support cells, as in computeCellFootPointEvaluatedFaceCurvature
    const surfaceScalarField snA(fvc::snGrad(alpha));
    const scalarField& snIn = snA.primitiveField();
    const scalar snMax = max(gMax(mag(snIn)()), VSMALL);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    boolList supportCell(mesh.nCells(), false);
    forAll(snIn, f)
    {
        if (mag(snIn[f]) <= 1e-8*snMax) { continue; }
        supportCell[own[f]] = true;
        supportCell[nei[f]] = true;
    }
    forAll(snA.boundaryField(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];
        if (!patch.coupled()) { continue; }
        const labelUList& fc = patch.faceCells();
        forAll(fc, i)
        {
            if (mag(snA.boundaryField()[patchI][i]) <= 1e-8*snMax) { continue; }
            supportCell[fc[i]] = true;
        }
    }

    volScalarField kappaCell(kappa);
    scalarField& kcIn = kappaCell.primitiveFieldRef();

    // the sign convention of the cell curvature field (positive if it is not set yet)
    scalar kSum = 0;
    forAll(kcIn, c) { if (supportCell[c]) { kSum += kcIn[c]; } }
    reduce(kSum, sumOp<scalar>());
    const scalar sg = (kSum < 0) ? -1 : 1;

    label nSupport = 0;
    scalar kMin = GREAT, kMax = -GREAT;
    forAll(kcIn, c)
    {
        if (!supportCell[c]) { continue; }
        ++nSupport;
        const vector y(C[c] - xc);
        // closest point: x_j = a_j^2 y_j/(a_j^2 + t), sum (a_j y_j/(a_j^2 + t))^2 = 1
        scalar t = 0;
        for (label it = 0; it < 40; ++it)
        {
            scalar g = -1, dg = 0;
            for (direction j = 0; j < 3; ++j)
            {
                const scalar q = a2[j] + t;
                g += a2[j]*sqr(y[j])/sqr(q);
                dg -= 2*a2[j]*sqr(y[j])/(q*sqr(q));
            }
            const scalar dt = -g/dg;
            t += dt;
            if (mag(dt) < 1e-14*a2[0]) { break; }
        }
        vector gF(Zero), HgF(Zero);
        scalar trH = 0;
        for (direction j = 0; j < 3; ++j)
        {
            gF[j] = 2*y[j]/(a2[j] + t);
            HgF[j] = 2*gF[j]/a2[j];
            trH += 2/a2[j];
        }
        const scalar mg = mag(gF);
        const scalar kEll = (sqr(mg)*trH - (gF & HgF))/(mg*sqr(mg));
        kcIn[c] = sg*kEll;
        kMin = min(kMin, kEll); kMax = max(kMax, kEll);
    }
    kappaCell.correctBoundaryConditions();
    kappaFace = fvc::interpolate(kappaCell);

    reduce(nSupport, sumOp<label>());
    reduce(kMin, minOp<scalar>()); reduce(kMax, maxOp<scalar>());
    Info<< "fittedEllipsoid curvature (oracle): semi-axes " << Foam::sqrt(a2.x()) << ' '
        << Foam::sqrt(a2.y()) << ' ' << Foam::sqrt(a2.z()) << ", centroid " << xc
        << ", " << nSupport << " support cells, kappa " << kMin << " to " << kMax << endl;
}

#endif
