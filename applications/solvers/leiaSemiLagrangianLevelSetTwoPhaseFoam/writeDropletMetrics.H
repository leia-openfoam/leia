{
    // Spurious-current amplitudes: L_inf and volume-averaged |U| (both global).
    const volScalarField magU(mag(U));
    const scalar maxMagU  = gMax(magU.primitiveField());
    const scalar meanMagU = magU.weightedAverage(mesh.V()).value();

    // Translation-aware disturbance metrics. For a translating equilibrium,
    // U_ref is the prescribed bulk velocity and U' = U-U_ref is the physically
    // relevant parasitic current. The cell loop keeps reductions explicit.
    const scalarField& V = mesh.V();
    scalar totalV = 0;
    scalar maxMagUPrime = 0;
    scalar integralMagUPrime = 0;
    // Volume-weighted L2 of the disturbance. L_inf on a parasitic current is a single
    // cell extremum whose location depends on where the interface happens to cut a cell,
    // i.e. on the SUB-CELL interface position, which is not a smooth function of h -- so
    // it cannot be expected to converge and must never carry a convergence verdict on its
    // own. L2 and L1 can. MEASURED 2026-09-03 on the translating ladder: over 256->512
    // the same data gives L_inf order 0.84 and -0.19 against L2 1.04 and 0.63.
    scalar integralMagUPrimeSq = 0;
    scalar disturbanceKineticEnergy = 0;
    scalar phaseVolume = 0;
    vector phaseFirstMoment(vector::zero);
    const vectorField& cellCentres = mesh.C();
    forAll(U, c)
    {
        const vector UPrime = U[c] - dropletReferenceVelocity;
        const scalar magUPrime = mag(UPrime);
        totalV += V[c];
        maxMagUPrime = max(maxMagUPrime, magUPrime);
        integralMagUPrime += V[c]*magUPrime;
        integralMagUPrimeSq += V[c]*magUPrime*magUPrime;
        disturbanceKineticEnergy += 0.5*V[c]*rho[c]*magSqr(UPrime);
        phaseVolume += V[c]*alpha1[c];
        phaseFirstMoment += V[c]*alpha1[c]*cellCentres[c];
    }
    reduce(totalV, sumOp<scalar>());
    reduce(maxMagUPrime, maxOp<scalar>());
    reduce(integralMagUPrime, sumOp<scalar>());
    reduce(integralMagUPrimeSq, sumOp<scalar>());
    reduce(disturbanceKineticEnergy, sumOp<scalar>());
    reduce(phaseVolume, sumOp<scalar>());
    reduce(phaseFirstMoment, sumOp<vector>());
    const scalar meanMagUPrime =
        (totalV > VSMALL) ? integralMagUPrime/totalV : 0;
    const scalar l2MagUPrime =
        (totalV > VSMALL) ? Foam::sqrt(integralMagUPrimeSq/totalV) : 0;
    const scalar phaseVolumeChange =
        (dropletInitialPhaseVolume > VSMALL)
      ? phaseVolume/dropletInitialPhaseVolume - 1 : 0;
    const scalar phaseVolumeRelError = mag(phaseVolumeChange);
    const point phaseCentroid =
        (phaseVolume > VSMALL)
      ? point(phaseFirstMoment/phaseVolume) : point::zero;
    const point expectedCentroid =
        dropletInitialCenter + dropletReferenceVelocity*runTime.value();
    const scalar centroidError = mag(phaseCentroid - expectedCentroid);

    // Geometric zero-set error for the translating-circle gate. Locate each
    // internal owner-neighbour psi sign crossing by linear interpolation, then
    // compare its radius about center_0 + U_ref*t with the exact radius. This
    // follows the moving reference, unlike the legacy stationary error object.
    const labelUList& fown = mesh.owner();
    const labelUList& fnei = mesh.neighbour();
    const vectorField& centres = mesh.C();
    scalar zeroSetCount = 0;
    scalar zeroSetRadialS2 = 0;
    scalar zeroSetRadialLinf = 0;
    scalar m2SumCos = 0, m2SumSin = 0;
    scalar m2SumCos2 = 0, m2SumCosSin = 0, m2SumSin2 = 0;
    scalar m2SumDr = 0, m2SumDrCos = 0, m2SumDrSin = 0;
    // One crossing: the owner value and centre, the neighbour value, and the
    // vector from the owner centre to the neighbour centre.
    auto addCrossing = [&]
    (
        const scalar psiOwn,
        const scalar psiNei,
        const point& centreOwn,
        const vector& ownToNei
    )
    {
        if (psiOwn*psiNei > 0 || mag(psiOwn - psiNei) < VSMALL)
        {
            return;
        }
        const scalar lambda = psiOwn/(psiOwn - psiNei);
        const point crossing = centreOwn + lambda*ownToNei;
        const vector radial = crossing - expectedCentroid;
        const scalar crossingRadius = mag(radial);
        const scalar signedRadialError = crossingRadius - dropletR;
        const scalar radialError = mag(signedRadialError);
        zeroSetCount += 1;
        zeroSetRadialS2 += sqr(radialError);
        zeroSetRadialLinf = max(zeroSetRadialLinf, radialError);
        if (crossingRadius > VSMALL)
        {
            const scalar cosTheta = radial.x()/crossingRadius;
            const scalar sinTheta = radial.y()/crossingRadius;
            const scalar cosMode2 = sqr(cosTheta) - sqr(sinTheta);
            const scalar sinMode2 = 2*cosTheta*sinTheta;
            m2SumCos += cosMode2;
            m2SumSin += sinMode2;
            m2SumCos2 += sqr(cosMode2);
            m2SumCosSin += cosMode2*sinMode2;
            m2SumSin2 += sqr(sinMode2);
            m2SumDr += signedRadialError;
            m2SumDrCos += signedRadialError*cosMode2;
            m2SumDrSin += signedRadialError*sinMode2;
        }
    };
    forAll(fnei, f)
    {
        const label own = fown[f];
        const label nei = fnei[f];
        addCrossing(psi[own], psi[nei], centres[own], centres[nei] - centres[own]);
    }
    // Crossings on PROCESSOR faces, counted once (on the owner side of the
    // patch): a serial run sees these faces as internal faces. With internal
    // faces alone the sample, and every statistic below, depended on the
    // decomposition. MEASURED 2026-09-27 (translating droplet, N = 100, to
    // t = 0.05): zeroSetRadialL2 3.4 % apart between serial and np 4 on fields
    // equal to 1e-8. delta() is the owner-to-neighbour centre vector.
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& fvp = mesh.boundary()[patchi];
        if
        (
            !isA<processorFvPatch>(fvp)
         || !refCast<const processorFvPatch>(fvp).procPolyPatch().owner()
        )
        {
            continue;
        }
        const labelUList& fc = fvp.faceCells();
        const scalarField psiNeiP(psi.boundaryField()[patchi].patchNeighbourField());
        const vectorField ownToNeiP(fvp.delta());
        forAll(fc, i)
        {
            addCrossing(psi[fc[i]], psiNeiP[i], centres[fc[i]], ownToNeiP[i]);
        }
    }
    reduce(zeroSetCount, sumOp<scalar>());
    reduce(zeroSetRadialS2, sumOp<scalar>());
    reduce(zeroSetRadialLinf, maxOp<scalar>());
    reduce(m2SumCos, sumOp<scalar>());
    reduce(m2SumSin, sumOp<scalar>());
    reduce(m2SumCos2, sumOp<scalar>());
    reduce(m2SumCosSin, sumOp<scalar>());
    reduce(m2SumSin2, sumOp<scalar>());
    reduce(m2SumDr, sumOp<scalar>());
    reduce(m2SumDrCos, sumOp<scalar>());
    reduce(m2SumDrSin, sumOp<scalar>());
    const scalar zeroSetRadialL2 =
        (zeroSetCount > 0) ? Foam::sqrt(zeroSetRadialS2/zeroSetCount) : 0;

    // Least-squares r-R = mean + a*cos(2 theta) + b*sin(2 theta).  Removing
    // the fitted mean makes the modal coefficients insensitive to the
    // nonuniform angular density of Cartesian face crossings.
    scalar m2MeanRadialOffset = 0;
    scalar m2CosCoefficient = 0;
    scalar m2SinCoefficient = 0;
    if (zeroSetCount > 3)
    {
        const scalar invCount = 1/zeroSetCount;
        const scalar cc = m2SumCos2 - sqr(m2SumCos)*invCount;
        const scalar ss = m2SumSin2 - sqr(m2SumSin)*invCount;
        const scalar cs = m2SumCosSin - m2SumCos*m2SumSin*invCount;
        const scalar dc = m2SumDrCos - m2SumDr*m2SumCos*invCount;
        const scalar ds = m2SumDrSin - m2SumDr*m2SumSin*invCount;
        const scalar determinant = cc*ss - sqr(cs);
        if (mag(determinant) > VSMALL)
        {
            m2CosCoefficient = (dc*ss - ds*cs)/determinant;
            m2SinCoefficient = (ds*cc - dc*cs)/determinant;
        }
        m2MeanRadialOffset =
            (m2SumDr - m2CosCoefficient*m2SumCos
             - m2SinCoefficient*m2SumSin)*invCount;
    }
    const scalar m2Amplitude =
        Foam::sqrt(sqr(m2CosCoefficient) + sqr(m2SinCoefficient));
    const scalar m2Phase =
        0.5*Foam::atan2(m2SinCoefficient, m2CosCoefficient);

    // Laplace jump: alpha-partitioned mean pressure, drop minus ambient,
    // volume-weighted so it is independent of the mesh and of any probe location.
    //
    // The two means are taken over the PURE phases (alpha1 > 1-eps and
    // alpha1 < eps), NOT over alpha1 >/< 1/2. Partitioning at 1/2 puts the whole
    // interface transition into the "drop" average, and those cells sit partway
    // across the pressure jump, so the reported jump is biased LOW by a few
    // percent -- an artefact of the probe, not of the solver.
    //
    // Measured on a frozen circle at N=128 with EXACT constant curvature
    // (kappa = 1000 exactly, max|U| ~ 3e-11 m/s, i.e. nothing physical moving):
    //   alpha1 >/< 1/2          : 70.4456 Pa  (-3.15% vs sigma/R = 72.74 Pa)
    //   alpha1 > 0.99 / < 0.01  : 72.7394 Pa  (-0.00%)
    //   pure phases             : 72.7400 Pa  (-0.00%)
    // The discrete Laplace jump is therefore EXACT to five significant figures;
    // the old partition was measuring the width of the alpha transition. It was
    // also non-monotone in solver quality -- at N=64 a computed curvature scored
    // -1.63% against -2.74% for an exact one, because the curvature error
    // partially cancelled the probe bias, and improving the curvature 27x made
    // the reported jump worse. Any earlier reported Laplace-jump convergence
    // (e.g. 4.2% -> 1.5% over a mesh ladder) is that artefact and not a solver
    // result.
    const scalar alphaPure = 1e-2;
    scalar vIn = 0, vOut = 0, pvIn = 0, pvOut = 0;
    forAll(alpha1, c)
    {
        if (alpha1[c] > 1 - alphaPure) { vIn  += V[c]; pvIn  += V[c]*p[c]; }
        else if (alpha1[c] < alphaPure) { vOut += V[c]; pvOut += V[c]*p[c]; }
        // cells inside the transition contribute to neither mean
    }
    reduce(vIn,   sumOp<scalar>());
    reduce(vOut,  sumOp<scalar>());
    reduce(pvIn,  sumOp<scalar>());
    reduce(pvOut, sumOp<scalar>());
    const scalar pIn      = (vIn  > SMALL) ? pvIn/vIn   : 0;
    const scalar pOut     = (vOut > SMALL) ? pvOut/vOut : 0;
    const scalar pLaplace = pIn - pOut;

    // The same jump over the cells with alpha1 = 1 and alpha1 = 0 EXACTLY
    // (2026-12-30, STATUS 11.49 item 190 and 11.50): for p = sigma kappa alpha1
    // + const the means above return sigma kappa times (mean of alpha1 over
    // alpha1 > 0.99 minus mean of alpha1 over alpha1 < 0.01), so pLaplace of a
    // balanced droplet is low by the threshold (6.3e-5 relative at N_f = 80).
    // Without the cut cells the jump measures the force balance alone. A new
    // column at the end of the file; pLaplace is not changed.
    scalar vIn1 = 0, vOut0 = 0, pvIn1 = 0, pvOut0 = 0;
    forAll(alpha1, c)
    {
        if (alpha1[c] == 1) { vIn1 += V[c]; pvIn1 += V[c]*p[c]; }
        else if (alpha1[c] == 0) { vOut0 += V[c]; pvOut0 += V[c]*p[c]; }
    }
    reduce(vIn1,   sumOp<scalar>());
    reduce(vOut0,  sumOp<scalar>());
    reduce(pvIn1,  sumOp<scalar>());
    reduce(pvOut0, sumOp<scalar>());
    const scalar pLaplacePureCells =
        ((vIn1 > SMALL) ? pvIn1/vIn1 : 0) - ((vOut0 > SMALL) ? pvOut0/vOut0 : 0);

    // --- curvature-error diagnostic in the snGrad(alpha) band --------------
    // kappa holds this step's curvature (slAlphaEqn). Compare with the exact 1/R
    // and record the min |grad psi| in the same band, to time-resolve whether the
    // curvature degrades before or after the spurious currents grow.
    const surfaceScalarField snA(fvc::snGrad(alpha1));
    const scalarField& snIi = snA.primitiveField();
    // The threshold and the band use the internal faces AND the processor
    // faces (internal faces of a serial run), so the band cell set does not
    // depend on the decomposition (2026-09-27; kErrL2Band 7.6 % and
    // gradPsiL2ErrorBand 3.8 % apart between serial and np 4 before).
    scalar snMxAll = snIi.size() ? max(mag(snIi)) : scalar(0);
    forAll(mesh.boundary(), patchi)
    {
        if (isA<processorFvPatch>(mesh.boundary()[patchi]) && snA.boundaryField()[patchi].size())
        {
            snMxAll = max(snMxAll, max(mag(snA.boundaryField()[patchi])));
        }
    }
    reduce(snMxAll, maxOp<scalar>());
    const scalar snMx = max(snMxAll, VSMALL);
    // The METRIC gradient: the unlimited gradPsiMetric scheme that every two-phase
    // fvSchemes template defines for exactly this use. FIXED 2026-09-26: this line used
    // fvc::grad(psi), i.e. the advection scheme's cellLimited leastSquares, which returns
    // exactly 0 at a local extremum and so biased min/max/L2 |grad psi| in the band.
    const volScalarField magGradPsi(mag(fvc::grad(psi, "gradPsiMetric")));
    boolList bnd(mesh.nCells(), false);
    forAll(snIi, f)
    {
        if (mag(snIi[f]) > 1e-8*snMx) { bnd[fown[f]] = true; bnd[fnei[f]] = true; }
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& fvp = mesh.boundary()[patchi];
        if (!isA<processorFvPatch>(fvp)) { continue; }
        const scalarField& snP = snA.boundaryField()[patchi];
        const labelUList& fc = fvp.faceCells();
        forAll(fc, i)
        {
            if (mag(snP[i]) > 1e-8*snMx) { bnd[fc[i]] = true; }
        }
    }
    scalar bV = 0, bs2 = 0, kLinf = 0;
    scalar gMinBand = GREAT, gMaxBand = -GREAT, gErrS2 = 0;
    // Popinet (JCP 228:5838) Fig. 10 quantity: the STANDARD DEVIATION of the
    // curvature along the interface, not its error against 1/R. The balanced-force
    // argument says a spatially UNIFORM curvature error is snGrad-free and the
    // pressure solve absorbs it exactly, so only the variation reaches momentum;
    // kErrL2Band mixes the two, and at numerical equilibrium Popinet's std dev
    // falls to round-off (1e-11) while the error against 1/R does NOT (his
    // equilibrium shape differs from the exact circle at O(h^2)). Accumulated as
    // raw moments in this same loop so it costs nothing.
    scalar sK = 0, sK2 = 0;
    forAll(bnd, c)
    {
        if (!bnd[c]) { continue; }
        const scalar e = mag(kappa[c] - kappaExactDrop);
        const scalar gMag = magGradPsi[c];
        bV += V[c]; bs2 += V[c]*e*e; kLinf = max(kLinf, e);
        sK += V[c]*kappa[c]; sK2 += V[c]*kappa[c]*kappa[c];
        gMinBand = min(gMinBand, gMag);
        gMaxBand = max(gMaxBand, gMag);
        gErrS2 += V[c]*sqr(gMag - 1);
    }
    reduce(bV, sumOp<scalar>());   reduce(bs2, sumOp<scalar>());
    reduce(kLinf, maxOp<scalar>()); reduce(gMinBand, minOp<scalar>());
    reduce(gMaxBand, maxOp<scalar>()); reduce(gErrS2, sumOp<scalar>());
    reduce(sK, sumOp<scalar>());   reduce(sK2, sumOp<scalar>());
    const scalar kErrL2 = (bV > 0) ? Foam::sqrt(bs2/bV) : 0;
    // mean and standard deviation of the CELL curvature over the band. The mean
    // minus the exact value is the ABSORBABLE part of the error; the standard
    // deviation is the part the balanced CSF force actually delivers. To
    // round-off, kErrL2^2 = (mean - exact)^2 + stdDev^2.
    const scalar kMeanBand = (bV > 0) ? sK/bV : 0;
    const scalar kStdBand =
        (bV > 0) ? Foam::sqrt(max(sK2/bV - kMeanBand*kMeanBand, scalar(0))) : 0;

    // WORK DONE BY THE NON-GRADIENT CAPILLARY FORCE.
    //   dU = rAU*reconstruct((phig - p_rghEqn.flux())/rAUf)
    // is the velocity increment the pressure solve could NOT absorb. The energy
    // it puts into the flow over one step is sum_c rho_c V_c (U_c . dU_c), and
    // the power is that divided by dt. On a stationary droplet the exact
    // curvature is constant, so the exact force is a pure gradient and this power
    // would be identically zero; everything measured here is spurious input.
    //   * capillaryResidualPower  [W]  -- rate of spurious energy input
    //   * capillaryResidualWork   [J]  -- running time integral of it
    //   * disturbanceKineticEnergy already gives E, so P/E is a growth rate in
    //     1/s directly comparable with the measured envelope and with the
    //     physical viscous decay 2*nu*k^2.
    scalar capillaryResidualPower = 0;
    if (mesh.foundObject<volVectorField>("USigmaResStore"))
    {
        const vectorField& dU =
            mesh.lookupObject<volVectorField>("USigmaResStore").primitiveField();
        const vectorField& Uc = U.primitiveField();
        const scalarField& rhoc = rho.primitiveField();
        scalar w = 0;
        forAll(dU, c) { w += rhoc[c]*V[c]*(Uc[c] & dU[c]); }
        reduce(w, sumOp<scalar>());
        capillaryResidualPower = w/max(runTime.deltaTValue(), VSMALL);
    }
    capillaryResidualWorkAccum += capillaryResidualPower*runTime.deltaTValue();

    // The same statistic on the FACES the force is assembled on, |Sf|-weighted
    // over the CSF-active set -- the closest available analogue of "along the
    // interface", since the force consumes face values.
    // faceKappaStats(kappaF) -> (mean, standard deviation, L2 error against the exact
    // droplet curvature), |Sf|-weighted over the CSF-active faces; every rank calls it.
    auto faceKappaStats = [&](const surfaceScalarField& kappaF) -> FixedList<scalar, 3>
    {
        const scalarField& kf = kappaF.primitiveField();
        const scalarField& aSf = mesh.magSf().primitiveField();
        scalar wSum = 0, wK = 0, wK2 = 0, wE2 = 0;
        forAll(snIi, f)
        {
            if (mag(snIi[f]) <= 1e-8*snMx) { continue; }
            wSum += aSf[f]; wK += aSf[f]*kf[f]; wK2 += aSf[f]*kf[f]*kf[f];
            wE2 += aSf[f]*sqr(kf[f] - kappaExactDrop);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& fvp = mesh.boundary()[patchi];
            if
            (
                !isA<processorFvPatch>(fvp)
             || !refCast<const processorFvPatch>(fvp).procPolyPatch().owner()
            )
            {
                continue;
            }
            const scalarField& snP = snA.boundaryField()[patchi];
            const scalarField& kfP = kappaF.boundaryField()[patchi];
            const scalarField& aP = mesh.magSf().boundaryField()[patchi];
            forAll(snP, i)
            {
                if (mag(snP[i]) <= 1e-8*snMx) { continue; }
                wSum += aP[i]; wK += aP[i]*kfP[i]; wK2 += aP[i]*kfP[i]*kfP[i];
                wE2 += aP[i]*sqr(kfP[i] - kappaExactDrop);
            }
        }
        reduce(wSum, sumOp<scalar>()); reduce(wK, sumOp<scalar>());
        reduce(wK2, sumOp<scalar>()); reduce(wE2, sumOp<scalar>());
        FixedList<scalar, 3> s(Zero);
        if (wSum > 0)
        {
            s[0] = wK/wSum;
            s[1] = Foam::sqrt(max(wK2/wSum - s[0]*s[0], scalar(0)));
            s[2] = Foam::sqrt(wE2/wSum);
        }
        return s;
    };
    // The face curvature that the surface tension force USES (2026-12-15): the field
    // named by surfaceTensionForce.faceCurvatureField if faceCurvatureSource is
    // registered (the foot-point deliveries), else the interpolate of the cell field.
    // kErrL2Band and the two columns below score the CELL field kappa, which for the
    // foot-point deliveries is the curvature of the level set through the cell centre
    // and not the curvature that the force applies.
    FixedList<scalar, 3> forceFaceStats(Zero);
    {
        const dictionary& stfMD =
            mesh.solutionDict().subDict("levelSet").subOrEmptyDict("surfaceTensionForce");
        const word fcSource = stfMD.getOrDefault<word>("faceCurvatureSource", "model");
        const word fcName = stfMD.getOrDefault<word>("faceCurvatureField", word::null);
        if
        (
            fcSource == "registered"
         && mesh.foundObject<surfaceScalarField>(fcName)
        )
        {
            forceFaceStats =
                faceKappaStats(mesh.lookupObject<surfaceScalarField>(fcName));
        }
        else
        {
            forceFaceStats = faceKappaStats(fvc::interpolate(kappa)());
        }
    }
    scalar kStdFaces = 0, kMeanFaces = 0;
    {
        const surfaceScalarField kappaF(fvc::interpolate(kappa));
        const scalarField& kf = kappaF.primitiveField();
        const scalarField& aSf = mesh.magSf().primitiveField();
        scalar wSum = 0, wK = 0, wK2 = 0;
        forAll(snIi, f)
        {
            if (mag(snIi[f]) <= 1e-8*snMx) { continue; }
            wSum += aSf[f]; wK += aSf[f]*kf[f]; wK2 += aSf[f]*kf[f]*kf[f];
        }
        // Processor faces once, on the owner side (internal faces of a serial run).
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& fvp = mesh.boundary()[patchi];
            if
            (
                !isA<processorFvPatch>(fvp)
             || !refCast<const processorFvPatch>(fvp).procPolyPatch().owner()
            )
            {
                continue;
            }
            const scalarField& snP = snA.boundaryField()[patchi];
            const scalarField& kfP = kappaF.boundaryField()[patchi];
            const scalarField& aP = mesh.magSf().boundaryField()[patchi];
            forAll(snP, i)
            {
                if (mag(snP[i]) <= 1e-8*snMx) { continue; }
                wSum += aP[i]; wK += aP[i]*kfP[i]; wK2 += aP[i]*kfP[i]*kfP[i];
            }
        }
        reduce(wSum, sumOp<scalar>()); reduce(wK, sumOp<scalar>());
        reduce(wK2, sumOp<scalar>());
        kMeanFaces = (wSum > 0) ? wK/wSum : 0;
        kStdFaces = (wSum > 0)
            ? Foam::sqrt(max(wK2/wSum - kMeanFaces*kMeanFaces, scalar(0))) : 0;
    }
    const scalar gMin = (bV > 0) ? gMinBand : 0;
    const scalar gMax = (bV > 0) ? gMaxBand : 0;
    const scalar gradPsiL2Error = (bV > 0) ? Foam::sqrt(gErrS2/bV) : 0;
    // The same norm over a band that does not depend on the narrow-band class or on
    // alpha (2026-12-03, for candidates that change the narrow band, e.g. PB0): the
    // cells whose distance estimate |psi|/|grad psi| to the zero set is below two cell
    // sizes, h_c = cbrt(V_c). Both arms of a comparison compute psi the same way, so
    // the cell set changes only where psi changes.
    scalar gDistV = 0, gDistS2 = 0;
    forAll(magGradPsi, c)
    {
        const scalar gMag = magGradPsi[c];
        if (mag(psi[c]) < 2*Foam::cbrt(V[c])*gMag)
        {
            gDistV += V[c];
            gDistS2 += V[c]*sqr(gMag - 1);
        }
    }
    reduce(gDistV, sumOp<scalar>()); reduce(gDistS2, sumOp<scalar>());
    const scalar gradPsiL2ErrorDistBand = (gDistV > 0) ? Foam::sqrt(gDistS2/gDistV) : 0;
    const scalar gradPsiRatio =
        (bV > 0) ? gMax/Foam::max(gMin, VSMALL) : 0;

    // --- WP0: band normal-profile mode spectrum (bandModeSpectrum.H) -------
    // A{2h,4h,8h} amplitudes along the LLS-plane normal; the leading
    // indicator candidates for the parasitic feedback (minGradPsiBand lags).
    const bandModeSpectrumNorms modeSpec = computeBandModeSpectrum
    (
        mesh, psi, mesh.lookupObject<volScalarField>("NarrowBand")
    );

    // --- WP8.1: where the delivered curvature varies (across the support
    // along the interface normal, or along the interface). Re-evaluates the
    // force model's face flux with the current fields and recovers kappa_f
    // from it, so the measure is model-agnostic.
    const capillaryDriverSplitNorms driverSplit = computeCapillaryDriverSplit
    (
        mesh, psi, alpha1, fSigma->faceSurfaceTensionForceFlux()(),
        slAdv->reconstruction()
    );

    // ---- solenoidality of the ADVECTING field (see createDropletMetricsFile.H)
    // div(phi) is zero to solver tolerance by construction; div(U_cell) from
    // fvc::reconstruct is not, and psi is transported with U_cell. Both are
    // measured on the same band (|psi| < 2h) so the ratio is meaningful, and
    // the last column converts div(U) into the per-step spurious normal
    // displacement it implies, in units of the cell size.
    scalar divUBandL2 = 0, divUBandLinf = 0;
    scalar divPhiBandL2 = 0, divPhiBandLinf = 0;
    scalar spuriousDispPerStepOverH = 0;
    {
        // fvc::div(volVectorField) would require a div(U) scheme entry in
        // every case; the flux form needs none (fvc::div of a
        // surfaceScalarField is surfaceIntegrate) and is the DIRECTLY
        // comparable quantity: the same discrete divergence operator applied
        // to the interpolated cell velocity and to the pressure-corrected
        // face flux.
        const volScalarField divU
        (
            fvc::div(fvc::interpolate(U) & mesh.Sf())
        );
        const volScalarField divPhi(fvc::div(phi));
        const scalarField& dU = divU.primitiveField();
        const scalarField& dP = divPhi.primitiveField();
        const scalarField& psiIn = psi.primitiveField();
        const scalarField& Vc = mesh.V();

        // Use the SAME band the other metrics use (the registered NarrowBand
        // field) rather than a |psi| threshold against a guessed cell size: on
        // a 2D mesh the cell volume is h^2*Lz, so no root of V is the cell
        // size, and a first attempt with pow(V, 1/nGeometricD) selected an
        // EMPTY band and silently reported zeros.
        const scalarField& nb =
            mesh.lookupObject<volScalarField>("NarrowBand").primitiveField();
        const scalar hCell = Foam::sqrt(gAverage(mesh.magSf()));

        scalar sU = 0, sP = 0, vSum = 0;
        forAll(psiIn, c)
        {
            if (nb[c] < 0.5) { continue; }
            sU += Vc[c]*sqr(dU[c]);
            sP += Vc[c]*sqr(dP[c]);
            vSum += Vc[c];
            divUBandLinf = max(divUBandLinf, mag(dU[c]));
            divPhiBandLinf = max(divPhiBandLinf, mag(dP[c]));
        }
        reduce(sU, sumOp<scalar>());
        reduce(sP, sumOp<scalar>());
        reduce(vSum, sumOp<scalar>());
        reduce(divUBandLinf, maxOp<scalar>());
        reduce(divPhiBandLinf, maxOp<scalar>());
        if (vSum > VSMALL)
        {
            divUBandL2 = Foam::sqrt(sU/vSum);
            divPhiBandL2 = Foam::sqrt(sP/vSum);
        }
        spuriousDispPerStepOverH =
            divUBandL2*hCell*runTime.deltaTValue()/max(hCell, VSMALL);
    }

    // ---- ENERGY RECORD (2026-12-15). The continuous energy balance of the droplet is
    //   d/dt (E_kin + sigma A) = - int 2 mu D:D dV,  and  int f_sigma.u dV = - sigma dA/dt.
    // The columns give every term in a discrete form, so that the post-processing finds
    // (i) the numerical dissipation E_kin + sigma A + viscousWork - const, and (ii) the
    // work of the capillary force against the release of surface energy. A is the
    // diffuse area sum |grad alpha| V. The capillary power is evaluated with the force
    // flux G_f that the momentum equation uses (fSigma->faceSurfaceTensionForceFlux,
    // as in the driver split above) in two forms: the face form G_f phi_f /(|Sf|
    // deltaCoeff_f), and the cell form sum V reconstruct(G).U. The viscous dissipation
    // uses the cell viscosity mixture.mu(). Read-only: every rank calls every reduction.
    scalar kineticEnergyTotal = 0, surfaceEnergy = 0;
    scalar capillaryPowerFace = 0, capillaryPowerCell = 0, viscousDissipation = 0;
    {
        const surfaceScalarField GE(fSigma->faceSurfaceTensionForceFlux());
        const scalarField& Gi = GE.primitiveField();
        const scalarField& phiI = phi.primitiveField();
        const scalarField& aI = mesh.magSf().primitiveField();
        const scalarField& dcI = mesh.deltaCoeffs().primitiveField();
        forAll(Gi, f)
        {
            capillaryPowerFace += Gi[f]*phiI[f]/(aI[f]*dcI[f]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& fvp = mesh.boundary()[patchi];
            if
            (
                !isA<processorFvPatch>(fvp)
             || !refCast<const processorFvPatch>(fvp).procPolyPatch().owner()
            )
            {
                continue;
            }
            const scalarField& GP = GE.boundaryField()[patchi];
            const scalarField& phiP = phi.boundaryField()[patchi];
            const scalarField& aP = mesh.magSf().boundaryField()[patchi];
            const scalarField& dcP = mesh.deltaCoeffs().boundaryField()[patchi];
            forAll(GP, i)
            {
                capillaryPowerFace += GP[i]*phiP[i]/(aP[i]*dcP[i]);
            }
        }

        const volVectorField fCell(leiaReconstruct(GE));
        const volVectorField gradAlphaE(fvc::grad(alpha1));
        const volTensorField gradUE(fvc::grad(U));
        const volScalarField muE(mixture.mu());
        const scalarField& Vc = mesh.V();
        forAll(Vc, c)
        {
            kineticEnergyTotal += 0.5*Vc[c]*rho[c]*magSqr(U[c]);
            surfaceEnergy += Vc[c]*mag(gradAlphaE[c]);
            capillaryPowerCell += Vc[c]*(fCell[c] & U[c]);
            const symmTensor D(symm(gradUE[c]));
            viscousDissipation += 2*muE[c]*Vc[c]*(D && D);
        }
        reduce(capillaryPowerFace, sumOp<scalar>());
        reduce(kineticEnergyTotal, sumOp<scalar>());
        reduce(surfaceEnergy, sumOp<scalar>());
        reduce(capillaryPowerCell, sumOp<scalar>());
        reduce(viscousDissipation, sumOp<scalar>());
        surfaceEnergy *= dropletSigma;
        const scalar dtE = runTime.deltaTValue();
        capillaryWorkFaceAccum += capillaryPowerFace*dtE;
        capillaryWorkCellAccum += capillaryPowerCell*dtE;
        viscousWorkAccum += viscousDissipation*dtE;
    }

    if (Pstream::master())
    {
        dropletFilePtr()
            << runTime.value() << ',' << maxMagU << ',' << meanMagU << ','
            << maxMagUPrime << ',' << meanMagUPrime << ','
            << l2MagUPrime << ','
            << disturbanceKineticEnergy << ',' << phaseVolume << ','
            << phaseVolumeChange << ',' << phaseVolumeRelError << ','
            << phaseCentroid.x() << ','
            << phaseCentroid.y() << ',' << phaseCentroid.z() << ','
            << centroidError << ',' << zeroSetRadialL2 << ','
            << zeroSetRadialLinf << ','
            << m2MeanRadialOffset << ',' << m2CosCoefficient << ','
            << m2SinCoefficient << ',' << m2Amplitude << ','
            << m2Phase << ','
            << pLaplace << ',' << kErrL2 << ',' << kLinf << ','
            << kMeanBand << ',' << kStdBand << ','
            << kMeanFaces << ',' << kStdFaces << ','
            << capillaryResidualPower << ',' << capillaryResidualWorkAccum << ','
            << gMin << ',' << gMax << ',' << gradPsiL2Error << ','
            << gradPsiRatio << ',' << rhoMassResidualL1 << ','
            << rhoMassResidualLinf << ',' << rhoMassResidualRelL1 << ','
            << rhoLENTResetL1 << ','
            << rhoClipL1 << ',' << rhoClipFraction << ','
            << massProjResidualBefore << ',' << massProjResidualAfter << ','
            << massProjGlobalDrift << ',' << massProjCorrFraction << ','
            << modeSpec.aMax[0] << ',' << modeSpec.aL2[0] << ','
            << modeSpec.aMax[1] << ',' << modeSpec.aL2[1] << ','
            << modeSpec.aMax[2] << ',' << modeSpec.aL2[2] << ','
            << modeSpec.nExcluded[1] << ',' << modeSpec.nExcluded[2] << ','
            << driverSplit.acrossSupportL2 << ','
            << driverSplit.alongInterfaceL2 << ','
            << driverSplit.acrossSupportMax << ','
            << driverSplit.alongInterfaceMax << ','
            << driverSplit.nAcross << ',' << driverSplit.nAlong << ','
            << driverSplit.normalDisagreementMeanDeg << ','
            << driverSplit.normalDisagreementMaxDeg << ','
            << driverSplit.nPlaneNormalFallback << ','
            << divUBandL2 << ',' << divUBandLinf << ','
            << divPhiBandL2 << ',' << divPhiBandLinf << ','
            << spuriousDispPerStepOverH << ','
            << gradPsiL2ErrorDistBand << ','
            << forceFaceStats[2] << ',' << forceFaceStats[0] << ','
            << forceFaceStats[1] << ','
            << kineticEnergyTotal << ',' << surfaceEnergy << ','
            << capillaryPowerFace << ',' << capillaryPowerCell << ','
            << viscousDissipation << ',' << capillaryWorkFaceAccum << ','
            << capillaryWorkCellAccum << ',' << viscousWorkAccum << ','
            << pLaplacePureCells << nl;
    }
}
