/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Application
    leiaTestMeanCurvature

Description
    Standalone accuracy test for the mean curvature evaluated symbolically from the
    semi-Lagrangian quadratic reconstruction (slAdvection::meanCurvature, i.e.
    kappa = div(grad psi/|grad psi|) from the fit's gradient and Hessian), on a
    circular interface whose exact curvature is known.

    For a circle/sphere of radius R initialised by leiaSetFields (signed distance),
    the exact interface curvature is kappa_exact = (d-1)/R (1/R in 2D, 2/R in 3D).
    The error of the reconstructed curvature is measured in the band of cells that
    carry the surface-tension force -- those adjacent to a face with a non-zero
    snGrad(alpha) -- since only there does the curvature enter the momentum balance.
    Reports the L1, L2 and Linf norms (volume-weighted) of kappa - kappa_exact for
      * div  : kappa = div(grad psi/|grad psi|)     (the method used by the solver);
      * lap  : kappa = Laplacian(psi) = tr(H)        (the signed-distance simplification),
    and writes leiaTestMeanCurvature.csv (one row) for the study aggregator.

    FACE-CENTERED section (leiaTestFaceCurvature.csv, tidy: one row per
    MODEL x FOOT_POINT): the quantity the CSF force actually applies is the FACE
    curvature kappa_f in G_sigma,f = sigma*kappa_f*snGrad(alpha)*|Sf|, on the
    ACTIVE faces (|snGrad(alpha)| > 0). For every curvature model the app
    assembles kappa_f exactly as the corresponding surfaceTensionForce path
    does (arithmetic fvc::interpolate for cell models, the Kang/GFM inverse-psi
    weighting, the connectedInterface native face field, the FVM div/trace face
    formulas) and measures |Sf|-weighted L1/L2/Linf plus the force-weighted
    (|snGrad(alpha)||Sf|) L2 of kappa_f - kappa_exact over the active faces.

    FOOT_POINT = 1 rows re-deliver the same kappa_f at the interface through
    the STABILIZED FOOT-POINT algorithm (slReconstruction::footPointDistance,
    stable-foot-point-3d.md): the signed face-centre offset d_f (owner/
    neighbour fits, inverse-|psi| Kang weighting) feeds the parallel-curve
    inverse kappa = kappa_d/(1 - d_f*kappa_d) (|1 - d*kappa| > 1/2 guarded).
    The correction is emitted only for CONTOUR-referenced models (their kappa_f
    is the curvature of the level contour through the face centre); interface-
    referenced models (Kang, foot extensions, foot-point HF, connected, iso,
    interface mean) evaluate at d ~ 0 by construction, so the correction does
    not apply to them and only the FOOT_POINT = 0 row is written. The
    stableFootPoint model is fully foot-point-native: the fit curvature of each
    adjacent cell evaluated AT the face centre, offset-inverted with that
    cell's own stabilized foot-point distance, then Kang-combined.

    2D only (footPointCurvature/connectedInterfaceCurvature requirement) and
    meant to run SERIAL (the connected reconstruction is serial; face rows are
    computed over internal faces).

    Run in a meshed, leiaSetFields-initialised case:
        blockMesh; leiaSetFields -alphaName alpha.water; leiaTestMeanCurvature

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "labelIOList.H"
#include "fvSolution.H"
#include "slAdvection.H"
#include "narrowBand.H"

// Foot-point height-function curvature (solver-side header; -I in Make/options).
#include "footPointCurvature.H"
// Iso-agnostic geometric (multi-cell circle-fit) curvature (library header).
#include "isoGeometricCurvature.H"
// Connected zero-surface curvature with native face delivery (solver-side).
#include "connectedInterfaceCurvature.H"
// CSF-support-weighted spatially constant curvature diagnostic (solver-side).
#include "interfaceMeanCurvature.H"
// The production face delivery's shared helpers (solver-side): the implicit
// Gaussian curvature of a cell's fit and the dimension-seamless
// parallel-surface inverse -- reused here so the gate measures EXACTLY the
// formula the solver applies.
#include "stabilizedFootPointFaceCurvature.H"
// The production curvature (curvatureExtension cellCentreInverse): the K-aware
// parallel-surface inverse applied to the CELL curvature (solver-side, 2026-09-29).
#include "cellCentreInverseCurvature.H"
#include "faceAreaFraction.H"
// Analytic surfaces: supply the POSITION-DEPENDENT exact curvature on the
// varying-curvature gates (a circle and a sphere cannot exercise averaging).
#include "levelSetImplicitSurfaces.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption
    (
        "alphaName", "word",
        "Name of the volume-fraction field for the snGrad band (default alpha.water)."
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const word alphaName = args.getOrDefault<word>("alphaName", "alpha.water");

    // The face-centered section covers INTERNAL faces only: in a decomposed
    // run the processor-seam faces (active faces of a centered droplet!)
    // would silently vanish from every norm while the reduce() scaffolding
    // still produced plausible global numbers. Enforce the serial contract
    // instead of documenting it away.
    if (Pstream::parRun())
    {
        FatalErrorInFunction
            << "leiaTestMeanCurvature is a SERIAL test: the face-centered "
            << "curvature norms cover internal faces only, so a parallel run "
            << "drops the processor-seam part of the CSF force support "
            << "(and the connected-interface model is serial anyway)."
            << exit(FatalError);
    }

    Info<< "Reading level set psi and volume fraction " << alphaName << nl << endl;
    volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh,
                 IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volScalarField alpha
    (
        IOobject(alphaName, runTime.timeName(), mesh,
                 IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    // The flux of a WRITTEN two-phase state (workflow/scripts/curvature_on_state.sh,
    // 2026-12-15): the reconstruction of the two-phase cases looks up phi for its
    // inflow faces. Read and registered only if the start time has a phi file, so
    // the static studies (no phi) are unchanged.
    autoPtr<surfaceScalarField> phiState;
    {
        IOobject phiIO
        (
            "phi", runTime.timeName(), mesh,
            IOobject::READ_IF_PRESENT, IOobject::NO_WRITE
        );
        if (phiIO.typeHeaderOk<surfaceScalarField>(true))
        {
            phiState.reset(new surfaceScalarField(phiIO, mesh));
            Info<< "Read the flux phi of the state (registered for the reconstruction)"
                << nl << endl;
        }
    }

    // Exact interface curvature.
    //
    // A circle and a sphere have CONSTANT exact curvature, so neither gate can
    // see the cost of a delivery that averages (over-smoothing is free when
    // there is nothing to smooth) nor the non-parallel-foliation residual of
    // plan sec. 11.2 (identically zero on an exact signed distance). Shapes
    // whose curvature VARIES along the interface therefore supply a
    // POSITION-DEPENDENT exact value, queried from the implicit surface at the
    // point where the error is taken.
    //
    // implicitSphere::curvature() returns 1/R in BOTH dimensions, which is the
    // 2D convention -- it disagrees with kappa = div(n) = 2/R on a 3D sphere.
    // So the radius-based constant is kept for that surface (bit-identical to
    // every previously published row) and the surface is only queried for the
    // types whose curvature() is known to be div(n) in this convention.
    const fvSolution& fvSol(mesh);
    const dictionary& implSurf =
        fvSol.subDict("levelSet").subDict("implicitSurface");
    const label nd = mesh.nGeometricD();
    const word surfType = implSurf.get<word>("type");
    const bool varyingKappa =
        (surfType == "signedDistanceEllipse"
      || surfType == "implicitEllipsoid"
      || surfType == "signedDistanceEllipsoid");

    autoPtr<implicitSurface> exactSurf;
    scalar R = 0, kappaExact = 0;
    if (surfType == "implicitEllipsoid")
    {
        // psi is the QUADRATIC FORM (x/a)^2 + (y/b)^2 - 1 -- a NON-PARALLEL
        // foliation (beta = |grad psi| varies by a/b along the interface,
        // D != 0). The delivered kappa_f still claims the INTERFACE curvature
        // at the foot, so the reference is the zero-set ellipse itself:
        // implicitEllipsoid::curvature(x) would be the curvature of the level
        // set THROUGH x, which is a different (and here unwanted) quantity.
        // The closest-point reference must match the DIMENSION. In 2D
        // signedDistanceEllipse reads only the x,y axes entries (the z = 1 the
        // ellipsoid psi needs is inert). In 3D that class would score the
        // delivery against the xy-SECTION's ellipse -- a wrong reference that
        // showed up as an order-0.00 "stall" identical across all models --
        // so the triaxial closest-point class is used instead.
        if (nd == 3)
        {
            exactSurf.reset
            (
                new signedDistanceEllipsoid
                (
                    implSurf.get<vector>("center"),
                    implSurf.get<vector>("axes")
                )
            );
        }
        else
        {
            exactSurf.reset
            (
                new signedDistanceEllipse
                (
                    implSurf.get<vector>("center"),
                    implSurf.get<vector>("axes")
                )
            );
        }
    }
    else if (varyingKappa)
    {
        exactSurf = implicitSurface::New(surfType, implSurf);
    }
    else
    {
        R = implSurf.get<scalar>("radius");
        kappaExact = scalar(nd - 1)/R;            // 1/R in 2D, 2/R in 3D
    }

    // The exact curvature of the interface at the foot point of x. For the
    // constant-curvature surfaces this is the same number everywhere, so every
    // norm below reduces EXACTLY to what it computed before.
    auto kappaExactAt = [&](const point& x) -> scalar
    {
        return varyingKappa ? exactSurf->curvature(x) : kappaExact;
    };

    // One number to report in the CSV and to normalise the relative prints.
    // Constant-curvature surfaces: the exact value. Varying: the |Sf|-weighted
    // mean of the exact face values over the force support, filled once the
    // active-face set exists (a mean is the only honest single number, and the
    // per-face errors above never use it).
    scalar kappaRef = kappaExact;

    if (varyingKappa)
    {
        Info<< "exact surface = " << surfType << " (curvature VARIES along the "
            << "interface; errors are taken against the local exact value), "
            << "geometric dims = " << nd << nl << endl;
    }
    else
    {
        Info<< "R = " << R << ", geometric dims = " << nd
            << ", kappa_exact = " << kappaExact << nl << endl;
    }

    // The FOOT_POINT = 1 face rows apply the parallel-curve inverse to the
    // interpolated CELL curvature, which must therefore be the raw
    // contour-referenced value: with fvSolution levelSet.semiLagrangian
    // offsetCorrection != none the reconstruction ALREADY offset-corrects at
    // the cell level and the face correction would be applied twice --
    // silently wrong "with foot point" rows. Fail loud instead.
    {
        const word offsetCorrection =
            fvSol.subDict("levelSet").subOrEmptyDict("semiLagrangian")
                 .getOrDefault<word>("offsetCorrection", "none");
        if (offsetCorrection != "none")
        {
            FatalErrorInFunction
                << "leiaTestMeanCurvature requires offsetCorrection none "
                << "(found " << offsetCorrection << "): the face-centered "
                << "FOOT_POINT rows apply the parallel-curve inverse "
                << "themselves and would double-correct."
                << exit(FatalError);
        }
    }

    // Curvature from the reconstruction: full div(n) and the SDF simplification tr(H).
    autoPtr<slAdvection> slAdv = slAdvection::New(mesh);

    volScalarField kappaDiv
    (
        IOobject("kappaDiv", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );
    // AUTO_WRITE (not a plain rename-copy of kappaDiv, which would not be written)
    // so the no-extension / Laplacian curvature fields land on disk for the
    // pole-error field analysis.
    volScalarField kappaLap
    (
        IOobject("kappaLap", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );
    volScalarField kappaNoExt
    (
        IOobject("kappaNoExt", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );

    slAdv->meanCurvature(psi, kappaDiv);              // div(n), normal-extended (foot)
    slAdv->meanCurvatureLaplacian(psi, kappaLap);     // tr(H), SDF simplification
    slAdv->meanCurvatureNoExtension(psi, kappaNoExt); // div(n) at cell centre, no extension

    // Trust-region closest-point (KKT) Newton foot on the cell's own quadratic
    // (the solver's curvatureExtension closestPointNewton path).
    volScalarField kappaCP
    (
        IOobject("kappaCP", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );
    slAdv->meanCurvatureClosestPoint(psi, kappaCP);

    // 2D-only models (foot-point height function, iso-geometric,
    // connectedInterface) FatalError on 3D meshes -- gate them and skip their
    // rows/columns in 3D (sentinel-empty CSV cells; the fig script tolerates
    // missing rows).
    const bool is2D = (mesh.nGeometricD() == 2);

    // The mesh size of a statically refined mesh (mesh: hexRefined). The CSV
    // columns DELTA_X / deltaX use the domain-average size on a uniform mesh.
    // That size is wrong on a refined mesh: the interface lies in the finest
    // cells. The rule: hCellMin and hCellMax are the global extremes of
    // cbrt(V_c). A spread below 1e-9 hCellMax is a uniform mesh, and the
    // existing expression stays as it is (bit-identical output). A mesh that
    // is not uniform and that carries the hexRef8 file constant/polyMesh/
    // cellLevel (refineHexMesh writes it) gets the size of the finest cell:
    // cbrt(V_min) in 3D, and sqrt(V_min/thickness) on a pseudo-2D mesh. A
    // polyhedral or perturbed mesh has no cellLevel and keeps the existing
    // expression, so the studies on those meshes do not change.
    const scalarField& cellVolumes = mesh.V();
    const scalar cellVolumeMin = gMin(cellVolumes);
    const scalar cellVolumeMax = gMax(cellVolumes);
    const scalar hCellMin = Foam::cbrt(cellVolumeMin);
    const scalar hCellMax = Foam::cbrt(cellVolumeMax);
    const bool hasCellLevel =
        IOobject
        (
            "cellLevel",
            mesh.facesInstance(),
            polyMesh::meshSubDir,
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ).typeHeaderOk<labelIOList>(false);
    const bool meshIsUniform =
        ((hCellMax - hCellMin) <= 1e-9*hCellMax) || !hasCellLevel;
    scalar hFinest = hCellMin;
    if (is2D)
    {
        const boundBox bbH(mesh.points());
        const vector spanH(bbH.max() - bbH.min());
        scalar thickness = 1;
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            if (mesh.geometricD()[d] == -1) { thickness *= spanH[d]; }
        }
        hFinest = Foam::sqrt(cellVolumeMin/max(thickness, VSMALL));
    }
    Info<< "mesh size: cbrt(V) min / max = " << hCellMin << " / " << hCellMax
        << (meshIsUniform ? "  (DELTA_X = domain average)"
                          : "  (hexRef8 levels: DELTA_X = finest cell)") << endl;

    // Foot-point HEIGHT-FUNCTION curvature (footPointCurvature.H): local parabola
    // fit of the linear-plane interface feet, delivered normal-constant by uniform
    // nearest-foot assignment. Needs the NarrowBand field (signChange model).
    autoPtr<narrowBand> nb = narrowBand::New(mesh, psi);
    nb->calc();
    volScalarField kappaFoot
    (
        IOobject("kappaFoot", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        kappaNoExt   // fallback = the symbolic cell-centre curvature
    );
    kappaFoot.rename("kappaFoot");
    const label nFootFallback =
        is2D
      ? computeFootPointCurvature
        (
            mesh, psi,
            mesh.lookupObject<volScalarField>("NarrowBand"),
            kappaFoot
        )
      : -1;

    // Face-average, cell-centred curvature: interpolate the normal-extended kappa to
    // the faces (as the CSF force does, sigma*interpolate(kappa)*snGrad(alpha)) and
    // average back to the cell centres -- the effective curvature the force applies.
    volScalarField kappaFaceAvg
    (
        IOobject("kappaFaceAvg", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        fvc::average(fvc::interpolate(kappaDiv))
    );

    // ISO-AGNOSTIC GEOMETRIC curvature (isoGeometricCurvature.H) from the psi=0 face-edge
    // crossings, two ways: the CONORMAL integral (kappa n)_c = sum_f L_f x n_f with the
    // owner/neighbour-mean normals (kappaIso, method 0) and the LOCAL tangent-frame
    // parabola height-function fit (kappaParab, method 1). psi is a signed distance
    // increasing outward -> sign +1; extend two layers to cover the snGrad(alpha) band.
    volScalarField kappaIso
    (
        IOobject("kappaIso", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );
    volScalarField kappaParab
    (
        IOobject("kappaParab", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0), "zeroGradient"
    );
    if (is2D)
    {
        boolList fl; label hole = 0;
        const label gCon = computeIsoGeometricCurvature
        (
            mesh, psi, /*isoValue*/ 0.0, /*sign*/ 1.0,
            /*nExtend*/ 2, /*nSmooth*/ 0, kappaIso, fl, hole, /*method*/ 0
        );
        Info<< "iso-CONORMAL curvature: " << gCon << " cells, " << hole << " skipped" << nl;
        const label gPar = computeIsoGeometricCurvature
        (
            mesh, psi, /*isoValue*/ 0.0, /*sign*/ 1.0,
            /*nExtend*/ 2, /*nSmooth*/ 0, kappaParab, fl, hole, /*method*/ 1
        );
        Info<< "iso-PARABOLA curvature: " << gPar << " cells, " << hole << " skipped" << nl;
        kappaIso.correctBoundaryConditions();
        kappaParab.correctBoundaryConditions();
    }

    // CONNECTED zero-surface curvature (connectedInterfaceCurvature.H): one
    // value per conforming interface element, tangential regularisation along
    // the chain (fvSolution levelSet.curvatureExtension controls; defaults
    // fitHalfWidth 3, helmholtz lambda 1, 30 iterations, estimator
    // connectedFit), Gauss-Bonnet additive-mode fix, and NORMAL-RAY delivery
    // directly to the face field -- the production faceInterpolation
    // connectedInterface path of reconstructedCurvature. Serial only.
    volScalarField kappaConn
    (
        IOobject("kappaConn", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        kappaNoExt   // fallback for deficient elements = the symbolic value
    );
    kappaConn.rename("kappaConn");
    surfaceScalarField kappaConnFace
    (
        IOobject("kappaConnFace", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar("k", dimless/dimLength, 0.0)
    );
    bool haveConnected = false;
    if (!Pstream::parRun() && is2D)
    {
        const label nConnDeficient = computeConnectedInterfaceCurvature
        (
            mesh, psi,
            mesh.lookupObject<volScalarField>("NarrowBand"),
            kappaConn,
            kappaConnFace
        );
        haveConnected = true;
        Info<< "connected-interface curvature: " << nConnDeficient
            << " deficient fits/open endpoints" << nl;
    }
    else
    {
        Info<< "connected-interface curvature: SKIPPED ("
            << (is2D ? "serial only" : "2D only") << ")" << nl;
    }

    // CSF-support-weighted spatially CONSTANT curvature (the interfaceMean
    // diagnostic): the |snGrad(alpha)||Sf|-weighted mean of the reconstructed
    // cell curvature, uniform over the whole domain.
    volScalarField kappaMean
    (
        IOobject("kappaMean", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        kappaNoExt
    );
    kappaMean.rename("kappaMean");
    const scalar kappaBar = applyInterfaceMeanCurvature(mesh, alpha, kappaMean);
    Info<< "interface-mean curvature kappaBar = " << kappaBar
        << " (exact " << (varyingKappa ? kappaExactAt(mesh.C()[0]) : kappaExact)
        << (varyingKappa ? ", position-dependent -- see kappaRef below" : "")
        << ")" << nl << endl;

    // Band of cells that feed the CSF force: those touching an internal face with
    // a non-zero snGrad(alpha). Only there does the curvature enter the momentum
    // balance (sigma*interpolate(kappa)*snGrad(alpha)).
    const surfaceScalarField snAlpha(fvc::snGrad(alpha));
    const scalarField& snI = snAlpha.primitiveField();
    const scalar snMax = max(gMax(mag(snI)), VSMALL);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    boolList band(mesh.nCells(), false);
    forAll(snI, f)
    {
        if (mag(snI[f]) > 1e-8*snMax)
        {
            band[own[f]] = true;
            band[nei[f]] = true;
        }
    }

    // Volume-weighted error norms over the band, for every estimator. A band cell
    // whose curvature was not computed (kappa = 0) contributes its full error, as
    // that is exactly what the momentum equation would see there.
    const scalarField& V = mesh.V();
    scalar sumV = 0, nBand = 0;
    forAll(band, c) { if (band[c]) { sumV += V[c]; nBand += 1; } }
    reduce(sumV, sumOp<scalar>()); reduce(nBand, sumOp<scalar>());

    auto bandError = [&](const volScalarField& kf,
                         scalar& L1, scalar& L2, scalar& Linf)
    {
        scalar s1 = 0, s2 = 0, li = 0;
        forAll(band, c)
        {
            if (!band[c]) { continue; }
            const scalar e = mag(kf[c] - kappaExactAt(mesh.C()[c]));
            s1 += V[c]*e; s2 += V[c]*e*e; li = max(li, e);
        }
        reduce(s1, sumOp<scalar>()); reduce(s2, sumOp<scalar>());
        reduce(li, maxOp<scalar>());
        L1 = (sumV > 0) ? s1/sumV : 0;
        L2 = (sumV > 0) ? Foam::sqrt(s2/sumV) : 0;
        Linf = li;
    };

    scalar L1d, L2d, linfd, L1l, L2l, linfl;
    scalar L1n, L2n, linfn, L1f, L2f, linff;
    scalar L1p, L2p, linfp, L1i, L2i, linfi, L1b, L2b, linfb;
    bandError(kappaDiv,     L1d, L2d, linfd);   // div(n), normal-extended
    bandError(kappaLap,     L1l, L2l, linfl);   // tr(H)
    bandError(kappaNoExt,   L1n, L2n, linfn);   // div(n), no extension
    bandError(kappaFaceAvg, L1f, L2f, linff);   // face-averaged extended kappa
    bandError(kappaFoot,    L1p, L2p, linfp);   // foot-point height function
    bandError(kappaIso,     L1i, L2i, linfi);   // iso-agnostic geometric CONORMAL
    bandError(kappaParab,   L1b, L2b, linfb);   // iso-agnostic geometric PARABOLA

    // VORTICAL-DRIVER metric: the balanced-force CSF sigma*interp(kappa)*snGrad(alpha)
    // is exactly balanced by pressure for face-UNIFORM kappa; its spurious-current
    // driver is the NON-GRADIENT part, whose 2D vorticity source is
    //     omega_dot ~ sigma*(grad kappa x grad alpha)/rho.
    // A smooth radial kappa offset (grad kappa || grad alpha) drives ~nothing (it only
    // shifts the Laplace jump); a grid-scale TANGENTIAL kappa oscillation
    // (grad kappa perp grad alpha) is a maximal vortical forcing. Report the band
    // max/L2 of |grad kappa x grad alpha| per estimator [1/m^3].
    const volVectorField gradAlphaV(fvc::grad(alpha));
    auto vortDriver = [&](const volScalarField& kf, scalar& VL2, scalar& Vinf)
    {
        const volVectorField gk(fvc::grad(kf));
        scalar s2 = 0, li = 0;
        forAll(band, c)
        {
            if (!band[c]) { continue; }
            const scalar w = mag(gk[c] ^ gradAlphaV[c]);
            s2 += V[c]*w*w; li = max(li, w);
        }
        reduce(s2, sumOp<scalar>()); reduce(li, maxOp<scalar>());
        VL2 = (sumV > 0) ? Foam::sqrt(s2/sumV) : 0;
        Vinf = li;
    };
    scalar Vd2, Vdi, Vp2, Vpi, Vi2, Vii, Vb2, Vbi;
    vortDriver(kappaDiv,   Vd2, Vdi);
    Info<< "vortical driver |grad(kappa) x grad(alpha)| (band L2 / Linf) [1/m^3]:" << nl
        << "  div(n) extended : " << Vd2 << " / " << Vdi << nl;
    if (is2D)
    {
        vortDriver(kappaFoot,  Vp2, Vpi);
        vortDriver(kappaIso,   Vi2, Vii);
        vortDriver(kappaParab, Vb2, Vbi);
        Info<< "  foot-point HF   : " << Vp2 << " / " << Vpi << nl
            << "  iso-CONORMAL    : " << Vi2 << " / " << Vii << nl
            << "  iso-PARABOLA    : " << Vb2 << " / " << Vbi << nl;
    }
    Info<< endl;

    // ======================= FACE-CENTERED CURVATURE =======================
    // The CSF force applies curvature at FACES:
    //     G_sigma,f = sigma * kappa_f * snGrad(alpha) * |Sf|,
    // so the force-relevant accuracy is that of kappa_f on the ACTIVE faces
    // (|snGrad(alpha)| > 0) -- measured here for every model's face delivery,
    // each with and without the stabilized foot-point interface referencing.

    const label nIntFaces = mesh.nInternalFaces();
    boolList activeFace(nIntFaces, false);
    label nActive = 0;
    forAll(activeFace, f)
    {
        if (mag(snI[f]) > 1e-8*snMax) { activeFace[f] = true; ++nActive; }
    }
    reduce(nActive, sumOp<label>());

    const vectorField& Cf = mesh.Cf().primitiveField();
    const scalarField& magSfIn = mesh.magSf().primitiveField();
    const scalarField& psiIn = psi.primitiveField();

    // ================= ORIENTATION-BINNED NON-GRADIENT CONTENT =================
    // THE DIAGONAL-CELL TEST. On a Cartesian mesh the interface normal is parallel
    // to a face normal only in special directions, and the MEASURE of well-aligned
    // interface differs sharply between the dimensions: taking "within 15 degrees of
    // a coordinate axis" as the criterion, a 2D circle has 4*30/360 = 33% of its
    // length well aligned, while a 3D sphere has 6*2pi(1-cos15)/4pi = 10% of its
    // area. That factor of three is a candidate explanation for the measured shift of
    // the coupled stability boundary, R/h* ~ 17.7 in 2D against ~13.4 in 3D.
    //
    // The orientation DISTRIBUTION is h-invariant -- a sphere samples every
    // direction at every resolution -- so orientation cannot produce an h-dependent
    // gain, only a constant offset between dimensions. That is why this is measured
    // per-orientation at FIXED h rather than along a refinement ladder, and why a
    // mesh rotation would prove nothing (a sphere is rotationally invariant).
    //
    // The binning variable is the alignment of the exact interface normal with the
    // nearest coordinate axis,
    //     a = max_i |nhat . e_i|,
    // which is 1 for an axis-aligned interface, 1/sqrt(2) = 0.707 at a 2D diagonal
    // and 1/sqrt(3) = 0.577 at a 3D body diagonal.
    //
    // The scored quantity is the ERROR in the non-absorbable part of the capillary
    // force, alpha_f*snGrad(kappa)*|Sf| -- the only content the pressure solve cannot
    // absorb. Its exact value is built from the exact curvature at the two adjacent
    // cell centres, so it is identically zero on a sphere (constant kappa) and
    // genuinely non-zero on an ellipse, and in both cases what is reported is the
    // deviation from it.
    //
    // The interface MEASURE per bin is reported alongside: a bin holding little area
    // would otherwise look quiet merely for being empty, and the measured populations
    // also check the binning against the analytic expectation (uniform in angle in
    // 2D, uniform in solid angle in 3D).
    {
        const label nBins = 6;
        const scalar aMin = 1.0/Foam::sqrt(scalar(nd));
        List<label>  binN(nBins, 0);
        scalarField  binArea(nBins, 0.0);
        scalarField  binErrSum(nBins, 0.0);      // |Sf|-weighted
        scalarField  binErrMax(nBins, 0.0);
        scalarField  binExactSum(nBins, 0.0);    // |Sf|-weighted exact magnitude
        scalarField  binKappaRelSum(nBins, 0.0); // relative cell curvature error

        // Exact interface normal, from the analytic surface rather than from the fit,
        // so the binning variable carries no discretisation error of its own.
        const vector sc = implSurf.getOrDefault<vector>("center", Zero);
        const vector sax = implSurf.getOrDefault<vector>("axes", vector::one);
        auto exactNormalAt = [&](const point& x) -> vector
        {
            vector n(Zero);
            if (surfType == "implicitSphere" || surfType == "implicitSlottedSphere")
            {
                n = x - sc;
            }
            else if (surfType == "implicitEllipsoid"
                  || surfType == "signedDistanceEllipse")
            {
                // gradient of (x_i - c_i)^2/a_i^2 is 2(x_i - c_i)/a_i^2
                for (direction i = 0; i < 3; ++i)
                {
                    const scalar ai = (mag(sax[i]) > VSMALL ? sax[i] : 1.0);
                    n[i] = 2.0*(x[i] - sc[i])/(ai*ai);
                }
            }
            else
            {
                n = x - sc;   // fallback: radial
            }
            // Only the GEOMETRIC directions may enter the alignment: on a pseudo-2D
            // mesh the empty direction would otherwise contribute a spurious
            // component and drag every face towards "aligned".
            for (direction i = 0; i < 3; ++i)
            {
                if (i >= direction(nd)) { n[i] = 0.0; }
            }
            const scalar m = mag(n);
            return (m > VSMALL ? n/m : vector(1, 0, 0));
        };

        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }

            const vector nh = exactNormalAt(Cf[f]);
            scalar a = 0.0;
            for (direction i = 0; i < direction(nd); ++i)
            {
                a = Foam::max(a, mag(nh[i]));
            }
            label b = label((a - aMin)/((1.0 - aMin)/scalar(nBins)));
            b = Foam::min(Foam::max(b, label(0)), nBins - 1);

            const label o = own[f], n2 = nei[f];
            const scalar dOwnNei = mag(mesh.C()[n2] - mesh.C()[o]) + VSMALL;
            const scalar alphaF = 0.5*(alpha[o] + alpha[n2]);

            // measured and exact non-gradient content on this face
            const scalar rMeas =
                alphaF*(kappaNoExt[n2] - kappaNoExt[o])/dOwnNei*magSfIn[f];
            const scalar rExact =
                alphaF*(kappaExactAt(mesh.C()[n2]) - kappaExactAt(mesh.C()[o]))
                /dOwnNei*magSfIn[f];
            const scalar err = mag(rMeas - rExact);

            const scalar kEx = 0.5*(kappaExactAt(mesh.C()[o])
                                  + kappaExactAt(mesh.C()[n2]));
            const scalar kMe = 0.5*(kappaNoExt[o] + kappaNoExt[n2]);

            ++binN[b];
            binArea[b]       += magSfIn[f];
            binErrSum[b]     += err*magSfIn[f];
            binErrMax[b]      = Foam::max(binErrMax[b], err);
            binExactSum[b]   += mag(rExact)*magSfIn[f];
            binKappaRelSum[b] += mag(kMe - kEx)/(mag(kEx) + VSMALL)*magSfIn[f];
        }
        Pstream::listCombineReduce(binN, plusEqOp<label>());
        forAll(binArea, b)
        {
            reduce(binArea[b], sumOp<scalar>());
            reduce(binErrSum[b], sumOp<scalar>());
            reduce(binErrMax[b], maxOp<scalar>());
            reduce(binExactSum[b], sumOp<scalar>());
            reduce(binKappaRelSum[b], sumOp<scalar>());
        }

        scalar areaTot = 0.0;
        forAll(binArea, b) { areaTot += binArea[b]; }

        if (Pstream::master())
        {
            OFstream os("leiaTestOrientationBins.csv");
            os.precision(10);
            os << "surface,nGeometricD,nCells,alignLo,alignHi,nFaces,areaFrac,"
               << "errPerArea,errMax,exactPerArea,kappaRelErr" << nl;
            Info<< nl << "ORIENTATION-BINNED non-gradient content error, "
                << surfType << " (" << nd << "D). alignment a = max_i|nhat.e_i|, "
                << "a = 1 axis-aligned, " << aMin << " at the body diagonal." << nl
                << "   a range      faces  areaFrac   err/area      errMax  "
                << "exact/area  kappaRelErr" << endl;
            forAll(binN, b)
            {
                const scalar lo = aMin + scalar(b)*(1.0 - aMin)/scalar(nBins);
                const scalar hi = lo + (1.0 - aMin)/scalar(nBins);
                const scalar A = binArea[b] + VSMALL;
                const scalar frac = binArea[b]/(areaTot + VSMALL);
                os  << surfType << ',' << nd << ',' << mesh.nCells() << ','
                    << lo << ',' << hi << ',' << binN[b] << ',' << frac << ','
                    << binErrSum[b]/A << ',' << binErrMax[b] << ','
                    << binExactSum[b]/A << ',' << binKappaRelSum[b]/A << '\n';
                Info<< "  " << lo << "-" << hi << "  " << binN[b]
                    << "  " << frac << "  " << binErrSum[b]/A
                    << "  " << binErrMax[b] << "  " << binExactSum[b]/A
                    << "  " << binKappaRelSum[b]/A << endl;
            }
            Info<< endl;
        }
    }

    // Stabilized foot-point signed offset of every active face centre from the
    // interface (stable-foot-point-3d.md engine on the owner/neighbour fits,
    // slReconstruction::footPointDistance) PLUS the implicit-surface GAUSSIAN
    // curvature of the adjacent fits (fitGaussianCurvature) -- both combined
    // with the inverse-|psi| Kang weighting so the near-interface side's fit
    // dominates. K is exactly +0 on pseudo-2D fits, so the general
    // parallel-SURFACE inverse below is bit-identical to the measured 2D
    // parallel-curve form there; in 3D K is load-bearing (without it the
    // inverse converges to 2/(R - d) on a sphere -- first order).
    const slReconstruction& recon = slAdv->reconstruction();
    scalarField dFace(nIntFaces, 0.0);
    scalarField KFace(nIntFaces, 0.0);
    boolList dOk(nIntFaces, false);
    label nFootFail = 0, nGaussFallback = 0;
    forAll(activeFace, f)
    {
        if (!activeFace[f]) { continue; }

        const scalar wP = mag(psiIn[nei[f]]);   // weight of the OWNER values
        const scalar wN = mag(psiIn[own[f]]);

        bool okO = false, okN = false;
        const scalar dO = recon.footPointDistance(own[f], Cf[f], 0.0, okO);
        const scalar dN = recon.footPointDistance(nei[f], Cf[f], 0.0, okN);
        if (okO && okN)
        {
            dFace[f] = (dO*wP + dN*wN)/(wP + wN + VSMALL);
            dOk[f] = true;
        }
        else if (okO) { dFace[f] = dO; dOk[f] = true; }
        else if (okN) { dFace[f] = dN; dOk[f] = true; }
        else { ++nFootFail; }

        bool okKO = false, okKN = false;
        const scalar KO = fitGaussianCurvature(recon, own[f], okKO);
        const scalar KN = fitGaussianCurvature(recon, nei[f], okKN);
        if (okKO && okKN) { KFace[f] = (KO*wP + KN*wN)/(wP + wN + VSMALL); }
        else if (okKO)    { KFace[f] = KO; }
        else if (okKN)    { KFace[f] = KN; }
        else              { ++nGaussFallback; }   // K = 0: the 2D form
    }
    reduce(nFootFail, sumOp<label>());
    reduce(nGaussFallback, sumOp<label>());

    // Dimension-seamless parallel-SURFACE inverse at the face (the exact
    // formula the solver delivery applies -- parallelSurfaceInverse from
    // stabilizedFootPointFaceCurvature.H), guarded past half the local
    // curvature radius. Faces without a converged foot stay uncorrected.
    auto footCorrect = [&](const scalarField& kf) -> tmp<scalarField>
    {
        auto tres = tmp<scalarField>::New(kf);
        scalarField& res = tres.ref();
        forAll(activeFace, f)
        {
            if (!activeFace[f] || !dOk[f]) { continue; }
            res[f] = parallelSurfaceInverse(kf[f], dFace[f], KFace[f]);
        }
        return tres;
    };

    // CONTROL: the 2D scalar inverse WITHOUT the Gaussian term. In 2D it is
    // identical to footCorrect (K = +0 exactly); in 3D it must FAIL at first
    // order (2/(R - d) on the sphere) -- the gate asserts that failure.
    auto footCorrectScalar2D = [&](const scalarField& kf) -> tmp<scalarField>
    {
        auto tres = tmp<scalarField>::New(kf);
        scalarField& res = tres.ref();
        forAll(activeFace, f)
        {
            if (!activeFace[f] || !dOk[f]) { continue; }
            res[f] = parallelSurfaceInverse(kf[f], dFace[f], scalar(0));
        }
        return tres;
    };

    // Arithmetic (fvc::interpolate) face values of the cell models -- the
    // reconstructedCurvature faceInterpolation=arithmetic CSF path.
    const scalarField kfQ(fvc::interpolate(kappaNoExt)().primitiveField());
    const scalarField kfLap(fvc::interpolate(kappaLap)().primitiveField());
    const scalarField kfExt(fvc::interpolate(kappaDiv)().primitiveField());
    const scalarField kfCP(fvc::interpolate(kappaCP)().primitiveField());
    const scalarField kfFoot(fvc::interpolate(kappaFoot)().primitiveField());
    const scalarField kfIso(fvc::interpolate(kappaIso)().primitiveField());
    const scalarField kfParab(fvc::interpolate(kappaParab)().primitiveField());
    const scalarField kfMean(fvc::interpolate(kappaMean)().primitiveField());

    // Kang/GFM inverse-|psi| interpolation TO the psi=0 crossing -- the
    // reconstructedCurvature faceInterpolation=interfaceWeighted path.
    scalarField kfKang(nIntFaces, 0.0);
    {
        const scalarField& kIn = kappaNoExt.primitiveField();
        forAll(kfKang, f)
        {
            const scalar wP = mag(psiIn[nei[f]]);
            const scalar wN = mag(psiIn[own[f]]);
            kfKang[f] = (kIn[own[f]]*wP + kIn[nei[f]]*wN)/(wP + wN + VSMALL);
        }
    }

    // FVM face curvatures exactly as the divGrad*/traceGrad* force models
    // assemble them (epsilon-guarded normal fields, then interpolate).
    tmp<volVectorField> tgradPsi = fvc::grad(psi);
    const dimensionedScalar deltaNP("deltaN", tgradPsi().dimensions(), SMALL);
    const volVectorField nPsi("nPsi", tgradPsi()/(mag(tgradPsi()) + deltaNP));
    const scalarField kfFvmDivPsi
    (
        fvc::interpolate(fvc::div(nPsi))().primitiveField()
    );
    const scalarField kfFvmTracePsi
    (
        fvc::interpolate(tr(fvc::grad(nPsi)))().primitiveField()
    );

    // interFoam-style alpha curvature: smoothed alpha (the divGradAlpha model
    // default nSmooth = 2), mesh-scale deltaN, kappa_f = interpolate(-div(n)).
    volScalarField alphaS("alphaS", alpha);
    for (label k = 0; k < 2; ++k)
    {
        alphaS = fvc::average(fvc::interpolate(alphaS));
    }
    tmp<volVectorField> tgradA = fvc::grad(alphaS);
    const dimensionedScalar deltaNA
    (
        "deltaN",
        tgradA().dimensions(),
        1e-8/Foam::cbrt(average(mesh.V()).value())
    );
    const volVectorField nAlpha("nAlpha", tgradA()/(mag(tgradA()) + deltaNA));
    const scalarField kfFvmDivAlpha
    (
        fvc::interpolate(-fvc::div(nAlpha))().primitiveField()
    );

    // Fully foot-point-NATIVE face curvature. A quadratic fit has a CONSTANT
    // Hessian, so its curvature is trustworthy only where the fit is centred:
    // evaluating kappa at the face centre and correcting with the face
    // centre's offset leaves an O(h) referencing residual (measured p ~ 1.1).
    // Instead each adjacent cell contributes its CELL-CENTRE fit curvature,
    // offset-inverted to the interface with that cell's own stabilized
    // foot-point distance OF THE CELL CENTRE -- per-side interface curvature
    // BEFORE the face combination -- then the two sides are Kang-combined.
    scalarField kfStable(nIntFaces, 0.0);
    label nStableUnset = 0;
    {
        const vectorField& C = mesh.C().primitiveField();
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }

            scalar kSide[2] = {0, 0};
            bool okSide[2] = {false, false};
            const label cells[2] = {own[f], nei[f]};
            for (label s = 0; s < 2; ++s)
            {
                const label c = cells[s];
                vector g(Zero);
                symmTensor H(Zero);
                if (recon.fitDerivatives(c, g, H) < 2) { continue; }

                const scalar gm = mag(g);
                if (gm < SMALL) { continue; }

                scalar kd = (tr(H)*gm*gm - (g & (H & g)))/(gm*gm*gm);
                const scalar Kc = (g & (cof(H) & g))/(gm*gm*gm*gm);
                bool okD = false;
                const scalar d = recon.footPointDistance(c, C[c], 0.0, okD);
                if (okD)
                {
                    kd = parallelSurfaceInverse(kd, d, Kc);
                }
                kSide[s] = kd;
                okSide[s] = true;
            }

            if (okSide[0] && okSide[1])
            {
                const scalar wP = mag(psiIn[nei[f]]);
                const scalar wN = mag(psiIn[own[f]]);
                kfStable[f] = (kSide[0]*wP + kSide[1]*wN)/(wP + wN + VSMALL);
            }
            else if (okSide[0]) { kfStable[f] = kSide[0]; }
            else if (okSide[1]) { kfStable[f] = kSide[1]; }
            else { ++nStableUnset; }
        }
    }
    reduce(nStableUnset, sumOp<label>());

    // CUT-CELL delivery (dimension-agnostic, 2D and 3D identical): ONE
    // interface curvature per cut cell (0 < alpha < 1), obtained by inverting
    // that cell's own centre curvature with its own foot-point distance, then
    // ASSIGNED to the cell's active faces -- the mean where both sides are cut
    // cells. All active faces of a cut cell then carry the same value, so the
    // curvature difference across the force support is identically zero.
    scalarField kfCutCell(kfQ);        // fallback: the interpolated value
    label nCutCells = 0, nNoCutSide = 0, nCutFootFail = 0;
    {
        const vectorField& C = mesh.C().primitiveField();
        const scalarField& aIn = alpha.primitiveField();
        scalarField kappaGamma(mesh.nCells(), 0.0);
        boolList isCut(mesh.nCells(), false);

        forAll(aIn, c)
        {
            if (aIn[c] <= SMALL || aIn[c] >= 1 - SMALL) { continue; }

            vector g(Zero);
            symmTensor H(Zero);
            if (recon.fitDerivatives(c, g, H) < 2) { continue; }
            const scalar gm = mag(g);
            if (gm < SMALL) { continue; }

            const scalar kc = (tr(H)*gm*gm - (g & (H & g)))/(gm*gm*gm);
            const scalar Kc = (g & (cof(H) & g))/(gm*gm*gm*gm);
            bool okD = false;
            const scalar dc = recon.footPointDistance(c, C[c], 0.0, okD);
            if (!okD) { ++nCutFootFail; continue; }

            kappaGamma[c] = parallelSurfaceInverse(kc, dc, Kc);
            isCut[c] = true;
            ++nCutCells;
        }

        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            const bool cO = isCut[own[f]], cN = isCut[nei[f]];
            if (cO && cN)
            {
                kfCutCell[f] = 0.5*(kappaGamma[own[f]] + kappaGamma[nei[f]]);
            }
            else if (cO) { kfCutCell[f] = kappaGamma[own[f]]; }
            else if (cN) { kfCutCell[f] = kappaGamma[nei[f]]; }
            else { ++nNoCutSide; }
        }
        reduce(nCutCells, sumOp<label>());
        reduce(nNoCutSide, sumOp<label>());
        reduce(nCutFootFail, sumOp<label>());
    }

    // CELL-MEAN delivery: the PER-FACE inversion (footCorrect, i.e. exactly the
    // production stabilizedFootPointFace values), averaged over the active faces
    // of each cut cell and assigned back to them. Structurally identical to
    // cutCellInverse -- one value per cut cell -- but assembled from n averaged
    // inversions instead of one concentrated inversion. Measured separately
    // because the gain, not the across-support structure, is what governs the
    // coupled growth rate (plan sec. 10), and averaging lowers the gain.
    const scalarField kfPerFace(footCorrect(kfQ)());
    scalarField kfCellMean(kfPerFace);
    label nMeanCells = 0, nMeanNoCutSide = 0;
    {
        const scalarField& aIn = alpha.primitiveField();
        scalarField fSum(mesh.nCells(), 0.0), fCnt(mesh.nCells(), 0.0);
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            fSum[own[f]] += kfPerFace[f]; fCnt[own[f]] += 1.0;
            fSum[nei[f]] += kfPerFace[f]; fCnt[nei[f]] += 1.0;
        }

        scalarField cellMean(mesh.nCells(), 0.0);
        boolList isCutM(mesh.nCells(), false);
        forAll(aIn, c)
        {
            if (aIn[c] <= SMALL || aIn[c] >= 1 - SMALL) { continue; }
            if (fCnt[c] < 0.5) { continue; }
            cellMean[c] = fSum[c]/fCnt[c];
            isCutM[c] = true;
            ++nMeanCells;
        }

        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            const bool cO = isCutM[own[f]], cN = isCutM[nei[f]];
            if (cO && cN) { kfCellMean[f] = 0.5*(cellMean[own[f]] + cellMean[nei[f]]); }
            else if (cO)  { kfCellMean[f] = cellMean[own[f]]; }
            else if (cN)  { kfCellMean[f] = cellMean[nei[f]]; }
            else          { ++nMeanNoCutSide; }
        }
        reduce(nMeanCells, sumOp<label>());
        reduce(nMeanNoCutSide, sumOp<label>());
    }

    // SYMMETRIC FACE-MEAN delivery: the same per-face inversions, smoothed over
    // each face's OWN owner+neighbour active-face set. That set is symmetric about
    // the face (owner and neighbour are mirror images through it), so the mean
    // annihilates linear fields and the smoothing error is O(h^2 d^2 kappa) --
    // unlike the cell-centred assignment of cutCellInverse/cellMeanInverse, which
    // gives a face a value centred on the CELL and costs an order wherever the
    // curvature varies along the interface.
    auto symFaceMean = [&](const scalar theta) -> scalarField
    {
        scalarField sum(mesh.nCells(), 0.0), cnt(mesh.nCells(), 0.0);
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            sum[own[f]] += kfPerFace[f]; cnt[own[f]] += 1.0;
            sum[nei[f]] += kfPerFace[f]; cnt[nei[f]] += 1.0;
        }
        scalarField res(kfPerFace);
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            const scalar s = (sum[own[f]] - kfPerFace[f])
                           + (sum[nei[f]] - kfPerFace[f]);
            const scalar n = (cnt[own[f]] - 1.0) + (cnt[nei[f]] - 1.0);
            if (n < 0.5) { continue; }
            res[f] = (1.0 - theta)*kfPerFace[f] + theta*(s/n);
        }
        return res;
    };
    const scalarField kfSym050(symFaceMean(0.5));
    const scalarField kfSym100(symFaceMean(1.0));

    // |Sf|-weighted error norms over the active faces (plus the force-weighted
    // |snGrad(alpha)||Sf| L2 -- the norm in which the error enters G_sigma,f).
    // An active face without a computed value (kappa_f = 0) contributes its
    // full error: that is exactly what the momentum equation would see there.
    scalar sumAf = 0, sumWf = 0;
    forAll(activeFace, f)
    {
        if (!activeFace[f]) { continue; }
        sumAf += magSfIn[f];
        sumWf += mag(snI[f])*magSfIn[f];
    }
    reduce(sumAf, sumOp<scalar>()); reduce(sumWf, sumOp<scalar>());

    if (varyingKappa && sumAf > 0)
    {
        scalar sk = 0;
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            sk += magSfIn[f]*kappaExactAt(Cf[f]);
        }
        reduce(sk, sumOp<scalar>());
        kappaRef = sk/sumAf;

        scalar kMin = GREAT, kMax = -GREAT;
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            const scalar ke = kappaExactAt(Cf[f]);
            kMin = min(kMin, ke); kMax = max(kMax, ke);
        }
        reduce(kMin, minOp<scalar>()); reduce(kMax, maxOp<scalar>());
        Info<< "exact face curvature over the force support: mean " << kappaRef
            << ", range [" << kMin << ", " << kMax << "] 1/m (ratio "
            << kMax/max(kMin, VSMALL) << ")" << nl << endl;
    }

    struct faceRow
    {
        word model;
        label footPoint;
        scalar L1, L2, Linf, L2w;
        label nZero;
    };
    DynamicList<faceRow> faceRows;

    // Per-ACTIVE-FACE dump of every delivered kappa_f alongside the exact face
    // value, so the error DISTRIBUTION (spatial pattern, angular dependence,
    // tails) can be inspected rather than only its norms. The norms in
    // leiaTestFaceCurvature.csv answer "how big"; this answers "where, and what
    // shape" -- which is the question that separates a uniform bias (absorbed
    // exactly by the pressure projection, since sigma*kappaBar*snGrad(alpha) is
    // snGrad of a cell field) from face-to-face variation (which is not, and
    // reaches the velocity at full strength).
    DynamicList<word> dumpNames;
    DynamicList<scalarField> dumpFields;

    auto addFaceRow =
        [&](const word& model, const label fp, const scalarField& kf)
    {
        dumpNames.append(model + (fp ? "_fp1" : "_fp0"));
        dumpFields.append(kf);
        scalar s1 = 0, s2 = 0, li = 0, sw2 = 0;
        label nZero = 0;
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            if (kf[f] == 0) { ++nZero; }
            const scalar e = mag(kf[f] - kappaExactAt(Cf[f]));
            s1 += magSfIn[f]*e;
            s2 += magSfIn[f]*e*e;
            li = max(li, e);
            sw2 += mag(snI[f])*magSfIn[f]*e*e;
        }
        reduce(s1, sumOp<scalar>()); reduce(s2, sumOp<scalar>());
        reduce(li, maxOp<scalar>()); reduce(sw2, sumOp<scalar>());
        reduce(nZero, sumOp<label>());
        faceRows.append
        ({
            model, fp,
            (sumAf > 0) ? s1/sumAf : 0,
            (sumAf > 0) ? Foam::sqrt(s2/sumAf) : 0,
            li,
            (sumWf > 0) ? Foam::sqrt(sw2/sumWf) : 0,
            nZero
        });
    };

    // Contour-referenced models: kappa_f is the curvature of the level contour
    // through the face centre -> the stabilized foot-point correction applies.
    addFaceRow("quadraticCellCentre", 0, kfQ);
    addFaceRow("quadraticCellCentre", 1, footCorrect(kfQ)());
    addFaceRow("trHessian", 0, kfLap);
    addFaceRow("trHessian", 1, footCorrect(kfLap)());
    addFaceRow("fvmDivGradPsi", 0, kfFvmDivPsi);
    addFaceRow("fvmDivGradPsi", 1, footCorrect(kfFvmDivPsi)());
    addFaceRow("fvmTraceGradGradPsi", 0, kfFvmTracePsi);
    addFaceRow("fvmTraceGradGradPsi", 1, footCorrect(kfFvmTracePsi)());
    addFaceRow("fvmDivGradAlpha", 0, kfFvmDivAlpha);
    addFaceRow("fvmDivGradAlpha", 1, footCorrect(kfFvmDivAlpha)());

    // CONTROL: the 2D scalar inverse without the Gaussian term -- identical to
    // the corrected row in 2D (K = +0 exactly), first-order-wrong in 3D
    // (2/(R - d) on the sphere). The 3D gate asserts this failure.
    addFaceRow("scalarInverse2D", 1, footCorrectScalar2D(kfQ)());

    // Interface-referenced models: the evaluation offset is ~0 by the model's
    // own construction, so the parallel-curve correction does not apply
    // (FOOT_POINT = 0 rows only).
    addFaceRow("kangQuadratic", 0, kfKang);
    addFaceRow("quadraticNewtonFoot", 0, kfExt);
    addFaceRow("quadraticClosestPoint", 0, kfCP);
    if (is2D)
    {
        addFaceRow("footPointHeightFunction", 0, kfFoot);
        addFaceRow("isoConormal", 0, kfIso);
        addFaceRow("isoParabola", 0, kfParab);
    }
    if (haveConnected)
    {
        addFaceRow("connectedInterface", 0, kappaConnFace.primitiveField());
    }
    addFaceRow("interfaceMean", 0, kfMean);

    // The fully foot-point-native delivery (defined only WITH the algorithm).
    // NAMING WARNING, learned the hard way: this row is a GATE-ONLY
    // experimental variant (per-side inversion at the cell centres, then
    // Kang-combined) and is NOT the solver's curvatureExtension
    // stabilizedFootPointFace, despite the similar name. It is FIRST order on
    // varying-curvature interfaces (tangential O(h) mislocation: the two
    // sides' values belong to two different interface points).
    addFaceRow("stableFootPoint", 1, kfStable);

    // The ACTUAL production delivery, called through the solver header --
    // interpolate(kappa) then ONE parallel-surface inversion at the face
    // centre's own foot. Algorithmically the quadraticCellCentre/footCorrect
    // row (second order on parallel foliations); this row exists so the gate
    // always scores the SHIPPED code path (mask, fallbacks, seam handling
    // included) and a mislabeled in-app variant can never again stand in for
    // production in a results table.
    {
        surfaceScalarField kfProd
        (
            IOobject
            (
                "kappaStableFootFaceGate", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            fvc::interpolate(kappaNoExt)
        );
        computeStabilizedFootPointFaceCurvature
        (
            mesh, psi, alpha, kappaNoExt, recon, kfProd
        );
        addFaceRow("solverStabFootFace", 1, kfProd.primitiveField());
    }

    // The foot-point-EVALUATED delivery, likewise called through the solver
    // header: per adjacent cell the fit curvature AT the foot point of the
    // FACE CENTRE on that cell's own zero set, linearly interpolated; no
    // parallel-surface conversion involved (FOOT_POINT = 0 by the same
    // convention as the other interface-referenced models).
    {
        surfaceScalarField kfFPE
        (
            IOobject
            (
                "kappaFootEvalFaceGate", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            fvc::interpolate(kappaNoExt)
        );
        computeFootPointEvaluatedFaceCurvature
        (
            mesh, psi, alpha, kappaNoExt, recon, kfFPE
        );
        addFaceRow("solverFootEvalFace", 0, kfFPE.primitiveField());
    }

    // The CELL-foot-evaluated delivery: the SAME stabilized foot-point
    // evaluation as the row above, but ONCE PER SUPPORT CELL at that cell's own
    // centre, then plain arithmetic interpolation to the faces. Same accuracy
    // family (interface-referenced, so FOOT_POINT = 0), but the delivered field
    // is the interpolate of a CELL field, which is what the pressure projection
    // can absorb: only the face-to-face VARIATION of kappa_f reaches the
    // velocity, and a per-face evaluation resamples the fitted conic at a
    // different point of its own zero set for every face.
    {
        surfaceScalarField kfCFPE
        (
            IOobject
            (
                "kappaCellFootEvalFaceGate", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            fvc::interpolate(kappaNoExt)
        );
        computeCellFootPointEvaluatedFaceCurvature
        (
            mesh, psi, alpha, kappaNoExt, recon, kfCFPE
        );
        addFaceRow("solverCellFootEvalFace", 0, kfCFPE.primitiveField());
    }

    // One interface curvature per CUT CELL, assigned to its active faces.
    addFaceRow("cutCellInverse", 1, kfCutCell);
    addFaceRow("cellMeanInverse", 1, kfCellMean);
    addFaceRow("symFaceMean050", 1, kfSym050);
    addFaceRow("symFaceMean100", 1, kfSym100);

    // THE PRODUCTION DELIVERY (2026-09-29): curvatureExtension cellCentreInverse, the K-aware
    // parallel-surface inverse applied to the CELL curvature by the solver's own function
    // (cellCentreInverseCurvature.H), delivered to the faces by the production arithmetic
    // interpolation (reconstructedCurvature.C). It was created on 2026-08-18, after the ellipse
    // gate of 2026-08-12, and had never been scored here as a face curvature. The NoK row is the
    // control without the Gaussian-curvature term (K = +0 exactly in 2D, so the two rows agree
    // there by construction). Appended after every older row, which stay byte-identical.
    {
        volScalarField kCCI
        (
            IOobject("kappaCellCentreInverseGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            kappaNoExt
        );
        applyCellCentreInverseCurvature(mesh, recon, kCCI, true);
        kCCI.correctBoundaryConditions();
        addFaceRow("solverCellCentreInverse", 1, fvc::interpolate(kCCI)().primitiveField());

        volScalarField kCCI0
        (
            IOobject("kappaCellCentreInverseNoKGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            kappaNoExt
        );
        applyCellCentreInverseCurvature(mesh, recon, kCCI0, false);
        kCCI0.correctBoundaryConditions();
        addFaceRow("solverCellCentreInverseNoK", 1, fvc::interpolate(kCCI0)().primitiveField());
    }

    // ---- REMAINDER-TERM CONVERGENCE ---------------------------------------
    // The user's decomposition splits the capillary force as
    //     sigma*kappa*grad(alpha) = grad(sigma*kappa*alpha) - sigma*alpha*grad(kappa)
    // The first term is snGrad of a CELL field, hence an EXACT discrete gradient
    // on any mesh: the pressure solve absorbs it completely and it contributes
    // no velocity. So ALL of the force's non-absorbable (non-gradient) content
    // sits in the second term. On a constant-curvature interface grad(kappa) is
    // identically zero, so whatever this term returns IS the error, and its
    // convergence order is the quantity that decides whether the scheme's
    // parasitic forcing vanishes under refinement.
    //
    // Measured here per CELL-CENTRED curvature model, because that is the only
    // freedom the potential form leaves (there is no face kappa to choose):
    //     R_f = alpha_f * snGrad(kappa_c)          [1/m^2]
    // with TWO choices of alpha_f, which are NOT the same field:
    //   lin  = fvc::interpolate(alpha), the plain linear face value;
    //   geom = the GEOMETRIC face liquid-area fraction of faceAreaFraction.H,
    //          triangulated from the per-cell least-squares planes -- the SAME
    //          alpha_f the rhoLENT mass flux uses for rhof = alpha_f rho1 +
    //          (1-alpha_f) rho2. Using `geom` makes the capillary term and the
    //          mass flux agree about where the interface is (mass-momentum
    //          consistency applied to the capillary term, not just the
    //          convective one), and it also breaks the exact product-rule
    //          identity that makes the `lin` choice collapse to arithmetic CSF
    //          -- so it is a genuinely distinct scheme, not a rearrangement.
    {
        const surfaceScalarField& magSfR = mesh.magSf();
        const scalarField& magSfRIn = magSfR.primitiveField();

        // representative cell size, computed locally: the app's `dx` is defined
        // further down, after this block
        const boundBox bbR(mesh.points());
        const scalar LxR = bbR.max().x() - bbR.min().x();
        const scalar LyR = bbR.max().y() - bbR.min().y();
        const scalar LzR = bbR.max().z() - bbR.min().z();
        const scalar dxRUniform =
            (mesh.nCells() > 0)
          ? (is2D ? Foam::sqrt(LxR*LyR/mesh.nCells())
                  : Foam::cbrt(LxR*LyR*LzR/mesh.nCells()))
          : 0;
        // refined mesh: the finest cell (see meshIsUniform above)
        const scalar dxR = meshIsUniform ? dxRUniform : hFinest;

        // linear face alpha
        const surfaceScalarField alphaFlin(fvc::interpolate(alpha));
        const scalarField& aLin = alphaFlin.primitiveField();

        // geometric face alpha (rhoLENT). Needs a flux only to pick the upwind
        // side; the CENTRAL average is used here so the measure carries no
        // dependence on a velocity field this static gate does not have.
        surfaceScalarField alphaFgeom
        (
            IOobject("alphaFgeomGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh, dimensionedScalar("a", dimless, Zero)
        );
        surfaceScalarField zeroPhi
        (
            IOobject("zeroPhiGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh, dimensionedScalar("p", dimVolume/dimTime, Zero)
        );
        bool haveGeom = false;
        if (mesh.foundObject<volScalarField>("NarrowBand"))
        {
            computeFaceAreaFractions
            (
                mesh, psi,
                mesh.lookupObject<volScalarField>("NarrowBand"),
                zeroPhi, alphaFgeom, false   // central, not upwind
            );
            haveGeom = true;
        }
        const scalarField& aGeom = alphaFgeom.primitiveField();

        OFstream os(runTime.path()/"leiaTestRemainderTerm.csv");
        os << "cellCurvatureModel,alphaFace,nActiveFaces,deltaX,"
              "R_L2,R_Linf,R_forceWeightedL2" << nl;

        const labelUList& ownR = mesh.owner();
        const labelUList& neiR = mesh.neighbour();

        auto scoreRemainderMasked =
            [&](const word& name, const volScalarField& kappaCell,
                const boolList* cellValid)
        {
            const surfaceScalarField snK(fvc::snGrad(kappaCell));
            const scalarField& sk = snK.primitiveField();
            for (label variant = 0; variant < (haveGeom ? 2 : 1); ++variant)
            {
                const scalarField& af = (variant == 0) ? aLin : aGeom;
                const word tag = (variant == 0) ? "lin" : "geom";
                scalar s2 = 0, li = 0, sw2 = 0;
                label nScored = 0;
                forAll(activeFace, f)
                {
                    if (!activeFace[f]) { continue; }
                    // Score only where the model is DEFINED on both sides.
                    // Without this, snGrad straddles the boundary between
                    // inverted and uninverted cells and reports that jump --
                    // which is an artefact of the mask, not of the curvature.
                    if (cellValid
                     && (!(*cellValid)[ownR[f]] || !(*cellValid)[neiR[f]]))
                    {
                        continue;
                    }
                    ++nScored;
                    const scalar R = af[f]*sk[f];
                    s2 += magSfRIn[f]*R*R;
                    li = max(li, mag(R));
                    sw2 += mag(snI[f])*magSfRIn[f]*R*R;
                }
                reduce(s2, sumOp<scalar>());
                reduce(li, maxOp<scalar>());
                reduce(sw2, sumOp<scalar>());
                reduce(nScored, sumOp<label>());
                const scalar L2 = (sumAf > 0) ? Foam::sqrt(s2/sumAf) : 0;
                const scalar L2w = (sumWf > 0) ? Foam::sqrt(sw2/sumWf) : 0;
                os  << name << ',' << tag << ',' << nScored << ','
                    << dxR << ',' << L2 << ',' << li << ',' << L2w << nl;
                Info<< "  remainder " << name << " x alpha_f:" << tag
                    << "  L2 = " << L2 << " 1/m^2, Linf = " << li
                    << ", forceWeighted = " << L2w
                    << " (" << nScored << " faces scored)" << endl;
            }
        };

        // The CELL-CENTRE parallel-surface inverse: per cell take kappa_c and
        // K_c from the fit AT ITS CENTRE, d_c as the stabilized foot-point
        // distance of the cell centre, and apply the SAME algebraic inverse the
        // face delivery uses -- i.e. the cutCellFootPointFace construction, but
        // kept as a CELL field instead of being pushed onto the cell's faces.
        // This is the one cell curvature that is genuinely SECOND order on
        // constant curvature (the circle gate scores cutCellInverse at order
        // 1.998, L2 0.0761 at N=512 -- the best accuracy of any model), so if
        // any cell field can make alpha_f*snGrad(kappa_c) converge, it is this
        // one. It has only ever been tested as a face DELIVERY, never as the
        // cell field of a potential-form assembly.
        // TWO offset definitions, because they are different functions and the
        // choice matters here:
        //   footPointDistance : the STABILIZED foot-point algorithm (alternating
        //       tangent-plane/surface-point projections + parabola correction),
        //       trust-region guarded, CAN FAIL -- and correctly does fail for a
        //       cell whose zero set lies outside its fit's trusted stencil. This
        //       is what the shipped cutCellFootPointFace uses, and that delivery
        //       only ever visits CUT cells, where failure is rare.
        //   signedOffset    : the algebraic stable quadratic root along the
        //       normal ray, d_c = 2 psi_c/(|g| + sqrt(D)); always returns, falls
        //       back to first order when the discriminant is small. This is the
        //       single offset definition the nSL transport and the curvature
        //       offsetCorrection share.
        volScalarField kappaCellInv
        (
            IOobject("kappaCellInvGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            kappaNoExt
        );
        volScalarField kappaCellInvSO
        (
            IOobject("kappaCellInvSOGate", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            kappaNoExt
        );
        boolList invValid(mesh.nCells(), false);
        boolList invSOValid(mesh.nCells(), false);
        {
            scalarField& kci = kappaCellInv.primitiveFieldRef();
            scalarField& kcs = kappaCellInvSO.primitiveFieldRef();
            const vectorField& Cc = mesh.C().primitiveField();
            label nInv = 0, nKeep = 0, nSO = 0;
            forAll(kci, c)
            {
                bool okK = false;
                const scalar KC = fitGaussianCurvature(recon, c, okK);
                const scalar Kuse = okK ? KC : 0.0;

                bool okD = false;
                const scalar dC = recon.footPointDistance(c, Cc[c], 0.0, okD);
                if (okD)
                {
                    kci[c] = parallelSurfaceInverse(kci[c], dC, Kuse);
                    invValid[c] = true;
                    ++nInv;
                }
                else { ++nKeep; }

                bool fb = false;
                const scalar dSO = recon.signedOffset(c, fb);
                if (std::isfinite(dSO))
                {
                    kcs[c] = parallelSurfaceInverse(kcs[c], dSO, Kuse);
                    invSOValid[c] = true;
                    ++nSO;
                }
            }
            reduce(nInv, sumOp<label>());
            reduce(nKeep, sumOp<label>());
            reduce(nSO, sumOp<label>());
            kappaCellInv.correctBoundaryConditions();
            kappaCellInvSO.correctBoundaryConditions();
            Info<< "cell-centre inverse: stabilized foot " << nInv
                << " cells (" << nKeep << " refused by the trust region), "
                << "signedOffset " << nSO << " cells" << endl;
        }

        auto scoreRemainder =
            [&](const word& name, const volScalarField& kappaCell)
        {
            scoreRemainderMasked(name, kappaCell, nullptr);
        };

        Info<< nl << "REMAINDER TERM alpha_f*snGrad(kappa_c) on the active faces"
            << " (exact value 0 on constant curvature):" << endl;
        // masked: only faces whose BOTH cells carry an inverted value
        scoreRemainderMasked("cellCentreInverse_stabFoot", kappaCellInv,
                             &invValid);
        scoreRemainderMasked("cellCentreInverse_signedOffset", kappaCellInvSO,
                             &invSOValid);

        // ------------------------------------------------------------------
        // WHICH INGREDIENT OF THE INVERSE CARRIES THE RESIDUAL?
        //
        // kappa_c^Gamma = parallelSurfaceInverse(kappa_c, d_c, K_c) has THREE
        // fitted inputs, and only their cell-to-cell VARIATION reaches momentum:
        // the balanced CSF force consumes alpha_f*snGrad(kappa_c), so a spatially
        // uniform curvature error is snGrad-free and the pressure solve absorbs
        // it exactly. On an exact sphere or circle every input has a closed form
        // -- at radius r = |x - c| the parallel surface through the cell has
        // kappa = (nd-1)/r, K = 1/r^2 in 3D and 0 in 2D, and d = r - R -- so each
        // input can be replaced by its exact value ONE AT A TIME and the
        // remainder re-scored on the identical face set. The substitution that
        // collapses the residual names the culprit; the all-exact row must return
        // kappa_exact to round-off, which is the harness gate.
        //
        // The one-at-a-time CONTRIBUTIONS are obtained by evaluating the inverse
        // itself, not by linearising it -- no algebra and no sign conventions to
        // get wrong, and exact at any d:
        //     T_kappa = PSI(kappa_fit, d_ex , K_ex ) - PSI(kappa_ex, d_ex, K_ex)
        //     T_d     = PSI(kappa_ex , d_fit, K_ex ) - PSI(kappa_ex, d_ex, K_ex)
        //     T_K     = PSI(kappa_ex , d_ex , K_fit) - PSI(kappa_ex, d_ex, K_ex)
        // What reaches the force is alpha_f*snGrad(T_*), scored exactly as the
        // remainder is; being separable to first order the three should sum to
        // the full residual, and any shortfall is the cross-term.
        //
        // THE HYPOTHESIS UNDER TEST. Differentiating the inverse on a sphere,
        // df/dK = -2d(R+d)^3/R^3 and df/dd = 2/R^2 exactly, so in R-normalised
        // form both the K and the d channel carry a factor d/R ~ h/R while the
        // kappa channel enters at O(1). That makes K a SHRINKING channel under
        // refinement -- 15.8:1 attenuation at R/h = 15.8, 20:1 at R/h = 20 --
        // which is the opposite of what a 3D amplifier needs, and it puts d on
        // exactly the same footing as K while being dimension-neutral in form.
        // But Delta(d) across the band is a SAWTOOTH: d runs a full cell width
        // from one side of the band to the other, so |Delta d| ~ h and e_d = O(1)
        // where e_K and e_kappa are convergent. If that is right, K cannot be
        // the 3D-specific amplifier and the foot-point distance is the suspect --
        // which is also where STATUS.md section 7 item 2 independently points.
        if (!varyingKappa && R > VSMALL)
        {
            const vector sCen = implSurf.getOrDefault<vector>("center", Zero);
            const vectorField& CcA = mesh.C().primitiveField();
            const scalar kExPar = scalar(nd - 1);          // (nd-1)/r, r below

            auto mkField = [&](const word& nm) -> tmp<volScalarField>
            {
                return tmp<volScalarField>::New
                (
                    IOobject(nm, runTime.timeName(), mesh,
                             IOobject::NO_READ, IOobject::NO_WRITE),
                    kappaNoExt
                );
            };

            tmp<volScalarField> tS1 = mkField("kInvKexact");
            tmp<volScalarField> tS2 = mkField("kInvDexact");
            tmp<volScalarField> tS3 = mkField("kInvKapExact");
            tmp<volScalarField> tS4 = mkField("kInvAllExact");
            tmp<volScalarField> tTk = mkField("contribKappa");
            tmp<volScalarField> tTd = mkField("contribD");
            tmp<volScalarField> tTK = mkField("contribK");

            scalarField& s1 = tS1.ref().primitiveFieldRef();
            scalarField& s2 = tS2.ref().primitiveFieldRef();
            scalarField& s3 = tS3.ref().primitiveFieldRef();
            scalarField& s4 = tS4.ref().primitiveFieldRef();
            scalarField& tk = tTk.ref().primitiveFieldRef();
            scalarField& td = tTd.ref().primitiveFieldRef();
            scalarField& tK = tTK.ref().primitiveFieldRef();

            // relative input errors, for the budget report
            scalar eKap2 = 0, eD2 = 0, eK2 = 0, eDmax = 0, eKmax = 0;
            label nAttr = 0;

            forAll(s1, c)
            {
                if (!invValid[c]) { continue; }

                const scalar r = mag(CcA[c] - sCen);
                if (r < VSMALL) { continue; }

                const scalar kapEx = kExPar/r;
                const scalar dEx   = r - R;
                const scalar KEx   = (nd == 3) ? 1.0/(r*r) : 0.0;

                bool okK = false;
                const scalar KFit = fitGaussianCurvature(recon, c, okK);
                const scalar KUse = okK ? KFit : 0.0;
                bool okD = false;
                const scalar dFit = recon.footPointDistance(c, CcA[c], 0.0, okD);
                const scalar kapFit = kappaNoExt[c];

                s1[c] = parallelSurfaceInverse(kapFit, dFit, KEx );
                s2[c] = parallelSurfaceInverse(kapFit, dEx , KUse);
                s3[c] = parallelSurfaceInverse(kapEx , dFit, KUse);
                s4[c] = parallelSurfaceInverse(kapEx , dEx , KEx );

                const scalar base = parallelSurfaceInverse(kapEx, dEx, KEx);
                tk[c] = parallelSurfaceInverse(kapFit, dEx , KEx ) - base;
                td[c] = parallelSurfaceInverse(kapEx , dFit, KEx ) - base;
                tK[c] = parallelSurfaceInverse(kapEx , dEx , KUse) - base;

                const scalar eKap = (kapFit - kapEx)/kapEx;
                const scalar eD   = (dFit - dEx)/dxR;
                const scalar eK   = (nd == 3 && KEx > VSMALL)
                                  ? (KUse - KEx)/KEx : 0.0;
                eKap2 += eKap*eKap; eD2 += eD*eD; eK2 += eK*eK;
                eDmax = max(eDmax, mag(eD)); eKmax = max(eKmax, mag(eK));
                ++nAttr;
            }
            reduce(eKap2, sumOp<scalar>()); reduce(eD2, sumOp<scalar>());
            reduce(eK2, sumOp<scalar>());   reduce(nAttr, sumOp<label>());
            reduce(eDmax, maxOp<scalar>()); reduce(eKmax, maxOp<scalar>());

            tS1.ref().correctBoundaryConditions();
            tS2.ref().correctBoundaryConditions();
            tS3.ref().correctBoundaryConditions();
            tS4.ref().correctBoundaryConditions();
            tTk.ref().correctBoundaryConditions();
            tTd.ref().correctBoundaryConditions();
            tTK.ref().correctBoundaryConditions();

            // L2 of alpha_f*snGrad(.) on exactly the faces the remainder scores
            auto bandL2 = [&](const volScalarField& fld) -> scalar
            {
                const surfaceScalarField sn(fvc::snGrad(fld));
                const scalarField& snf = sn.primitiveField();
                scalar acc = 0;
                forAll(activeFace, f)
                {
                    if (!activeFace[f]) { continue; }
                    if (!invValid[ownR[f]] || !invValid[neiR[f]]) { continue; }
                    const scalar q = aLin[f]*snf[f];
                    acc += magSfRIn[f]*q*q;
                }
                reduce(acc, sumOp<scalar>());
                return (sumAf > 0) ? Foam::sqrt(acc/sumAf) : 0;
            };

            const scalar rAll  = bandL2(kappaCellInv);
            const scalar rKex  = bandL2(tS1());
            const scalar rDex  = bandL2(tS2());
            const scalar rKapx = bandL2(tS3());
            const scalar rAllx = bandL2(tS4());
            const scalar cKap  = bandL2(tTk());
            const scalar cD    = bandL2(tTd());
            const scalar cK    = bandL2(tTK());

            const scalar nrm = (nAttr > 0) ? 1.0/scalar(nAttr) : 0.0;
            Info<< nl
                << "INVERSE INPUT ATTRIBUTION (exact-geometry substitution, "
                << nAttr << " cells)" << nl
                << "  residual L2 of alpha_f*snGrad(kappa_c^Gamma) [1/m^2]:" << nl
                << "    all fitted (production) : " << rAll  << nl
                << "    K   -> exact            : " << rKex
                << "   (x" << (rAll > 0 ? rKex/rAll  : 0) << ")" << nl
                << "    d   -> exact            : " << rDex
                << "   (x" << (rAll > 0 ? rDex/rAll  : 0) << ")" << nl
                << "    kappa -> exact          : " << rKapx
                << "   (x" << (rAll > 0 ? rKapx/rAll : 0) << ")" << nl
                << "    all exact (harness gate): " << rAllx
                << "   (must be ~0)" << nl
                << "  one-at-a-time contributions, same norm:" << nl
                << "    from kappa error : " << cKap << nl
                << "    from d error     : " << cD   << nl
                << "    from K error     : " << cK   << nl
                << "  relative input errors over the same cells:" << nl
                << "    e_kappa L2 = " << Foam::sqrt(eKap2*nrm) << nl
                << "    e_d     L2 = " << Foam::sqrt(eD2*nrm)
                << " (in units of h), max = " << eDmax << nl
                << "    e_K     L2 = " << Foam::sqrt(eK2*nrm)
                << ", max = " << eKmax << endl;

            OFstream oa(runTime.path()/"leiaTestInverseAttribution.csv");
            oa << "surface,nGeometricD,nCells,deltaX,radius,nCellsScored,"
                  "resid_allFitted,resid_Kexact,resid_dexact,resid_kappaExact,"
                  "resid_allExact,contrib_kappa,contrib_d,contrib_K,"
                  "eKappaL2,eDL2,eDMax,eKL2,eKMax" << nl;
            oa  << surfType << ',' << nd << ',' << mesh.globalData().nTotalCells()
                << ',' << dxR << ',' << R << ',' << nAttr
                << ',' << rAll << ',' << rKex << ',' << rDex << ',' << rKapx
                << ',' << rAllx << ',' << cKap << ',' << cD << ',' << cK
                << ',' << Foam::sqrt(eKap2*nrm) << ',' << Foam::sqrt(eD2*nrm)
                << ',' << eDmax << ',' << Foam::sqrt(eK2*nrm) << ',' << eKmax
                << nl;
        }
        else
        {
            Info<< nl << "INVERSE INPUT ATTRIBUTION skipped: needs a closed-form"
                << " exact distance and Gaussian curvature, i.e. a circle or"
                << " sphere (varyingKappa = " << varyingKappa << ")" << endl;
        }

        // ------------------------------------------------------------------
        // WHAT THE PSI FILTER INJECTS, AND WHY ITS SIGN DEPENDS ON DIMENSION.
        //
        // The biharmonic band filter applies psi <- psi - theta*L(L(psi)) with
        // L(psi) = psi - average(interpolate(psi)). On a uniform hex mesh that is
        // L = (1/2)(I - A), A the arithmetic mean of the 2*nd face neighbours, so
        // to leading order L = -(h^2/4nd) Lap and L^2 is a scaled BIHARMONIC.
        //
        // On an exact signed distance Lap(psi) = kappa_tot = (nd-1)/r, so the
        // ISOTROPIC part of L^2(psi) is proportional to Lap((nd-1)/r):
        //   2D: Lap(1/r) = 1/r^3 =/= 0  -- a nonzero, radially uniform drift, i.e.
        //       a CONSTANT-curvature error, which snGrad annihilates and the
        //       pressure solve absorbs exactly. Predicted h^4/(64 R^3).
        //   3D: Lap(2/r) == 0 -- 1/r is HARMONIC. The isotropic channel vanishes
        //       identically and whatever remains is the anisotropic
        //       Sum_i d^4/dx_i^4 term, i.e. pure MESH-LOCKED content, which is
        //       exactly the non-absorbable kind.
        // If that is right, the filter's smooth residual is harmless in 2D by
        // absorption and non-absorbable in 3D by construction -- a second
        // dimension-specific mechanism alongside the Gaussian-curvature channel,
        // and one that would explain why the same theta damps at R/h = 15.8 but
        // creates growth at R/h = 10.
        //
        // Reported: the band-restricted MEAN of L^2(psi) (the isotropic/volume
        // channel), its RMS (the anisotropic/shape-and-current channel), their
        // ratio, and the same pair on the NEVER-FILTERED SHELL -- cells the L^2
        // stencil reaches but the in-band update never corrects, which is the
        // reservoir a masked filter can pump from. A psi perturbation displaces
        // the interface by delta_psi at |grad psi| = 1, so theta*RMS/h^2 is the
        // curvature error it induces on grid-scale structure; that is quoted too,
        // to make the injection commensurable with the delivery residual above.
        {
            const volScalarField L1
            (
                "L1psiGate", psi - fvc::average(fvc::interpolate(psi))
            );
            const volScalarField L2p
            (
                "L2psiGate", L1 - fvc::average(fvc::interpolate(L1))
            );
            const scalarField& l2 = L2p.primitiveField();

            // band and the one-ring shell outside it
            boolList inBand(mesh.nCells(), false);
            if (mesh.foundObject<volScalarField>("NarrowBand"))
            {
                const volScalarField& nb =
                    mesh.lookupObject<volScalarField>("NarrowBand");
                forAll(inBand, c) { inBand[c] = (nb[c] > 0.5); }
            }
            else
            {
                // fall back to the CSF-active support: cells of active faces
                forAll(activeFace, f)
                {
                    if (activeFace[f])
                    { inBand[ownR[f]] = true; inBand[neiR[f]] = true; }
                }
            }
            boolList inShell(mesh.nCells(), false);
            forAll(ownR, f)
            {
                const label o = ownR[f], n2 = neiR[f];
                if (inBand[o] && !inBand[n2]) { inShell[n2] = true; }
                if (inBand[n2] && !inBand[o]) { inShell[o]  = true; }
            }

            auto stats = [&](const boolList& sel, scalar& mn, scalar& rms,
                             label& cnt)
            {
                scalar s = 0, s2 = 0; label k = 0;
                forAll(l2, c)
                {
                    if (!sel[c]) { continue; }
                    s += l2[c]; s2 += l2[c]*l2[c]; ++k;
                }
                reduce(s, sumOp<scalar>()); reduce(s2, sumOp<scalar>());
                reduce(k, sumOp<label>());
                mn = (k > 0) ? s/scalar(k) : 0;
                rms = (k > 0) ? Foam::sqrt(s2/scalar(k)) : 0;
                cnt = k;
            };

            scalar mB = 0, rB = 0, mS = 0, rS = 0;
            label nB = 0, nS = 0;
            stats(inBand, mB, rB, nB);
            stats(inShell, mS, rS, nS);

            const scalar thetaRef = 0.2;
            const scalar h4R3 = (R > VSMALL)
                              ? Foam::pow(dxR, 4)/(64.0*Foam::pow(R, 3)) : 0;

            Info<< nl << "PSI FILTER RESIDUAL on the exact level set"
                << " (theta_ref = " << thetaRef << ")" << nl
                << "  band cells " << nB << ", never-filtered shell " << nS << nl
                << "  band  mean(L2 psi) = " << mB
                << "   rms = " << rB
                << "   |mean|/rms = " << (rB > 0 ? mag(mB)/rB : 0) << nl
                << "  shell mean(L2 psi) = " << mS
                << "   rms = " << rS
                << "   |mean|/rms = " << (rS > 0 ? mag(mS)/rS : 0) << nl
                << "  shell/band rms ratio = " << (rB > 0 ? rS/rB : 0) << nl
                << "  2D isotropic prediction h^4/(64 R^3) = " << h4R3
                << "   measured band mean / prediction = "
                << (h4R3 > 0 ? mB/h4R3 : 0) << nl
                << "  induced curvature error theta*rms/h^2 = "
                << thetaRef*rB/(dxR*dxR) << " 1/m"
                << "   (band mean channel: " << thetaRef*mag(mB)/(dxR*dxR)
                << " 1/m)" << endl;

            OFstream of(runTime.path()/"leiaTestFilterResidual.csv");
            of << "surface,nGeometricD,nCells,deltaX,radius,thetaRef,"
                  "nBand,nShell,bandMean,bandRms,bandMeanOverRms,"
                  "shellMean,shellRms,shellRmsOverBandRms,"
                  "isoPrediction2D,bandMeanOverPrediction,"
                  "inducedKappaFromRms,inducedKappaFromMean" << nl;
            of  << surfType << ',' << nd << ','
                << mesh.globalData().nTotalCells() << ',' << dxR << ',' << R
                << ',' << thetaRef << ',' << nB << ',' << nS
                << ',' << mB << ',' << rB << ',' << (rB > 0 ? mag(mB)/rB : 0)
                << ',' << mS << ',' << rS << ',' << (rB > 0 ? rS/rB : 0)
                << ',' << h4R3 << ',' << (h4R3 > 0 ? mB/h4R3 : 0)
                << ',' << thetaRef*rB/(dxR*dxR)
                << ',' << thetaRef*mag(mB)/(dxR*dxR) << nl;
        }
        scoreRemainder("quadraticCellCentre", kappaNoExt);
        scoreRemainder("newtonFoot", kappaDiv);
        scoreRemainder("closestPointNewton", kappaCP);
        scoreRemainder("trHessian", kappaLap);
        Info<< endl;
    }

    // ---- per-active-face dump (see dumpNames/dumpFields above) -------------
    {
        OFstream os(runTime.path()/"leiaTestFaceCurvatureField.csv");
        os << "x,y,z,theta,r,snGradAlpha,magSf,kappaExact";
        forAll(dumpNames, i) { os << ',' << dumpNames[i]; }
        os << nl;

        // droplet centre: the area-weighted centroid of the active faces, so
        // theta is measured about the interface itself and needs no case input
        vector cAcc(Zero);
        scalar aAcc = 0;
        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            cAcc += magSfIn[f]*Cf[f];
            aAcc += magSfIn[f];
        }
        reduce(cAcc, sumOp<vector>());
        reduce(aAcc, sumOp<scalar>());
        const vector ctr = (aAcc > 0) ? cAcc/aAcc : vector::zero;

        forAll(activeFace, f)
        {
            if (!activeFace[f]) { continue; }
            const vector d = Cf[f] - ctr;
            os  << Cf[f].x() << ',' << Cf[f].y() << ',' << Cf[f].z() << ','
                << Foam::atan2(d.y(), d.x()) << ',' << Foam::mag(d) << ','
                << snI[f] << ',' << magSfIn[f] << ',' << kappaExactAt(Cf[f]);
            forAll(dumpFields, i) { os << ',' << dumpFields[i][f]; }
            os << nl;
        }
        Info<< "wrote leiaTestFaceCurvatureField.csv ("
            << dumpNames.size() << " deliveries x " << nActive
            << " active faces)" << endl;
    }

    Info<< "face-centered curvature, " << nActive << " active faces"
        << " (foot-point unset: " << nFootFail
        << ", Gaussian fallbacks: " << nGaussFallback
        << ", stableFootPoint unset: " << nStableUnset
        << "; cut cells: " << nCutCells
        << ", active faces with no cut side: " << nNoCutSide
        << ", cut-cell foot failures: " << nCutFootFail << "):" << nl;
    for (const auto& r : faceRows)
    {
        Info<< "  " << r.model << (r.footPoint ? " +footPoint" : "")
            << "  L1/L2/Linf = " << r.L1 << " / " << r.L2 << " / " << r.Linf
            << "  (forceW L2 = " << r.L2w
            << ", zero faces = " << r.nZero << ")" << nl;
    }
    Info<< endl;

    // Representative cell size h (informational; the study uses N_CELLS):
    // sqrt(area/n) on pseudo-2D meshes, cbrt(volume/n) in 3D -- getting this
    // wrong corrupts every order fitted against DELTA_X by a factor 1.5.
    const boundBox bb(mesh.points());
    const scalar Lx = bb.max().x() - bb.min().x();
    const scalar Ly = bb.max().y() - bb.min().y();
    const scalar Lz = bb.max().z() - bb.min().z();
    const scalar dxUniform =
        (mesh.nCells() > 0)
      ? (is2D
         ? Foam::sqrt(Lx*Ly/mesh.nCells())
         : Foam::cbrt(Lx*Ly*Lz/mesh.nCells()))
      : 0;
    // refined mesh: the finest cell (see meshIsUniform above)
    const scalar dx = meshIsUniform ? dxUniform : hFinest;

    Info<< "band cells                    : " << label(nBand) << nl
        << "kappa_exact (reference)       : " << kappaRef << nl
        << "div(n) extended  L1/L2/Linf   : " << L1d << " / " << L2d << " / " << linfd
        << "   (rel L2 = " << L2d/kappaRef << ")" << nl
        << "div(n) NO extension L1/L2/Linf: " << L1n << " / " << L2n << " / " << linfn
        << "   (rel L2 = " << L2n/kappaRef << ")" << nl
        << "face-avg extended  L1/L2/Linf : " << L1f << " / " << L2f << " / " << linff
        << "   (rel L2 = " << L2f/kappaRef << ")" << nl
        << "tr(H)             L1/L2/Linf  : " << L1l << " / " << L2l << " / " << linfl
        << "   (rel L2 = " << L2l/kappaRef << ")" << nl
        << "foot-point HF     L1/L2/Linf  : " << L1p << " / " << L2p << " / " << linfp
        << "   (rel L2 = " << L2p/kappaRef << ", fallbacks = " << nFootFallback
        << ")" << nl
        << "iso-CONORMAL     L1/L2/Linf   : " << L1i << " / " << L2i << " / " << linfi
        << "   (rel L2 = " << L2i/kappaRef << ")" << nl
        << "iso-PARABOLA     L1/L2/Linf   : " << L1b << " / " << L2b << " / " << linfb
        << "   (rel L2 = " << L2b/kappaRef << ")" << nl << endl;

    if (Pstream::master())
    {
        OFstream os("leiaTestMeanCurvature.csv");
        os.precision(10);
        os << "TIME,DELTA_X,N_BAND,KAPPA_EXACT,"
              "E_L1_DIV,E_L2_DIV,E_LINF_DIV,E_L1_LAP,E_L2_LAP,E_LINF_LAP,"
              "E_L1_NOEXT,E_L2_NOEXT,E_LINF_NOEXT,"
              "E_L1_FACEAVG,E_L2_FACEAVG,E_LINF_FACEAVG,"
              "E_L1_FOOT,E_L2_FOOT,E_LINF_FOOT,N_FOOT_FALLBACK,"
              "E_L1_ISO,E_L2_ISO,E_LINF_ISO,E_L1_PARAB,E_L2_PARAB,E_LINF_PARAB" << nl;
        os << runTime.value() << ',' << dx << ',' << label(nBand) << ','
           << kappaRef << ',' << L1d << ',' << L2d << ',' << linfd << ','
           << L1l << ',' << L2l << ',' << linfl << ','
           << L1n << ',' << L2n << ',' << linfn << ','
           << L1f << ',' << L2f << ',' << linff << ',';
        // 2D-only models: sentinel-empty cells in 3D (their fields hold the
        // fallback copy of kappaNoExt there -- writing those numbers would
        // silently mislabel them).
        if (is2D)
        {
            os << L1p << ',' << L2p << ',' << linfp << ',' << nFootFallback << ','
               << L1i << ',' << L2i << ',' << linfi << ','
               << L1b << ',' << L2b << ',' << linfb << nl;
        }
        else
        {
            os << ",,," << nFootFallback << ",,,,,," << nl;
        }
    }

    // Face-centered curvature errors, tidy (one row per MODEL x FOOT_POINT),
    // for make_face_curvature_fig.py.
    if (Pstream::master())
    {
        OFstream osF("leiaTestFaceCurvature.csv");
        osF.precision(10);
        osF << "MODEL,FOOT_POINT,N_ACTIVE_FACES,DELTA_X,KAPPA_EXACT,"
               "E_L1,E_L2,E_LINF,E_L2_FORCEW,N_ZERO_FACES,N_FOOT_FAIL" << nl;
        for (const auto& r : faceRows)
        {
            osF << r.model << ',' << r.footPoint << ',' << nActive << ','
                << dx << ',' << kappaRef << ','
                << r.L1 << ',' << r.L2 << ',' << r.Linf << ','
                << r.L2w << ',' << r.nZero << ',' << nFootFail << nl;
        }
    }

    runTime.writeNow();   // write kappaDiv/kappaNoExt/kappaFaceAvg/kappaLap fields

    Info<< "End\n" << endl;
    return 0;
}


// ************************************************************************* //
