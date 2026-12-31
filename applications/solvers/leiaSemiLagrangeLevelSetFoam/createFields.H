// Signed distance / level set
Info<< "Reading field psi\n" << endl;
volScalarField psi
(
    IOobject
    (
        "psi",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Phase-indicator
Info<< "Reading field alpha\n" << endl;
volScalarField alpha
(
    IOobject
    (
        "alpha",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Volumetric flux (used only for the convective Courant number report /
// adjustTimeStep; the semi-Lagrangian update advects with the cell velocity U).
Info<< "Reading field phi\n" << endl;
surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar ("phi", dimVolume / dimTime, 0)
);

// Velocity (the advecting field; semi-Lagrangian trajectories use it directly)
Info<< "Initializing field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("U", dimVelocity, vector(0,0,0))
);

// Level Set narrowBand model
autoPtr<narrowBand> narrowBand = narrowBand::New(mesh, psi);
narrowBand->calc();
narrowBand->write();

// Level Set phase-indicator model
autoPtr<phaseIndicator> phaseInd = phaseIndicator::New(mesh);
phaseInd->calcPhaseIndicator(alpha, psi);
alpha.write();

// Advection velocity model (prescribed verification velocity)
autoPtr<velocityModel> velocityModel = velocityModel::New(mesh);

velocityModel->setVolumetricFlux(phi);
phi.write();

velocityModel->setVelocity(U);
U.write();

// Semi-Lagrangian advection engine (reconstruction selected from
// levelSet.semiLagrangian.reconstruction; default quadraticWeightedLeastSquares).
autoPtr<slAdvection> slAdv = slAdvection::New(mesh);

// ---- dynamic mesh (AMR line, STATUS 11.44) -------------------------------------
// Nothing below changes a run on a static mesh: `none` is the inert transfer, and
// the band and the reference profile are built for a dynamic mesh only.
const bool dynamicMesh = mesh.dynamic();
autoPtr<slMeshTransfer> meshTransfer = slMeshTransfer::New(mesh);
autoPtr<slRefinementBand> refinementBand;
// The coarsening rule (2026-12-04): which merges of the band the mesh may do.
// Default `always` blocks no merge (inert).
autoPtr<slCoarseningRule> coarseningRule;
// psi in the cells below the finest level (2026-12-07). Default `transported` (inert).
autoPtr<slFarField> farField;
// The exact reference of the error metrics on the PRESENT mesh: the profile of
// the implicit surface, evaluated at x for a flow that returns and at x - U T for
// `endReference translate` (the one-way translation). On a static mesh the
// reference fields psiEnd/alphaEnd of the pre-processing are used, as before.
autoPtr<implicitSurface> referenceSurface;
autoPtr<profile> referenceProfile;
vector referenceShift(Zero);
// `endReference characteristic` (2026-12-01): the reference of the error metrics is
// the EXACT field at the present time, psi_0 at the foot of the characteristic
// through the cell centre (characteristicReference.H). It holds at every time of a
// prescribed flow, also at T/2 of a reversed flow, on a static and on a dynamic mesh.
// The default `none` is unchanged: a static mesh then never builds the profile.
const bool characteristicReference
(
    mesh.solutionDict().getOrDefault<word>("endReference", "none") == "characteristic"
);
if (characteristicReference && !dynamicMesh)
{
    const dictionary& lsDict = mesh.solutionDict().subDict("levelSet");
    const dictionary& surfDict = lsDict.subDict("implicitSurface");
    referenceSurface = implicitSurface::New(surfDict.get<word>("type"), surfDict);
    referenceProfile = profile::New(mesh, referenceSurface.ref());
    Info<< "Error reference: characteristic (the exact field at the report time)"
        << nl << endl;
}
// The far field family has its composition root on a static mesh too (2026-12-31,
// STATUS 11.54): `interfaceBandRebuild` rebuilds psi outside a band of cell layers.
// The default `transported` does nothing.
farField = slFarField::New(mesh);
if (dynamicMesh)
{
    refinementBand = slRefinementBand::New(mesh);   // default `interface` (inert)
    coarseningRule = slCoarseningRule::New(mesh);   // default `always` (inert)
    const dictionary& lsDict = mesh.solutionDict().subDict("levelSet");
    const dictionary& surfDict = lsDict.subDict("implicitSurface");
    referenceSurface = implicitSurface::New(surfDict.get<word>("type"), surfDict);
    referenceProfile = profile::New(mesh, referenceSurface.ref());
    const word endReference
    (
        mesh.solutionDict().getOrDefault<word>("endReference", "none")
    );
    if (endReference == "translate")
    {
        referenceShift =
            mesh.solutionDict().subDict("velocityModel").get<vector>("velocity")
           *runTime.endTime().value();
    }
    else if (endReference != "none" && endReference != "characteristic")
    {
        FatalErrorInFunction
            << "endReference " << endReference << ": none | translate | characteristic"
            << exit(FatalError);
    }
    Info<< "Dynamic mesh: meshTransfer " << meshTransfer->type()
        << ", reference shift " << referenceShift << nl << endl;
}

// ---- oracle (DIAGNOSTIC of the AMR line, 2026-12-05, STATUS 11.47 U9) ---------------
// fvSolution `oracle none | belowFinest | newCells | belowFinestAndNewCells`, default
// none (nothing below runs). It replaces psi by the EXACT field of the prescribed flow
// (psi_0 at the foot of the characteristic through the cell centre, as in
// referenceOnPresentMesh.H) in a set of cells, to locate the source of an error:
//   belowFinest  every cell below the finest level, after each transport step and
//                after each mesh change (the coarse region carries no error);
//   newCells     every newly refined cell, after a mesh change (exact prolongation).
// Never a method: it needs the exact solution. A dynamic mesh only.
const word oracle(mesh.solutionDict().getOrDefault<word>("oracle", "none"));
const bool oracleBelowFinest =
    (oracle == "belowFinest" || oracle == "belowFinestAndNewCells");
const bool oracleNewCells =
    (oracle == "newCells" || oracle == "belowFinestAndNewCells");
if (oracle != "none" && !oracleBelowFinest && !oracleNewCells)
{
    FatalErrorInFunction
        << "oracle " << oracle
        << ": none | belowFinest | newCells | belowFinestAndNewCells"
        << exit(FatalError);
}
if (oracle != "none" && !dynamicMesh)
{
    FatalErrorInFunction
        << "oracle " << oracle << " needs a dynamic mesh" << exit(FatalError);
}
// The cell level before a mesh update, mapped by the mesh (a child gets the level
// of its parent): a cell whose mapped level is below its present level is new.
autoPtr<volScalarField> oracleLevelPtr;
if (oracleNewCells)
{
    oracleLevelPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                "oracleLevel",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                true
            ),
            mesh,
            dimensionedScalar(dimless, Zero),
            "zeroGradient"
        )
    );
}
if (oracle != "none")
{
    Info<< "ORACLE (diagnostic): psi is replaced by the exact field, mode " << oracle
        << nl << endl;
}
// The exact psi at the point x at the present time.
auto oracleExactPsi = [&](const vector& x) -> scalar
{
    const scalar tauRef = velocityModel->tau();
    const scalar sRef =
        velocityModel->isOscillating()
      ? (tauRef/constant::mathematical::pi)
       *Foam::sin(constant::mathematical::pi*runTime.value()/tauRef)
      : runTime.value();
    const label nRef = max(label(1), label(std::ceil(mag(sRef)/0.005)));
    const scalar ds = -sRef/nRef;
    vector X(velocityModel->toFlowFrame(x, runTime.value()));
    for (label i = 0; i < nRef; ++i)
    {
        const vector k1(velocityModel->velocity(X));
        const vector k2(velocityModel->velocity(X + 0.5*ds*k1));
        const vector k3(velocityModel->velocity(X + 0.5*ds*k2));
        const vector k4(velocityModel->velocity(X + ds*k3));
        X += (ds/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
    }
    return referenceProfile->value(X);
};
// Apply the oracle. newCells = true: after a mesh change (also the new cells).
auto applyOracle = [&](const bool afterMeshChange)
{
    if (oracle == "none" || (!afterMeshChange && !oracleBelowFinest)) { return; }
    const labelList& cl = mesh.lookupObject<labelIOList>("cellLevel");
    const label finest = returnReduce(cl.size() ? max(cl) : label(0), maxOp<label>());
    const vectorField& Cc = mesh.C();
    scalarField& p = psi.primitiveFieldRef();
    label nBelow = 0, nNew = 0;
    forAll(p, c)
    {
        if (oracleBelowFinest && cl[c] < finest)
        {
            p[c] = oracleExactPsi(Cc[c]);
            ++nBelow;
        }
        else if
        (
            afterMeshChange && oracleNewCells
         && oracleLevelPtr()[c] < scalar(cl[c]) - 0.5
        )
        {
            p[c] = oracleExactPsi(Cc[c]);
            ++nNew;
        }
    }
    psi.correctBoundaryConditions();
    reduce(nBelow, sumOp<label>());
    reduce(nNew, sumOp<label>());
    Info<< "oracle: exact psi in " << nBelow << " cells below the finest level and "
        << nNew << " new cells" << endl;
};
