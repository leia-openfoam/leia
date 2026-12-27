// Initialize fields for error analysis.
// phi0 (a full surfaceScalarField) is read ONLY by oscillateVelocity() on the
// reversed/oscillating path; the steady path never touches it, so only allocate
// it when oscillating (saves ~one surfaceScalarField on steady cases).
autoPtr<surfaceScalarField> phi0Ptr;
if (velocityModel->isOscillating())
{
    phi0Ptr.reset(new surfaceScalarField("phi0", phi));
}
volVectorField U0("U0", U);

// Previous-step velocity u^n reused by the semi-Lagrangian trajectory
// (updated each step; = U0 scaled by the oscillation factor at t^n).
volVectorField Uold("Uold", U);

// Trace-velocity source (levelSet.semiLagrangian.traceVelocity):
//   cellCentred   -- (default) trace with the prescribed CELL velocity.
//   projectedFlux -- trace with fvc::reconstruct(phi), the cell field of the
//                    DISCRETELY DIVERGENCE-FREE face flux. This is what
//                    Basilisk-style advection transports with. The prescribed
//                    cell velocity is only analytically solenoidal; its
//                    discrete divergence is not zero, and a semi-Lagrangian
//                    map preserves the enclosed volume exactly only when the
//                    tracing field is discretely divergence-free. The reversed
//                    vortex, whose exact answer is the initial condition, is
//                    the sharpest test of the difference.
const word slTraceVelocity
(
    static_cast<const fvSolution&>(mesh).subDict("levelSet")
        .subOrEmptyDict("semiLagrangian")
        .getOrDefault<word>("traceVelocity", "cellCentred")
);
if (slTraceVelocity != "cellCentred" && slTraceVelocity != "projectedFlux")
{
    FatalErrorInFunction
        << "levelSet.semiLagrangian.traceVelocity = '" << slTraceVelocity
        << "'. Valid: cellCentred, projectedFlux." << exit(FatalError);
}
const bool traceFromFlux = (slTraceVelocity == "projectedFlux");

// Which face flux the projectedFlux trace reconstructs (2026-09-26):
//   physical  (default) reconstruct(phi), byte-identical to every earlier run;
//   extension reconstruct(phiExt) of the selected velocityExtension model, so a
//             velocity extension enters the semi-Lagrangian trace.
// A model that acts on the trace itself does not need this switch (see extendsTrace below).
const word slTraceFlux
(
    static_cast<const fvSolution&>(mesh).subDict("levelSet")
        .subOrEmptyDict("semiLagrangian")
        .getOrDefault<word>("traceFlux", "physical")
);
if (slTraceFlux != "physical" && slTraceFlux != "extension")
{
    FatalErrorInFunction
        << "levelSet.semiLagrangian.traceFlux = '" << slTraceFlux
        << "'. Valid: physical, extension." << exit(FatalError);
}
const bool traceFluxExtension = (slTraceFlux == "extension");
if (traceFluxExtension && !traceFromFlux)
{
    FatalErrorInFunction
        << "traceFlux extension needs traceVelocity projectedFlux." << exit(FatalError);
}
autoPtr<velocityExtension> velExtPtr;
if (traceFluxExtension)
{
    velExtPtr = velocityExtension::New(mesh);
    velExtPtr->correct();
}
else if
(
    static_cast<const fvSolution&>(mesh).subDict("levelSet")
        .subOrEmptyDict("velocityExtension")
        .getOrDefault<word>("type", "none") != "none"
)
{
    velExtPtr = velocityExtension::New(mesh);
    if (!velExtPtr->actsOnTrace())
    {
        WarningInFunction
            << "levelSet.velocityExtension selects a model that acts on the flux, but"
            << " this solver uses such a model only with levelSet.semiLagrangian.traceFlux"
            << " extension: the model does NOT enter this run." << nl << endl;
        velExtPtr.clear();
    }
}
// A model that acts on the trace itself (velocityExtension::extendTrace, as in the
// two-phase solver) gets the pair of trace velocities of every advection (2026-12-27,
// STATUS 11.49 item 97). Without such a model nothing changes.
const bool extendsTrace = (velExtPtr && velExtPtr->actsOnTrace());
autoPtr<volVectorField> UtracePtr;
autoPtr<volVectorField> UtraceOldPtr;
if (traceFromFlux)
{
    Info<< "SL trace velocity: reconstruct(phi) -- divergence-free face flux"
        << nl << endl;
    UtracePtr.reset(new volVectorField("Utrace", fvc::reconstruct(phi)));
    UtraceOldPtr.reset(new volVectorField("UtraceOld", UtracePtr()));
}

// Use psiEnd if present as field, otherwise copy psi
volScalarField psi0
(
    IOobject
    (
        "psiEnd",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    psi
);

// Use alphaEnd if present as field, otherwise copy alpha
volScalarField alpha0
(
    IOobject
    (
        "alphaEnd",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    alpha
);


// Say which reference the error metrics use (2026-09-29): psiEnd/alphaEnd when the case has
// them, otherwise the initial fields, which is right only for a flow that returns. The silent
// fallback hid a reversed translation for four weeks (STATUS 11.19). Every rank computes the
// sum (a collective), the master prints; the CSVs do not change.
{
    const scalar refDiff = gSumMag(psi0.primitiveField() - psi.primitiveField());
    Info<< "Error reference: "
        << (characteristicReference
            ? "characteristic (the exact field at the report time)"
            : refDiff > 0
            ? "psiEnd/alphaEnd (the exact end state of the case)"
            : "the initial fields (valid only for a flow that returns to its start)")
        << nl << endl;
}

// Open error file for output
OFstream errorFile("leiaSemiLagrangeLevelSetFoam.csv");

// CSV Header (same columns as leiaLevelSetFoam.csv for direct comparison)
errorFile << Foam::advectionErrorsCsvHeader();

#include "CourantNo.H"

// Report initial errors
reportErrors(errorFile, psi, psi0, alpha, alpha0, phi, CoNum);
