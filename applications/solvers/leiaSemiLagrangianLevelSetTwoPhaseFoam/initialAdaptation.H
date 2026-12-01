// The initial adaptation of a dynamic mesh, BEFORE any field of the solver exists.
// Included by the solver after createDyMControls.H. A static mesh (no
// constant/dynamicMeshDict, or `dynamicFvMesh staticFvMesh`) does not enter the block,
// and a restart (time index above zero) does not either.
//
// The case starts on the coarse mesh with the fields of the pre-processing. The block
// reads every cell field of the start time, so that the mesh maps them. The mesh
// refines one level per update and updates once per time index. So the time INDEX is
// advanced without a change of the time VALUE, the band is computed, the mesh is
// updated, and psi is set again from the exact profile on the new mesh, until an
// update changes nothing. The block then writes the mesh and the fields at the start
// time and releases the fields. The solver reads them from there and builds its start
// state (phase indicator, density, curvature, initial pressure) on the adapted mesh
// with the same statements as on a static mesh.
//
// psi comes from the exact profile and the phase indicator is computed from psi on the
// adapted mesh. A uniform start field (velocity, pressure) is mapped exactly. A start
// field that is not uniform is mapped with first order in the refined cells.
if (mesh.dynamic() && runTime.timeIndex() == 0)
{
    const label startTimeIndex = runTime.timeIndex();

    IOobjectList startObjects(mesh, runTime.timeName());
    PtrList<volScalarField> startScalarFields;
    ReadFields(mesh, startObjects, startScalarFields);
    PtrList<volVectorField> startVectorFields;
    ReadFields(mesh, startObjects, startVectorFields);

    if (!mesh.foundObject<volScalarField>("psi"))
    {
        FatalErrorInFunction
            << "the initial adaptation needs the level set psi at time "
            << runTime.timeName() << exit(FatalError);
    }
    volScalarField& psiStart = mesh.lookupObjectRef<volScalarField>("psi");

    const dictionary& lsStartDict = mesh.solutionDict().subDict("levelSet");
    const dictionary& surfStartDict = lsStartDict.subDict("implicitSurface");
    autoPtr<implicitSurface> startSurface =
        implicitSurface::New(surfStartDict.get<word>("type"), surfStartDict);
    autoPtr<profile> startProfile = profile::New(mesh, startSurface.ref());
    autoPtr<slRefinementBand> startBand = slRefinementBand::New(mesh);

    // The mesh refines only at a time index that is a multiple of refineInterval of
    // constant/dynamicMeshDict (default 1): each pass advances the index to the next
    // multiple.
    const label adaptInterval = max
    (
        label(1),
        IOdictionary
        (
            IOobject
            (
                "dynamicMeshDict",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        ).getOrDefault<label>("refineInterval", 1)
    );

    const label maxPasses = 8;
    label pass = 0;
    for (; pass < maxPasses; ++pass)
    {
        runTime.setTime
        (
            runTime.value(),
            (runTime.timeIndex()/adaptInterval + 1)*adaptInterval
        );
        startBand->calc(psiStart);
        mesh.update();
        // Fill the direction caches of the mesh on EVERY rank now. OpenFOAM clears them at
        // a topology change, and their computation (polyMesh::calcDirections) reduces over
        // all ranks; code that reads them only in band cells (the plane fit of the phase
        // indicator, mesh.geometricD()) then calls the reduction on the ranks with band
        // cells only. MEASURED 2026-12-01: the adapted droplet at N = 104 on 16 ranks hung in
        // the first phase indicator after the initial adaptation (8 ranks without band
        // cells); 4 ranks, all with band cells, passed. The values do not change.
        (void)mesh.geometricD();
        (void)mesh.solutionD();
        if (!mesh.topoChanging()) { break; }

        // The exact start field on the new mesh replaces the mapped one.
        const vectorField& Cc = mesh.C();
        scalarField& psiCells = psiStart.primitiveFieldRef();
        forAll(psiCells, c) { psiCells[c] = startProfile->value(Cc[c]); }
        psiStart.correctBoundaryConditions();
    }
    if (pass == maxPasses)
    {
        FatalErrorInFunction
            << "the initial adaptation did not settle in " << maxPasses
            << " mesh updates" << exit(FatalError);
    }

    Info<< "Initial adaptation: " << pass << " mesh update(s), "
        << returnReduce(mesh.nCells(), sumOp<label>()) << " cells" << nl << endl;

    if (pass > 0)
    {
        // The phase indicator of the start state, from psi on the adapted mesh, with
        // the narrow band and the phase indicator model of the solver. The solver
        // builds its start density from the phase indicator FILE (createFields.H)
        // before it computes the phase indicator again. The mapped file holds the
        // values of the coarse cells in their children, which are wrong by O(1) at the
        // interface. MEASURED 2026-12-01 without this block: the translating droplet
        // (0.05 m/s) has a velocity disturbance of 13 m/s at step 2; the droplet at
        // rest shows nothing, because the error enters with ddt(rho) U.
        {
            const IOdictionary startTransport
            (
                IOobject
                (
                    "transportProperties",
                    runTime.constant(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );
            const wordList startPhases(startTransport.lookup("phases"));
            const word alphaStartName("alpha." + startPhases[0]);
            if (!mesh.foundObject<volScalarField>(alphaStartName))
            {
                FatalErrorInFunction
                    << "the initial adaptation needs the phase indicator "
                    << alphaStartName << " at time " << runTime.timeName()
                    << exit(FatalError);
            }
            volScalarField& alphaStart =
                mesh.lookupObjectRef<volScalarField>(alphaStartName);
            autoPtr<Foam::narrowBand> startNarrowBand =
                Foam::narrowBand::New(mesh, psiStart);
            startNarrowBand->calc();
            autoPtr<phaseIndicator> startPhaseInd = phaseIndicator::New(mesh);
            startPhaseInd->calcPhaseIndicator(alphaStart, psiStart);
            alphaStart.correctBoundaryConditions();
        }

        // The mesh and every field at the start time. The solver reads them below;
        // nothing of this block stays registered.
        runTime.writeNow();
    }

    // The time index back to the start. The passes advanced it (the mesh updates once
    // per time index), and OpenFOAM's backward scheme takes its start-up Euler step only
    // while timeIndex < 2: without this the first step of a dynamic run was a BDF2 step
    // with both old levels equal to the start state. MEASURED 2026-12-01
    // (config/slAmr/twoPhaseAmrNullFields3D.yaml, debug build): the momentum diagonal of
    // step 1 differed by the factor 1.47 (sum of rAU 0.3456 static, 0.2349 dynamic), and
    // the largest velocity of the droplet at rest by -29.5 % at step 1 and +0.6 % at
    // step 70 (twoPhaseAmrCorrectPhi3D, twoPhaseAmrNullCause3D). Needs blastAMR with an
    // update test per distinct time index (adaptiveFvMesh::firstUpdate, 2026-12-01).
    runTime.setTime(runTime.value(), startTimeIndex);
}
