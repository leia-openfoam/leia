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
// The band keeps every cell that changes its level outside the layers that the
// interface and the surface tension force read. A uniform start field (velocity,
// pressure) is mapped exactly. A start field that is not uniform is mapped with first
// order in the refined cells.
if (mesh.dynamic() && runTime.timeIndex() == 0)
{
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
        // The mesh and every mapped field at the start time. The solver reads them
        // below; nothing of this block stays registered.
        runTime.writeNow();
    }
}
