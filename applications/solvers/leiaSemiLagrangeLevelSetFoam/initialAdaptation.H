// The initial adaptation of a dynamic mesh, before the first time step. Included by
// the solver after errorCalculation.H, inside `if (dynamicMesh)`.
//
// The case starts on the coarse mesh with psi from leiaSetFields. The mesh refines one
// level per update and updates once per time index. So the time INDEX is advanced
// without a change of the time VALUE, the mesh is updated, and psi is set again from
// the exact profile on the new mesh, until an update changes nothing. The run then
// starts with the exact initial field on the adapted mesh. No function object runs
// here, and nothing is written.
{
    // The mesh refines only at a time index that is a multiple of refineInterval of
    // constant/dynamicMeshDict (default 1). So each pass advances the index to the next
    // multiple; with the interval 1 this is the next index, as before 2026-12-01.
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
        refinementBand->calc(psi);
        coarseningRule->apply(psi, refinementBand->bandRef());
        meshTransfer->store(psi);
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

        #include "rebuildAfterMeshChange.H"

        // The exact initial field on the new mesh replaces the transferred one.
        const vectorField& Cc = mesh.C();
        scalarField& p = psi.primitiveFieldRef();
        forAll(p, c) { p[c] = referenceProfile->value(Cc[c]); }
        psi.correctBoundaryConditions();
        narrowBand->calc();
    }
    if (pass == maxPasses)
    {
        FatalErrorInFunction
            << "the initial adaptation did not settle in " << maxPasses
            << " mesh updates" << exit(FatalError);
    }
    phaseInd->calcPhaseIndicator(alpha, psi);
    Info<< "Initial adaptation: " << pass << " mesh update(s), "
        << returnReduce(mesh.nCells(), sumOp<label>()) << " cells" << nl << endl;
}
