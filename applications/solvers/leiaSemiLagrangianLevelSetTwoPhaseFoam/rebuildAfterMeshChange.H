// After a topology change of the mesh (refinement, unrefinement, redistribution).
// Included by the solver inside `if (slDynamicMesh && mesh.topoChanging())`, in the
// first PIMPLE iteration of a step, before the interface step. Every field holds the
// state of the old time level with the values that the mesh gave it.
//
// What the mesh maps without help: every registered field (velocity, pressure, phase
// indicator, density, face fractions, trace velocities, their old-time levels). The
// band keeps every cell that changes its level outside the layers that the interface
// reads, so the phase indicator, the density and the face fractions are 0 or 1, or a
// phase value, in those cells, and their mapping is exact. The mesh maps the velocity
// and the pressure with first order in the refined cells; step 0 below replaces the
// velocity by the quadratic, conservative transfer, and the pressure keeps the map of
// the mesh. correctPhi.H of the solver makes the flux divergence-free on the new faces.
{
    // Fill the direction caches of the mesh on EVERY rank now. OpenFOAM clears them at
    // a topology change, and their computation (polyMesh::calcDirections) reduces over
    // all ranks; code that reads them only in band cells (the plane fit of the phase
    // indicator, mesh.geometricD()) then calls the reduction on the ranks with band
    // cells only. MEASURED 2026-12-01: the adapted droplet at N = 104 on 16 ranks hung in
    // the first phase indicator after the initial adaptation (8 ranks without band
    // cells); 4 ranks, all with band cells, passed. The values do not change.
    (void)mesh.geometricD();
    (void)mesh.solutionD();

    // 0. The velocity and its old time levels on the new mesh: the quadratic fit of
    //    each component, conservative (the mean of the children is the parent value;
    //    slQuadraticFitMeshTransfer). Then the face velocity Uf and its old levels on
    //    every face of a corrected cell from the corrected cell values, so that the
    //    ddt correction reads no flux of the old mesh there. correctPhi.H of the solver
    //    then makes phi = Sf & Uf divergence-free on the new faces.
    meshTransfer->applyAverage(U);
    {
        const boolList& changed = meshTransfer->changedCells();
        if (Uf.valid() && changed.size() == mesh.nCells())
        {
            boolList nbrChanged;
            syncTools::swapBoundaryCellList(mesh, changed, nbrChanged);
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            surfaceVectorField* ufLevel = &Uf();
            const volVectorField* uLevel = &U;
            const label nLevels = 1 + min(Uf().nOldTimes(), U.nOldTimes());
            for (label k = 0; k < nLevels; ++k)
            {
                const surfaceVectorField uI(fvc::interpolate(*uLevel));
                vectorField& ufI = ufLevel->primitiveFieldRef();
                forAll(own, f)
                {
                    if (changed[own[f]] || changed[nei[f]]) { ufI[f] = uI[f]; }
                }
                auto& ufB = ufLevel->boundaryFieldRef();
                forAll(ufB, patchi)
                {
                    const fvPatch& pp = mesh.boundary()[patchi];
                    const labelUList& fc = pp.faceCells();
                    forAll(fc, i)
                    {
                        const label bf = pp.start() + i - mesh.nInternalFaces();
                        const bool nbr = pp.coupled() && nbrChanged[bf];
                        if (changed[fc[i]] || nbr)
                        {
                            ufB[patchi][i] = uI.boundaryField()[patchi][i];
                        }
                    }
                }
                if (k + 1 < nLevels)
                {
                    ufLevel = &ufLevel->oldTime();
                    uLevel = &uLevel->oldTime();
                }
            }
        }
    }

    // 1. psi on the new mesh, second order.
    meshTransfer->apply(psi);

    // 2. Every object that is built for one mesh is constructed again. Each autoPtr
    //    is cleared FIRST: two objects must not register a field of the same name.
    //    The stencil object of OpenFOAM is deleted by the topology change, so the
    //    old reconstruction must not be used again. Order: the narrow band before
    //    the phase indicator and the source (they hold a reference to its field).
    meshTransfer.clear();
    slAdv.clear();
    slVelExt.clear();
    fSigma.clear();
    source.clear();
    phaseInd.clear();
    narrowBand.clear();

    narrowBand = Foam::narrowBand::New(mesh, psi);
    narrowBand->calc();
    phaseInd = phaseIndicator::New(mesh);
    source = sdplsSource::New(mesh);
    slAdv = slAdvection::New(mesh);
    slVelExt = velocityExtension::New(mesh);
    fSigma = surfaceTensionForce::New(mesh);
    meshTransfer = slMeshTransfer::New(mesh);

    // 3. The reference cell of the pressure is a cell label.
    setRefCell(p, p_rgh, pimple.dict(), pRefCell, pRefValue);

    Info<< "Mesh changed: " << returnReduce(mesh.nCells(), sumOp<label>())
        << " cells; the interface objects are built again" << nl << endl;
}
