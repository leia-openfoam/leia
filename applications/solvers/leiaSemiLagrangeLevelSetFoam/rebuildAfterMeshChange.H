// After a topology change of the mesh (refinement, unrefinement, redistribution).
// psi holds psi^n with the values that the mesh gave it. Included by the solver
// inside `if (dynamicMesh && mesh.topoChanging())`.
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

    // 1. psi on the new mesh, second order.
    meshTransfer->apply(psi);

    // 2. Every object that is built for one mesh is constructed again. Each
    //    autoPtr is cleared FIRST: two objects must not register a field of the
    //    same name. The stencil object of OpenFOAM is deleted by the topology
    //    change, so the old reconstruction must not be used again.
    meshTransfer.clear();
    slAdv.clear();
    narrowBand.clear();
    phaseInd.clear();
    velocityModel.clear();

    velocityModel = Foam::velocityModel::New(mesh);
    // The prescribed flux and velocity, exact on the new mesh (not mapped values).
    // The step rescales them to t^{n+1} from U0 and phi0 as on a static mesh.
    velocityModel->setVolumetricFlux(phi);
    velocityModel->setVelocity(U);
    U0 == U;
    Uold == U;
    if (phi0Ptr.valid())
    {
        phi0Ptr.reset(new surfaceScalarField("phi0", phi));
    }
    // The flux and the velocity at the present time t^{n+1}, as on a static mesh
    // at this point of the step. Until 2026-12-01 they kept the base amplitude
    // here, and the time step of a reversed flow on a dynamic mesh came from the
    // base flux: it stayed at its first value instead of following
    // Co = maxCo (MEASURED: 1520 steps against 1046 of the uniform mesh,
    // deformation flow, finest cell 1/64; deltaT constant in the log).
    if (velocityModel->isOscillating())
    {
        velocityModel->oscillateVelocity(U, U0, phi, phi0Ptr(), runTime);
    }
    if (traceFluxExtension)
    {
        velExtPtr.clear();
        velExtPtr = velocityExtension::New(mesh);
        velExtPtr->correct();
    }
    else if (extendsTrace)
    {
        velExtPtr.clear();
        velExtPtr = velocityExtension::New(mesh);
    }
    if (traceFromFlux)
    {
        UtracePtr.reset(new volVectorField("Utrace", fvc::reconstruct(phi)));
        UtraceOldPtr.reset(new volVectorField("UtraceOld", UtracePtr()));
    }

    narrowBand = Foam::narrowBand::New(mesh, psi);
    narrowBand->calc();
    phaseInd = phaseIndicator::New(mesh);
    slAdv = slAdvection::New(mesh);
    meshTransfer = slMeshTransfer::New(mesh);

    Info<< "Mesh changed: " << returnReduce(mesh.nCells(), sumOp<label>())
        << " cells; the semi-Lagrangian objects are built again" << nl << endl;
}
