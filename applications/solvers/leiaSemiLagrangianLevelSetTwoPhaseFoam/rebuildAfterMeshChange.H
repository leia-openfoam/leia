// After a topology change of the mesh (refinement, unrefinement, redistribution).
// Included by the solver inside `if (slDynamicMesh && mesh.topoChanging())`, in the
// first PIMPLE iteration of a step, before the interface step. Every field holds the
// state of the old time level with the values that the mesh gave it.
//
// What the mesh maps without help: every registered field (velocity, pressure, phase
// indicator, density, face fractions, trace velocities, their old-time levels). The
// band keeps every cell that changes its level outside the layers that the interface
// reads, so the phase indicator, the density and the face fractions are 0 or 1, or a
// phase value, in those cells, and their mapping is exact. The velocity and the
// pressure are mapped with first order in the refined cells; correctPhi.H of the
// solver makes the flux divergence-free on the new faces.
{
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
