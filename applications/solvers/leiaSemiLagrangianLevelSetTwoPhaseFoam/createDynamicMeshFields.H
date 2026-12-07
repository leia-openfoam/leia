// The composition roots of the dynamic mesh (2026-12-01, the port of the AMR line of
// leiaSemiLagrangeLevelSetFoam; goal of the supervisor: dynamic AMR with Navier-Stokes
// results). Included after createTransportFields.H. On a static mesh nothing is
// built, and no statement of the time loop that reads these objects runs.
//
//   refinementBand  the cells that the mesh keeps at the finest level (family
//                   slRefinementBand, fvSolution levelSet.semiLagrangian.refinementBand).
//                   The class interfaceStencil follows the rule of the supervisor: the
//                   cells with a sign change of psi across a face and the layers of
//                   neighbours that the curvature of the balanced force reads.
//   meshTransfer    psi on the new cells with second order (family slMeshTransfer).
const bool slDynamicMesh = mesh.dynamic();
autoPtr<slMeshTransfer> meshTransfer;
autoPtr<slRefinementBand> refinementBand;
//   coarseningRule  which merges of the band the mesh may do (family slCoarseningRule,
//                   fvSolution levelSet.semiLagrangian.coarseningRule; default `always`,
//                   inert; 2026-12-04).
autoPtr<slCoarseningRule> coarseningRule;
//   farField        psi in the cells below the finest level (family slFarField, fvSolution
//                   levelSet.semiLagrangian.farField; default `transported`, inert; 2026-12-07).
autoPtr<slFarField> farField;
if (slDynamicMesh)
{
    meshTransfer = slMeshTransfer::New(mesh);
    refinementBand = slRefinementBand::New(mesh);
    coarseningRule = slCoarseningRule::New(mesh);
    farField = slFarField::New(mesh);
    Info<< "Dynamic mesh: refinementBand " << refinementBand->type()
        << ", meshTransfer " << meshTransfer->type() << nl << endl;
}
