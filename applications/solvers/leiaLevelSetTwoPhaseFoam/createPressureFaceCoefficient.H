// Composition root of the family pressureFaceCoefficient (STATUS 11.49 item 76,
// 2026-12-26): the face coefficient rAUf of the pressure equation and the cell
// velocity that belongs to it. The default model is the form of interFoam and
// leaves pEqn.H unchanged bit for bit. Shared by the Eulerian and the
// semi-Lagrangian two-phase solver, as pEqn.H is. The models hold no field, so
// nothing is rebuilt after a mesh change.
autoPtr<pressureFaceCoefficient> pFaceCoeff
(
    pressureFaceCoefficient::New(mesh)
);
