// The flux correction after a change of the mesh, with the face coefficient
// of the family pressureFaceCoefficient (2026-12-26). This file replaces
// correctPhi.H of interFoam, which holds fvc::interpolate(rAU()) and is the
// default model of the family: with the default this file is the same
// expression. The Eulerian solver finds this file in its own folder, the
// semi-Lagrangian solver through its first include path.
//
// initCorrectPhi.H of interFoam still includes interFoam's own file (a quoted
// include is searched first in the folder of the including file). There rAU
// is the uniform start value 1, and every model of the family returns a
// uniform coefficient for a uniform rAU.
CorrectPhi
(
    U,
    phi,
    p_rgh,
    surfaceScalarField("rAUf", pFaceCoeff->rAUf(rAU())),
    geometricZeroField(),
    pimple
);

#include "continuityErrs.H"
