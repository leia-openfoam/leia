/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.
Class
    Foam::movingClosestPointTraceTwoPass

Description
    movingClosestPointTrace as a predictor and corrector: in the second pass
    of a step the velocity of the new time level is sampled at the points of
    the PREDICTED interface (STATUS.md 11.53 item 10, 2026-12-31). NOT the
    default.

    WHY. movingClosestPointTrace samples the velocity of the new time level
    at the old interface point of the cell moved along the normal,
    p + dt (u.n) n. The interface point of a FIXED cell on the new interface
    is another point: with the material image q = p + dt u(p), the new
    normal n' and the curvature tensor K of the interface it is
        p' = q + (I + d K)^-1 (I - n'n') (x - q) + O(dt^2),
    d the distance of the cell x from the interface. The difference to
    p + dt (u.n) n is of first order in dt and grows with d (for a sphere of
    radius R: dt V_t d/(R + d) plus the turn of the normal). Where the
    velocity varies along the interface, the transport velocity of the cell
    then has an error of first order in dt. MEASURED: rigid rotation at
    N = 32, shape error 4.99e-3 against 4.65e-5 without the extension, and
    2.55e-3 against 1.16e-5 with half the time step (ratios 1.96 and 4.00);
    the translation is exact, because its velocity is uniform.

    HOW. No formula for p': the locator finds it.
      pass 1 (predictor): movingClosestPointTrace as it is. The solver
              advects psi^n to a predicted psi*.
      pass 2 (corrector): the solver calls newLevelSet(psi*), restores psi^n
              and calls extendTrace again. The locator searches the interface
              points of psi*, and the velocity of the new time level is
              sampled THERE. The old slot keeps the velocity of the old time
              level at the points of psi^n. The semi-Lagrangian step then
              advects psi^n again with the two slots (its trapezoidal path).
    The interface of psi* has an error of second order in dt (the first
    order error of pass 1 vanishes at the interface, d = 0), so the sampled
    velocity is of second order in every cell. For a rigid motion psi* is
    the rigidly moved level set up to the error of the transport, so the
    points are those of the exact new interface: no term is dropped.

    The kinematic solver reads nTracePasses() = 2 and makes the second pass.
    The two-phase solver has outer iterations of its own and calls
    newLevelSet() in each of them after the first: with this model each of
    those passes samples at the interface of the iteration before.

    COST: a second search of the locator in a step, and in the kinematic
    solver a second advection.

    Dictionary: that of movingClosestPointTrace, with
        velocityExtension { type movingClosestPointTraceTwoPass; ... }

SourceFiles
    movingClosestPointTraceTwoPass.C

\*---------------------------------------------------------------------------*/

#ifndef movingClosestPointTraceTwoPass_H
#define movingClosestPointTraceTwoPass_H

#include "movingClosestPointTrace.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class movingClosestPointTraceTwoPass
:
    public movingClosestPointTrace
{
public:

    TypeName("movingClosestPointTraceTwoPass");

    movingClosestPointTraceTwoPass(const fvMesh& mesh);

    virtual ~movingClosestPointTraceTwoPass() = default;

    virtual label nTracePasses() const { return 2; }

    virtual void extendTrace
    (
        const volScalarField& psi,
        const volVectorField& Unew,
        const volVectorField& Uold,
        tmp<volVectorField>& tUnew,
        tmp<volVectorField>& tUold
    );
};

} // End namespace Foam

#endif

// ************************************************************************* //
