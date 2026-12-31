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
    Foam::movingClosestPointTrace

Description
    closestPointTrace with each velocity taken at the interface of its own
    time (STATUS 11.49 item 104, 2026-12-27). NOT the default.

    closestPointTrace samples u^n and u^{n+1} at the closest point p of
    psi^n. The interface of t^{n+1} is dt (u.n) n away from p, so u^{n+1} is
    read off the interface, and the foot has the normal error
    dt^2/2 (u.n) d(u.n)/dn in every step: first order in time. It changes the
    volume of a body whose shape changes; a translation does not show it.

    Here the old slot is u^n at p, and the new slot is the new velocity at
    p + dt (u^n(p).n) n, the point of the new interface to second order. No
    second search. In the later outer iterations of a step
      - the old slot is that of the first iteration: psi^n and u^n are the
        same, and the flux and the face fractions then belong to t^{n+1};
      - the sampler gets the level set of the iteration before, to which the
        flux and the face fractions belong (newLevelSet).

    The dictionary is that of closestPointTrace.

SourceFiles
    movingClosestPointTrace.C

\*---------------------------------------------------------------------------*/

#ifndef movingClosestPointTrace_H
#define movingClosestPointTrace_H

#include "closestPointTrace.H"

namespace Foam
{

class movingClosestPointTrace
:
    public closestPointTrace
{
protected:

    //- The level set of the outer iteration before; empty in the first one
    autoPtr<volScalarField> psiNew_;

    //- The old slot and the sample points of the new slot of this step
    autoPtr<volVectorField> UoldExt_;
    pointField newPoints_;
    boolList oldFound_;

    //- U at the given points in the cells of the locator; U elsewhere
    tmp<volVectorField> extendAt
    (
        const word& name,
        const volVectorField& U,
        const pointField& points,
        boolList& found
    );


public:

    TypeName("movingClosestPointTrace");

    movingClosestPointTrace(const fvMesh& mesh);

    virtual ~movingClosestPointTrace() = default;

    virtual void newLevelSet(const volScalarField& psiNew);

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
