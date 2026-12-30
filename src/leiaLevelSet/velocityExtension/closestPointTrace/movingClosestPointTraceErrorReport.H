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
    Foam::movingClosestPointTraceErrorReport

Description
    movingClosestPointTraceJumpReport with a table of errors against the
    EXACT extended velocity of a prescribed flow (STATUS.md 11.52 item 9,
    2026-12-30). A DIAGNOSTIC, NOT the default, a sphere only. The velocities
    are those of movingClosestPointTrace in every bit.

    REQUIREMENT of the supervisor (2026-12-30): "The extension must be wide
    enough so that fvc::reconstruct of it's flux works." fvc::reconstruct is
    second order only for a field that is C1 over a cell and its face
    neighbours (SAAMPLE, Tolle, Bothe, Maric, Comput. Fluids 2020, Eq. 31 and
    Section 4.2).

    THE EXACT EXTENDED VELOCITY of a point x at the time t^n is the
    prescribed velocity at the closest point of the exact interface,
    u_e(x) = u(p_e(x), t^n); p_e from exactFlowInterfaceMarkers.

    THE TABLE, every `errorInterval` steps and in the first step, for the old
    slot (t^n), by the layer k = round(s/h) of a cell, s the signed distance
    of its centre to the exact interface (negative in the liquid), h the cell
    size, |k| <= 12. L1 (mean) and L2 (root mean square) of the size of the
    difference:

      R  fvc::reconstruct of the prescribed flux against the prescribed
         velocity at the cell centre (the reconstruction that the code does);
      S  the sample of this reconstructed field at p_e against u_e (the
         route of the code with exact points);
      C  the extended velocity of the run against u_e (the route of the code
         with its own points);
      F  fvc::reconstruct of the flux u_e(x_f).S_f of the exact extended
         velocity against u_e at the cell centre. NOT a route of this model:
         the transport does not use it. It measures what a reconstruction of
         an extended flux would give;
      G  the least-squares cell gradient of the foot integrator
         taylorCellGradient for the field u_e of the cell centres against the
         gradient of u_e from central differences over h/2 (the operator of
         the code that differentiates the extended velocity).

    THE REFERENCE is exactFlowInterfaceMarkers with `secondOrder true` and
    400000 markers. The first-order point of that class has the error
    d kappa s, which was as large as the errors F and G of this table
    (MEASURED, STATUS.md 11.52 item 9).

    Dictionary: that of movingClosestPointTraceJumpReport, and
        errorInterval   50;
        errorReference  { markers 400000; secondOrder true; }

SourceFiles
    movingClosestPointTraceErrorReport.C

\*---------------------------------------------------------------------------*/

#ifndef movingClosestPointTraceErrorReport_H
#define movingClosestPointTraceErrorReport_H

#include "movingClosestPointTraceJumpReport.H"
#include "exactFlowInterfaceMarkersLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class movingClosestPointTraceErrorReport
:
    public movingClosestPointTraceJumpReport
{
    //- The exact interface
    exactFlowInterfaceMarkersLocator exact_;

    label interval_;

    //- The dictionary of the markers: `errorReference`, second order with
    //  400000 markers unless it says otherwise
    static dictionary referenceDict(const dictionary& dict);

public:

    TypeName("movingClosestPointTraceErrorReport");

    movingClosestPointTraceErrorReport(const fvMesh& mesh);

    virtual ~movingClosestPointTraceErrorReport() = default;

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
