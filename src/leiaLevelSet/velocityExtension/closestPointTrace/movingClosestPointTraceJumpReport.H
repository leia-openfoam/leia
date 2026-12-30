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
    Foam::movingClosestPointTraceJumpReport

Description
    movingClosestPointTrace with one more line in the log for each call
    (STATUS.md 11.52, 2026-12-30). NOT the default. The velocities are those
    of movingClosestPointTrace in every bit.

    THE LINE. A jump of the transport velocity between two neighbour cells
    enters the cell gradient of the foot integrator with the size jump/h.
    Over the faces between two cells of the band of `jumpLayers` layers
    around the interface (interfaceCellLayers.H; default 6, the count that
    the stencils of the transport give, STATUS.md 11.52 item 3):

      - the count of the cells and of those without a point of the locator;
      - the count of the faces, and the mean and the largest |u_N - u_P| of
        the extended new velocity and of the velocity before the extension;
      - the count of the faces between a cell with a point and a cell
        without one, and the two means over these faces.

    A processor face is counted once (on its owner side). A cyclic face is
    not counted.

    Dictionary: that of closestPointTrace, and
        jumpLayers  6;

SourceFiles
    movingClosestPointTraceJumpReport.C

\*---------------------------------------------------------------------------*/

#ifndef movingClosestPointTraceJumpReport_H
#define movingClosestPointTraceJumpReport_H

#include "movingClosestPointTrace.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class movingClosestPointTraceJumpReport
:
    public movingClosestPointTrace
{
    label jumpLayers_;

public:

    TypeName("movingClosestPointTraceJumpReport");

    movingClosestPointTraceJumpReport(const fvMesh& mesh);

    virtual ~movingClosestPointTraceJumpReport() = default;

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
