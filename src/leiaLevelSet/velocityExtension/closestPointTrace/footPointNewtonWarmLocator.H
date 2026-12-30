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
    Foam::footPointNewtonWarmLocator

Description
    footPointNewton with a warm start: the foot point of a cell starts from
    its foot point of the search before, and the lines of grad(psi) of the
    locator inside are not searched in a normal step (STATUS.md 11.52 item
    20, 2026-12-31). NOT the default.

    WHY. The search of the start points (one line of grad(psi) for every
    cell in every step) is about 6 of the 7 parts of the run time with the
    extension. Between two steps the interface moves by less than a cell,
    so the foot point of the last step is a start within the reach of the
    Newton iteration.

    HOW, in every search but the first one:
      1. A cell with a foot point of the last search starts from this point
         (not moved). (SP2) puts it onto the zero set of the present psi, and
         the Newton iteration of the base class follows, with its guard and
         its fallback.
      2. THE NEIGHBOUR TEST, in sweeps. A cell looks at the foot points of
         its face neighbours (also across processor faces). If the nearest of
         them is nearer to the centre of the cell than its own foot point by
         more than 1e-6 cell sizes, or if the cell has no foot point, the
         cell starts from that point; the result is taken if it is nearer
         than the own one. Each sweep reads the state of the sweep before.
         The distance of a cell to its point falls in every change, so the
         sweeps end. This replaces a point that is no longer the closest one
         (another part of the interface came nearer) and gives a start to a
         cell whose warm start failed.
      3. If cells are still without a foot point, the locator inside is
         searched in this step, and these cells start from its points (the
         cold start of the base class).
    The first search, and a search after a change of the count of cells, is
    the cold start of the base class.

    THE SOURCE of the foot point iteration is cited in the headers of
    footPointTangentParabola and footPointNewton (Hartmann 2003). The warm
    start and the neighbour test are not in the source.

    Counters in the log: warm starts taken and refused, changes by the
    neighbour test and its sweeps, cold starts, and those of the base class.

    Dictionary: that of footPointNewton, with
        type    footPointNewtonWarm;

SourceFiles
    footPointNewtonWarmLocator.C

\*---------------------------------------------------------------------------*/

#ifndef footPointNewtonWarmLocator_H
#define footPointNewtonWarmLocator_H

#include "footPointNewtonLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class footPointNewtonWarmLocator
:
    public footPointNewtonLocator
{
    //- Global counts of the last search
    label nWarm_, nRefused_, nNeighbour_, nSweeps_, nCold_;
    bool cold_;

protected:

    virtual void reportMethod(Ostream& os, const counts& n, const label nCells) const;

public:

    TypeName("footPointNewtonWarm");

    footPointNewtonWarmLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~footPointNewtonWarmLocator() = default;

    virtual void locate(const volScalarField& psi);
};

} // End namespace Foam

#endif

// ************************************************************************* //
