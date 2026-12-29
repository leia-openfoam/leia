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
    Foam::movedPointGradientLineLocator

Description
    gradientLineStiffExact that keeps the points of the cells far from the
    interface from one time step to the next (STATUS.md 11.49 item 148,
    2026-12-29). NOT the default.

    WHY. A line is about 16 cells long and takes 27 steps, for every cell in
    every time step, while the interface moves about 0.02 cells in a step.

    HOW. The point p of the cell centre x lies on psi = 0, and the offset of
    x from the straight normal through p,
        o = (I - n n).(x - p),    n = grad(psi)/|grad(psi)| at p,
    is zero for a distance and small if the line is nearly straight. A full
    search gives p and o. In the next steps p solves, in the quadratic P of
    the cell that holds it,
        P(p) = 0    and    (I - n n).(x - p) = (I - n n).o,
    by Newton steps: normal -P/|grad P|, tangential a from
        (I + d S).a = (I - n n).(x - p - o),   d = (x - p).n,
        S = (I - n n).H.(I - n n)/|grad P|.
    Both equations hold for the present psi in every step, so the errors of
    the steps do not add up. Kept from the last full search is o alone, the
    small effect of the curvature of the line.

    WHICH CELLS. The lines of the cells that the surface-tension force reads
    are followed in every step, bit for bit as in the base class. The force
    reads 3 layers of point neighbours about the cells that the interface
    cuts, so the centre of such a cell is at most (3 + 1) cell diagonals away:
    a line that is not longer than 4 sqrt(3) cells is followed. A line that met
    no interface is followed, too (`lost`).

    THE FULL SEARCH runs if the mesh changed, and before the largest motion of
    the interface since the last one exceeds one cell: the width of the travel
    layer of the refinement band. No parameter.

    A MOVED POINT IS GIVEN UP, and its line followed in every step until the
    next full search, if the cell holds no quadratic, if the point leaves
    through a patch or by more than a cell in one step, or if I + d S has a
    tangential eigenvalue below 1/2: x is then nearer to a centre of curvature
    than to the interface, and the point is not well defined.

    A RIDGE of |psi| can move over x. The line of x then ends on another part
    of the interface, and the two equations have a solution on the old part
    too. The direction m of grad(psi) at x shows it at once. The change of the
    bend b = m - n since the last full search moves the end of the line by
    about |x - p| |b - b_0|/2. A cell with more than `bend` cells is given up.

    THE RECORD of a moved point lives on the rank that holds the point. It goes
    to the next rank through the processor face that the point crosses, as a
    line of the base class. No global search.

    After a restart the first search is a full one.

    Dictionary:
        type    gradientLineMovedPoints;
        layers  1000;   // as gradientLine
        reach   1;      // as gradientLineExact
        bend    0.1;    // the limit of the bend test, in cells
        lost    follow; // or freeze: a cell whose long line met no interface
                        // has no point until the next full search

SourceFiles
    movedPointGradientLineLocator.C

\*---------------------------------------------------------------------------*/

#ifndef movedPointGradientLineLocator_H
#define movedPointGradientLineLocator_H

#include "stiffExactGradientLineLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class movedPointGradientLineLocator
:
    public stiffExactGradientLineLocator
{
    //- One kept point, on the rank that holds it
    struct record
    {
        label proc;     // the rank and the cell that own the line
        label origin;
        label cell;     // the local cell that holds p
        point p;
        point x;        // the centre of the cell of the line
        vector o;       // its offset from the straight normal
        vector n;       // the normal at p
        bool ok;
    };

    //- Size of a record in a message: record, the end of the segment, cell
    static constexpr label nPackRecord = 19;

    DynamicList<record> records_;

    //- The lines of this rank that are followed in every step
    DynamicList<label> followed_;

    //- The mesh of the last full search
    vectorField centres_;

    //- Motion of the interface since the last full search, in the smallest cells
    scalar travel_;

    //- Fill records_ in ended()
    bool collect_;
    scalar shortLine_;

    //- Lines that ended here and are long: rank, cell, found (1 or 0)
    DynamicList<FixedList<label, 3>> long_;

    //- A moved point is given up if the change of the bend of its line since
    //  the last full search moves its end by more than this, in cells
    const scalar bendLimit_;

    //- Follow the long lines that met no interface in every step
    const bool followLost_;

    //- Per cell of this rank: its line is followed in every step; the bend
    //  m - n at the last full search, m the direction of grad(psi) at x
    boolList isFollowed_;
    vectorField bend_;

    //- m - n of the cell c
    vector bend(const label c) const;

    //- Counts for the report
    label nBend_;
    bool full_;
    label nFull_, nMoved_, nGivenUp_, nFollowed_;
    scalar driftRms_, driftMax_, driftFar_;

    virtual void ended(const tracer& t, const lineState st, const point& x);

    virtual bool needsEnds() const { return collect_; }

    //- The point of the record in the quadratic of its cell. False: given up
    bool solve(const volScalarField& psi, record& r) const;

    //- All records to the present psi, also over processor faces
    void moveRecords(const volScalarField& psi);

    //- The answers of the records in points_, normals_ and state_ of the cells
    //  that own them. Returns the cells whose point was given up
    labelList answer();

    void fullSearch(const volScalarField& psi);


public:

    TypeName("gradientLineMovedPoints");

    movedPointGradientLineLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~movedPointGradientLineLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
