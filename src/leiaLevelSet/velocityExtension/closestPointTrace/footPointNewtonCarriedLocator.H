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
    Foam::footPointNewtonCarriedLocator

Description
    footPointNewton with the foot point AND ITS CELL carried from step to
    step (STATUS.md 11.53, 2026-12-31; order of the supervisor: "optimize the
    foot point for performance while ensuring highest accuracy"). NOT the
    default.

    WHY (MEASURED with HPCToolkit, deformation flow, 64^3 cells, 8 ranks,
    STATUS.md 11.53): with footPointNewton the lines of grad(psi) of the
    locator inside take the largest share of the run time, and the way from
    the cell centre to the start point through the cells (move) is the
    largest share of the foot point part. footPointNewtonWarm removes the
    lines in a rigid motion, but in the deformation flow a few cells without
    a foot point bring the lines of every cell back in every step, and each
    failed start costs up to 50 steps of (FP1): it is slower than
    footPointNewton there.

    HOW, in every search but the first one:
      1. THE CARRIED START. A cell with a point of the last search starts AT
         this point IN THE CELL THAT HELD IT (the rank and the cell are
         stored with the point): no way through the cells from the cell
         centre. (SP2) puts the point onto the zero set of the present psi,
         and the Newton iteration with the Hessian follows, with the
         distance guard. No step of (FP1) is made here.
      2. THE NEIGHBOUR TEST of footPointNewtonWarm, in sweeps, with the
         carried cell of the neighbour's point as the start cell and with
         the Newton iteration alone. A start that failed for a cell is not
         tried again in the same search.
      3. THE COLD START OF THE CELLS THAT ARE LEFT. For the cells whose
         Newton iteration failed from the carried point and from every
         neighbour, the locator inside searches the lines of grad(psi) of
         THESE CELLS ONLY (tracePointLocator::locateCells), and each of them
         starts from the end of its line as in footPointNewton: (SP2), the
         Newton iteration, (FP1) as the fallback, the distance guard; if the
         foot point fails, the end of the line is kept. A cell whose line
         has no end keeps its carried point, put onto the present zero set
         by (SP2) (footPointNewton with interfaceBandFilled takes the point
         of a neighbour there). Counted as `cold starts` and `kept`.
      4. The lines of ALL cells are searched in the FIRST search only (the
         cold start of footPointNewton), and after a change of the count of
         cells.
    A cell without a point gets one only through the neighbour test. The set
    of cells with a point is that of the first search plus these cells: a
    band of the locator inside that is narrower than the mesh is NOT applied
    again after the first search (difference to footPointNewtonWarm).

    THE SOURCE of the foot point iteration is cited in the headers of
    footPointTangentParabola and footPointNewton: E. Hartmann, "Geometry and
    Algorithms for Computer Aided Design", lecture notes, Department of
    Mathematics, Darmstadt University of Technology, October 2003,
    https://www2.mathematik.tu-darmstadt.de/~ehartmann/cdgen.pdf ; procedure
    surfacepoint, step (SP2) of Section 5.8.2, and the Newton iteration on
    the full system, step (2) of Section 4.5.2. DIFFERENCES FROM THE SOURCE,
    beyond those of the two base classes: the start is the carried point
    (the source starts from surfacepoint(p)); the cell of the start is
    carried; (FP1) with the tangent parabola is used in the first search
    only. The bounds are those of the base classes (the iteration ends at
    1e-6 cell sizes); none is changed here.

    Counters in the log: carried starts taken, cells that keep the carried
    point, changes by the neighbour test and its sweeps, cells that got
    their first point, and those of the base classes.

    Dictionary: that of footPointNewton, with
        type    footPointNewtonCarried;

SourceFiles
    footPointNewtonCarriedLocator.C

\*---------------------------------------------------------------------------*/

#ifndef footPointNewtonCarriedLocator_H
#define footPointNewtonCarriedLocator_H

#include "footPointNewtonLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class footPointNewtonCarriedLocator
:
    public footPointNewtonLocator
{
    //- Per cell: the rank (of the run) and the cell that hold the point; -1:
    //  not known
    labelList rankOf_, cellOf_;

    //- Global counts of the last search
    label nCarried_, nKept_, nNeighbour_, nSweeps_, nNew_, nCold_, nNear_;
    bool cold_;

    //- The foot point of the centre of the cell c from the point `start` in
    //  the cell (rank, cell) (cell < 0: the way from the cell centre).
    //  (SP2), the Newton iteration, the distance guard. onSurface: (SP2)
    //  ended on the zero set; then `surf` is that point. `end` is the place
    //  of the result (the foot point, or the surface point)
    result carriedFootOf
    (
        const label c,
        const point& start,
        const label rank,
        const label cell,
        point& foot,
        vector& normal,
        bool& onSurface,
        point& surf,
        vector& surfNormal,
        label& endRank,
        label& endCell,
        counts& n
    ) const;

protected:

    //- (FP1) as the fallback of the cold start (rule 3). The class
    //  footPointNewtonCarriedLean returns false
    virtual bool coldFallback() const { return true; }

    //- The count of cell layers around the interface (interfaceCellLayers)
    //  whose cells start cold in EVERY search, as in footPointNewton. 0:
    //  none. The class footPointNewtonCarriedNearCold returns 6
    virtual label coldLayers() const { return 0; }

    virtual void reportMethod(Ostream& os, const counts& n, const label nCells) const;

public:

    TypeName("footPointNewtonCarried");

    footPointNewtonCarriedLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~footPointNewtonCarriedLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual const labelList& pointRank() const { return rankOf_; }
    virtual const labelList& pointCell() const { return cellOf_; }
};


/*---------------------------------------------------------------------------*\
                Class footPointNewtonCarriedLeanLocator Declaration
\*---------------------------------------------------------------------------*/

//- footPointNewtonCarried without (FP1): in the cold start of rule 3 the
//  Newton iteration alone follows the end of the line; if it fails, the end
//  of the line is kept. WHY: MEASURED (STATUS.md 11.53), the (FP1) steps of
//  the few cells of the cold start are most of the (SP2) steps of a search
//  and sit on the ranks that hold these cells.
//      type    footPointNewtonCarriedLean;
class footPointNewtonCarriedLeanLocator
:
    public footPointNewtonCarriedLocator
{
protected:

    virtual bool coldFallback() const { return false; }

public:

    TypeName("footPointNewtonCarriedLean");

    footPointNewtonCarriedLeanLocator(const fvMesh& mesh, const dictionary& dict)
    :
        footPointNewtonCarriedLocator(mesh, dict)
    {}

    virtual ~footPointNewtonCarriedLeanLocator() = default;
};


/*---------------------------------------------------------------------------*\
             Class footPointNewtonCarriedNearColdLocator Declaration
\*---------------------------------------------------------------------------*/

//- footPointNewtonCarried with the cold start of footPointNewton, in every
//  search, for the cells of the 6 layers around the interface (STATUS.md
//  11.53 item 12). The lines of grad(psi) of these cells are short. The
//  count 6 is the count of layers whose velocity the transport of the
//  curvature layers reads (DERIVED in STATUS.md 11.52 item 3): in these
//  cells the points are those of footPointNewton; the cells beyond them
//  carry their points.
//      type    footPointNewtonCarriedNearCold;
class footPointNewtonCarriedNearColdLocator
:
    public footPointNewtonCarriedLocator
{
protected:

    virtual label coldLayers() const { return 6; }

public:

    TypeName("footPointNewtonCarriedNearCold");

    footPointNewtonCarriedNearColdLocator(const fvMesh& mesh, const dictionary& dict)
    :
        footPointNewtonCarriedLocator(mesh, dict)
    {}

    virtual ~footPointNewtonCarriedNearColdLocator() = default;
};


/*---------------------------------------------------------------------------*\
              Class footPointNewtonCarriedCheckLocator Declaration
\*---------------------------------------------------------------------------*/

//- A DIAGNOSTIC (STATUS.md 11.53 item 12): footPointNewtonCarried, and after
//  each search a cold search of footPointNewton on the same psi. One line in
//  the log counts the cells whose carried point is more than 1e-3 cell sizes
//  from the cold one, by the distance of the cell from its cold point, and
//  says which of the two points is nearer to the cell. The points that the
//  model uses are the carried ones. Not for production: the cold search
//  costs what footPointNewton costs.
//      type    footPointNewtonCarriedCheck;
class footPointNewtonCarriedCheckLocator
:
    public footPointNewtonCarriedLocator
{
    footPointNewtonLocator cold_;

    //- The counts of the last search (global)
    labelList count_;

public:

    TypeName("footPointNewtonCarriedCheck");

    footPointNewtonCarriedCheckLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~footPointNewtonCarriedCheckLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
