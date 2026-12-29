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
    Foam::gradientLineLocator

Description
    The point of the interface at the end of the line of grad(psi) through
    the cell centre (STATUS 11.49 items 96 and 97).

    WHY. The rate of |grad psi| along the flow is -n.(grad u).n with
    n = grad(psi)/|grad(psi)|. It is zero if u is constant along the lines
    of grad(psi). The closest point gives a velocity that is constant along
    the straight normals of the interface. The two agree only if psi is a
    distance. This class makes no such assumption.

    HOW. Every cell c sends one point x along
        dx/ds = grad(P)/|grad(P)|^2,   so that psi changes by ds,
    from x_c until psi = 0. P is the quadratic of psi of the cell that holds
    x, P(x) = psi_k + g_k.d + d.H_k.d/2, d = x - x_k (fit `fit`). One step is
    one step of the classical Runge-Kutta method of fourth order. Its length
    is at most half of the cell size and a quarter of |grad P|/|H| (the
    length over which grad P changes by its own size). The last step ends on
    P = 0; the point is then put on P = 0 of the cell that holds it.

    THE MOTION THROUGH THE MESH is a walk from face to face: the straight
    segment of a step leaves a cell through the face that it meets first.
    At a processor face the point goes to the rank behind that face, with
    the rest of its segment. No global search, no particle library, no
    structured index. The result goes back to the rank of the cell.

    A LINE THAT TURNS BACK. The quadratics of two neighbour cells differ, so
    a line can go from one cell to the other and back. With a change of the
    sign of P between the two, the interface lies between them: the point is
    found. Without it the line is in a valley of |psi|. It goes on as long as
    |P| falls from one turn to the next, and is trapped otherwise.

    A LINE INTO A MINIMUM OF |psi|. If H_k is definite with the sign of P, the
    line runs into the critical point x* of P and gets there in thousands of
    small steps. Along the line every component of x - x* in the eigenvectors
    of H_k falls to zero without a change of sign, so the line stays in the box
    between x and x* along these vectors. It is stopped at once if this box
    lies inside the cell and P has the same sign at x*: |P| falls along the
    line, so it meets no interface. The result is that of the full line
    (items 106 and 107).

    A cell has no point if its line meets a physical or cyclic patch, is
    trapped, or ends at a critical point of psi, or if the last cell has no
    quadratic. There
    is no limit at a radius of curvature and no width.

    Dictionary:
        type    gradientLine;
        fit     cubicLatticeQuadraticWeightedLeastSquares;
        layers  1000;   // largest length of a line, in cells (the smallest
                        // cell size of the mesh); a research instrument

SourceFiles
    gradientLineLocator.C

\*---------------------------------------------------------------------------*/

#ifndef gradientLineLocator_H
#define gradientLineLocator_H

#include "tracePointLocator.H"
#include "slReconstruction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class gradientLineLocator
:
    public tracePointLocator
{
    autoPtr<slReconstruction> fit_;
    scalar layers_;


protected:

    //- The state of a cell or of its line
    enum lineState
    {
        ON_WAY = 0,     // still moving
        FOUND,          // on the interface
        BEYOND,         // longer than `layers`
        AT_PATCH,       // left through a physical or cyclic patch
        CRITICAL,       // grad(psi) vanishes
        NO_FIT,         // no quadratic in a cell of the line
        TOO_LONG,       // the limit of the count of steps (a safety cap)
        TRAPPED         // turns back between cells and |psi| does not fall
    };
    static constexpr label nStates = 8;

    //- One moving point
    struct tracer
    {
        point x;        // position
        point to;       // end of the segment of the present step
        label proc;     // the rank and the cell that ask
        label origin;
        label cell;     // the local cell that holds x
        label steps;
        scalar length;  // of the line up to now
        bool moving;    // inside a segment
        bool last;      // the segment ends on the interface
        vector way;     // direction of the last segment
        scalar P;       // psi at the start of the last segment
        scalar turn;    // |psi| where the line last turned back
    };

    //- Size of a tracer in a message
    static constexpr label nPack = 17;

    //- The quadratics of psi, and the cell sizes
    virtual void prepare(const volScalarField& psi);

    //- The quadratics of all cells, and the local cell size
    vectorField g_;
    symmTensorField H_;
    labelList order_;
    scalarField size_;

    //- A minimum of |P| > 0 inside its cell: the point and the eigenvectors
    struct sink { point x; tensor e; };
    List<sink> sinks_;
    labelList sinkOf_;      // cell to sink, -1: none

    //- The step from x on the line of P in the cell k (k1 from slope), at most
    //  half a cell; last: it ends at P = 0. False: a critical point
    virtual bool advance
    (
        const label k,
        const point& x,
        const scalar P,
        const vector& k1,
        vector& step,
        bool& last
    ) const;

    //- grad(P)/|grad(P)|^2 of the cell k at x. False: a critical point
    bool slope(const label k, const point& x, vector& dir) const;

    //- Move x along its segment through the cells of this rank. Returns the
    //  processor patch face (mesh index) where it leaves the rank, -1 at the
    //  end of the segment, -2 at another patch
    label walk(tracer& t) const;

    //- The processor patch towards every rank, -1: none
    labelList patchOfRank() const;

    //- The lines of these cells: fills points_, normals_, inBand_ and state_
    //  of these cells and counts all cells. Needs prepare(). Collective
    void trace(const volScalarField& psi, const labelUList& cells);

    //- Called where a line ends, on the rank that holds its end; x is the
    //  point on the interface if st is FOUND. Base: nothing
    virtual void ended(const tracer& t, const lineState st, const point& x) {}

    //- lineState of every cell of this rank
    labelList state_;


private:

    //- Counts of the last locate (global)
    label nBand_, nWithout_, nRounds_;
    labelList count_;
    scalar meanSteps_, meanLength_, maxLength_;
    //- Steps of all lines, and minima of |psi| where a line is stopped
    scalar allSteps_, nSinks_;

    //- Fill sinks_ and sinkOf_
    void findSinks(const scalarField& psi);

    //- The box between x* and x lies inside the cell k (y: x - x*, or 0)
    bool boxInside(const label k, const sink& s, const vector& y) const;

    //- The next segment of the line. Returns ON_WAY or the reason to stop
    lineState nextSegment(const volScalarField& psi, tracer& t, const scalar maxLength) const;

    //- The end of a line: onto P = 0, and the answer to the rank of the cell
    void finish
    (
        const volScalarField& psi,
        const tracer& t,
        lineState st,
        List<DynamicList<scalar>>& answers
    );


public:

    TypeName("gradientLine");

    gradientLineLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~gradientLineLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual label nBand() const { return nBand_; }
    virtual label nWithoutPoint() const { return nWithout_; }
    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
