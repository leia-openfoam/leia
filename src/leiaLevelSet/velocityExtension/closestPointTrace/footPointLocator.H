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
    Foam::footPointLocator

Description
    The foot point of a cell centre on the zero set of the level set, by the
    stable first order foot point algorithm with the tangent parabola
    (STATUS.md 11.52 item 16, 2026-12-30; ordered by the supervisor). NOT the
    default.

    WHY. The end of a line of grad(psi) (the locators gradientLine*) is the
    closest point of the interface only if psi is a signed distance. A
    velocity extension that shall be constant along the normal needs the
    foot point: the point x of the zero set with (x - p) parallel to grad
    f(x).

    SOURCE. E. Hartmann, "Geometry and Algorithms for Computer Aided Design",
    lecture notes, Department of Mathematics, Darmstadt University of
    Technology, October 2003,
    https://www2.mathematik.tu-darmstadt.de/~ehartmann/cdgen.pdf .
    The notes do not number their equations; section and step label are
    given. For an implicit surface Phi: f(x) = 0 and a point p, Section 5.8.2
    ("Foot point algorithm for implicit surfaces"; it "agrees literally with
    the version for planar implicit curves", Section 4.5.3.2, with procedure
    curvepoint of Section 4.3.1):

      Procedure surfacepoint:
      (SP1) Choose a starting point Q0: q0 in the vicinity of the surface,
      (SP2) repeat q_{i+1} = q_i - f(q_i)/(grad f(q_i))^2 grad f(q_i)
            (Newton step for f(q_i + t grad f(q_i)))
            until |q_{i+1} - q_i| small enough.  surfacepoint = q_{i+1}.

      (FP0) p_0 = surfacepoint(p)
      (FP1) repeat
            q_i = p - ((p - p_i).grad f(p_i))/(grad f(p_i))^2 grad f(p_i)
                                          (foot point on tangent plane),
            p_{i+1} = surfacepoint(q_i),  f1 := q_i - p_i,  f2 := p_{i+1} - q_i,
            if |q_i - p_i| > eps then (one Newton step for the foot point on
            the tangent parabola x = p_i + alpha f1 + alpha^2 f2)
              a0 := (p - p_i).f1,  a1 := 2 f2.(p - p_i) - f1^2,
              a2 := -3 f1.f2,      a3 := -2 f2^2,
              alpha := 1 - (a0 + a1 + a2 + a3)/(a1 + 2 a2 + 3 a3)
              if 0 < alpha < alpha_max then (prevent extreme cases)
                q_i = p_i + alpha f1 + alpha^2 f2,  p_{i+1} = surfacepoint(q_i)
            until |p_i - p_{i+1}| < eps.
            foot point f = p_{i+1}.

    "Suitable choices for the boundaries: eps = 1e-6 and alpha_max = 20"
    (Sections 4.5.3.1 and 5.8.1).

    DIFFERENCES FROM THE SOURCE.
      1. f is not one smooth function. It is the quadratic of psi of the
         cell that holds the point, f(x) = psi_k + g_k.d + d.H_k.d/2 with
         d = x - x_k (fit `fit`), changed when the point leaves its cell. Two
         neighbour quadratics differ at a face by the error of the fit.
      2. (FP0): the start is not surfacepoint(p). It is the point of the
         locator inside (`inner`): the end of the line of grad(psi), or the
         point of a neighbour cell where interfaceBandFilled gives one.
      3. (SP2): as in the source, with three additions. The step is limited
         to `trust` cells. The cell that holds q is found again after each
         step by a walk from face to face. If q goes from a cell A to a cell
         B and back to A, the quadratic of A is kept to the end of this call.
      4. (FP1) and a0 to a3, alpha: as in the source, with two additions. The
         step to the tangent plane, q_i - p_i, is limited to `trust` cells
         (the parabola step is then left out), and a parabola step longer
         than `trust` cells is refused. If surfacepoint fails after a
         parabola step, the p_{i+1} of the tangent step is kept.
      5. The bounds are in cell sizes h (the smallest cell size of the mesh),
         one value for every case: eps = 1e-6 h, alpha_max = 20 (as in the
         source), trust = 2 h, at most 20 steps in (SP2) and 50 in (FP1).
      6. No convergence in 50 steps of (FP1): if the last change is below
         1e-2 h (the size of the difference of two neighbour quadratics) the
         last point is taken and counted as `stalled`; otherwise the start
         point is kept and the cell is counted as `not converged`.
      7. A critical point (grad f = 0 to 1e-10 of its size in the cell), a
         cell without a quadratic, a physical patch or a cell of a rank
         outside the group on the way: the start point is kept, counted.
      8. A cell without a start has no point (it keeps its own velocity).
     8a. THE DISTANCE GUARD (not in the source): a foot point that is
         farther from the cell centre than the start point is refused, the
         start is kept, and the cell is counted as `farther`. Near a middle
         surface the foot point is not unique, and an iteration can end at
         another stationary point of the distance (MEASURED by the main
         session, STATUS.md 11.49 item 210: Newton in 192 of 624 cells
         within 2 to 5 cells of the middle surface of an ellipsoid; the
         guard finds 160 of them at N = 32 and all at N = 64).
      9. Parallel: every rank treats its own cells and reads the quadratics
         of the cells of the other ranks of the group from the shared
         memory of lineCellGroup (`group machine`), without a message, so a
         point has the same bits for every decomposition of one machine.
         With `group rank` a point that leaves the rank keeps its start.

    Dictionary:
        type    footPointTangentParabola;
        inner   (interfaceBandFilled gradientLineStiffExact);
        fit     cubicLatticeQuadraticWeightedLeastSquares;
        group   machine;    // or rank

SourceFiles
    footPointLocator.C

\*---------------------------------------------------------------------------*/

#ifndef footPointLocator_H
#define footPointLocator_H

#include "tracePointLocator.H"
#include "slReconstruction.H"
#include "lineCellGroup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class footPointLocator
:
    public tracePointLocator
{
protected:

    typedef lineCellGroup::cells lineCells;

    //- A point and the cell of the group that holds it
    struct place
    {
        label at;       // index of the rank in the group
        label cell;
        point x;
    };

    //- Counts of one rank, summed over the ranks in locate()
    struct counts
    {
        label foot = 0;         // steps of (FP1)
        label parabola = 0;     // parabola steps taken
        label refused = 0;      // parabola steps refused
        label surface = 0;      // steps of (SP2)
        label newton = 0;       // steps of the Newton iteration with H
        label fallback = 0;     // cells that left the Newton iteration
    };

    //- Result for one cell
    enum result { CONVERGED = 0, STALLED, NOT_CONVERGED, STOPPED, FARTHER };

    //- The bounds, in cell sizes
    scalar eps_, alphaMax_, trust_, stalled_;
    label maxSurface_, maxFoot_;

    //- The smallest cell size of the mesh
    scalar h_;

    //- The distance guard: x is not farther from p than the start
    bool nearer(const point& p, const point& x, const scalar startDistance) const
    {
        return mag(x - p) <= startDistance + 1e-9*h_;
    }

    //- The cells of the ranks that share their quadratics
    lineCellGroup group_;

    //- Move s to the point `to` through the cells. False: a physical patch
    //  or a cell outside the group
    bool move(place& s, const point& to) const;

    //- f and grad f of the quadratic of the cell of s at s.x. False: no
    //  quadratic, or a critical point
    bool value(const place& s, scalar& f, vector& grad) const;

    //- (SP2): s onto f = 0
    bool surfacePoint(place& s, counts& n) const;

    //- (FP1): at most maxIter steps from the surface point s for the point
    //  p. change: the last |p_i - p_{i+1}|
    result firstOrder
    (
        const point& p,
        place& s,
        const label maxIter,
        scalar& change,
        counts& n
    ) const;

    //- The foot point of p from the surface point s. Here: (FP1) alone
    virtual result footPoint(const point& p, place& s, counts& n) const;

    //- The quadratics and the cell sizes of psi, to the group. Collective
    void prepare(const volScalarField& psi);

    //- The foot point of the centre of the cell c of this rank from the
    //  point `start`: the way to it, (SP2), footPoint() and the distance
    //  guard. foot and normal are set if the result is CONVERGED or STALLED
    result footOf
    (
        const label c,
        const point& start,
        point& foot,
        vector& normal,
        counts& n
    ) const;

    //- Store the sums of a search. Collective; it is also the collective
    //  operation that has to follow the last read of the group
    void finish
    (
        counts n,
        labelList nResult,
        label nStart,
        scalar sumShift,
        scalar maxShift
    );

    //- The locator of the start points
    autoPtr<tracePointLocator> inner_;

    //- Per cell: the point is a foot point of the last search
    boolList foot_;

    //- CPU seconds of all ranks since the start of the run: the search of
    //  the start points, and the foot points
    scalar secondsStart_, secondsFoot_;

    //- One line on the method of footPoint()
    virtual void reportMethod(Ostream& os, const counts& n, const label nCells) const;

private:

    autoPtr<slReconstruction> fit_;

    vectorField g_;
    symmTensorField H_;
    labelList order_;
    scalarField size_;

    //- Global counts of the last locate
    label nBand_, nWithout_;
    labelList nResult_;
    counts n_;
    scalar meanShift_, maxShift_;

public:

    TypeName("footPointTangentParabola");

    footPointLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~footPointLocator() = default;

    virtual void locate(const volScalarField& psi);

    //- Per cell: the point is a foot point of the last search (a diagnostic
    //  reads it)
    const boolList& isFoot() const { return foot_; }

    virtual label nBand() const { return nBand_; }

    virtual label nWithoutPoint() const { return nWithout_; }

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
