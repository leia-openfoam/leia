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
    Foam::footPointNewtonLocator

Description
    footPointTangentParabola with the Newton iteration on the full foot
    point system, which uses the Hessian of the cell quadratic (STATUS.md
    11.52 item 16, 2026-12-30; supervisor: "You can use higher derivatives
    here because you have a quadratic reconstruction"). NOT the default.

    SOURCE. E. Hartmann, "Geometry and Algorithms for Computer Aided Design",
    lecture notes, Department of Mathematics, Darmstadt University of
    Technology, October 2003,
    https://www2.mathematik.tu-darmstadt.de/~ehartmann/cdgen.pdf ,
    Section 4.5.2 ("Foot point on an implicit curve"), step (2):

      (2) The foot point is the solution of the system
              (x - p).(f_y(x), -f_x(x)) = 0,   f(x) = 0.
          (Where (f_y(x), -f_x(x)) is a tangent vector at curve point x.)
          This system will be solved by a Newton-iteration with starting
          point x0 from (1). (Second derivatives are needed!)

    The first order part (SP2), (FP0), (FP1) is that of the base class; see
    its header for the text of the source and for its differences.

    DIFFERENCES FROM THE SOURCE.
      1. The notes give step (2) for a planar curve, with the tangent vector
         (f_y, -f_x). For a surface in three dimensions the same condition,
         (x - p) parallel to grad f(x), is written with a multiplier:
             x - p + lambda grad f(x) = 0,   f(x) = 0,
         four unknowns (x, lambda). The Newton step solves
             [ I + lambda H   grad f ] [ dx      ]     [ x - p + lambda grad f ]
             [ grad f^T       0      ] [ dlambda ] = - [ f                     ].
      2. f is the quadratic of the cell that holds x (base class, difference
         1): grad f = g_k + H_k d, and H_k is the Hessian, constant in the
         cell. The quadratic is changed when x leaves its cell, with the rule
         of the base class for a point that goes back.
      3. The start x0 is the surface point of the start of the base class
         (its difference 2), as in step (1) of the source. No step of (FP1)
         comes first: with 3 steps of (FP1) first, 3360 of 32768 cells left
         the Newton iteration in the test with the ellipsoid at N = 32,
         because (FP1) moves away from the foot point where the distance is
         above the radius of curvature (MEASURED, STATUS.md 11.52 item 17).
         lambda starts from -((x - p).grad f)/(grad f)^2.
      4. Bounds, in cell sizes h, one value for every case: the iteration
         ends at |dx| < 1e-6 h, after at most 20 steps. A step is cut to one
         cell (trust region), and it is halved, at most 4 times, while the
         residual |x - p + lambda grad f| + |f|/|grad f| does not fall.
      5. Fallback to (FP1) of the base class, from the start point: if the
         residual does not fall after 4 halvings, if the matrix is singular,
         at a critical point or a patch, with no convergence in 20 steps, or
         if the point that the iteration found is farther from the cell
         centre than the start (the distance guard of the base class, its
         difference 8a). Counted in the log.
      6. Parallel: as the base class.

    Dictionary: that of footPointTangentParabola, with
        type    footPointNewton;

SourceFiles
    footPointNewtonLocator.C

\*---------------------------------------------------------------------------*/

#ifndef footPointNewtonLocator_H
#define footPointNewtonLocator_H

#include "footPointLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class footPointNewtonLocator
:
    public footPointLocator
{
    label maxNewton_;

protected:

    //- Step (2): the Newton iteration on (x, lambda) from s. False: fallback
    bool newton(const point& p, place& s, counts& n) const;

    virtual result footPoint(const point& p, place& s, counts& n) const;

    virtual void reportMethod(Ostream& os, const counts& n, const label nCells) const;

public:

    TypeName("footPointNewton");

    footPointNewtonLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~footPointNewtonLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
