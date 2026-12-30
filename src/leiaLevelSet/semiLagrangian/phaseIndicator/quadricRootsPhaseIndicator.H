/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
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
    Foam::quadricRootsPhaseIndicator

Description
    The volume fraction from the roots of the quadratic fit of the cell
    (2026-12-30, STATUS 11.49 items 173 to 177).

    The cell is cut into the tetrahedra of detrixheAslam (cell centre, face
    centre, the two points of a face edge). The level-set function in the
    cell is the polynomial of the fit,

        P(d) = psi_c + g . d + 0.5 d . H . d,     d = x - x_c,

    with g and H from slReconstruction::fitDerivatives. On an edge of a
    tetrahedron P is a quadratic in the edge coordinate t,

        q(t) = P_i + (P_j - P_i - A) t + A t^2,   A = 0.5 e . H . e,

    and the root between two vertices of different sign has a closed form.
    It is the limit of the Newton iteration that starts from the linear
    root. The cut volume is a closed form of the root shares t of the
    edges: one vertex inside, t1 t2 t3; three inside, 1 - t1 t2 t3; two
    inside, the wedge between the two vertices and the four roots, with the
    mean of the two diagonals of the root quadrilateral, because four roots
    of a quadratic are not in one plane.

    Difference to detrixheAslam. That class fits ONE plane for each cell to
    the cell and its face neighbours. The offset of the plane is the mean
    of these values, psi_c + h^2 lap(psi)/7 on cubes, so the zero set moves
    by h^2 lap(psi)/(7 |grad psi|). For a liquid sheet of w cells this
    removes the share 0.405/w^2 of the liquid (MEASURED, item 174). Here
    the error depends on the shape of the zero set only.

    The cells. A cell is cut when the cell values around one of its points
    have both signs (the test of the narrow band pointSignChange, computed
    here, so that the class does not depend on the band of the case).
    Every other cell takes the sign of psi_c. A cell with a constant
    fallback of the fit takes the sign too.

    Limits. An edge whose two vertices are outside while the sheet crosses
    it has two roots; they are not found, so a sheet thinner than one cell
    loses liquid (17 % at half a cell in the numpy prototype). The class
    owns one fit object (slReconstruction::New), updated in every call.

    Boundary faces. The fit of the class decides at its first update which
    boundary faces are data (stencilBoundaryFaces). The kinematic solver
    constructs the phase indicator before it sets the flux, and a
    pre-processing utility has no flux, so with inflowOnly the fit of the
    class keeps every boundary face. The log line counts the cut cells
    with a boundary face; the rule matters in these cells only.

    Usage (fvSolution, levelSet): phaseIndicator { type quadricRoots; }

SourceFiles
    quadricRootsPhaseIndicator.C

\*---------------------------------------------------------------------------*/

#ifndef quadricRootsPhaseIndicator_H
#define quadricRootsPhaseIndicator_H

#include "phaseIndicator.H"
#include "slReconstruction.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class quadricRootsPhaseIndicator Declaration
\*---------------------------------------------------------------------------*/

class quadricRootsPhaseIndicator
:
    public phaseIndicator
{
    // Private Data

        const fvMesh& mesh_;

        //- A flux of zero, registered only when the fit of the case reads a
        //  flux (stencilBoundaryFaces inflowOnly) and none is registered (a
        //  pre-processing utility). Every boundary face is then data.
        autoPtr<surfaceScalarField> restFlux_;

        //- The fit that gives the polynomial of each cell.
        autoPtr<slReconstruction> fit_;

public:

    // Static Data Members

    TypeName("quadricRoots");

    // Constructors

        //- Construct from components
        quadricRootsPhaseIndicator(const fvMesh& mesh);

    //- Destructor
    virtual ~quadricRootsPhaseIndicator() = default;

    // Member Functions

        //- Share of the edge from a vertex with the value Pi to the root of
        //  q(t) = Pi + (Pj - Pi - A) t + A t^2 in [0, 1]. Pi and Pj have
        //  different signs. fallback counts the edges that take the linear
        //  root (round-off only).
        static scalar rootShare
        (
            const scalar Pi,
            const scalar Pj,
            const scalar A,
            label& fallback
        );

        //- Share of a tetrahedron with P < 0, from the 4 vertex values and
        //  the 6 edge coefficients A[i][j] = 0.5 e_ij . H . e_ij.
        static scalar tetNegativeShare
        (
            const scalar P[4],
            const scalar A[4][4],
            label& fallback
        );

        virtual void calcPhaseIndicator
        (
            volScalarField& alpha,
            const volScalarField& psi
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
