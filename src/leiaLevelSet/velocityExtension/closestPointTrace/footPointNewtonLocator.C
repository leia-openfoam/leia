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

\*---------------------------------------------------------------------------*/

#include "footPointNewtonLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(footPointNewtonLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        footPointNewtonLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::footPointNewtonLocator::footPointNewtonLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    footPointLocator(mesh, dict),
    firstSteps_(3),
    maxNewton_(20)
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::footPointNewtonLocator::newton
(
    const point& p,
    place& s,
    counts& n
) const
{
    scalar f;
    vector grad;
    if (!value(s, f, grad)) { return false; }
    scalar lambda = -((s.x - p) & grad)/magSqr(grad);
    scalar resOld = GREAT;
    label beforeAt = -1, beforeCell = -1;
    bool pinned = false;
    for (label it = 0; it < maxNewton_; ++it)
    {
        if (!value(s, f, grad)) { return false; }
        // step (2), in three dimensions: x - p + lambda grad f = 0, f = 0
        const vector r(s.x - p + lambda*grad);
        const scalar res = mag(r) + mag(f)/mag(grad);
        if (!(res < resOld)) { return false; }
        resOld = res;

        // the Jacobian [[I + lambda H, grad f], [grad f^T, 0]] with the
        // Hessian H of the cell quadratic; elimination with pivoting
        const symmTensor& H = group_[s.at].H[s.cell];
        scalar A[4][5];
        for (direction i = 0; i < 3; ++i)
        {
            for (direction j = 0; j < 3; ++j)
            {
                A[i][j] = lambda*tensor(H)(i, j) + (i == j ? 1 : 0);
            }
            A[i][3] = grad[i];
            A[3][i] = grad[i];
            A[i][4] = -r[i];
        }
        A[3][3] = 0;
        A[3][4] = -f;
        const scalar scale = 1 + mag(lambda)*mag(H) + mag(grad);
        for (label k = 0; k < 4; ++k)
        {
            label piv = k;
            for (label i = k + 1; i < 4; ++i)
            {
                if (mag(A[i][k]) > mag(A[piv][k])) { piv = i; }
            }
            if (!(mag(A[piv][k]) > 1e-12*scale)) { return false; }
            if (piv != k)
            {
                for (label j = 0; j < 5; ++j) { std::swap(A[k][j], A[piv][j]); }
            }
            for (label i = k + 1; i < 4; ++i)
            {
                const scalar m = A[i][k]/A[k][k];
                for (label j = k; j < 5; ++j) { A[i][j] -= m*A[k][j]; }
            }
        }
        scalar y[4];
        for (label k = 3; k >= 0; --k)
        {
            scalar sum = A[k][4];
            for (label j = k + 1; j < 4; ++j) { sum -= A[k][j]*y[j]; }
            y[k] = sum/A[k][k];
        }
        const vector dx(y[0], y[1], y[2]);
        const scalar len = mag(dx);
        // trust region of one cell
        if (!(len <= h_)) { return false; }
        ++n.newton;
        lambda += y[3];
        if (pinned)
        {
            s.x += dx;
        }
        else
        {
            const label at0 = s.at, cell0 = s.cell;
            if (!move(s, s.x + dx)) { return false; }
            if (s.at != at0 || s.cell != cell0)
            {
                pinned = (s.at == beforeAt && s.cell == beforeCell);
                beforeAt = at0; beforeCell = cell0;
            }
        }
        if (len < eps_*h_) { return true; }
    }
    return false;
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::footPointLocator::result Foam::footPointNewtonLocator::footPoint
(
    const point& p,
    place& s,
    counts& n
) const
{
    // difference 3: a few steps of (FP1) as the stable start
    scalar change;
    const result r = firstOrder(p, s, firstSteps_, change, n);
    if (r == CONVERGED || r == STOPPED) { return r; }

    const place start(s);
    if (newton(p, s, n)) { return CONVERGED; }

    // difference 5: back to (FP1)
    ++n.fallback;
    s = start;
    return firstOrder(p, s, maxFoot_, change, n);
}


void Foam::footPointNewtonLocator::reportMethod
(
    Ostream& os,
    const counts& n,
    const label nCells
) const
{
    os  << ", " << scalar(n.newton)/max(nCells, label(1))
        << " Newton steps with the Hessian, " << n.fallback
        << " cells back to (FP1)";
}

// ************************************************************************* //
