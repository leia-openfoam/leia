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
    // step (2), in three dimensions: x - p + lambda grad f = 0, f = 0;
    // the residual as a length
    scalar res = mag(s.x - p + lambda*grad) + mag(f)/mag(grad);
    for (label it = 0; it < maxNewton_; ++it)
    {
        // the Jacobian [[I + lambda H, grad f], [grad f^T, 0]] with the
        // Hessian H of the cell quadratic; elimination with pivoting
        const vector r(s.x - p + lambda*grad);
        const tensor H(group_[s.at].H[s.cell]);
        scalar A[4][5];
        for (direction i = 0; i < 3; ++i)
        {
            for (direction j = 0; j < 3; ++j)
            {
                A[i][j] = lambda*H(i, j) + (i == j ? 1 : 0);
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
        vector dx(y[0], y[1], y[2]);
        scalar dl = y[3];
        scalar len = mag(dx);
        const bool last = (len < eps_*h_);
        // trust region of one cell
        if (len > h_) { dx *= h_/len; dl *= h_/len; len = h_; }

        // the step, halved while the residual does not fall (the last step
        // is below the tolerance and is taken as it is)
        bool taken = false;
        scalar beta = 1;
        for (label half = 0; half < 5; ++half)
        {
            place t(s);
            scalar ft;
            vector gt;
            if (!move(t, s.x + beta*dx) || !value(t, ft, gt)) { return false; }
            const scalar lt = lambda + beta*dl;
            const scalar rt = mag(t.x - p + lt*gt) + mag(ft)/mag(gt);
            if (last || rt < res)
            {
                s = t; lambda = lt; f = ft; grad = gt; res = rt;
                taken = true;
                break;
            }
            beta *= 0.5;
        }
        if (!taken) { return false; }
        ++n.newton;
        if (last) { return true; }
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
    // difference 3: from the start point at once
    scalar change;
    const place start(s);
    // the distance guard of the base class (its difference 8a) also sends a
    // Newton result that is farther than the start back to (FP1)
    if (newton(p, s, n) && nearer(p, s.x, mag(start.x - p))) { return CONVERGED; }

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
