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

#include "exactGradientLineLocator.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(exactGradientLineLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        exactGradientLineLocator,
        dictionary
    );

    // Jacobi rotations: orthonormal rows E and values l with H = E^T diag(l) E,
    // also for equal eigenvalues
    static void eigenSystem(const symmTensor& H, vector& l, tensor& E)
    {
        scalar a[3][3] =
        {
            {H.xx(), H.xy(), H.xz()},
            {H.xy(), H.yy(), H.yz()},
            {H.xz(), H.yz(), H.zz()}
        };
        scalar v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        const scalar small = 1e-15*mag(H);
        for (label sweep = 0; sweep < 20; ++sweep)
        {
            if (mag(a[0][1]) + mag(a[0][2]) + mag(a[1][2]) <= small) { break; }
            for (label p = 0; p < 2; ++p)
            for (label q = p + 1; q < 3; ++q)
            {
                if (a[p][q] == 0) { continue; }
                const scalar th = (a[q][q] - a[p][p])/(2*a[p][q]);
                const scalar t = (th < 0 ? -1 : 1)/(mag(th) + std::hypot(th, scalar(1)));
                const scalar c = 1/std::sqrt(1 + t*t), s = t*c;
                for (label i = 0; i < 3; ++i)
                {
                    const scalar x = a[i][p], y = a[i][q];
                    a[i][p] = c*x - s*y; a[i][q] = s*x + c*y;
                }
                for (label i = 0; i < 3; ++i)
                {
                    const scalar x = a[p][i], y = a[q][i];
                    a[p][i] = c*x - s*y; a[q][i] = s*x + c*y;
                }
                for (label i = 0; i < 3; ++i)
                {
                    const scalar x = v[p][i], y = v[q][i];
                    v[p][i] = c*x - s*y; v[q][i] = s*x + c*y;
                }
                a[p][q] = a[q][p] = 0;
            }
        }
        l = vector(a[0][0], a[1][1], a[2][2]);
        E = tensor
        (
            v[0][0], v[0][1], v[0][2],
            v[1][0], v[1][1], v[1][2],
            v[2][0], v[2][1], v[2][2]
        );
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::exactGradientLineLocator::exactGradientLineLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    gradientLineLocator(mesh, dict),
    reach_(dict.getOrDefault<scalar>("reach", 1)),
    cache_(group_.size())
{
    if (!(reach_ > 0 && reach_ <= 1))
    {
        FatalIOErrorInFunction(dict)
            << "reach must lie in (0,1], got " << reach_ << exit(FatalIOError);
    }
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::exactGradientLineLocator::prepare(const volScalarField& psi)
{
    gradientLineLocator::prepare(psi);
    for (eigenCache& q : cache_) { q.have.clear(); }
}


bool Foam::exactGradientLineLocator::advance
(
    const lineCells& v,
    const label k,
    const point& x,
    const scalar P,
    const vector& k1,
    vector& step,
    bool& last
) const
{
    eigenCache& q = cache_[v.at];
    if (q.have.empty())
    {
        q.l.resize_nocopy(v.nCells); q.e.resize_nocopy(v.nCells);
        q.have.resize(v.nCells, false);
    }
    if (!q.have[k]) { eigenSystem(v.H[k], q.l[k], q.e[k]); q.have[k] = true; }
    const scalar s = sign(P);
    const vector l(s*q.l[k]);
    const vector g(s*(q.e[k] & (k1/magSqr(k1))));    // grad |P| in the e_i

    // the displacement in the e_i at tau, and |P| there
    auto dispAt = [&](const scalar tau)
    {
        vector y;
        for (direction i = 0; i < 3; ++i)
        {
            const scalar z = l[i]*tau;
            // the series is exact to 5e-16 for |z| < 0.03, and cheaper
            const scalar f =
                mag(z) < 0.03
              ? tau*(1 - z/2*(1 - z/3*(1 - z/4*(1 - z/5*(1 - z/6*(1 - z/7))))))
              : -std::expm1(-z)/l[i];
            y[i] = g[i] == 0 ? 0 : -g[i]*f;
        }
        return y;
    };
    auto valueAt = [&](const vector& y)
    {
        scalar val = mag(P);
        for (direction i = 0; i < 3; ++i) { val += y[i]*(g[i] + 0.5*l[i]*y[i]); }
        return val;
    };

    // the end after `longest`: |y| grows with tau. If it stays shorter, the
    // line ends at the minimum of |P|, and tau becomes large
    const scalar longest = reach_*v.size[k];
    scalar lo = 0, hi = GREAT;
    // l_i < 0: |y_i| grows as an exponential and has the length `longest` at
    // the bound below. Without the bound the exponential overflows at a point
    // next to a maximum of |P|, where g is small
    for (direction i = 0; i < 3; ++i)
    {
        if (l[i] < 0 && mag(g[i]) > VSMALL)
        {
            hi = min(hi, std::log1p(-longest*l[i]/mag(g[i]))/(-l[i]));
        }
    }
    // The bound `hi` is the time at which one component alone has the length
    // `longest`. If the gradient lies along that eigenvector, the first trial
    // length equals `longest` in exact arithmetic, and the last bit would
    // choose between this step and a step of 0.95 of it: the point then
    // depends on the order of the cells and on the number of ranks (MEASURED,
    // STATUS.md 11.49 item 144). A length equal to `longest` up to round-off
    // is accepted. The step is exact in this quadratic for any length
    const scalar accepted = longest*(1 + 1e-9);
    scalar tau = min(longest/mag(g), hi);
    bool longer = false;        // a tau with |y| > longest is known
    vector y(dispAt(tau));
    for (label it = 0; it < 60; ++it)
    {
        const scalar d = mag(y);
        if (d <= accepted && d >= 0.9*longest) { break; }
        if (d < longest) { lo = tau; tau = min(2*tau*longest/d, 0.5*(tau + hi)); }
        else { longer = true; hi = tau; tau = max(0.95*tau*longest/d, 0.5*(lo + tau)); }
        const vector yOld(y);
        y = dispAt(tau);
        if (!longer && mag(y - yOld) <= 1e-12*longest) { break; }
    }
    if (mag(y) > accepted) { tau = lo; y = dispAt(tau); }

    // the interface comes first: |P|(tau) = 0, Newton between two bounds
    last = (valueAt(y) <= 0);
    if (last)
    {
        lo = 0; hi = tau;
        scalar t = 0;
        for (label it = 0; it < 60 && hi - lo > 1e-14*hi; ++it)
        {
            y = dispAt(t);
            const scalar val = valueAt(y);
            (val > 0 ? lo : hi) = t;
            scalar dv = 0;
            for (direction i = 0; i < 3; ++i) { dv += sqr(g[i] + l[i]*y[i]); }
            if (mag(val) <= 1e-14*mag(P)) { break; }
            t += val/max(dv, VSMALL);
            if (!(t > lo && t < hi)) { t = 0.5*(lo + hi); }
        }
    }
    step = (y & q.e[k]);         // sum_i y_i e_i
    return true;
}

// ************************************************************************* //
