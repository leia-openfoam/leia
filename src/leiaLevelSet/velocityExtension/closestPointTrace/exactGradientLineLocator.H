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
    Foam::exactGradientLineLocator

Description
    gradientLineLocator with the exact line of the quadratic of each cell
    (STATUS 11.49 item 109, 2026-12-27).

    The base class follows the line with Runge-Kutta steps of at most
    0.25 |g|/|H|. On the floor of a flat valley of |psi| the largest curvature
    of the quadratic, across the valley, limits the step along the floor to
    about 0.01 cells, and a line takes thousands of steps.

    With s = sign(P), g the gradient of P at x, and the eigenvalues l_i and the
    eigenvectors e_i of s H, the line of the quadratic through x is

        x(tau) = x - sum_i s (g.e_i) f(l_i, tau) e_i,
        f(l, tau) = (1 - exp(-l tau))/l,     f(0, tau) = tau,

    and |P| falls along it. The step ends at P = 0, or after `reach` cells
    (each quadratic holds in its own cell), or at the minimum of
    |P| if that is nearer. There is no other limit of the step and no error of
    the integration in a cell.

    Dictionary:
        type    gradientLineExact;
        layers  1000;   // as gradientLine
        reach   1;      // longest step in cells (default 1, STATUS 11.49 item 110)

SourceFiles
    exactGradientLineLocator.C

\*---------------------------------------------------------------------------*/

#ifndef exactGradientLineLocator_H
#define exactGradientLineLocator_H

#include "gradientLineLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class exactGradientLineLocator
:
    public gradientLineLocator
{
    //- Longest step, in cells
    const scalar reach_;

    //- Eigenvalues and eigenvectors (rows) of H of the cells of one rank, made
    //  at the first use
    struct eigenCache { List<vector> l; List<tensor> e; boolList have; };

    //- For every rank of the group
    mutable List<eigenCache> cache_;


protected:

    virtual void prepare(const volScalarField& psi);

    virtual bool advance
    (
        const lineCells& v,
        const label k,
        const point& x,
        const scalar P,
        const vector& k1,
        vector& step,
        bool& last
    ) const;


public:

    TypeName("gradientLineExact");

    exactGradientLineLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~exactGradientLineLocator() = default;
};

} // End namespace Foam

#endif

// ************************************************************************* //
