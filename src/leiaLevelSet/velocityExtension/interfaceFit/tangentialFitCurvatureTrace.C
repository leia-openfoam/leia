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

#include "tangentialFitCurvatureTrace.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(tangentialFitCurvatureTrace, 0);
    addToRunTimeSelectionTable
    (
        curvatureTrace,
        tangentialFitCurvatureTrace,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tangentialFitCurvatureTrace::tangentialFitCurvatureTrace
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    curvatureTrace(mesh, dict),
    fit_(mesh, dict)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::tangentialFitCurvatureTrace::apply
(
    const volScalarField& alpha,
    const boolList& has,
    const pointField& points,
    scalarField& kappa
) const
{
    labelList cells;
    vectorField N;
    scalarField b;
    tangentialInterfaceFit::support(alpha, nullptr, cells, N, b);

    DynamicList<label> cl;
    DynamicList<vector> Nl;
    forAll(cells, i)
    {
        if (has[cells[i]]) { cl.append(cells[i]); Nl.append(N[i]); }
    }
    label nLost = cells.size() - cl.size();
    const pointField x(points, cl);
    fit_.build
    (
        x,
        tangentialInterfaceFit::gathered(x),
        tangentialInterfaceFit::gathered(Nl)
    );
    const scalarField k
    (
        tangentialInterfaceFit::gathered(scalarField(kappa, cl))
    );

    scalar change = 0;
    for (label r = 0; r < fit_.nRows(); ++r)
    {
        const label c = cl[fit_.target(r)];
        const scalar kNew = fit_.value(r, k);
        change += sqr(kNew - kappa[c]);
        kappa[c] = kNew;
    }
    label n = cl.size();
    reduce(change, sumOp<scalar>());
    reduce(n, sumOp<label>());
    reduce(nLost, sumOp<label>());
    Info<< "curvatureTrace tangentialFit: " << n << " support cells, " << nLost
        << " without a point; ";
    fit_.report(Info);
    Info<< "; rms change " << Foam::sqrt(change/max(n, 1)) << " 1/m" << endl;
}

// ************************************************************************* //
