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
    Foam::tangentialFitCurvatureTrace

Description
    The curvature of a support cell is read from the fit along the interface
    (tangentialInterfaceFit) through the curvatures of the support cells,
    with the operator that the trace sampler forceConjugate uses for the
    velocity (STATUS 11.49 item 117, 2026-12-27).

    WHY. The fit P moves the interface with P w, w the speeds on which the
    force does its work. The force then has to act through the same operator:
    the power w^T A P K P w keeps its sign if A P is symmetric and the
    curvature operator K opposes a disturbance. If only one of the two sides
    is read with the fit, the droplet at rest gains energy (linear analysis,
    workflow/scripts/resting_droplet_analysis/linear_growth.py).

    A constant curvature stays constant to round-off, so the exact balance of
    the sphere is kept.

    Dictionary (curvatureExtension):
        trace { type tangentialFit; degree 2; reach 3; }

SourceFiles
    tangentialFitCurvatureTrace.C

\*---------------------------------------------------------------------------*/

#ifndef tangentialFitCurvatureTrace_H
#define tangentialFitCurvatureTrace_H

#include "curvatureTrace.H"
#include "tangentialInterfaceFit.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class tangentialFitCurvatureTrace
:
    public curvatureTrace
{
    mutable tangentialInterfaceFit fit_;

public:

    TypeName("tangentialFit");

    tangentialFitCurvatureTrace(const fvMesh& mesh, const dictionary& dict);

    virtual ~tangentialFitCurvatureTrace() = default;

    virtual bool active() const { return true; }

    virtual void apply
    (
        const volScalarField& alpha,
        const boolList& has,
        const pointField& points,
        scalarField& kappa
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
