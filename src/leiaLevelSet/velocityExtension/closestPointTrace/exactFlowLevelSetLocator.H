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
    Foam::exactFlowLevelSetLocator

Description
    A DIAGNOSTIC of the velocity extension closestPointTrace (STATUS.md 11.52,
    2026-12-30). NOT the default, and never a method: it needs the exact
    solution of a prescribed flow.

    The locator inside (`inner`) searches the points in the EXACT level set
    of the prescribed flow and not in the transported one. So the points and
    the normals of the extension carry no error of the transport. If a defect
    of a run disappears with this locator, the extension suffers from the
    error of its own level set.

    THE EXACT FIELD is that of referenceOnPresentMesh.H of
    leiaSemiLagrangeLevelSetFoam: the level set is constant along the
    characteristics, so its value in a cell is psi_0(X), with X the point
    that the flow carries to the cell centre. X follows from the classical
    Runge-Kutta method with steps of at most 0.005 in the integral of the
    time factor (the setting of the reference; not a setting of the method).

    THE TIME. locate(psi) gets psi^n while the clock of the solver shows
    t^{n+1}. The exact field is taken at t^n = value() - deltaTValue().

    The flow (`velocityModel`), the surface (`levelSet.implicitSurface`) and
    the profile are built from the dictionaries of the case, as the solver
    builds them. The boundary values of the exact field are those of psi.

    Dictionary:
        type    exactFlowLevelSet;
        inner   (gradientLineStiffExact);   // nestedTraceLocator.H

SourceFiles
    exactFlowLevelSetLocator.C

\*---------------------------------------------------------------------------*/

#ifndef exactFlowLevelSetLocator_H
#define exactFlowLevelSetLocator_H

#include "tracePointLocator.H"
#include "velocityModel.H"
#include "levelSetImplicitSurfaces.H"
#include "profile.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class exactFlowLevelSetLocator
:
    public tracePointLocator
{
    autoPtr<tracePointLocator> inner_;

    autoPtr<velocityModel> flow_;
    autoPtr<implicitSurface> surface_;
    autoPtr<profile> profile_;

    //- The time of the last exact field, and the L1 mean of |psi - psi_exact|
    scalar time_, meanDiff_;

public:

    TypeName("exactFlowLevelSet");

    exactFlowLevelSetLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~exactFlowLevelSetLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual label nBand() const { return inner_->nBand(); }

    virtual label nWithoutPoint() const { return inner_->nWithoutPoint(); }

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
