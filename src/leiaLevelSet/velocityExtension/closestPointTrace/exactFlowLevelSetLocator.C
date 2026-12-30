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

#include "exactFlowLevelSetLocator.H"
#include "nestedTraceLocator.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(exactFlowLevelSetLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        exactFlowLevelSetLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::exactFlowLevelSetLocator::exactFlowLevelSetLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointLocator(mesh, dict),
    inner_(tracePointLocator::New(mesh, nestedTraceLocatorDict(dict))),
    flow_(velocityModel::New(mesh)),
    surface_(nullptr),
    profile_(nullptr),
    time_(0),
    meanDiff_(0)
{
    const dictionary& surfDict =
        mesh.solutionDict().subDict("levelSet").subDict("implicitSurface");
    surface_ = implicitSurface::New(surfDict.get<word>("type"), surfDict);
    profile_ = profile::New(mesh, surface_.ref());
    Info<< "exactFlowLevelSet: the locator " << inner_->type()
        << " searches in the EXACT level set of the prescribed flow"
        << " (a diagnostic)" << endl;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::exactFlowLevelSetLocator::locate(const volScalarField& psi)
{
    const Time& runTime = mesh_.time();
    const scalar pi = constant::mathematical::pi;

    volScalarField psiE
    (
        IOobject
        (
            psi.name(), runTime.timeName(), mesh_,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        psi
    );

    // psi is psi^n; the clock shows t^{n+1}
    time_ = runTime.value() - runTime.deltaTValue();
    const scalar tau = flow_->tau();
    const scalar s =
        flow_->isOscillating() ? (tau/pi)*Foam::sin(pi*time_/tau) : time_;
    const label nSteps = max(label(1), label(std::ceil(mag(s)/0.005)));
    const scalar ds = -s/nSteps;

    const vectorField& C = mesh_.C().primitiveField();
    scalarField& p = psiE.primitiveFieldRef();
    scalar sumDiff = 0;
    forAll(p, c)
    {
        vector X(flow_->toFlowFrame(C[c], time_));
        for (label i = 0; i < nSteps; ++i)
        {
            const vector k1(flow_->velocity(X));
            const vector k2(flow_->velocity(X + 0.5*ds*k1));
            const vector k3(flow_->velocity(X + 0.5*ds*k2));
            const vector k4(flow_->velocity(X + ds*k3));
            X += (ds/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
        }
        const scalar v = profile_->value(X);
        sumDiff += mag(v - p[c]);
        p[c] = v;
    }
    psiE.correctBoundaryConditions();
    label n = p.size();
    reduce(sumDiff, sumOp<scalar>());
    reduce(n, sumOp<label>());
    meanDiff_ = sumDiff/max(n, label(1));

    inner_->locate(psiE);

    inBand_ = inner_->inBand();
    points_ = inner_->points();
    normals_ = inner_->normals();
}


void Foam::exactFlowLevelSetLocator::report(Ostream& os) const
{
    inner_->report(os);
    os  << "; exactFlowLevelSet: points of the exact level set at t = "
        << time_ << ", mean |psi - psi_exact| " << meanDiff_;
}

// ************************************************************************* //
