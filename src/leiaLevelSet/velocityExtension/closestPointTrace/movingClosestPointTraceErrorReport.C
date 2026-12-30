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

#include "movingClosestPointTraceErrorReport.H"
#include "slTaylorCellGradientFootIntegrator.H"
#include "fvcReconstruct.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(movingClosestPointTraceErrorReport, 0);
    addToRunTimeSelectionTable
    (
        velocityExtension,
        movingClosestPointTraceErrorReport,
        Mesh
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::dictionary Foam::movingClosestPointTraceErrorReport::referenceDict
(
    const dictionary& dict
)
{
    dictionary d(dict.subOrEmptyDict("errorReference"));
    if (!d.found("markers")) { d.add("markers", label(400000)); }
    if (!d.found("secondOrder")) { d.add("secondOrder", true); }
    return d;
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingClosestPointTraceErrorReport::movingClosestPointTraceErrorReport
(
    const fvMesh& mesh
)
:
    movingClosestPointTraceJumpReport(mesh),
    exact_(mesh, referenceDict(velExtDict_)),
    interval_(velExtDict_.getOrDefault<label>("errorInterval", 50))
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movingClosestPointTraceErrorReport::extendTrace
(
    const volScalarField& psi,
    const volVectorField& Unew,
    const volVectorField& Uold,
    tmp<volVectorField>& tUnew,
    tmp<volVectorField>& tUold
)
{
    movingClosestPointTraceJumpReport::extendTrace(psi, Unew, Uold, tUnew, tUold);

    const fvMesh& mesh = psi.mesh();
    const Time& runTime = mesh.time();
    // collective calls below: one decision for all ranks
    if (runTime.timeIndex() != 1 && (runTime.timeIndex() % interval_)) { return; }

    const scalar tn = runTime.value() - runTime.deltaTValue();
    exact_.locate(psi);     // the markers at t^n, and p_e of the cell centres
    const velocityModel& flow = exact_.flow();
    const pointField& pe = exact_.points();
    const vectorField& ne = exact_.normals();
    const vectorField& C = mesh.cellCentres();
    const label nC = mesh.nCells();
    const scalar h = Foam::cbrt(gMin(mesh.V().field()));
    const label K = 12;

    // -- the layer of a cell, and u_e
    labelList layer(nC);
    vectorField ue(nC);
    forAll(C, c)
    {
        layer[c] = label(std::floor(((C[c] - pe[c]) & ne[c])/h + 0.5));
        ue[c] = flow.velocityAt(pe[c], tn);
    }

    // -- S: the reconstructed field of the solver at the exact points
    vectorField uS;
    boolList found;
    {
        const boolList all(nC, true);
        sampler_->sample(Uold, all, pe, uS, found);
    }

    // -- F: the reconstruction of the flux of the exact extended velocity
    surfaceScalarField phiE
    (
        IOobject
        (
            "phiExactExtension", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        mesh,
        dimensionedScalar(dimVelocity*dimArea, Zero)
    );
    {
        auto flux = [&](const point& xf, const vector& Sf)
        {
            point p; vector n;
            exact_.closest(xf, p, n);
            return flow.velocityAt(p, tn) & Sf;
        };
        const vectorField& Cf = mesh.Cf().primitiveField();
        const vectorField& Sf = mesh.Sf().primitiveField();
        scalarField& pI = phiE.primitiveFieldRef();
        forAll(pI, f) { pI[f] = flux(Cf[f], Sf[f]); }
        forAll(phiE.boundaryField(), pi)
        {
            const vectorField& pCf = mesh.Cf().boundaryField()[pi];
            const vectorField& pSf = mesh.Sf().boundaryField()[pi];
            scalarField& pp = phiE.boundaryFieldRef()[pi];
            forAll(pp, i) { pp[i] = flux(pCf[i], pSf[i]); }
        }
    }
    const volVectorField UF(fvc::reconstruct(phiE));

    // -- G: the cell gradient of the foot integrator for the field u_e
    volVectorField Ue
    (
        IOobject
        (
            "UexactExtension", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        ),
        Uold
    );
    Ue.primitiveFieldRef() = ue;
    Ue.correctBoundaryConditions();
    const tensorField Gh(slTaylorCellGradientFootIntegrator::cellGradient(Ue));

    // -- sums by layer: count, then sum and sum of squares of R, S, C, F, G
    const label nL = 2*K + 1;
    scalarField count(nL, Zero), sum(5*nL, Zero), sumSq(5*nL, Zero);
    const vectorField& uR = Uold.primitiveField();
    const vectorField& uC = tUold().primitiveField();
    const scalar delta = 0.25*h;
    forAll(C, c)
    {
        if (mag(layer[c]) > K) { continue; }
        const label k = layer[c] + K;
        tensor Ge(Zero);
        for (direction a = 0; a < 3; ++a)
        {
            vector e(Zero); e[a] = 1;
            point p; vector n;
            exact_.closest(C[c] + delta*e, p, n);
            const vector up(flow.velocityAt(p, tn));
            exact_.closest(C[c] - delta*e, p, n);
            Ge += e*((up - flow.velocityAt(p, tn))/(2*delta));
        }
        const scalar err[5] =
        {
            mag(uR[c] - flow.velocityAt(C[c], tn)),
            found[c] ? mag(uS[c] - ue[c]) : scalar(0),
            mag(uC[c] - ue[c]),
            mag(UF[c] - ue[c]),
            mag(Gh[c] - Ge)
        };
        count[k] += 1;
        for (label q = 0; q < 5; ++q)
        {
            sum[5*k + q] += err[q];
            sumSq[5*k + q] += sqr(err[q]);
        }
    }
    reduce(count, sumOp<scalarField>());
    reduce(sum, sumOp<scalarField>());
    reduce(sumSq, sumOp<scalarField>());

    Info<< "closestPointTrace error: t = " << tn << ", h = " << h
        << "; layer, cells, then L1 and L2 of R, S, C, F, G" << nl;
    for (label k = 0; k < nL; ++k)
    {
        if (count[k] < 0.5) { continue; }
        Info<< "closestPointTrace error layer " << (k - K) << " "
            << label(count[k]);
        for (label q = 0; q < 5; ++q)
        {
            Info<< " " << sum[5*k + q]/count[k] << " "
                << Foam::sqrt(sumSq[5*k + q]/count[k]);
        }
        Info<< nl;
    }
    Info<< flush;
}

// ************************************************************************* //
