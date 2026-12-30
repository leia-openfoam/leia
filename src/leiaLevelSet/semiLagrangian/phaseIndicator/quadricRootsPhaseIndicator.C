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

\*---------------------------------------------------------------------------*/

#include "quadricRootsPhaseIndicator.H"
#include "addToRunTimeSelectionTable.H"
#include "syncTools.H"
#include "emptyPolyPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(quadricRootsPhaseIndicator, false);
addToRunTimeSelectionTable(phaseIndicator, quadricRootsPhaseIndicator, Mesh);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

quadricRootsPhaseIndicator::quadricRootsPhaseIndicator(const fvMesh& mesh)
:
    phaseIndicator(mesh),
    mesh_(mesh),
    restFlux_(),
    fit_()
{
    const dictionary slDict(levelSetDict_.subOrEmptyDict("semiLagrangian"));
    const word fluxName
    (
        slDict.getOrDefault<word>("stencilBoundaryFlux", "phi")
    );
    if
    (
        slDict.getOrDefault<word>("stencilBoundaryFaces", "include")
     == "inflowOnly"
     && !mesh.foundObject<surfaceScalarField>(fluxName)
    )
    {
        restFlux_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    fluxName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar(dimVolume/dimTime, Zero)
            )
        );
        Info<< "quadricRoots: no flux " << fluxName << " is registered;"
            << " the fit takes every boundary face as data" << endl;
    }
    fit_.reset(slReconstruction::New(mesh).ptr());

    if (!fit_->providesFitDerivatives())
    {
        FatalIOErrorInFunction(phaseIndDict_)
            << "phaseIndicator quadricRoots reads the gradient and the Hessian"
            << " of the fit of each cell. The reconstruction "
            << "levelSet.semiLagrangian.reconstruction of this case does not"
            << " give them (fitDerivatives)."
            << exit(FatalIOError);
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar quadricRootsPhaseIndicator::rootShare
(
    const scalar Pi,
    const scalar Pj,
    const scalar A,
    label& fallback
)
{
    // The linear root. The signs differ, so Pi - Pj is not zero.
    const scalar lin = Pi/(Pi - Pj);

    const scalar B = Pj - Pi - A;
    const scalar disc = B*B - 4*A*Pi;
    if (disc < 0)
    {
        // q(0) q(1) <= 0 gives a real root. Only round-off comes here.
        ++fallback;
        return lin;
    }

    // The two roots without cancellation: q/A and Pi/q.
    const scalar q = -0.5*(B + (B >= 0 ? 1 : -1)*Foam::sqrt(disc));
    scalar t = lin;
    bool found = false;
    if (q != 0)
    {
        const scalar r = Pi/q;
        if (r >= -1e-9 && r <= 1 + 1e-9)
        {
            t = r;
            found = true;
        }
    }
    if (A != 0)
    {
        const scalar r = q/A;
        if
        (
            r >= -1e-9 && r <= 1 + 1e-9
         && (!found || mag(r - lin) < mag(t - lin))
        )
        {
            t = r;
            found = true;
        }
    }
    if (!found)
    {
        ++fallback;
    }
    return min(max(t, scalar(0)), scalar(1));
}


scalar quadricRootsPhaseIndicator::tetNegativeShare
(
    const scalar P[4],
    const scalar A[4][4],
    label& fallback
)
{
    label in[4];
    label out[4];
    label nIn = 0;
    label nOut = 0;
    for (label v = 0; v < 4; ++v)
    {
        if (P[v] < 0) { in[nIn++] = v; } else { out[nOut++] = v; }
    }

    if (nIn == 0) return 0;
    if (nIn == 4) return 1;

    if (nIn == 1)
    {
        const label i = in[0];
        scalar s = 1;
        for (label k = 0; k < 3; ++k)
        {
            s *= rootShare(P[i], P[out[k]], A[i][out[k]], fallback);
        }
        return s;
    }
    if (nIn == 3)
    {
        const label i = out[0];
        scalar s = 1;
        for (label k = 0; k < 3; ++k)
        {
            s *= rootShare(P[i], P[in[k]], A[i][in[k]], fallback);
        }
        return 1 - s;
    }

    // Two vertices inside (a, d), two outside (j1, j2). The wedge between
    // a, d and the roots b (a -> j1), c (a -> j2), e (d -> j1), f (d -> j2):
    // tetrahedron (a b c d), then (b c d e) + (c d e f) for the diagonal c-e
    // of the root quadrilateral, or (b c d f) + (b d e f) for the diagonal b-f.
    const label a = in[0], d = in[1], j1 = out[0], j2 = out[1];
    const scalar tb = rootShare(P[a], P[j1], A[a][j1], fallback);
    const scalar tc = rootShare(P[a], P[j2], A[a][j2], fallback);
    const scalar te = rootShare(P[d], P[j1], A[d][j1], fallback);
    const scalar tf = rootShare(P[d], P[j2], A[d][j2], fallback);
    return
        tb*tc
      + 0.5
       *(
            (1 - tb)*tc*te + (1 - tc)*te*tf
          + tb*(1 - tc)*tf + (1 - tb)*te*tf
        );
}


void quadricRootsPhaseIndicator::calcPhaseIndicator
(
    volScalarField& alpha,
    const volScalarField& psi
)
{
    const fvMesh& mesh = mesh_;

    // The fit of the present psi. Collective: every rank calls it.
    fit_->update(psi);

    // The cells to cut: the cell values around one of the points of the cell
    // have both signs. The same on every rank that holds the point.
    const labelListList& cp = mesh.cellPoints();
    scalarField pMin(mesh.nPoints(), GREAT);
    scalarField pMax(mesh.nPoints(), -GREAT);
    forAll(cp, c)
    {
        for (const label p : cp[c])
        {
            pMin[p] = min(pMin[p], psi[c]);
            pMax[p] = max(pMax[p], psi[c]);
        }
    }
    syncTools::syncPointList(mesh, pMin, minEqOp<scalar>(), scalar(GREAT));
    syncTools::syncPointList(mesh, pMax, maxEqOp<scalar>(), scalar(-GREAT));

    const pointField&  points      = mesh.points();
    const faceList&    faces       = mesh.faces();
    const vectorField& faceCentres = mesh.faceCentres();
    const vectorField& cellCentres = mesh.cellCentres();

    label nCut = 0;
    label nLinear = 0;
    label nSign = 0;
    label nFallback = 0;
    label nAtPatch = 0;
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();

    forAll(alpha, c)
    {
        alpha[c] = (psi[c] < 0) ? 1 : 0;

        bool cutCell = false;
        for (const label p : cp[c])
        {
            if (pMin[p] <= 0 && pMax[p] >= 0) { cutCell = true; break; }
        }
        if (!cutCell) continue;

        vector g(Zero);
        symmTensor H(Zero);
        const label order = fit_->fitDerivatives(c, g, H);
        if (order == 0)
        {
            ++nSign;
            continue;
        }
        ++nCut;
        if (order == 1) ++nLinear;
        for (const label faceI : mesh.cells()[c])
        {
            if (mesh.isInternalFace(faceI)) continue;
            const polyPatch& pp = pbm[pbm.whichPatch(faceI)];
            if (!pp.coupled() && !isA<emptyPolyPatch>(pp))
            {
                ++nAtPatch;
                break;
            }
        }

        const point& xc = cellCentres[c];
        const scalar Pc = psi[c];
        auto value = [&](const vector& d)
        {
            return Pc + (g & d) + 0.5*(d & (H & d));
        };
        auto edge = [&](const vector& e)
        {
            return 0.5*(e & (H & e));
        };

        scalar liquidVol = 0;
        scalar totalVol  = 0;

        for (const label faceI : mesh.cells()[c])
        {
            const face& f = faces[faceI];
            const vector df = faceCentres[faceI] - xc;
            const scalar Pf = value(df);

            forAll(f, ip)
            {
                const vector d0 = points[f[ip]] - xc;
                const vector d1 = points[f.nextLabel(ip)] - xc;

                const scalar vol = mag((df ^ d0) & d1)/6.0;
                if (vol <= VSMALL) continue;

                const vector x[4] = {vector::zero, df, d0, d1};
                const scalar P[4] = {Pc, Pf, value(d0), value(d1)};
                scalar A[4][4];
                for (label i = 0; i < 4; ++i)
                {
                    A[i][i] = 0;
                    for (label j = i + 1; j < 4; ++j)
                    {
                        A[i][j] = edge(x[j] - x[i]);
                        A[j][i] = A[i][j];
                    }
                }

                liquidVol += tetNegativeShare(P, A, nFallback)*vol;
                totalVol  += vol;
            }
        }

        if (totalVol > VSMALL)
        {
            alpha[c] = min(max(liquidVol/totalVol, scalar(0)), scalar(1));
        }
    }

    alpha.correctBoundaryConditions();

    // Collective, on every rank.
    reduce(nCut, sumOp<label>());
    reduce(nLinear, sumOp<label>());
    reduce(nSign, sumOp<label>());
    reduce(nFallback, sumOp<label>());
    reduce(nAtPatch, sumOp<label>());
    Info<< "quadricRoots: cut cells " << nCut
        << ", of these with a linear fit " << nLinear
        << ", cells with a constant fit (sign of psi) " << nSign
        << ", edges with the linear root " << nFallback
        << ", cut cells with a boundary face " << nAtPatch << endl;
}

} // End namespace Foam

// ************************************************************************* //
