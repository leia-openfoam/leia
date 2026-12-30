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

#include "exactFlowInterfaceMarkersLocator.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"
#include "labelVector.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(exactFlowInterfaceMarkersLocator, 0);
    addToRunTimeSelectionTable
    (
        tracePointLocator,
        exactFlowInterfaceMarkersLocator,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::exactFlowInterfaceMarkersLocator::exactFlowInterfaceMarkersLocator
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointLocator(mesh, dict),
    flow_(velocityModel::New(mesh)),
    x_(),
    xm_(),
    nm_(),
    time_(0),
    eps_(0),
    nCells_(0), nClipped_(0),
    meanDistance_(0)
{
    const dictionary& surfDict =
        mesh.solutionDict().subDict("levelSet").subDict("implicitSurface");
    if (surfDict.get<word>("type") != "implicitSphere")
    {
        FatalIOErrorInFunction(surfDict)
            << "exactFlowInterfaceMarkers needs the surface implicitSphere"
            << exit(FatalIOError);
    }
    const point centre(surfDict.get<point>("center"));
    const scalar R = surfDict.get<scalar>("radius");
    const label M = dict.getOrDefault<label>("markers", 200000);
    const scalar pi = constant::mathematical::pi;
    const scalar golden = pi*(3.0 - Foam::sqrt(5.0));

    eps_ = 1e-5*R;
    x_.setSize(3*M);
    for (label i = 0; i < M; ++i)
    {
        const scalar z = 1.0 - (2.0*i + 1.0)/M;
        const scalar r = Foam::sqrt(max(scalar(0), 1.0 - z*z));
        const vector N(r*Foam::cos(golden*i), r*Foam::sin(golden*i), z);
        // two unit tangents with e1 ^ e2 = N
        const vector a(mag(N.z()) < 0.9 ? vector(0, 0, 1) : vector(1, 0, 0));
        const vector e1(normalised(N ^ a));
        const vector e2(N ^ e1);
        x_[3*i] = centre + R*N;
        x_[3*i + 1] = centre + R*normalised(N + (eps_/R)*e1);
        x_[3*i + 2] = centre + R*normalised(N + (eps_/R)*e2);
    }
    xm_.setSize(M);
    nm_.setSize(M);

    Info<< "exactFlowInterfaceMarkers: " << M << " material points of the"
        << " sphere give the closest point of the EXACT interface"
        << " (a diagnostic)" << endl;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::exactFlowInterfaceMarkersLocator::advance(const scalar t)
{
    if (t < time_ - 1e-12)
    {
        FatalErrorInFunction
            << "the markers are at the time " << time_ << ", after " << t
            << exit(FatalError);
    }
    const label nSteps = label(std::ceil((t - time_)/0.005 - 1e-9));
    if (nSteps > 0)
    {
        const scalar dt = (t - time_)/nSteps;
        for (label s = 0; s < nSteps; ++s)
        {
            const scalar ta = time_ + s*dt;
            forAll(x_, i)
            {
                const point x(x_[i]);
                const vector k1(flow_->velocityAt(x, ta));
                const vector k2(flow_->velocityAt(x + 0.5*dt*k1, ta + 0.5*dt));
                const vector k3(flow_->velocityAt(x + 0.5*dt*k2, ta + 0.5*dt));
                const vector k4(flow_->velocityAt(x + dt*k3, ta + dt));
                x_[i] = x + (dt/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
            }
        }
        time_ = t;
    }
    forAll(xm_, i)
    {
        xm_[i] = x_[3*i];
        nm_[i] = normalised
        (
            (x_[3*i + 1] - x_[3*i]) ^ (x_[3*i + 2] - x_[3*i])
        );
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::exactFlowInterfaceMarkersLocator::locate(const volScalarField& psi)
{
    const Time& runTime = mesh_.time();
    // psi is psi^n; the clock shows t^{n+1}
    advance(runTime.value() - runTime.deltaTValue());

    // -- the bins: cubes of two cell sizes over the box of the mesh
    const boundBox& bb = mesh_.bounds();
    const scalar g = 2.0*Foam::cbrt(gMin(mesh_.V().field()));
    labelVector n;
    for (direction d = 0; d < 3; ++d)
    {
        n[d] = max(label(1), label(std::ceil(bb.span()[d]/g)));
    }
    auto binOf = [&](const point& p)
    {
        labelVector b;
        for (direction d = 0; d < 3; ++d)
        {
            b[d] = min(n[d] - 1, max(label(0), label((p[d] - bb.min()[d])/g)));
        }
        return b;
    };
    const label nBins = n.x()*n.y()*n.z();
    labelList start(nBins + 1, Zero);
    forAll(xm_, i)
    {
        const labelVector b(binOf(xm_[i]));
        ++start[b.x() + n.x()*(b.y() + n.y()*b.z()) + 1];
    }
    for (label b = 0; b < nBins; ++b) { start[b + 1] += start[b]; }
    labelList fill(start);
    labelList ids(xm_.size());
    forAll(xm_, i)
    {
        const labelVector b(binOf(xm_[i]));
        ids[fill[b.x() + n.x()*(b.y() + n.y()*b.z())]++] = i;
    }
    const label rMax = max(n.x(), max(n.y(), n.z()));

    const vectorField& C = mesh_.cellCentres();
    const label nC = mesh_.nCells();
    points_.setSize(nC);
    normals_.setSize(nC);
    inBand_.setSize(nC);
    inBand_ = true;

    nClipped_ = 0;
    scalar sumD = 0;
    forAll(C, c)
    {
        const point& x = C[c];
        const labelVector b0(binOf(x));
        scalar best = GREAT;
        label m = -1;
        auto visit = [&](const label i, const label j, const label k)
        {
            if (i < 0 || j < 0 || k < 0 || i >= n.x() || j >= n.y() || k >= n.z())
            {
                return;
            }
            const label b = i + n.x()*(j + n.y()*k);
            for (label q = start[b]; q < start[b + 1]; ++q)
            {
                const scalar d = magSqr(xm_[ids[q]] - x);
                if (d < best || (d == best && ids[q] < m)) { best = d; m = ids[q]; }
            }
        };
        for (label r = 0; r <= rMax; ++r)
        {
            // a bin of the ring r is at least (r - 1) g away
            if (m >= 0 && sqr((r - 1)*g) > best) { break; }
            for (label di = -r; di <= r; ++di)
            {
                for (label dj = -r; dj <= r; ++dj)
                {
                    if (mag(di) == r || mag(dj) == r)
                    {
                        for (label dk = -r; dk <= r; ++dk)
                        {
                            visit(b0.x() + di, b0.y() + dj, b0.z() + dk);
                        }
                    }
                    else
                    {
                        visit(b0.x() + di, b0.y() + dj, b0.z() - r);
                        if (r) { visit(b0.x() + di, b0.y() + dj, b0.z() + r); }
                    }
                }
            }
        }
        const vector& nrm = nm_[m];
        const vector off(x - xm_[m]);
        vector t(off - (off & nrm)*nrm);
        if (mag(t) > g) { t *= g/mag(t); ++nClipped_; }
        points_[c] = xm_[m] + t;
        normals_[c] = nrm;
        sumD += mag(x - points_[c]);
    }

    nCells_ = nC;
    reduce(nCells_, sumOp<label>());
    reduce(nClipped_, sumOp<label>());
    reduce(sumD, sumOp<scalar>());
    meanDistance_ = sumD/max(nCells_, label(1));
}


void Foam::exactFlowInterfaceMarkersLocator::report(Ostream& os) const
{
    os  << "exactFlowInterfaceMarkers: closest points of the exact interface"
        << " at t = " << time_ << " for " << nCells_ << " cells, mean distance "
        << meanDistance_ << ", " << nClipped_
        << " tangential offsets limited to one bin";
}

// ************************************************************************* //
