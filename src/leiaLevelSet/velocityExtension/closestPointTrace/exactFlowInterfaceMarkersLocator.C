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
#include "indexedOctree.H"
#include "treeDataPoint.H"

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
    secondOrder_(dict.getOrDefault<bool>("secondOrder", false)),
    stride_(secondOrder_ ? 6 : 3),
    tree_(nullptr),
    far_(0), limit_(0),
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

    // the second-order form takes second differences: a larger distance
    eps_ = (secondOrder_ ? 1e-3 : 1e-5)*R;
    x_.setSize(stride_*M);
    for (label i = 0; i < M; ++i)
    {
        const scalar z = 1.0 - (2.0*i + 1.0)/M;
        const scalar r = Foam::sqrt(max(scalar(0), 1.0 - z*z));
        const vector N(r*Foam::cos(golden*i), r*Foam::sin(golden*i), z);
        // two unit tangents with e1 ^ e2 = N
        const vector a(mag(N.z()) < 0.9 ? vector(0, 0, 1) : vector(1, 0, 0));
        const vector e1(normalised(N ^ a));
        const vector e2(N ^ e1);
        const label j = stride_*i;
        x_[j] = centre + R*N;
        x_[j + 1] = centre + R*normalised(N + (eps_/R)*e1);
        x_[j + 2] = centre + R*normalised(N + (eps_/R)*e2);
        if (secondOrder_)
        {
            x_[j + 3] = centre + R*normalised(N - (eps_/R)*e1);
            x_[j + 4] = centre + R*normalised(N - (eps_/R)*e2);
            x_[j + 5] = centre + R*normalised(N + (eps_/R)*(e1 + e2));
        }
    }
    xm_.setSize(M);
    nm_.setSize(M);

    Info<< "exactFlowInterfaceMarkers: " << M << " material points of the"
        << " sphere give the closest point of the EXACT interface"
        << " (a diagnostic)"
        << (secondOrder_ ? ", second order in the marker spacing" : "")
        << endl;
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
        const label j = stride_*i;
        xm_[i] = x_[j];
        nm_[i] = normalised((x_[j + 1] - x_[j]) ^ (x_[j + 2] - x_[j]));
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::exactFlowInterfaceMarkersLocator::closest
(
    const point& x,
    point& p,
    vector& n
) const
{
    const label m = tree_().findNearest(x, far_).index();
    if (m < 0)
    {
        FatalErrorInFunction
            << "no marker found for the point " << x << exit(FatalError);
    }
    if (secondOrder_)
    {
        // the map of the two material coordinates (a, b) of the marker to
        // the space, to second order: X = X0 + a T1 + b T2
        //   + (a^2 T11 + 2 a b T12 + b^2 T22)/2; the point of X nearest to x
        //   by Newton steps for (a, b)
        const label j = stride_*m;
        const point& X0 = x_[j];
        const vector T1((x_[j + 1] - x_[j + 3])/(2*eps_));
        const vector T2((x_[j + 2] - x_[j + 4])/(2*eps_));
        const vector T11((x_[j + 1] - 2*X0 + x_[j + 3])/sqr(eps_));
        const vector T22((x_[j + 2] - 2*X0 + x_[j + 4])/sqr(eps_));
        const vector T12
        (
            (x_[j + 5] - X0 - eps_*(T1 + T2) - 0.5*sqr(eps_)*(T11 + T22))
           /sqr(eps_)
        );
        scalar a = 0, b = 0;
        vector Xa(T1), Xb(T2);
        point X(X0);
        bool ok = true;
        for (label it = 0; it < 12; ++it)
        {
            const vector r(X - x);
            const scalar ga = r & Xa, gb = r & Xb;
            scalar haa = (Xa & Xa) + (r & T11);
            scalar hab = (Xa & Xb) + (r & T12);
            scalar hbb = (Xb & Xb) + (r & T22);
            scalar det = haa*hbb - hab*hab;
            if (haa <= 0 || det <= 0)
            {
                // beyond a centre of curvature: the step of Gauss and Newton
                haa = Xa & Xa; hab = Xa & Xb; hbb = Xb & Xb;
                det = haa*hbb - hab*hab;
            }
            const scalar da = -(hbb*ga - hab*gb)/det;
            const scalar db = -(haa*gb - hab*ga)/det;
            a += da; b += db;
            Xa = T1 + a*T11 + b*T12;
            Xb = T2 + a*T12 + b*T22;
            X = X0 + a*T1 + b*T2 + 0.5*(a*a*T11 + 2*a*b*T12 + b*b*T22);
            if (mag(X - X0) > limit_) { ok = false; break; }
            if (mag(da*Xa) + mag(db*Xb) < 1e-13) { break; }
        }
        if (ok)
        {
            p = X;
            n = normalised(Xa ^ Xb);
            return false;
        }
        // else: the first-order point below, counted
    }

    const vector& nrm = nm_[m];
    const vector off(x - xm_[m]);
    vector t(off - (off & nrm)*nrm);
    const bool clipped = secondOrder_ || (mag(t) > limit_);
    if (mag(t) > limit_) { t *= limit_/mag(t); }
    p = xm_[m] + t;
    n = nrm;
    return clipped;
}


void Foam::exactFlowInterfaceMarkersLocator::locate(const volScalarField& psi)
{
    const Time& runTime = mesh_.time();
    // psi is psi^n; the clock shows t^{n+1}
    advance(runTime.value() - runTime.deltaTValue());

    // -- the search tree of the markers; the same on every rank
    treeBoundBox bb(xm_);
    bb.inflate(0.01);
    tree_.reset
    (
        new indexedOctree<treeDataPoint>
        (
            treeDataPoint(xm_),
            bb,
            10,     // largest depth
            10.0,   // points for each leaf
            3.0
        )
    );
    far_ = magSqr(mesh_.bounds().span()) + magSqr(bb.span());
    limit_ = 2.0*Foam::cbrt(gMin(mesh_.V().field()));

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
        if (closest(C[c], points_[c], normals_[c])) { ++nClipped_; }
        sumD += mag(C[c] - points_[c]);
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
        << " tangential offsets limited to two cell sizes";
}

// ************************************************************************* //
