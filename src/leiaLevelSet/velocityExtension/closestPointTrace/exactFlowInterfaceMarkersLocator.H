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
    Foam::exactFlowInterfaceMarkersLocator

Description
    A DIAGNOSTIC of the velocity extension closestPointTrace (STATUS.md 11.52
    item 6, 2026-12-30). NOT the default, and never a method: it needs the
    exact solution of a prescribed flow, and the surface must be a sphere.

    Every cell takes the closest point of the EXACT interface and the exact
    normal there. Nothing is read from the transported level set, so the
    points carry no error of the transport and no cell is without a point.
    exactFlowLevelSet cannot give this: the exact level set of a deformation
    flow is not resolved by the mesh, and its quadratics have critical
    points (MEASURED, STATUS.md 11.52 item 5).

    THE EXACT INTERFACE is a set of material points of the initial sphere
    (`markers` points of a Fibonacci lattice). Each point and two companions
    at the distance 1e-5 R along two tangents move with the prescribed
    velocity velocityAt(x, t) (classical Runge-Kutta method, steps of at most
    0.005 in time, one step for a time step of the solver). The cross product
    of the two moved tangents is the exact normal of the interface at the
    point. Every rank moves all points, with the same bits.

    THE CLOSEST POINT of a cell centre x: the nearest marker m (an octree of
    the markers, built again in every search), then the projection of x onto
    the tangent plane of the marker,
        p = x_m + (I - n n).(x - x_m).
    The tangential part is limited to two cell sizes. The error is the spacing
    of the markers squared times the curvature.

    THE ERROR of this point is d kappa s/sqrt(2) at most (d the distance of x
    to the interface, kappa the curvature, s the marker spacing): the normal
    of the marker is not that of the foot. It is below 0.1 cell sizes for the
    cells that the transport reads.

    `secondOrder true` (used by movingClosestPointTraceErrorReport as the
    reference of an error table): five companions for each marker at the
    distance 1e-3 R give the first and second derivatives of the map from two
    material coordinates of the marker to the space, and the point of this
    quadratic patch nearest to x follows by Newton steps. The error is of
    third order in the marker spacing.

    THE TIME is that of exactFlowLevelSet: t^n = value() - deltaTValue().

    Dictionary:
        type      exactFlowInterfaceMarkers;
        markers      200000;
        secondOrder  false;

SourceFiles
    exactFlowInterfaceMarkersLocator.C

\*---------------------------------------------------------------------------*/

#ifndef exactFlowInterfaceMarkersLocator_H
#define exactFlowInterfaceMarkersLocator_H

#include "tracePointLocator.H"
#include "velocityModel.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class exactFlowInterfaceMarkersLocator
:
    public tracePointLocator
{
    autoPtr<velocityModel> flow_;

    //- The markers: positions, each followed by its two companions (3 M)
    pointField x_;

    //- Positions and unit normals of the markers (M)
    pointField xm_;
    vectorField nm_;

    //- The time of the markers
    scalar time_;

    //- Initial distance of a companion
    scalar eps_;

    //- Second order in the marker spacing: five companions for each marker
    bool secondOrder_;
    label stride_;

    //- The search tree of the markers of the last locate, the start distance
    //  of a search (squared) and the limit of the tangential offset
    autoPtr<indexedOctree<treeDataPoint>> tree_;
    scalar far_, limit_;

    //- Global counts of the last locate, and the mean distance of a cell to
    //  its point
    label nCells_, nClipped_;
    scalar meanDistance_;

    //- Move the markers to the time t
    void advance(const scalar t);

public:

    TypeName("exactFlowInterfaceMarkers");

    exactFlowInterfaceMarkersLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~exactFlowInterfaceMarkersLocator() = default;

    virtual void locate(const volScalarField& psi);

    //- The closest point p of the exact interface of the last locate to any
    //  point x, and the unit normal there. True: the tangential offset was
    //  limited. Not collective
    bool closest(const point& x, point& p, vector& n) const;

    //- The time of the markers
    scalar time() const { return time_; }

    //- The prescribed flow
    const velocityModel& flow() const { return flow_(); }

    virtual label nBand() const { return nCells_; }

    virtual label nWithoutPoint() const { return 0; }

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
