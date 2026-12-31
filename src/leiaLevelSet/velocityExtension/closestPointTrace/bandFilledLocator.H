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
    Foam::bandFilledLocator

Description
    A locator of the velocity extension closestPointTrace that leaves no cell
    of a band around the interface without a point (STATUS.md 11.52,
    2026-12-30). NOT the default.

    WHY. A cell without a point keeps its own velocity. Next to a cell with a
    point the transport velocity then jumps, and the cell gradient of the
    foot integrator differentiates the jump. The gradient lines of a
    transported level set end at critical points in a growing part of the
    cells.

    HOW. The locator inside (`inner`) searches the points. The band holds the
    cells with a sign change of psi across a face and `bandLayers` layers of
    point neighbours (interfaceCellLayers.H). A band cell without a point
    takes the point and the normal of a face neighbour that has one; of
    several neighbours it takes the one whose point is nearest to its own
    centre. The sweeps are repeated until no cell changes. Each sweep reads
    the state of the sweep before, and the neighbours across processor faces
    take part, so the result does not depend on the order of the cells or on
    the decomposition.

    THE COUNT bandLayers follows from the stencils (STATUS.md 11.52 item 3):
    3 layers that the curvature of the force reads, 1 of travel, 1 of the
    quadratic at the foot, 1 of the velocity gradient of the foot integrator:
    6. A larger count is a pad.

    OUTSIDE THE BAND. `outside inner` (default): a cell keeps the result of
    the inner locator. `outside physical`: a cell has no point and keeps its
    own velocity.

    Dictionary:
        type        interfaceBandFilled;
        inner       (gradientLineStiffExact);   // nestedTraceLocator.H
        bandLayers  6;
        outside     inner;                      // or physical

SourceFiles
    bandFilledLocator.C

\*---------------------------------------------------------------------------*/

#ifndef bandFilledLocator_H
#define bandFilledLocator_H

#include "tracePointLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bandFilledLocator
:
    public tracePointLocator
{
    autoPtr<tracePointLocator> inner_;

    label bandLayers_;
    bool outsidePhysical_;

    //- Global counts of the last locate: cells with and without a point, band
    //  cells, band cells without a point of the inner locator, filled cells,
    //  band cells left without a point, sweeps, cells outside whose point was
    //  removed
    label nBand_, nWithout_, nGeom_, nMissing_, nFilled_, nLeft_, nSweeps_,
        nRemoved_;

public:

    TypeName("interfaceBandFilled");

    bandFilledLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~bandFilledLocator() = default;

    virtual void locate(const volScalarField& psi);

    //- The search of the locator inside for the listed cells, WITHOUT the
    //  fill (the fill needs the points of the cells that are not searched)
    virtual void locateCells
    (
        const volScalarField& psi,
        const labelUList& cells
    );

    virtual label nBand() const { return nBand_; }

    virtual label nWithoutPoint() const { return nWithout_; }

    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
