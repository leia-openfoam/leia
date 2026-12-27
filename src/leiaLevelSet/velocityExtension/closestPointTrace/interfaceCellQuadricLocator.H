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
    Foam::interfaceCellQuadricLocator

Description
    The closest point of every band cell on the quadratic of an INTERFACE
    cell (STATUS 11.49 item 71, measured in the replay utility; moved here
    in item 72).

    The interface cells are the cells with a sign change of psi against a
    face neighbour (processor faces included). Each has the quadratic of psi
    of the fit `fit` (default cubicLatticeQuadraticWeightedLeastSquares).
    Every cell takes its closest point on the quadratic of ONE interface cell:
    the one whose centre is nearest to that closest point. The search goes in
    Jacobi sweeps over the face neighbours: a cell tests the quadratics that
    its neighbours use. The data of a quadratic travel as cell fields, so the
    patch exchange carries them over processor boundaries. At equal distance
    the interface cell whose centre is first in (x, y, z) wins, so the choice
    does not depend on the decomposition. A point is accepted within `layers`
    cells of the cell and within `trust` cells of the centre of its interface
    cell. All cells on one normal use one quadratic: the point and the normal
    are single-valued.

    Compact per sweep, no global search, no structured index.

    Dictionary:
        type    interfaceCellQuadric;
        fit     cubicLatticeQuadraticWeightedLeastSquares;
        layers  6;      // reach of the band in cells. NOT DERIVED: the value
                        // of the replay of item 71; the rule for the band
                        // edge is open (STATUS 11.49 item 71).
        trust   2;      // cells; the cell that holds the point can be a
                        // point neighbour of the nearest interface cell

    The cell size is the smallest distance of two cell centres of the mesh
    (one size for the whole mesh: a mesh with several refinement levels needs
    a local size, not done here).

SourceFiles
    interfaceCellQuadricLocator.C

\*---------------------------------------------------------------------------*/

#ifndef interfaceCellQuadricLocator_H
#define interfaceCellQuadricLocator_H

#include "tracePointLocator.H"
#include "slReconstruction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class interfaceCellQuadricLocator
:
    public tracePointLocator
{
    autoPtr<slReconstruction> fit_;
    scalar layers_;
    scalar trust_;
    scalar h_;

    //- Counts of the last locate (global)
    label nBand_, nNoConv_, nTrust_, nSrc_, nSrcBad_, nSweeps_;
    scalar mMean_, mMax_;


protected:

    //- The cell size of the tolerances
    scalar h() const { return h_; }

    //- The closest point of the point a (relative to the centre of the fit)
    //  on P(d) = ps + g.d + d.H.d/2 = 0
    virtual bool footOn
    (
        const vector& a,
        const scalar ps,
        const vector& g,
        const symmTensor& H,
        vector& d
    ) const;


public:

    TypeName("interfaceCellQuadric");

    interfaceCellQuadricLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~interfaceCellQuadricLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual label nBand() const { return nBand_; }
    virtual label nWithoutPoint() const { return nNoConv_ + nTrust_; }
    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
