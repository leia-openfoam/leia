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
    Foam::tangentialInterfaceFit

Description
    One least-squares polynomial along the interface through data at interface
    points, read at any point near the interface (STATUS 11.49 item 117,
    2026-12-27). The velocity of the interface (trace sampler forceConjugate)
    and the curvature of the capillary force (curvatureTrace tangentialFit)
    are read with this one operator.

    Data points: one per cell that the capillary force acts on (support cell):
    the interface point x_c of the cell and the area vector
        N_c = sum_f w_cf (alpha_N - alpha_P) S_f,
    w_cf the weights of the linear interpolation. The value at a point p is
    the constant term of the polynomial of the given degree in the two
    tangential coordinates, weights |N_c| (1 - r^2/rho^2)^2, rho = reach
    cells. A constant is reproduced to round-off. A fit that is not determined
    falls back to a lower degree; the counts are global.

    THE SHEET (STATUS 11.49 item 120, 2026-12-28). Where a phase is thinner
    than the reach, the interface has two sheets inside the reach, and the
    tangential coordinates do not separate them. `sheet all` (default) takes
    every data point. `sheet same` takes only the points with N . N_0 > 0,
    N_0 the area vector of the data point closest to p. NOT A METHOD, and NOT
    inert for a sphere: the area vectors of cells with a very small cut are
    tilted, so a few pairs on ONE sheet have N . N_0 <= 0 (weight below 2e-3,
    same_sheet_test_sphere.py). It did not lower the volume gain of case B.

    The data of all ranks are gathered (a surface, not a volume): the result
    does not depend on the decomposition.

SourceFiles
    tangentialInterfaceFit.C

\*---------------------------------------------------------------------------*/

#ifndef tangentialInterfaceFit_H
#define tangentialInterfaceFit_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "globalIndex.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class tangentialInterfaceFit
{
    const fvMesh& mesh_;
    label degree_;
    scalar reach_;
    bool sameSheet_;

    //- Row r: the value at target rowTarget_[r]
    labelList rowTarget_, rowStart_, rowIndex_;
    scalarField rowWeight_;
    label nQuadratic_, nLinear_, nMean_, nNone_;

    //- Data points left out because they lie on another sheet
    label nOtherSheet_;

public:

    //- Reads sheet (all | same), degree (default 2) and reach (default 3 cells: the smallest whole
    //  number for which the quadratic fit is stable, item 117)
    tangentialInterfaceFit(const fvMesh& mesh, const dictionary& dict);

    //- Fill the rows. x, N: the data points of all ranks (gathered)
    void build
    (
        const pointField& targets,
        const pointField& x,
        const vectorField& N
    );

    label nRows() const { return rowTarget_.size(); }
    label target(const label r) const { return rowTarget_[r]; }

    //- The value of row r from the data of all ranks
    template<class Type>
    Type value(const label r, const Field<Type>& data) const
    {
        Type s(Zero);
        for (label q = rowStart_[r]; q < rowStart_[r+1]; ++q)
        {
            s += rowWeight_[q]*data[rowIndex_[q]];
        }
        return s;
    }

    //- Print the counts of the degrees
    void report(Ostream& os) const;

    //- The support cells of this rank, their area vectors N_c and, for a flux,
    //  b_c = sum_f w_cf (alpha_N - alpha_P) phi_f
    static void support
    (
        const volScalarField& alpha,
        const surfaceScalarField* phi,
        labelList& cells,
        vectorField& N,
        scalarField& b
    );

    //- The data of all ranks, in the order of the ranks
    template<class Type>
    static Field<Type> gathered(const UList<Type>& mine)
    {
        const globalIndex gi(mine.size());
        List<Type> all;
        gi.gather(mine, all);
        Pstream::broadcast(all);
        return Field<Type>(std::move(all));
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
