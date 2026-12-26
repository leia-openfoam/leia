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
    Foam::uncutCellQuadricLocator

Description
    The locator interfaceCellQuadric with ONE change (STATUS 11.49 item 74,
    2026-12-26): every cell that the zero set CAN CUT is not in the band. A
    cell can be cut if the distance between its centre and its interface
    point is at most the largest distance between its centre and one of its
    points (the radius of the sphere about the cell). These cells keep the
    trace velocity of the solver, which is consistent with their own face
    fluxes; the cells that cannot be cut take the velocity of their interface
    point as before. The radius comes from the mesh, so the rule holds on a
    polyhedral mesh too.

    WHY (item 74). The locator offInterfaceCellQuadric of item 73 takes out
    the cells with a sign change of psi against a FACE neighbour. A cell that
    the zero set cuts only at a corner has no such sign change, so item 73
    left exactly the corner-cut cells in the band, and these are the cells of
    the hypothesis H-corner. MEASURED on arm EXT2 of item 73 (solver CSV,
    while it runs): max|U| = 0.088, 0.083, 0.078 m/s at steps 20, 80, 160;
    the arm EXT of item 72 has 0.091, 0.082, 0.090 and the baseline 0.058,
    0.049, 0.057. The early excess of the gas velocity is still there.

    PRE-REGISTERED (2026-12-26, before the run; arm EXT2b = EXT of item 72
    with traceLocator uncutCellQuadric, one change; uniform N = 80, 16 ranks,
    tree leia-amr-ve3 = tree leia-amr-ve2 plus this class):
      U-early  max|U| at steps 20, 80, 160. H-corner SUPPORTED if at most
               1.15 times the baseline (0.058, 0.049, 0.057 m/s) at all three.
               FALSIFIED if 0.9 times EXT2 or more (0.088, 0.083, 0.078) at
               all three: the early excess then comes from cells that the
               zero set cannot cut.
      E0, G, U, E1, K and H-kink as in item 73, against the same baseline.
      W        the cumulative work of the grid-scale part of the curvature on
               the face flux at 2.0 ms (leiaKineticEnergyBudget, PsigmaFace -
               PsigmaSmooth): baseline -0.170 nJ, EXT -0.020 nJ (item 74).
               Reported; it shows how much of the sink returns when the cut
               cells move with their own velocity again.
      Control  the baseline is not repeated: the class adds one file to the
               library and changes no existing class; tree ve2 passed the
               control C0 of item 73 if the other agent reports so, and tree
               ve3 is checked by 142 steps of the baseline against veBASE.

    Dictionary:
        type    uncutCellQuadric;
        (the entries of interfaceCellQuadric)

SourceFiles
    uncutCellQuadricLocator.C

\*---------------------------------------------------------------------------*/

#ifndef uncutCellQuadricLocator_H
#define uncutCellQuadricLocator_H

#include "interfaceCellQuadricLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class uncutCellQuadricLocator
:
    public interfaceCellQuadricLocator
{
    //- Per cell: the largest distance between the centre and a point
    scalarField cellRadius_;

    //- Global counts of the last locate
    label nTakenOut_;
    label nBandUncut_;


public:

    TypeName("uncutCellQuadric");

    uncutCellQuadricLocator(const fvMesh& mesh, const dictionary& dict);

    virtual ~uncutCellQuadricLocator() = default;

    virtual void locate(const volScalarField& psi);

    virtual label nBand() const { return nBandUncut_; }
    virtual void report(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
