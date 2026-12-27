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
    Foam::fv::addedMassMomentum

Description
    The momentum of the mass that the bound of the auxiliary density adds or
    removes (STATUS 11.49 item 85, 2026-12-27).

    THE DEFECT. The momentum equation uses the density of the auxiliary mass
    equation, ddt(rho) + div(rhoPhi) = 0, so that a uniform velocity is a
    solution of ddt(rho U) + div(rhoPhi U) = 0. The bound of that density
    (massFlux.boundRho: min(rho1, rho2) <= rho <= max) adds the mass

        r = ddt(rho) + div(rhoPhi)          [kg/(m^3 s)]

    to a cell, and the momentum equation gives this mass the velocity ZERO.
    A cell that moves with U then feels the false force -r U. MEASURED (item
    84, droplet in a uniform stream, exact curvature): 0.046 m/s of false
    velocity with the bound, 2e-9 m/s without it. Without the bound the run
    DIVERGED (density out of its range), so the bound has to stay.

    THE REMEDY. The added mass gets the velocity that the cell had at the old
    time level:

        ddt(rho U) + div(rhoPhi U) = ... + r U^n.

    A uniform velocity is again an exact solution, for every rho. The old
    velocity makes the term explicit and constant in the outer iterations; the
    implicit form r U^{n+1} would be the equation without the bound. Where the
    bound does not act, r is round-off and so is the term.

    system/fvOptions (absent: nothing changes):
        addedMassMomentum
        {
            type    addedMassMomentum;
            fields  (U);
            rhoPhi  rhoPhi;     // the mass flux of div(rhoPhi,U)
        }

SourceFiles
    addedMassMomentum.C

\*---------------------------------------------------------------------------*/

#ifndef addedMassMomentum_H
#define addedMassMomentum_H

#include "fvOption.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

class addedMassMomentum
:
    public fv::option
{
    //- Name of the mass flux that the momentum equation convects with
    word rhoPhiName_;


public:

    TypeName("addedMassMomentum");

    addedMassMomentum
    (
        const word& sourceName,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    addedMassMomentum(const addedMassMomentum&) = delete;
    void operator=(const addedMassMomentum&) = delete;

    virtual ~addedMassMomentum() = default;

    //- The source of the momentum equation with a variable density
    virtual void addSup
    (
        const volScalarField& rho,
        fvMatrix<vector>& eqn,
        const label fieldi
    );

    //- Read the dictionary
    virtual bool read(const dictionary& dict);
};

} // End namespace fv
} // End namespace Foam

#endif

// ************************************************************************* //
