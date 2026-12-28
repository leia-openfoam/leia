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
    Foam::fv::addedMassMomentumExtrapolated

Description
    As addedMassMomentum, with the velocity of the NEW time level for the mass
        r = ddt(rho) + div(rhoPhi)
    that the bound of the auxiliary density adds or removes (STATUS 11.49 item 130).

    DERIVATION. ddt(rho v) + div(rhoPhi v) - r v^(n+1) is the discrete rho Dv/Dt
    for every rho. addedMassMomentum uses r v^n, which leaves the force
    r (v^(n+1) - v^n) = O(dt) in the cells where the bound acts. Here
        v^(n+1) ~ v^n + (dt^n/dt^(n-1)) (v^n - v^(n-1)),
    an error of O(dt^2). The term is explicit and constant in the outer
    iterations. A uniform velocity is an exact solution, as before.

    system/fvOptions:

        addedMassMomentum
        {
            type    addedMassMomentumExtrapolated;
            fields  (U);
            rhoPhi  rhoPhi;
        }

SourceFiles
    addedMassMomentumExtrapolated.C

\*---------------------------------------------------------------------------*/

#ifndef addedMassMomentumExtrapolated_H
#define addedMassMomentumExtrapolated_H

#include "fvOption.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

class addedMassMomentumExtrapolated
:
    public fv::option
{
    //- Name of the mass flux that the momentum equation convects with
    word rhoPhiName_;


public:

    TypeName("addedMassMomentumExtrapolated");

    addedMassMomentumExtrapolated
    (
        const word& sourceName,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    addedMassMomentumExtrapolated(const addedMassMomentumExtrapolated&) = delete;
    void operator=(const addedMassMomentumExtrapolated&) = delete;

    virtual ~addedMassMomentumExtrapolated() = default;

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
