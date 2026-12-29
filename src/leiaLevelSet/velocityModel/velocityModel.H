/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021 Tomislav Maric, TU Darmstadt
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
    Foam::velocityModel

Description
    Abstract base for runtime-selectable *prescribed* (verification) advection
    velocity fields, e.g. rigid rotation, deformation, vortex. Selected by
    `velocityModel { type ...; }` in fvSolution. Sets the cell-centred velocity
    U and the volumetric face flux phi from an analytic `velocity(x)`. This is
    the verification velocity; it will be replaced by a Navier-Stokes solve.

SourceFiles
    velocityModel.C
    prescribedVelocityModels.C

\*---------------------------------------------------------------------------*/

#ifndef velocityModel_H
#define velocityModel_H

#include "fvMesh.H"
#include "fvSolution.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "Switch.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class velocityModel Declaration
\*---------------------------------------------------------------------------*/

class velocityModel
{
protected:

    const fvSolution& fvSolution_;
    const dictionary& velocityDict_;
    Switch isOscillating_;
    const scalar tau_;

    //- velocityModel.fluxProjection: none (default) | helmholtz. The face
    //  flux U(x_f) & S_f of an analytically solenoidal field is not discretely
    //  divergence-free; on polyhedral meshes the defect is large, and the
    //  semi-Lagrangian projectedFlux trace reconstructs its cell velocity from
    //  that flux. helmholtz projects the flux once, in setVolumetricFlux
    //  (correctFlux); the cos(pi t/tau) scaling of the reversed tests keeps it
    //  divergence-free. Set by the token FLUX_PROJECTION, helmholtz in the
    //  polyhedral parameter layer (cases/<case>_poly.parameter) only.
    word fluxProjection_;

public:

    //- Runtime type information
    TypeName("none");

    // Declare run-time constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        velocityModel,
        Mesh,
        (
            const fvMesh& mesh
        ),
        (mesh)
    );

    // Constructors

        //- Construct from mesh (reads fvSolution velocityModel sub-dict)
        velocityModel(const fvMesh& mesh);

    // Selectors

        //- Select from fvSolution velocityModel.type
        static autoPtr<velocityModel> New(const fvMesh& mesh);

    //- Destructor
    virtual ~velocityModel() = default;

    // Member Functions

        Switch isOscillating() const
        {
            return isOscillating_;
        }

        //- Reversal period tau (defaults to endTime). Lets a consumer
        //  reconstruct the analytic velocity at any time as
        //  velocity(x) * oscillationFactor(t, tau()).
        scalar tau() const
        {
            return tau_;
        }

        scalar oscillationFactor(const scalar time, const scalar tau) const;

        // The prescribed velocity at a time t (2026-12-29, for rotatingFrame).
        // The defaults are the product velocity(x)*oscillationFactor(t) with
        // the expressions that the solvers had before.

            //- True if the velocity is not a product of a function of x and
            //  a function of t, because the frame moves
            virtual bool movingFrame() const
            {
                return false;
            }

            //- The point x of the laboratory in the frame of the flow
            //  velocity(x) at the time t; the frames agree at t = 0
            virtual vector toFlowFrame(const vector& x, const scalar t) const
            {
                return x;
            }

            //- The velocity at the point x and the time t
            virtual vector velocityAt(const vector& x, const scalar t) const
            {
                const scalar f =
                    isOscillating() ? oscillationFactor(t, tau_) : scalar(1);
                return f*velocity(x);
            }

            //- The cell velocity of a reversed flow at the time t; U0 is the
            //  field of setVelocity
            virtual void velocityAt
            (
                volVectorField& U,
                const volVectorField& U0,
                const scalar t
            ) const;

            //- The volumetric flux of a reversed flow at the time t; phi0 is
            //  the field of setVolumetricFlux
            virtual tmp<surfaceScalarField> fluxAt
            (
                const surfaceScalarField& phi0,
                const scalar t
            ) const;

        //- Scale U and phi by cos(pi t / tau) for reversed (oscillating) tests
        virtual void oscillateVelocity
        (
            volVectorField& U,
            const volVectorField& U0,
            surfaceScalarField& phi,
            const surfaceScalarField& phi0,
            const Time& runTime
        ) const;

        //- Analytic velocity at a point (implemented by concrete models)
        virtual vector velocity(const vector& x) const;

        //- The velocity that setVelocity and setVolumetricFlux write
        virtual vector fieldVelocity(const vector& x) const
        {
            return velocity(x);
        }

        //- Fill U from velocity(cellCentre) on internal + boundary fields
        virtual void setVelocity(volVectorField& U) const;

        //- Fill phi from velocity(faceCentre) & Sf on internal + boundary
        //  faces, report its divergence, and project it when
        //  fluxProjection is helmholtz
        virtual void setVolumetricFlux(surfaceScalarField& phi) const;

        //- The selected flux projection (none | helmholtz)
        const word& fluxProjection() const
        {
            return fluxProjection_;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
