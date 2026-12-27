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
    Foam::closestPointTrace

Description
    Velocity extension of the semi-Lagrangian trace (STATUS 11.49 items 70 to
    72, 2026-12-25): every band cell is moved with the trace velocity of the
    solver at ITS POINT OF THE INTERFACE, so the advecting velocity is
    constant along the interface normal and the transport does not change
    |grad psi| across the interface. The interface moves as without the
    extension, because the extended velocity equals the trace velocity there.

    The model acts in extendTrace only: it gets the level set and the pair of
    trace velocities of one advect call from the solver (for the two-phase
    solver fvc::reconstruct(phi), the flux-consistent velocity) and returns
    the extended pair. It does not look up a velocity by name. correct() is
    the identity of the base class, so Uext and phiExt stay the base fields.

    Three strategy families compose it; each is selected by a dictionary word
    and can be exchanged without a change of this class or of a solver:

        traceLocator     where the point of a band cell is, and the band
                         (tracePointLocator; default interfaceCellQuadric)
        traceSampler     the velocity at a point
                         (tracePointSampler; default cellPoint)
        traceProjection  which part of that velocity the cell takes
                         (traceProjection; default normalSpeed)

    The keys carry the prefix "trace" because all velocity-extension models
    share the dictionary levelSet.velocityExtension, and haloLimited owns the
    key "sampler" (launch failure of 2026-12-25, STATUS 11.49 item 72).

    fvSolution:
        levelSet
        {
            velocityExtension
            {
                type             closestPointTrace;
                traceLocator     { type interfaceCellQuadric; }
                traceSampler     { type cellPoint; }
                traceProjection  { type normalSpeed; }
            }
        }
    with levelSet.semiLagrangian.traceFlux physical (the default): the trace
    is reconstruct(phi) and this model extends it.

    MEASURED in the replay of the per-cell oscillating droplet (item 71): the
    kink of |grad psi| at the interface is 5 % of its size without the
    extension and less, no drift over 25 ms, the motion of the interface
    within 1 %. NOT MEASURED YET: a coupled run, a kinematic convergence
    study, a polyhedral mesh. The edge of the band is an open defect.

SourceFiles
    closestPointTrace.C

\*---------------------------------------------------------------------------*/

#ifndef closestPointTrace_H
#define closestPointTrace_H

#include "velocityExtension.H"
#include "tracePointLocator.H"
#include "tracePointSampler.H"
#include "traceProjection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class closestPointTrace
:
    public velocityExtension
{
protected:

    autoPtr<tracePointLocator> locator_;
    autoPtr<tracePointSampler> sampler_;
    autoPtr<traceProjection> projection_;

    //- The input of the last search: the cell centres, and psi in the cells
    //  and on the patches. The search depends on nothing else.
    vectorField lastCentres_;
    scalarField lastPsi_;
    bool located_;

    //- Search the closest points of psi, unless psi and the mesh are, on
    //  every rank, bit for bit those of the last search (the outer iterations
    //  of one step start from the same psi^n). Collective. True: searched.
    bool locate(const volScalarField& psi);

    //- A sub-dictionary of velocityExtension with a default type
    static dictionary strategyDict
    (
        const dictionary& parent,
        const word& key,
        const word& defaultType
    );


public:

    TypeName("closestPointTrace");

    closestPointTrace(const fvMesh& mesh);

    virtual ~closestPointTrace() = default;

    //- The extended copy of U for a located level set: every band cell of
    //  the locator takes the projected sample of U at its point; every other
    //  cell keeps U. Also used by leiaReplaySLAdvection, so that the replay
    //  and the solver run the same code.
    static tmp<volVectorField> extend
    (
        const word& name,
        const volVectorField& U,
        const tracePointLocator& locator,
        tracePointSampler& sampler,
        const traceProjection& projection,
        boolList& extended
    );

    virtual void extendTrace
    (
        const volScalarField& psi,
        const volVectorField& Unew,
        const volVectorField& Uold,
        tmp<volVectorField>& tUnew,
        tmp<volVectorField>& tUold
    );

    virtual bool actsOnTrace() const { return true; }
};

} // End namespace Foam

#endif

// ************************************************************************* //
