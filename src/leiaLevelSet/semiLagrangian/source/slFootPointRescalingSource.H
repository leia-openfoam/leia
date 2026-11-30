/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slFootPointRescalingSource

Description
    A research instrument (2026-11-30, a probe for the supervisor; not part of
    the pre-print): at a prescribed NUMBER of instants (t_k = k T/(n + 1), as
    slScheduledRescalingSource) psi of a cell is replaced by the signed distance
    of the cell centre to the zero set of the quadratic fit of that cell, found
    with the stabilized foot-point algorithm of the reconstruction
    (slReconstruction::footPointDistance). This is the exact distance to the
    zero set of the fit, where the second-order map of slRescalingSource is the
    root of the fit along the gradient direction only. A cell without a foot
    point (no zero set inside the trust region of its fit) keeps its value.

    Dictionary: levelSet { semiLagrangian { source { type
    scheduledFootPointRescaling; events 1; } } }.

SourceFiles
    slFootPointRescalingSource.C

\*---------------------------------------------------------------------------*/

#ifndef slFootPointRescalingSource_H
#define slFootPointRescalingSource_H

#include "slSource.H"

namespace Foam
{

class slFootPointRescalingSource
:
    public slSource
{
    label nSchedule_;
    label nDone_;

public:

    TypeName("scheduledFootPointRescaling");

    explicit slFootPointRescalingSource(const fvMesh& mesh);

    virtual ~slFootPointRescalingSource() = default;

    virtual bool active() const
    {
        return true;
    }

    virtual void apply
    (
        volScalarField& psi,
        const volVectorField& Utrajectory,
        slReconstruction& geometryFit,
        const scalar dt
    );
};

} // End namespace Foam

#endif
