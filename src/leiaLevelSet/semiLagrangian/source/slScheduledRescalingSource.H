/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slScheduledRescalingSource

Description
    The algebraic rescaling of slRescalingSource at a prescribed NUMBER of
    instants: `events n` applies the map n times, in the first step that
    reaches t_k = k T/(n + 1), k = 1..n, with T the end time of the run. One
    event is at T/2, two events are at T/3 and 2T/3. Between the events the
    source does nothing; with `events 0` (the default) it never acts.

    The map, its region and its keys are those of slRescalingSource; this class
    requires `trigger everyStep` (the base class then applies the map in every
    call that this class passes on).

    A study instrument (2026-11-30): the number of events is chosen by the
    study. It is not a trigger rule. The automatic trigger on max||g| - 1| of
    the base class is not cleared by its own action (negative log, 2026-11-23).

    Dictionary: levelSet { semiLagrangian { source { type scheduledRescaling;
    events 1; trigger everyStep; order second; } } }.

SourceFiles
    slScheduledRescalingSource.C

\*---------------------------------------------------------------------------*/

#ifndef slScheduledRescalingSource_H
#define slScheduledRescalingSource_H

#include "slRescalingSource.H"

namespace Foam
{

class slScheduledRescalingSource
:
    public slRescalingSource
{
    //- Number of events of the run, and the events done.
    label nSchedule_;
    label nDone_;

public:

    TypeName("scheduledRescaling");

    explicit slScheduledRescalingSource(const fvMesh& mesh);

    virtual ~slScheduledRescalingSource() = default;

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
