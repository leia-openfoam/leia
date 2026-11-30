/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slScheduledRescalingSource.H"
#include "addToRunTimeSelectionTable.H"
#include "Time.H"

namespace Foam
{
    defineTypeNameAndDebug(slScheduledRescalingSource, 0);
    addToRunTimeSelectionTable(slSource, slScheduledRescalingSource, Mesh);
}


Foam::slScheduledRescalingSource::slScheduledRescalingSource(const fvMesh& mesh)
:
    slRescalingSource(mesh),
    nSchedule_(dict_.getOrDefault<label>("events", 0)),
    nDone_(0)
{
    if (nSchedule_ < 0)
    {
        FatalIOErrorInFunction(dict_)
            << "events must be >= 0" << exit(FatalIOError);
    }
    if (dict_.getOrDefault<word>("trigger", "gradientDeviation") != "everyStep")
    {
        FatalIOErrorInFunction(dict_)
            << "scheduledRescaling requires `trigger everyStep`: this class"
            << " decides when the map of the base class runs"
            << exit(FatalIOError);
    }
    Info<< "slScheduledRescalingSource: " << nSchedule_
        << " event(s) at t_k = k T/(n + 1), T = "
        << mesh.time().endTime().value() << endl;
}


void Foam::slScheduledRescalingSource::apply
(
    volScalarField& psi,
    const volVectorField& Utrajectory,
    slReconstruction& geometryFit,
    const scalar dt
)
{
    if (nDone_ >= nSchedule_) { return; }

    const scalar T = mesh_.time().endTime().value();
    const scalar tk = scalar(nDone_ + 1)*T/scalar(nSchedule_ + 1);
    if (mesh_.time().value() < tk - 1e-10*T) { return; }

    ++nDone_;
    Info<< "slScheduledRescalingSource: event " << nDone_ << " of "
        << nSchedule_ << " at t = " << mesh_.time().value() << endl;
    slRescalingSource::apply(psi, Utrajectory, geometryFit, dt);
}

// ************************************************************************* //
