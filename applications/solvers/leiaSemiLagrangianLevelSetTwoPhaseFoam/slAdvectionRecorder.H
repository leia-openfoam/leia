/*---------------------------------------------------------------------------*\
    slAdvectionRecorder -- a DIAGNOSTIC of the coupled semi-Lagrangian step
    (2026-12-18, STATUS 11.49 item 43). Inert unless fvSolution has
        levelSet { recordAdvection true; }
    (default false; no case template renders it, a diagnostic script sets it).

    It records every call slAdv->advect(psi, Unew, Uold) of the coupled step:
    per call the trace velocity in the new slot (slRecUnew<pass>), and the old
    slot once per step (slRecUold1) unless a later pass has a different old slot
    (then slRecUold<pass> too, flag oldSame 0). The fields go in binary to the
    time directory of the call, <case>[/processorN]/<time>/ (regIOobject::
    writeObject sets the instance to the current time; MEASURED 2026-12-18 in
    the short test); the master appends one row per call
    to <case>/slRecord.csv: timeIndex, time, deltaT, pass, dtScale, oldSame.
    applications/utilities/leiaReplaySLAdvection replays the calls in the same
    order on the same mesh and decomposition (bit-identity gate), or with a
    changed set of calls (one call per step, the converged velocity).

    Cost: about 4 vector fields per step (49 MB per step at 80^3 cells).
\*---------------------------------------------------------------------------*/

#ifndef slAdvectionRecorder_H
#define slAdvectionRecorder_H

#include "volFields.H"
#include "OFstream.H"
#include "IOstreamOption.H"

namespace Foam
{

class slAdvectionRecorder
{
    const fvMesh& mesh_;
    const bool active_;
    label lastTimeIndex_;
    label pass_;
    autoPtr<volVectorField> uOld1_;
    autoPtr<OFstream> csv_;

    void writeField(const volVectorField& U, const word& name) const
    {
        const Time& runTime = mesh_.time();
        volVectorField rec
        (
            IOobject
            (
                name,
                runTime.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            U
        );
        rec.writeObject(IOstreamOption(IOstreamOption::BINARY), true);
    }

public:

    explicit slAdvectionRecorder(const fvMesh& mesh)
    :
        mesh_(mesh),
        active_
        (
            mesh.solutionDict().subDict("levelSet")
               .getOrDefault<bool>("recordAdvection", false)
        ),
        lastTimeIndex_(-1),
        pass_(0)
    {
        if (active_)
        {
            Info<< "slAdvectionRecorder: ON -- every advect call is recorded"
                << " in the time directories and slRecord.csv (diagnostic)" << endl;
            if (Pstream::master())
            {
                csv_.reset(new OFstream(mesh.time().globalPath()/"slRecord.csv"));
                csv_().precision(17);
                csv_() << "timeIndex,time,deltaT,pass,dtScale,oldSame" << nl;
            }
        }
    }

    bool active() const { return active_; }

    //- Call right after slAdv->advect(psi, Unew, Uold) with the same fields
    //  and the dt scale of that call. Collective (gMax) when active.
    void record
    (
        const volVectorField& Unew,
        const volVectorField& Uold,
        const scalar dtScale
    )
    {
        if (!active_) { return; }
        const Time& runTime = mesh_.time();
        if (runTime.timeIndex() != lastTimeIndex_)
        {
            lastTimeIndex_ = runTime.timeIndex();
            pass_ = 0;
        }
        ++pass_;

        writeField(Unew, "slRecUnew" + Foam::name(pass_));

        label oldSame = 1;
        if (pass_ == 1)
        {
            writeField(Uold, "slRecUold1");
            uOld1_.reset(new volVectorField("slRecUold1Copy", Uold));
        }
        else
        {
            const scalar d =
                gMax(mag(Uold.primitiveField() - uOld1_().primitiveField()));
            if (d != 0)
            {
                oldSame = 0;
                writeField(Uold, "slRecUold" + Foam::name(pass_));
            }
        }

        if (csv_)
        {
            csv_() << runTime.timeIndex() << ',' << runTime.value() << ','
                << runTime.deltaTValue() << ',' << pass_ << ',' << dtScale
                << ',' << oldSame << nl;
            csv_().flush();
        }
    }
};

} // End namespace Foam

#endif
