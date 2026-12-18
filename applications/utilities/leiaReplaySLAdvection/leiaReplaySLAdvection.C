/*---------------------------------------------------------------------------*\
Application
    leiaReplaySLAdvection

Description
    A DIAGNOSTIC (2026-12-18, STATUS 11.49 item 43): replays the semi-Lagrangian
    advection of a coupled run with the trace velocities that the coupled run
    recorded (leiaSemiLagrangianLevelSetTwoPhaseFoam with fvSolution
    levelSet.recordAdvection true; slAdvectionRecorder.H), with no momentum
    equation. It asks whether the change of psi that the coupled run makes is a
    property of the recorded velocity or of the way the coupled step calls the
    advection.

    The case is a copy of the recorded case: the same mesh, decomposition,
    fvSolution (levelSet.semiLagrangian and narrowBand) and psi at the start
    time. The recorded fields are read from the RECORDED case (-record <dir>,
    an absolute path): <dir>/slRecord.csv and the time directories of
    <dir>[/processorN], found by their time value (OpenFOAM writes the
    recorder's fields into the time directory of the call, see
    slAdvectionRecorder.H). Nothing is written into the recorded case.
    For every recorded time index it sets
    the recorded deltaT, increments the time, and per -mode:

      exact  every recorded call in order: psi restored to psi^n before the
             passes 2, 3, ... (as the coupled step does), advect with the
             recorded (Unew_p, Uold_p) and dt scale, narrow band after each
             call. It must reproduce the coupled psi bit for bit (the gate of
             the instrument). The wall states of cubicLatticeWallTensor advance
             once per call, as in the coupled run.
      final  one call per step with the pair of the LAST recorded pass (the
             pair that made psi^{n+1} in the coupled run); the wall states
             advance once per step.
      clean  one call per step with the converged pair (u^{n+1}, u^n): the
             new slot is the old slot recorded at the next time index (the
             trace of the converged flux phi^{n+1}), the old slot the one of
             this index; at the last index the last new slot is used.

    psi is written at the write times of system/controlDict. The registered
    flux "phi" (read by the reconstruction once, to sort the boundary faces
    into inflow and outflow) is ZERO: the replay is valid for a closed box,
    where the coupled flux on the walls is zero as well.

Usage
    leiaReplaySLAdvection -record <recorded case> -mode exact|final|clean [-parallel]
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "narrowBand.H"
#include "slAdvection.H"
#include "IFstream.H"
#include "DynamicList.H"
#include "OSspecific.H"

using namespace Foam;

struct recCall
{
    label timeIndex;
    scalar time;
    scalar deltaT;
    label pass;
    scalar dtScale;
    label oldSame;
};


static List<recCall> readRecord(const fileName& path)
{
    IFstream is(path);
    if (!is.good())
    {
        FatalErrorInFunction << "cannot read " << path << exit(FatalError);
    }
    DynamicList<recCall> calls;
    string line;
    is.getLine(line);   // header
    while (is.good())
    {
        is.getLine(line);
        if (line.empty()) { continue; }
        // timeIndex,time,deltaT,pass,dtScale,oldSame
        IStringStream ls(string(line).replaceAll(",", " "));
        recCall c;
        ls >> c.timeIndex >> c.time >> c.deltaT >> c.pass >> c.dtScale >> c.oldSame;
        calls.append(c);
    }
    return List<recCall>(std::move(calls));
}


int main(int argc, char *argv[])
{
    argList::addOption("mode", "word", "exact | final | clean (default exact)");
    argList::addOption("record", "dir", "the recorded case (absolute path)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"

    const word mode = args.getOrDefault<word>("mode", "exact");
    if (mode != "exact" && mode != "final" && mode != "clean")
    {
        FatalErrorInFunction << "unknown -mode " << mode << exit(FatalError);
    }

    volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh,
                 IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    );
    volScalarField psiN("psiN", psi);

    autoPtr<narrowBand> band = narrowBand::New(mesh, psi);
    band->calc();
    autoPtr<slAdvection> slAdv = slAdvection::New(mesh);

    const fileName recDir = args.get<fileName>("record");
    if (!recDir.isAbsolute())
    {
        FatalErrorInFunction << "-record needs an absolute path" << exit(FatalError);
    }
    const fileName recProc =
        Pstream::parRun()
      ? recDir/("processor" + Foam::name(Pstream::myProcNo()))
      : recDir;

    // the time directories of the recorded case (this rank), by value
    DynamicList<scalar> recTimes;
    DynamicList<word> recNames;
    for (const fileName& d : readDir(recProc, fileName::DIRECTORY))
    {
        scalar v;
        if (readScalar(d, v)) { recTimes.append(v); recNames.append(d); }
    }
    const List<recCall> calls = readRecord(recDir/"slRecord.csv");

    // The directory names carry timePrecision digits only, so a name can
    // differ from the recorded value by up to half a unit of its last digit.
    // Take the nearest directory and require it within a quarter of the
    // smallest recorded time step, so that a neighbouring step cannot match.
    scalar dtMin = GREAT;
    for (const recCall& c : calls) { dtMin = min(dtMin, c.deltaT); }

    auto recInstance = [&](const scalar t) -> fileName
    {
        label best = -1;
        scalar dBest = GREAT;
        forAll(recTimes, k)
        {
            const scalar d = mag(recTimes[k] - t);
            if (d < dBest) { dBest = d; best = k; }
        }
        if (best < 0 || dBest > 0.25*dtMin)
        {
            FatalErrorInFunction << "no time directory for t = " << t
                << " in " << recProc << " (nearest distance " << dBest
                << ", limit " << 0.25*dtMin << ")" << exit(FatalError);
        }
        return recProc/recNames[best];
    };
    Info<< "leiaReplaySLAdvection: mode " << mode << ", " << calls.size()
        << " recorded advect calls" << nl << endl;

    // the first call of every time index, and the index of each step's group
    DynamicList<label> first;
    forAll(calls, i)
    {
        if (i == 0 || calls[i].timeIndex != calls[i - 1].timeIndex)
        {
            first.append(i);
        }
    }
    first.append(calls.size());

    auto readU = [&](const scalar t, const word& name)
    {
        return volVectorField
        (
            IOobject(name, recInstance(t), mesh,
                     IOobject::MUST_READ, IOobject::NO_WRITE,
                     IOobject::NO_REGISTER),
            mesh
        );
    };

    for (label g = 0; g + 1 < first.size(); ++g)
    {
        const label i0 = first[g];
        const label i1 = first[g + 1];
        const recCall& c0 = calls[i0];

        runTime.setDeltaT(c0.deltaT, false);
        ++runTime;
        if (runTime.timeIndex() != c0.timeIndex
         || mag(runTime.value() - c0.time) > 1e-12*max(mag(c0.time), SMALL))
        {
            FatalErrorInFunction
                << "time index " << runTime.timeIndex() << " t = "
                << runTime.value() << " does not match the record ("
                << c0.timeIndex << ", " << c0.time << ")" << exit(FatalError);
        }

        const volVectorField Uold1(readU(c0.time, "slRecUold1"));

        if (mode == "exact")
        {
            psiN == psi;
            for (label i = i0; i < i1; ++i)
            {
                const recCall& c = calls[i];
                if (c.pass > 1) { psi == psiN; }
                const volVectorField Unew
                (
                    readU(c.time, "slRecUnew" + Foam::name(c.pass))
                );
                slAdv->setDtScale(c.dtScale);
                if (c.oldSame || c.pass == 1)
                {
                    slAdv->advect(psi, Unew, Uold1);
                }
                else
                {
                    const volVectorField Uold
                    (
                        readU(c.time, "slRecUold" + Foam::name(c.pass))
                    );
                    slAdv->advect(psi, Unew, Uold);
                }
                slAdv->setDtScale(1.0);
                band->calc();
            }
        }
        else
        {
            const recCall& cl = calls[i1 - 1];
            const volVectorField Unew
            (
                (mode == "clean" && g + 2 < first.size())
              ? readU(calls[i1].time, "slRecUold1")
              : readU(cl.time, "slRecUnew" + Foam::name(cl.pass))
            );
            if (mode == "final" && !cl.oldSame && cl.pass > 1)
            {
                const volVectorField Uold
                (
                    readU(cl.time, "slRecUold" + Foam::name(cl.pass))
                );
                slAdv->setDtScale(cl.dtScale);
                slAdv->advect(psi, Unew, Uold);
            }
            else
            {
                slAdv->setDtScale(mode == "final" ? cl.dtScale : c0.dtScale);
                slAdv->advect(psi, Unew, Uold1);
            }
            slAdv->setDtScale(1.0);
            band->calc();
        }

        runTime.write();
        if (runTime.writeTime())
        {
            Info<< "Time = " << runTime.timeName() << " written" << endl;
        }
    }

    Info<< nl << "End" << nl << endl;
    return 0;
}
