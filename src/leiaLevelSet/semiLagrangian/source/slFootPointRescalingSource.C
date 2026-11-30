/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slFootPointRescalingSource.H"
#include "addToRunTimeSelectionTable.H"
#include "slReconstruction.H"
#include "Time.H"

namespace Foam
{
    defineTypeNameAndDebug(slFootPointRescalingSource, 0);
    addToRunTimeSelectionTable(slSource, slFootPointRescalingSource, Mesh);
}


Foam::slFootPointRescalingSource::slFootPointRescalingSource(const fvMesh& mesh)
:
    slSource(mesh),
    nSchedule_(dict_.getOrDefault<label>("events", 0)),
    nDone_(0)
{
    Info<< "slFootPointRescalingSource: " << nSchedule_
        << " event(s) at t_k = k T/(n + 1)" << endl;
}


void Foam::slFootPointRescalingSource::apply
(
    volScalarField& psi,
    const volVectorField&,
    slReconstruction& geometryFit,
    const scalar
)
{
    if (nDone_ >= nSchedule_) { return; }
    const scalar T = mesh_.time().endTime().value();
    const scalar tk = scalar(nDone_ + 1)*T/scalar(nSchedule_ + 1);
    if (mesh_.time().value() < tk - 1e-10*T) { return; }
    ++nDone_;

    psi.correctBoundaryConditions();
    geometryFit.update(psi);

    const vectorField& C = mesh_.C().primitiveField();
    scalarField newPsi(psi.primitiveField());
    label nSet = 0, nKept = 0;
    forAll(newPsi, c)
    {
        bool ok = false;
        const scalar d = geometryFit.footPointDistance(c, C[c], 0.0, ok);
        if (ok && std::isfinite(d)) { newPsi[c] = d; ++nSet; }
        else { ++nKept; }
    }
    psi.primitiveFieldRef() = newPsi;
    psi.correctBoundaryConditions();

    reduce(nSet, sumOp<label>());
    reduce(nKept, sumOp<label>());
    Info<< "slFootPointRescalingSource: event " << nDone_ << " of " << nSchedule_
        << " at t = " << mesh_.time().value() << ": " << nSet
        << " cells set to the foot-point distance, " << nKept << " kept" << endl;
}

// ************************************************************************* //
