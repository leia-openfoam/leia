/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilAndFlowWallsRefinementBand.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilAndFlowWallsRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilAndFlowWallsRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilAndFlowWallsRefinementBand::
slInterfaceStencilAndFlowWallsRefinementBand(const fvMesh& mesh)
:
    slInterfaceStencilAndWallBandRefinementBand(mesh),
    velocityName_
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
            .getOrDefault<word>("refinementBandVelocity", "U")
    )
{
    Info<< "slInterfaceStencilAndFlowWallsRefinementBand: one level in the zone of a wall"
        << " with flow through it, the local zone on every other wall" << endl;
}


Foam::labelList
Foam::slInterfaceStencilAndFlowWallsRefinementBand::crossedPatches() const
{
    const labelList patches(domainPatches());
    const volVectorField* Uptr = mesh_.findObject<volVectorField>(velocityName_);

    // The registry is the same on every rank, so this return is collective.
    if (!Uptr) { return patches; }
    const volVectorField& U = *Uptr;

    // A patch field that a mesh change left with another size is not read.
    scalarField through(patches.size(), Zero);
    scalar speed = 0;
    for (const vector& u : U.primitiveField()) { speed = max(speed, mag(u)); }
    forAll(patches, i)
    {
        const fvPatchVectorField& Up = U.boundaryField()[patches[i]];
        const vectorField n(Up.patch().nf());
        forAll(Up, f)
        {
            speed = max(speed, mag(Up[f]));
            through[i] = max(through[i], mag(Up[f] & n[f]));
        }
    }
    reduce(speed, maxOp<scalar>());
    Pstream::listReduce(through, maxOp<scalar>());
    if (speed <= VSMALL) { return patches; }

    DynamicList<label> crossed(patches.size());
    forAll(patches, i)
    {
        if (through[i] > 1e-6*speed) { crossed.append(patches[i]); }
    }
    return labelList(std::move(crossed));
}


void Foam::slInterfaceStencilAndFlowWallsRefinementBand::raiseTargets
(
    labelList& target,
    const labelList& level,
    const scalarField& r
) const
{
    // The local zone on every wall, once: its seed is the bulk band. A second
    // call would grow the zone again from the cells that the first call raised.
    slInterfaceStencilAndWallBandRefinementBand::raiseTargets(target, level, r);

    // One level in the zone of each wall that the flow crosses.
    const scalar width = zoneWidth();
    const labelList crossed(crossedPatches());
    labelListList zones(crossed.size());
    forAll(crossed, i)
    {
        const scalarField g(wallDistance(r, width, labelList(1, crossed[i])));
        DynamicList<label> zone(mesh_.nCells()/8 + 1);
        forAll(g, c)
        {
            if (g[c] < width - SMALL) { zone.append(c); }
        }
        zones[i].transfer(zone);
    }

    labelList zoneLevel(crossed.size(), Zero);
    label nRaised = 0;
    bool changed = crossed.size() > 0;
    while (changed)
    {
        labelList highest(crossed.size(), Zero);
        forAll(zones, i)
        {
            for (const label c : zones[i])
            {
                highest[i] = max(highest[i], target[c]);
            }
        }
        Pstream::listReduce(highest, maxOp<label>());
        changed = false;
        forAll(zones, i)
        {
            if (highest[i] <= zoneLevel[i]) { continue; }
            changed = true;
            zoneLevel[i] = highest[i];
            for (const label c : zones[i])
            {
                if (target[c] < zoneLevel[i])
                {
                    target[c] = zoneLevel[i];
                    ++nRaised;
                }
            }
        }
    }
    reduce(nRaised, sumOp<label>());

    Info<< "slInterfaceStencilAndFlowWallsRefinementBand: walls with flow through them (";
    forAll(crossed, i)
    {
        Info<< (i ? " " : "") << mesh_.boundaryMesh()[crossed[i]].name()
            << ":level " << zoneLevel[i];
    }
    Info<< "), " << nRaised << " cells raised" << endl;
}

// ************************************************************************* //
