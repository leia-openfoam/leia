/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeWallTensorKeptInflowReconstruction.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeWallTensorKeptInflowReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeWallTensorKeptInflowReconstruction,
        Mesh
    );
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeWallTensorKeptInflowReconstruction::faceHasDatum
(
    const label c,
    const label a,
    const volScalarField& psi
) const
{
    const label f = wallFace_[c][a];
    if (f < 0) { return true; }
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    return psi.boundaryField()[pbm.whichPatch(f)].fixesValue();
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::cubicLatticeWallTensorKeptInflowReconstruction::hasBoundaryDatum
(
    const label c,
    const label k,
    const volScalarField& psi
) const
{
    // the wall axes of the kind: 1..3 a face, 4..6 the edges (0 1), (0 2),
    // (1 2), 7 the corner
    bool w[3] = {false, false, false};
    if (k <= 3) { w[k - 1] = true; }
    else if (k == 4) { w[0] = w[1] = true; }
    else if (k == 5) { w[0] = w[2] = true; }
    else if (k == 6) { w[1] = w[2] = true; }
    else { w[0] = w[1] = w[2] = true; }
    for (label a = 0; a < 3; ++a)
    {
        if (w[a] && !faceHasDatum(c, a, psi)) { return false; }
    }
    return true;
}


Foam::scalar Foam::cubicLatticeWallTensorKeptInflowReconstruction::initialFaceValue
(
    const label c,
    const label a,
    const volScalarField& psi
) const
{
    if (faceHasDatum(c, a, psi))
    {
        return cubicLatticeWallTensorReconstruction::initialFaceValue(c, a, psi);
    }
    // Linear extrapolation along axis a: the nodes are {wall, 0, 1} (cell
    // sizes), the wall is half a cell from node 0. The inward cell is the
    // tensor point with the node index 2 on axis a and 1 on the other axes.
    label id[3] = {1, 1, 1};
    id[a] = 2;
    const label t = 9*id[0] + 3*id[1] + id[2];
    if (tKind_[c][t] != 0)
    {
        FatalErrorInFunction
            << "the inward tensor point of cell " << c << " on axis " << a
            << " is not a cell" << exit(FatalError);
    }
    return 1.5*psi[c] - 0.5*stPsi_[c][tRaw_[c][t]];
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeWallTensorKeptInflowReconstruction::
cubicLatticeWallTensorKeptInflowReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorReconstruction(mesh)
{}

// ************************************************************************* //
