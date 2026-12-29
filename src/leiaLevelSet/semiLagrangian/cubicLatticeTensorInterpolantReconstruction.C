/*---------------------------------------------------------------------------*\
    See the header.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeTensorInterpolantReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeTensorInterpolantReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeTensorInterpolantReconstruction,
        Mesh
    );
}


Foam::cubicLatticeTensorInterpolantReconstruction::
cubicLatticeTensorInterpolantReconstruction(const fvMesh& mesh)
:
    cubicLatticeWallTensorInteriorStartReconstruction(mesh),
    invLattice_(),
    reported_(false)
{}


void Foam::cubicLatticeTensorInterpolantReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeWallTensorInteriorStartReconstruction::update(psiOld);
    if (reported_) { return; }          // the object lives as long as the mesh

    invLattice_.setSize(mesh_.nCells());
    label nTensor = 0, nWall = 0;
    FixedList<scalar, 27> v;
    forAll(invLattice_, c)
    {
        const bool cube = mag(det(cellLattice(c))) > VSMALL;
        invLattice_[c] = cube ? inv(cellLattice(c)) : tensor::zero;
        if (tensor_.size() && tensor_[c]) { ++nWall; }
        else if (cube && latticeValues(c, v)) { ++nTensor; }
    }
    reduce(nTensor, sumOp<label>());
    reduce(nWall, sumOp<label>());
    Info<< "cubicLatticeTensorInterpolant: " << nTensor
        << " cells with the 27-point interpolant, " << nWall
        << " with the wall tensor, "
        << returnReduce(mesh_.nCells(), sumOp<label>()) - nTensor - nWall
        << " with the least-squares fit" << endl;
    reported_ = true;
}


Foam::scalar Foam::cubicLatticeTensorInterpolantReconstruction::evaluateRaw
(
    const label c,
    const point& x
) const
{
    FixedList<scalar, 27> v;
    if ((tensor_.size() && tensor_[c]) || !latticeValues(c, v))
    {
        return cubicLatticeWallTensorInteriorStartReconstruction::evaluateRaw(c, x);
    }
    const vector xi((x - mesh_.C()[c]) & invLattice_[c]);
    scalar w[3][3];
    for (label a = 0; a < 3; ++a)
    {
        const scalar s = xi[a];
        w[a][0] = 0.5*s*(s - 1); w[a][1] = 1 - s*s; w[a][2] = 0.5*s*(s + 1);
    }
    // lattice order: index 9 i + 3 j + k without the centre (index 13), which is
    // the last entry (latticeCoord)
    scalar r = 0;
    for (label i = 0; i < 3; ++i)
    for (label j = 0; j < 3; ++j)
    {
        const label b = 9*i + 3*j;
        scalar q = 0;
        for (label k = 0; k < 3; ++k)
        {
            const label m = b + k;
            q += w[2][k]*v[m == 13 ? 26 : (m < 13 ? m : m - 1)];
        }
        r += w[0][i]*w[1][j]*q;
    }
    return r;
}

// ************************************************************************* //
