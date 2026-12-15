/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "cubicLatticeHessianFootReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeHessianFootReconstruction, 0);
    addToRunTimeSelectionTable
    (
        slReconstruction,
        cubicLatticeHessianFootReconstruction,
        Mesh
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cubicLatticeHessianFootReconstruction::
cubicLatticeHessianFootReconstruction(const fvMesh& mesh)
:
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction(mesh),
    gradH_(),
    nEval_(0),
    nCorrected_(0)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cubicLatticeHessianFootReconstruction::update
(
    const volScalarField& psiOld
)
{
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction::update(psiOld);

    // Report the previous update's counts. Every rank calls both reductions.
    const label nE = returnReduce(nEval_, sumOp<label>());
    const label nK = returnReduce(nCorrected_, sumOp<label>());
    if (nE > 0)
    {
        Info<< "cubicLatticeHessianFoot: " << nK << " of " << nE
            << " foot-point curvatures with the corrected Hessian" << endl;
    }
    nEval_ = 0;
    nCorrected_ = 0;

    const label nC = mesh_.nCells();
    gradH_.setSize(nC);

    for (direction k = 0; k < symmTensor::nComponents; ++k)
    {
        volScalarField Hk
        (
            IOobject
            (
                "hessianFootH" + Foam::name(label(k)),
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh_,
            dimensionedScalar(dimless, Zero),
            zeroGradientFvPatchScalarField::typeName
        );
        scalarField& hIn = Hk.primitiveFieldRef();
        vector g;
        symmTensor H;
        forAll(hIn, c)
        {
            fitDerivatives(c, g, H);   // H = 0 for a fit below second order
            hIn[c] = H.component(k);
        }
        Hk.correctBoundaryConditions();

        const volVectorField gHk(fvc::grad(Hk));
        const vectorField& gIn = gHk.primitiveField();
        forAll(gIn, c) { gradH_[c][k] = gIn[c]; }
    }
}


Foam::scalar
Foam::cubicLatticeHessianFootReconstruction::curvatureAtFootPoint
(
    const label c,
    const point& p,
    bool& ok
) const
{
    const vector dp(p - mesh_.C()[c]);
    vector s(Zero), gFoot(Zero);
    symmTensor H(Zero);
    ok = footPoint(c, dp, 0.0, s, gFoot, H);
    if (!ok) { return 0; }
    ++nEval_;

    if (gradH_.size() != mesh_.nCells())
    {
        return kappaOf(gFoot, H);
    }

    // dH = T.s: the change of every Hessian component over the displacement s.
    const FixedList<vector, 6>& T = gradH_[c];
    symmTensor dH(Zero);
    for (direction k = 0; k < symmTensor::nComponents; ++k)
    {
        dH.component(k) = T[k] & s;
    }
    ++nCorrected_;

    return kappaOf(gFoot + 0.5*(dH & s), H + dH);
}

// ************************************************************************* //
