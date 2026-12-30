/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slQuadraticFitMeshTransfer.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "labelIOList.H"
#include <cmath>

namespace Foam
{
    defineTypeNameAndDebug(slQuadraticFitMeshTransfer, 0);
    addToRunTimeSelectionTable(slMeshTransfer, slQuadraticFitMeshTransfer, Mesh);
}

namespace
{
template<class Type>
Foam::IOobject transferIO(const Foam::word& name, const Foam::fvMesh& mesh)
{
    // Registered (the mesh maps it), never written.
    return Foam::IOobject
    (
        name,
        mesh.time().timeName(),
        mesh,
        Foam::IOobject::NO_READ,
        Foam::IOobject::NO_WRITE,
        true
    );
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::slQuadraticFitMeshTransfer::slQuadraticFitMeshTransfer(const fvMesh& mesh)
:
    slMeshTransfer(mesh),
    fit_(slReconstruction::New(mesh)),
    grad_
    (
        transferIO<vector>("slTransferGrad", mesh), mesh,
        dimensionedVector(dimless, Zero),
        zeroGradientFvPatchVectorField::typeName
    ),
    hess_
    (
        transferIO<symmTensor>("slTransferHess", mesh), mesh,
        dimensionedSymmTensor(dimless, Zero),
        zeroGradientFvPatchSymmTensorField::typeName
    ),
    centre_
    (
        transferIO<vector>("slTransferCentre", mesh), mesh,
        dimensionedVector(dimless, Zero),
        zeroGradientFvPatchVectorField::typeName
    ),
    level_
    (
        transferIO<scalar>("slTransferLevel", mesh), mesh,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    size_
    (
        transferIO<scalar>("slTransferSize", mesh), mesh,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    stored_(false),
    avgGrad_(),
    avgHess_(),
    nAvgLevels_(0),
    haveAverageFits_(false),
    changed_()
{}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::labelList Foam::slQuadraticFitMeshTransfer::presentLevel() const
{
    if (mesh_.foundObject<labelIOList>("cellLevel"))
    {
        const labelList& cl = mesh_.lookupObject<labelIOList>("cellLevel");
        if (cl.size() == mesh_.nCells()) { return cl; }
    }
    return labelList(mesh_.nCells(), Zero);
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::slQuadraticFitMeshTransfer::store(const volScalarField& psi)
{
    fit_->update(psi);

    const labelList lev(presentLevel());
    const vectorField& C = mesh_.C();
    const scalarField& V = mesh_.V();
    vectorField& g = grad_.primitiveFieldRef();
    symmTensorField& H = hess_.primitiveFieldRef();
    vectorField& x = centre_.primitiveFieldRef();
    scalarField& L = level_.primitiveFieldRef();
    scalarField& h = size_.primitiveFieldRef();
    forAll(g, c)
    {
        fit_->fitDerivatives(c, g[c], H[c]);   // order 1 or 0: H or g is zero
        x[c] = C[c];
        L[c] = lev[c];
        h[c] = Foam::cbrt(V[c]);
    }
    stored_ = true;
}


Foam::label Foam::slQuadraticFitMeshTransfer::apply(volScalarField& psi)
{
    if (!stored_)
    {
        FatalErrorInFunction
            << "apply() without store() on the mesh before the change"
            << exit(FatalError);
    }
    const labelList lev(presentLevel());
    const vectorField& C = mesh_.C();
    const vectorField& g = grad_.primitiveField();
    const symmTensorField& H = hess_.primitiveField();
    const vectorField& x = centre_.primitiveField();
    const scalarField& L = level_.primitiveField();
    const scalarField& h = size_.primitiveField();
    scalarField& p = psi.primitiveFieldRef();

    label nChild = 0, nMerged = 0;
    forAll(p, c)
    {
        const label Lold = label(std::floor(L[c] + 0.5));
        if (lev[c] > Lold)
        {
            const vector d = C[c] - x[c];
            p[c] += (g[c] & d) + 0.5*(d & (H[c] & d));
            ++nChild;
        }
        else if (lev[c] < Lold)
        {
            p[c] -= 0.125*sqr(h[c])*tr(H[c]);
            ++nMerged;
        }
    }
    psi.correctBoundaryConditions();
    stored_ = false;

    reduce(nChild, sumOp<label>());
    reduce(nMerged, sumOp<label>());
    Info<< "slMeshTransfer quadraticFit: " << nChild << " child cells, "
        << nMerged << " merged cells corrected" << endl;
    return nChild + nMerged;
}


// * * * * * * * * * * Fields of cell averages (velocity)  * * * * * * * * * * //

void Foam::slQuadraticFitMeshTransfer::storeAverage
(
    const volVectorField& U,
    const bool mayRefine
)
{
    if (!stored_)
    {
        FatalErrorInFunction
            << "storeAverage() before store(psi): the levels and the centres of the"
            << " cells are kept by store()" << exit(FatalError);
    }

    // The old time levels that this step will use. storeOldTimes() moves the levels
    // now if the time index has changed, as the first change of U in this step would
    // do; the mesh then maps the levels that the step reads.
    U.storeOldTimes();
    nAvgLevels_ = 1 + U.nOldTimes();
    avgGrad_.clear();
    avgHess_.clear();
    haveAverageFits_ = mayRefine;
    if (!mayRefine) { return; }   // only a new cell reads the fits
    avgGrad_.setSize(3*nAvgLevels_);
    avgHess_.setSize(3*nAvgLevels_);

    const volVectorField* level = &U;
    for (label k = 0; k < nAvgLevels_; ++k)
    {
        for (direction i = 0; i < vector::nComponents; ++i)
        {
            const label n = 3*k + i;
            const word tag("slTransferAvg" + Foam::name(k) + Foam::name(i));
            avgGrad_.set
            (
                n,
                new volVectorField
                (
                    transferIO<vector>(tag + "Grad", mesh_), mesh_,
                    dimensionedVector(dimless, Zero),
                    zeroGradientFvPatchVectorField::typeName
                )
            );
            avgHess_.set
            (
                n,
                new volSymmTensorField
                (
                    transferIO<symmTensor>(tag + "Hess", mesh_), mesh_,
                    dimensionedSymmTensor(dimless, Zero),
                    zeroGradientFvPatchSymmTensorField::typeName
                )
            );

            const volScalarField Ui(level->component(i));
            updateFitOfAverages(fit_(), Ui);
            vectorField& g = avgGrad_[n].primitiveFieldRef();
            symmTensorField& H = avgHess_[n].primitiveFieldRef();
            forAll(g, c)
            {
                fit_->fitDerivatives(c, g[c], H[c]);
            }
        }
        if (k + 1 < nAvgLevels_)
        {
            level = &level->oldTime();
        }
    }
}


Foam::label Foam::slQuadraticFitMeshTransfer::applyAverage(volVectorField& U)
{
    if (!stored_ || nAvgLevels_ == 0)
    {
        FatalErrorInFunction
            << "applyAverage() without store() and storeAverage() on the mesh before"
            << " the change, or after apply(psi)" << exit(FatalError);
    }

    const labelList lev(presentLevel());
    const vectorField& C = mesh_.C();
    const scalarField& V = mesh_.V();
    const vectorField& x = centre_.primitiveField();
    const scalarField& L = level_.primitiveField();

    changed_.setSize(mesh_.nCells());
    changed_ = false;
    label nChild = 0;
    forAll(changed_, c)
    {
        if (lev[c] > label(std::floor(L[c] + 0.5)))
        {
            changed_[c] = true;
            ++nChild;
        }
    }
    if (nChild && !haveAverageFits_)
    {
        FatalErrorInFunction
            << nChild << " new cells, but storeAverage() was told that the mesh"
            << " splits no cell: the refinement band and the thresholds of"
            << " dynamicMeshDict do not agree" << exit(FatalError);
    }

    volVectorField* level = &U;
    for (label k = 0; k < nAvgLevels_; ++k)
    {
        vectorField& u = level->primitiveFieldRef();
        for (direction i = 0; haveAverageFits_ && i < vector::nComponents; ++i)
        {
            const label n = 3*k + i;
            const vectorField& g = avgGrad_[n].primitiveField();
            const symmTensorField& H = avgHess_[n].primitiveField();
            forAll(u, c)
            {
                if (!changed_[c]) { continue; }
                const vector d = C[c] - x[c];
                const scalar hc = Foam::cbrt(V[c]);
                u[c].component(i) +=
                    (g[c] & d) + 0.5*(d & (H[c] & d)) - 0.125*sqr(hc)*tr(H[c]);
            }
        }
        level->correctBoundaryConditions();
        if (k + 1 < nAvgLevels_)
        {
            level = &level->oldTime();
        }
    }

    avgGrad_.clear();
    avgHess_.clear();
    nAvgLevels_ = 0;

    reduce(nChild, sumOp<label>());
    Info<< "slMeshTransfer quadraticFit: " << nChild << " child cells of the cell"
        << " averages " << U.name() << " corrected (quadratic, conservative)" << endl;
    return nChild;
}
