/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceStencilAndWallsTravelRefinementBand.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceFields.H"
#include "labelIOList.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceStencilAndWallsTravelRefinementBand, 0);
    addToRunTimeSelectionTable
    (
        slRefinementBand,
        slInterfaceStencilAndWallsTravelRefinementBand,
        Mesh
    );
}


Foam::slInterfaceStencilAndWallsTravelRefinementBand::
slInterfaceStencilAndWallsTravelRefinementBand(const fvMesh& mesh)
:
    slInterfaceStencilAndWallsRefinementBand(mesh),
    step_(0),
    travelled_(0),
    lastCells_(-1),
    requested_(true),
    advanced_(false)
{
    const IOdictionary dict
    (
        IOobject
        (
            "dynamicMeshDict",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    if (dict.getOrDefault<label>("refineInterval", 1) != 1)
    {
        FatalIOErrorInFunction(dict)
            << "the band " << typeName << " needs refineInterval 1"
            << exit(FatalIOError);
    }
}


void Foam::slInterfaceStencilAndWallsTravelRefinementBand::advance
(
    const surfaceScalarField& phi
)
{
    scalarField s(mesh_.nCells(), Zero);
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const scalarField& phiI = phi.primitiveField();
    forAll(nei, f)
    {
        const scalar a = mag(phiI[f]);
        s[own[f]] += a;
        s[nei[f]] += a;
    }
    forAll(phi.boundaryField(), p)
    {
        const scalarField& phiP = phi.boundaryField()[p];
        const labelUList& fc = mesh_.boundary()[p].faceCells();
        forAll(phiP, i) { s[fc[i]] += mag(phiP[i]); }
    }

    const labelIOList* levelPtr = mesh_.findObject<labelIOList>("cellLevel");
    const bool levels = levelPtr && levelPtr->size() == mesh_.nCells();
    const scalarField& V = mesh_.V();
    step_ = 0;
    forAll(s, c)
    {
        if (levels && (*levelPtr)[c] < maxLevel_) { continue; }
        step_ = max(step_, 0.5*s[c]/V[c]);
    }
    reduce(step_, maxOp<scalar>());
    step_ *= mesh_.time().deltaTValue();
    advanced_ = true;
}


void Foam::slInterfaceStencilAndWallsTravelRefinementBand::calc
(
    const volScalarField& psi
)
{
    const label nCells = returnReduce(mesh_.nCells(), sumOp<label>());

    // Without a displacement (the initial adaptation) the band is always renewed.
    if
    (
        !advanced_ || requested_ || nCells != lastCells_
     || travelled_ + step_ > 1
    )
    {
        Info<< typeName << ": band renewed after a travel of " << travelled_
            << " finest cells" << endl;
        slInterfaceStencilAndWallsRefinementBand::calc(psi);
        requested_ = mayRefine();
        travelled_ = 0;
    }
    else
    {
        band_.primitiveFieldRef() = 0.5;
        band_.correctBoundaryConditions();
    }
    travelled_ += (advanced_ ? step_ : scalar(0));
    lastCells_ = nCells;
    advanced_ = false;
}

// ************************************************************************* //
