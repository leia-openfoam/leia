/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "signPreservingValueBound.H"
#include "slReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(signPreservingValueBound, 0);
    addToRunTimeSelectionTable(slValueBound, signPreservingValueBound, Mesh);
}


Foam::signPreservingValueBound::signPreservingValueBound
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    slValueBound(mesh, dict)
{}


void Foam::signPreservingValueBound::interval
(
    const slReconstruction&,
    const label,
    const point&,
    const bool,
    const scalar stencilLo,
    const scalar stencilHi,
    slBoundResult& r
) const
{
    // The runaway cap of `none` first; a one-signed stencil then gets the bound
    // toward zero.
    runawayCap(stencilLo, stencilHi, r);
    if (stencilLo > 0)
    {
        r.lo = stencilLo;
        r.enforced = true;
    }
    else if (stencilHi < 0)
    {
        r.hi = stencilHi;
        r.enforced = true;
    }
}


void Foam::signPreservingValueBound::printBanner() const
{
    Info<< "slValueBound signPreserving: a one-signed stencil keeps its sign"
        << " (bound toward zero at the stencil value nearest to zero)" << endl;
}
