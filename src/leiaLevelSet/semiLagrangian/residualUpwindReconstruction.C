/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "residualUpwindReconstruction.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(residualUpwindReconstruction, 0);
    addToRunTimeSelectionTable(slReconstruction, residualUpwindReconstruction, Mesh);
}

Foam::residualUpwindReconstruction::residualUpwindReconstruction
(
    const fvMesh& mesh
)
:
    cubicLatticeWallTensorKeptInflowReconstruction(mesh)
{}


Foam::scalar Foam::residualUpwindReconstruction::evaluateRaw
(
    const label c,
    const point& x
) const
{
    const scalar high =
        cubicLatticeWallTensorKeptInflowReconstruction::evaluateRaw(c, x);
    if (wallBuilt_ && tensor_[c]) { return high; }

    const point& centre = mesh_.C()[c];
    const vector d = x - centre;
    vector g;
    symmTensor H;
    if (magSqr(d) == 0 || fitDerivatives(c, g, H) != 2) { return high; }

    // Use the physical cell centres in the compact stencil, including
    // remote cells. No additional halo or face values are needed.
    const List<scalar>& psi = stencilPsi_[c];
    scalar h2 = GREAT;
    scalar weights = 0, rss = 0, up = 0, sumUp = 0;
    for (label i = 1; i < psi.size(); ++i)
    {
        if (stencilIsBoundaryFace(c, i)) { continue; }
        const vector r = stencilC(c, i) - centre;
        const scalar r2 = magSqr(r);
        if (r2 == 0) { continue; }
        h2 = min(h2, r2);
        const scalar w = 1/r2;
        const scalar delta = psi[i] - psi[0];
        const scalar error = delta - (g & r) - 0.5*(r & (H & r));
        weights += w;
        rss += w*sqr(error);
        const scalar u = w*max(d & r, scalar(0));
        up += u*delta;
        sumUp += u;
    }
    if (weights == 0 || rss == 0) { return high; }

    // Squared length scale between h^2 and h^2 (1 + |grad P|^2).
    const scalar b = rss/(rss + weights*h2*Foam::sqrt(1 + magSqr(g)));
    const scalar co = min(scalar(1), Foam::sqrt(magSqr(d)/h2));
    const scalar low = psi[0] + (sumUp > 0 ? co*up/sumUp : 0);
    return high + b*(low - high);
}
