/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::signPreservingValueBound

Description
    A bound that keeps the SIGN of psi where the whole stencil of the arrival cell
    has one sign (2026-12-08, STATUS 11.47 U13; a candidate).

    The level-set function is constant on trajectories, and the departure point
    lies inside the stencil of the arrival cell for a Courant number below 1. A
    new value of the other sign than every stencil value is therefore a FALSE zero
    of the reconstruction. Such zeros appear in cells below the finest level of a
    refining mesh (deformation flow, finest 1/256, two levels: 14 to 114 cells in
    one step, 8 to 9 finest layers away from the interface) and the refinement
    band then refines them.

    Rule: if every stencil value is positive, the value may not fall below the
    smallest stencil value; if every stencil value is negative, it may not rise
    above the largest one. Otherwise (a stencil with both signs, which contains
    the interface) there is no bound beyond the runaway cap of `none`.

    The bound acts only TOWARD zero and only on one-signed stencils. It cannot
    flatten an extremum away from zero (the minimum of psi inside a sheet, the
    centre of a drop), which is what the two-sided clip `stencilBounds` did.
    No setting. The corrector counts the bounded cell-steps.

    Selected with `valueBound signPreserving`.

SourceFiles
    signPreservingValueBound.C

\*---------------------------------------------------------------------------*/

#ifndef signPreservingValueBound_H
#define signPreservingValueBound_H

#include "slValueBound.H"

namespace Foam
{

class signPreservingValueBound
:
    public slValueBound
{
public:

    TypeName("signPreserving");

    signPreservingValueBound(const fvMesh& mesh, const dictionary& dict);

    virtual ~signPreservingValueBound() = default;

    virtual void interval
    (
        const slReconstruction& recon,
        const label c,
        const point& foot,
        const bool eligible,
        const scalar stencilLo,
        const scalar stencilHi,
        slBoundResult& r
    ) const;

    virtual void printBanner() const;
};

} // End namespace Foam

#endif
