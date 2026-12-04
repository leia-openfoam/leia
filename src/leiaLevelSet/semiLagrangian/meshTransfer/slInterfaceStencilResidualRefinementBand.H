/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceStencilResidualRefinementBand

Description
    The band `interfaceStencil` (the rule of the supervisor: the cells with a sign
    change of psi across a face, and 3 + 1 + guard + travel finest layers around
    them) and, in addition, the target level from the residual of the quadratic
    fit of the band `interfaceResidual`: a cell outside the band stays coarse only
    where the fit of the scheme represents psi on its size. The target of the
    stencil band is never lowered.

    WHY (MEASURED 2026-12-04, config/slAmr/amrDeformationGuard5B64.yaml, READING):
    on the deformation flow at finest 1/256 the adapted mesh has 1.77 times the
    shape error of the uniform mesh. At base 16 the field output against the exact
    psi shows a coarser cell far from the interface, in a valley of psi, that
    undershoots with the quadratic fit at twice the finest size and makes a FALSE
    zero crossing (exact psi 0.18, adapted psi 0). The sign-change band protects
    the interface; the residual protects the field that the interface will meet.

    THE INDICATOR AND THE TARGET: as `interfaceResidual` (the same 9 x 26 matrix of
    the anchored weighted least-squares quadratic on the unit lattice, eps = the
    displacement of the level sets that the quadratic does not hold, in finest cell
    sizes; one level changes eps by 8). The code of the indicator is a copy of that
    class (a refactor into one helper needs a bit-identity gate of both classes).

    ONE dimensionless tolerance for every case
    (levelSet.semiLagrangian.refinementBandResidualTolerance, in finest cell sizes,
    token SL_REFINEMENT_RESIDUAL_TOL; CLAUDE.md "No free parameters", item 2: the
    gate must show the same result over a range of it). STATUS: a candidate.

    Selected with `refinementBand interfaceStencilResidual`, with the mesh
    dictionary blastAMRgraded.

SourceFiles
    slInterfaceStencilResidualRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceStencilResidualRefinementBand_H
#define slInterfaceStencilResidualRefinementBand_H

#include "slInterfaceStencilRefinementBand.H"
#include "scalarMatrices.H"

namespace Foam
{

class slInterfaceStencilResidualRefinementBand
:
    public slInterfaceStencilRefinementBand
{
    scalar tol_;

    //- The 9 x 26 matrix of the anchored weighted least-squares quadratic on
    //  the unit lattice, and its 26 x 9 basis (lattice index
    //  9 (i+1) + 3 (j+1) + (k+1), the centre 13 left out of the fit).
    scalarRectangularMatrix A_, B_;

    //- psi of the present calc(), for the hook raiseTargets.
    const volScalarField* psiPtr_;

    //- Counters of the last calc(), for the log.
    mutable label nRegular_, nAbove_;

protected:

    virtual void raiseTargets
    (
        labelList& target,
        const labelList& level,
        const scalarField& r
    ) const;

public:

    TypeName("interfaceStencilResidual");

    explicit slInterfaceStencilResidualRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceStencilResidualRefinementBand() = default;

    virtual void calc(const volScalarField& psi);
};

} // End namespace Foam

#endif
