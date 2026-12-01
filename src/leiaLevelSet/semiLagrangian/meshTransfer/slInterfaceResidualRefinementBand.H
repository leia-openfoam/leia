/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceResidualRefinementBand

Description
    The graded refinement band of the interface (slInterfaceGradedRefinementBand)
    and, in addition, a target level from the residual of the quadratic fit: a
    cell stays coarse only where the fit of the scheme represents psi on its
    size.

    WHY (MEASURED 2026-12-01, STATUS 11.47 F3, G4, prototype
    docs/analysis-amplification-sl/numpy/sl_proto_amr.py). The deficit of the
    dynamic mesh at T of a reversed flow is the information that coarse cells
    lose outside the band. A prototype that keeps a block coarse only where the
    fit represents the field within a tolerance removes the deficit (1.02 times
    the uniform error at 0.42 of the uniform cells, tolerance 1; the graded
    band has 1.18 at 0.34). An indicator from face neighbours only is worse
    than the graded band (negative log, 2026-12-01).

    THE INDICATOR. A "regular" cell has its 26 cell-point-cell neighbours at
    the lattice positions of its own size H (no finer or coarser cell, no
    boundary face). For it, with d_m = psi_m - psi_c and the anchored weighted
    least-squares quadratic of the scheme (9 coefficients, weights 1/|d|^2,
    one 9 x 26 matrix),
        res_c = max_m |d_m - q_c(x_m)|        (third order in H)
        g_c   = |grad q_c| H                  (first order)
        eps_c = (H / h_finest) res_c / g_c    (third order in H)
    eps is the displacement of the level sets that the quadratic of the cell
    does not hold, in finest cell sizes. A cell that is not regular takes the
    largest eps of its regular face neighbours of the same level (zero if it
    has none).

    THE TARGET. With eps third order in H, one level changes eps by 8:
        eps > tol:   target = level + ceil(log_8(eps/tol))
        otherwise:   target = level - floor(log_8(tol/(2 eps)))   (factor 2:
                     a cell is merged only if the merged cell stays below tol/2)
    limited to [0, maxLevel]; the target of the graded band is never lowered.

    ONE dimensionless tolerance for every case
    (levelSet.semiLagrangian.refinementBandResidualTolerance, in finest cell
    sizes; no default value in the class: the study states it). CLAUDE.md "No
    free parameters", item 2: the gate must show the same result over a range
    of it. STATUS: a candidate; not adopted.

    Selected with `refinementBand interfaceResidual`, with the mesh dictionary
    blastAMRgraded.

SourceFiles
    slInterfaceResidualRefinementBand.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceResidualRefinementBand_H
#define slInterfaceResidualRefinementBand_H

#include "slInterfaceGradedRefinementBand.H"
#include "scalarMatrices.H"

namespace Foam
{

class slInterfaceResidualRefinementBand
:
    public slInterfaceGradedRefinementBand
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

    TypeName("interfaceResidual");

    explicit slInterfaceResidualRefinementBand(const fvMesh& mesh);

    virtual ~slInterfaceResidualRefinementBand() = default;

    virtual void calc(const volScalarField& psi);
};

} // End namespace Foam

#endif
