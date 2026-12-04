/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slCoarseningRule

Description
    The coarsening rule of the AMR line (2026-12-04, R2 of STATUS 11.47 U8): which
    groups of eight children the mesh may merge. The refinement band marks every
    cell 1 (refine), 0.5 (keep) or 0 (coarsen); blastAMR merges a group only if all
    of its children have the value 0. A rule can only BLOCK a merge: it sets the
    children of a blocked group to 0.5. It never starts a refinement.

    This class is the inert default of the family, `always`: it blocks no merge.
    Selected with levelSet.semiLagrangian.coarseningRule (default `always`).

    apply(psi, band) is called after the band is computed and before mesh.update().

SourceFiles
    slCoarseningRule.C

\*---------------------------------------------------------------------------*/

#ifndef slCoarseningRule_H
#define slCoarseningRule_H

#include "fvMesh.H"
#include "volFields.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class slCoarseningRule
{
protected:

    const fvMesh& mesh_;

public:

    TypeName("always");

    declareRunTimeSelectionTable
    (
        autoPtr,
        slCoarseningRule,
        Mesh,
        (const fvMesh& mesh),
        (mesh)
    );

    explicit slCoarseningRule(const fvMesh& mesh);

    //- levelSet.semiLagrangian.coarseningRule, default `always`.
    static autoPtr<slCoarseningRule> New(const fvMesh& mesh);

    virtual ~slCoarseningRule() = default;

    //- Block merges in band (set children to 0.5). Returns the number of
    //  blocked groups over all ranks. The default blocks nothing.
    virtual label apply(const volScalarField& psi, volScalarField& band);
};

} // End namespace Foam

#endif
