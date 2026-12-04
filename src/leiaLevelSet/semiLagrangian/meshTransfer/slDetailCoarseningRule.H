/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slDetailCoarseningRule

Description
    A coarsening rule that keeps the fine-scale information (R2 of STATUS 11.47 U8,
    config/slAmr/amrCoarsenDetailB16B32.yaml). A group of eight children may merge
    only if the children are ONE quadratic within a fraction of their sign margin.

    THE GROUP. Every child of a hexahedral 2:1 split has exactly one corner point
    with a refinement level below its own (its anchor, a corner of the parent). The
    centre of the parent is the corner of every child that is farthest from its
    anchor. A point is the centre of a group if it has exactly eight point cells,
    all at the same level L >= 1, and it is the farthest corner from the anchor of
    each of them. Only `cellLevel` and `pointLevel` of the refiner are read, so the
    rule needs no refinement history. Points on a boundary face (also a processor
    face) are skipped: blastAMR does not merge a group there either, so the rule
    does not depend on the decomposition.

    THE TEST. With the fit derivatives g_i, H_i of the children (the reconstruction
    of levelSet.semiLagrangian.reconstruction, fitDerivatives), the centres x_i, the
    child size h_c = V^(1/3):
        x_P = mean x_i,   g_P = mean g_i,   H_P = mean H_i,
        psi_P = mean psi_i - (h_c^2/8) tr H_P        (the merge value of quadraticFit)
        d_i = psi_i - (psi_P + g_P.r_i + r_i.H_P.r_i/2),   r_i = x_i - x_P.
    d_i = 0 for a quadratic psi. The group may merge only if psi has one sign in
    all children and
        max_i |d_i| <= coarseningDetailRatio * min_i |psi_i|.
    Otherwise its children get the band value 0.5 (keep). Only groups whose eight
    children all have the band value 0 are tested.

    coarseningDetailRatio (no default) is ONE global dimensionless constant; the
    study sweeps it (CLAUDE.md "No free parameters", item 2). The log line counts
    the tested and the blocked groups at every call.

    Selected with `coarseningRule detail`.

SourceFiles
    slDetailCoarseningRule.C

\*---------------------------------------------------------------------------*/

#ifndef slDetailCoarseningRule_H
#define slDetailCoarseningRule_H

#include "slCoarseningRule.H"

namespace Foam
{

class slDetailCoarseningRule
:
    public slCoarseningRule
{
    scalar ratio_;

public:

    TypeName("detail");

    explicit slDetailCoarseningRule(const fvMesh& mesh);

    virtual ~slDetailCoarseningRule() = default;

    virtual label apply(const volScalarField& psi, volScalarField& band);
};

} // End namespace Foam

#endif
