/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.

    Weight an upwind departure estimate by the quadratic fit residual.
    The initial level set has length units and unit interface gradient.
    The wall tensor interpolant and the fit used for geometry are unchanged.
    See docs/sl-amr/thin-gap/ASTRA-LOG.md, sections 2 and 5.
\*---------------------------------------------------------------------------*/

#ifndef residualUpwindReconstruction_H
#define residualUpwindReconstruction_H

#include "cubicLatticeWallTensorKeptInflowReconstruction.H"

namespace Foam
{

class residualUpwindReconstruction
:
    public cubicLatticeWallTensorKeptInflowReconstruction
{
public:

    TypeName("residualUpwind");

    explicit residualUpwindReconstruction(const fvMesh& mesh);

    virtual scalar evaluateRaw(const label c, const point& x) const override;
};

} // End namespace Foam

#endif
