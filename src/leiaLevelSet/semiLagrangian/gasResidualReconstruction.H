/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.

    Use the fit residual to weight an upwind estimate in gas alone.
    The initial level set has length units and unit interface gradient.
    The wall tensor interpolant and the fit used for geometry are unchanged.
    See docs/sl-amr/thin-gap/ASTRA-LOG.md, sections 18 and 19.
\*---------------------------------------------------------------------------*/

#ifndef gasResidualReconstruction_H
#define gasResidualReconstruction_H

#include "cubicLatticeTensorInterpolantReconstruction.H"

namespace Foam
{

class gasResidualReconstruction
:
    public cubicLatticeTensorInterpolantReconstruction
{
public:

    TypeName("gasResidual");

    explicit gasResidualReconstruction(const fvMesh& mesh);

    virtual scalar evaluateRaw(const label c, const point& x) const override;
};

} // End namespace Foam

#endif
