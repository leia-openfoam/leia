/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.

    Retain the high-order departure estimate on every stencil containing
    liquid. In gas, use the residual response only if the upwind estimate
    raises the departure value. See ASTRA-LOG.md, Section 28.
\*---------------------------------------------------------------------------*/

#ifndef gasTroughReconstruction_H
#define gasTroughReconstruction_H

#include "gasResidualReconstruction.H"

namespace Foam
{

class gasTroughReconstruction
:
    public gasResidualReconstruction
{
public:

    TypeName("gasTrough");

    explicit gasTroughReconstruction(const fvMesh& mesh);

    virtual scalar evaluateRaw(const label c, const point& x) const override;
};

} // End namespace Foam

#endif
