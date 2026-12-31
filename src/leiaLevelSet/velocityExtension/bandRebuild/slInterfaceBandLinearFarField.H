/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceBandLinearFarField

Description
    psi outside a band of cell layers around the interface continues the band
    with the SLOPE of the band and never comes nearer to zero than the band
    (STATUS.md 11.57, 2026-12-31). NOT the default. A static mesh with cells
    of one size.

    WHY. The harmonic continuation (slInterfaceBandHarmonicFarField) fixes the
    value at the edge of the band and not the slope: outside it is almost the
    constant of the edge, psi has a kink of the full gradient at the edge, and
    the transport carries a flat field into the band (STATUS.md 11.57 item 3:
    a mismatch of 0.3 to 1.8 layers in the first layer outside; the shear flow
    at N = 64 is 5 times worse at T/2). The quadratic of the band without a
    bound (slInterfaceBandRebuildFarField) is exact for a quadratic psi and
    failed in real flows, because an extrapolated quadratic can turn back
    towards zero (STATUS.md 11.54). This class keeps the slope and the bound.

    HOW, after the transport of a step, with the layers of interfaceCellLayers
    on the new psi (layer 0: a sign change across a face; layer k: a point
    neighbour of layer k - 1):
      band     layers 0 .. bandLayers: the transported psi. Unchanged.
      outside  every other cell takes the nearest OWNER cell o of the layer
               bandLayers - 1 (its 26-neighbour fit lies in the band; the
               nearest-owner sweep is that of slInterfaceBandRebuildFarField:
               from cell to cell over the face neighbours, processor faces
               included, ties by (x, y, z), so the result does not depend on
               the order of the cells or on the decomposition). With
               r = x - x_o, d = |r|, s = sign(psi_o), g_o and H_o the gradient
               and the Hessian of the fit of o:
      order 1  psi(x) = psi_o + s |g_o| d.
      order 2  psi(x) = psi_o + g_o.r + r.H_o.r/2, the quadratic of the owner,
               WHERE it still moves away from zero along r at x:
                   s (g_o + H_o r).r >= 0   and   s (g_o.r + r.H_o.r/2) >= 0;
               in every other cell the value of order 1. A quadratic psi whose
               size grows away from the interface (a sphere, outside and
               inside up to its centre) is reproduced in every cell.

    BOUND. In both orders |psi(x)| >= |psi_o| and sign(psi(x)) = sign(psi_o):
    no sign change can be born outside the band, and psi outside is never
    nearer to zero than the band is. The log counts the cells that break this
    (it must be zero) and the cells of order 2 that fell back to order 1.

    Compact per sweep, no linear solve, no global search, no structured index.
    The boundary values that the wall treatment of the transport holds as
    unknowns of its own are not touched.

    Dictionary (levelSet.semiLagrangian):
        farField            interfaceBandLinear;
        farFieldBandLayers  6;
        farFieldOrder       1;      // 1 | 2, see above
        farFieldFit         cubicLatticeQuadraticWeightedLeastSquares;

SourceFiles
    slInterfaceBandLinearFarField.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceBandLinearFarField_H
#define slInterfaceBandLinearFarField_H

#include "slFarField.H"
#include "slReconstruction.H"

namespace Foam
{

class slInterfaceBandLinearFarField
:
    public slFarField
{
    label bandLayers_;
    label order_;
    autoPtr<slReconstruction> fit_;

    //- The layers of psi after the last call (-1: outside); empty before
    labelList lastLayer_;

    scalar cpuSum_;
    label nCalls_;

public:

    TypeName("interfaceBandLinear");

    explicit slInterfaceBandLinearFarField(const fvMesh& mesh);

    virtual ~slInterfaceBandLinearFarField() = default;

    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif

// ************************************************************************* //
