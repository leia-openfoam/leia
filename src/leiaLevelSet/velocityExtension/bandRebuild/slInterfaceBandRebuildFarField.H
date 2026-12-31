/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceBandRebuildFarField

Description
    psi outside a band of cell layers around the interface is NOT the
    transported psi: it is rebuilt from the band in every step, one way
    (STATUS.md 11.54, 2026-12-31). NOT the default. A static mesh with cells
    of one size.

    WHY. Supervisor, 2026-12-30: a "narrow-band hybrid method that does
    quadratic SLLS only in the curvature-band near the interface, and
    disregards the rest", with a thick band and a pad, and "can we prevent the
    transport carrying the outside data into the band?". Three pieces act
    together: (1) the velocity extension inside the band (locator
    interfaceBandFilled, `outside physical`) moves the band data with the
    interface, so the flow carries no outside data into the band; (2) this
    class: the outside holds no data of its own; (3) the band is the layers
    that the curvature and the transport read, plus a pad. Each piece failed
    alone (negative log 2026-11-25, `layerBlended`; 2026-12-07, `farField
    bandExtension`).

    HOW, after the transport of a step, with the layers of interfaceCellLayers
    on the new psi (layer 0: a sign change across a face; layer k: a point
    neighbour of layer k - 1):
      band    layers 0 .. bandLayers: psi is the transported psi. Unchanged.
      shell   layers bandLayers + 1 .. bandLayers + shellLayers: psi is the
              quadratic of an OWNER cell, evaluated at the cell centre:
                  psi(x) = psi_o + g_o.(x - x_o) + (x - x_o).H_o.(x - x_o)/2.
              The owners are the cells of the layer bandLayers - 1: the
              26-neighbour stencil of their fit lies in the band. A cell takes
              the owner whose centre is nearest to its own centre. The choice
              goes from cell to cell over the face neighbours in Jacobi sweeps
              (processor faces included; at equal distance the owner that is
              first in (x, y, z) wins), so it does not depend on the order of
              the cells or on the decomposition. A quadratic psi is
              reproduced.
      far     all other cells: psi keeps its value of the last step. Nothing
              is transported there. (In the first step they keep the
              transported psi.) A cell that the band approaches is a shell
              cell first, so it has a rebuilt value before the band reads it.

    THE COUNT shellLayers = 3 follows from the stencils (DERIVED): the
    transport of a band cell reads psi at its departure point, at most one
    cell away (Courant number below 1), with the fit of that cell, one layer
    more: 2 layers. The band moves by at most one layer in a step: 3.

    GUARD. A rebuilt value whose sign differs from the sign of psi of its
    owner would be a new zero crossing outside the band. The value is then the
    value of the owner. Counted in the log; the count must be zero where psi
    is a quadratic.

    Dictionary (levelSet.semiLagrangian):
        farField            interfaceBandRebuild;
        farFieldBandLayers  6;      // as the band of the velocity extension
        farFieldShellLayers 3;      // derived, see above
        farFieldFit         cubicLatticeQuadraticWeightedLeastSquares;

    The class is in libleiaVelocityExtension, because it uses the layers of
    the band of the velocity extension (interfaceCellLayers.H).

SourceFiles
    slInterfaceBandRebuildFarField.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceBandRebuildFarField_H
#define slInterfaceBandRebuildFarField_H

#include "slFarField.H"
#include "slReconstruction.H"

namespace Foam
{

class slInterfaceBandRebuildFarField
:
    public slFarField
{
    label bandLayers_;
    label shellLayers_;
    autoPtr<slReconstruction> fit_;

    //- psi after the last call; empty before the first call
    scalarField last_;

public:

    TypeName("interfaceBandRebuild");

    explicit slInterfaceBandRebuildFarField(const fvMesh& mesh);

    virtual ~slInterfaceBandRebuildFarField() = default;

    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif
