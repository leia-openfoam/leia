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
      band     layers 0 .. bandLayers: psi is the transported psi. Unchanged.
      outside  every other cell: psi is the quadratic of an OWNER cell,
               evaluated at the cell centre:
                   psi(x) = psi_o + g_o.(x - x_o) + (x - x_o).H_o.(x - x_o)/2.
               The owners are the cells of the layer bandLayers - 1: the
               26-neighbour stencil of their fit lies in the band. A cell
               takes the owner whose centre is nearest to its own centre. The
               choice goes from cell to cell over the face neighbours
               (processor faces included; at equal distance the owner that is
               first in (x, y, z) wins) until no cell changes, so it does not
               depend on the order of the cells or on the decomposition. A
               quadratic psi is reproduced in every cell.

    `farFieldOutside kept` (the FIRST FORM, kept for the record): only a shell
    of shellLayers layers is rebuilt, and the cells beyond it keep their psi
    of the last step. It FAILED the exact translation (STATUS.md 11.54 item
    4): the wall treatment of the transport holds boundary values as unknowns
    of its own, and next to cells with a stale psi they do not fit the band
    when it arrives. shellLayers = 3 was derived for it (a departure point at
    most one cell away, one layer of its fit, one layer of band motion).

    `farFieldOutside signGuard` (STATUS.md 11.54 item 7): psi outside the band
    stays the TRANSPORTED psi. Only a cell whose psi has the other sign than
    the psi of its owner takes the value of the owner. An interface moves by
    less than one cell in a step, so a sign change beyond the band is not an
    interface; this option removes such sign changes and nothing else.

    `farFieldOutside birthGuard` (STATUS.md 11.54 item 8): signGuard cannot
    act, because a piece that is born in a step is an interface of the new
    psi and has a band of its own. birthGuard uses the band of the psi BEFORE
    the transport of the step: a cell outside that band whose psi has changed
    its sign in the step takes its psi of the last step back. Nothing else is
    changed; no owner and no fit is used.

    GUARD. A rebuilt value whose sign differs from the sign of psi of its
    owner would be a new zero crossing outside the band. The value is then the
    value of the owner. Counted in the log; the count must be zero where psi
    is a quadratic.

    Dictionary (levelSet.semiLagrangian):
        farField            interfaceBandRebuild;
        farFieldBandLayers  6;      // as the band of the velocity extension
        farFieldOutside     rebuilt;    // or birthGuard, signGuard, kept (failed)
        farFieldShellLayers 3;      // read by `kept` only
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

    //- farFieldOutside kept: the cells beyond the shell keep their psi
    bool keepFar_;

    //- farFieldOutside signGuard: psi outside stays the transported psi,
    //  except where its sign differs from the sign of its owner
    bool signOnly_;

    //- farFieldOutside birthGuard: see the description
    bool birthOnly_;
    autoPtr<slReconstruction> fit_;

    //- psi after the last call; empty before the first call
    scalarField last_;

    //- birthGuard: the layers of psi after the last call (-1: outside the band)
    labelList lastLayer_;

public:

    TypeName("interfaceBandRebuild");

    explicit slInterfaceBandRebuildFarField(const fvMesh& mesh);

    virtual ~slInterfaceBandRebuildFarField() = default;

    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif
