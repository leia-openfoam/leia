/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slBandExtensionFarField

Description
    psi in the cells below the finest level is NOT the transported psi: it is the
    extension of the psi of the finest cells (the band), layer by layer outward
    (a candidate; STATUS 11.47 U10). The finest cells are not changed.

    Layers are cell-point-cell layers with point synchronisation across
    processor patches, as in the refinement band. Layer 0 is the finest cells.
    For a layer k >= 1:
      1. every cell j of layer k - 1 gives each of its points p the Taylor value of
         its polynomial, v = psi_j + g_j.r + r.H_j.r/2, r = p - x_j, the gradient
         g_j + H_j.r and H_j; the points take the mean over the giving cells
         (sums synchronised over the processors);
      2. a cell x of layer k takes the mean over its points with data of
         v_p + g_p.s + s.H_p.s/2, s = x - p, and the gradient g_p + H_p.s.
    g_j, H_j of the finest cells are the derivatives of the fit of
    levelSet.semiLagrangian.reconstruction (fitDerivatives).

    farFieldOrder 1: H = 0 everywhere (a linear extension, the gradient carried).
    farFieldOrder 2: the first layer uses H of the finest cells (a quadratic
        extension over the cells that the stencils of the finest cells read); from
        the second layer on H = 0, so that the extension cannot bend to a false
        zero far from the band.
    farFieldInterval n: applied at the time indices that are multiples of n
        (1 = every step; the adaptation interval = at the adaptation steps).
    Sign guard: a cell whose extended value has the other sign than ALL of its
    source values takes their mean (a constant extension); the log counts it.

    Both settings are study axes of the candidate, not tuned values: the study
    states them and what each one showed.

    Selected with `farField bandExtension`.

SourceFiles
    slBandExtensionFarField.C

\*---------------------------------------------------------------------------*/

#ifndef slBandExtensionFarField_H
#define slBandExtensionFarField_H

#include "slFarField.H"

namespace Foam
{

class slBandExtensionFarField
:
    public slFarField
{
    label order_;
    label interval_;

public:

    TypeName("bandExtension");

    explicit slBandExtensionFarField(const fvMesh& mesh);

    virtual ~slBandExtensionFarField() = default;

    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif
