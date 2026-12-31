/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slInterfaceBandHarmonicFarField

Description
    psi outside a band of cell layers around the interface is the HARMONIC
    continuation of the band: the solution of laplacian(psi) = 0 with the
    transported psi of the band cells as fixed cell values (STATUS.md 11.57,
    2026-12-31). NOT the default. A static mesh with cells of one size.

    WHY. Supervisor, 2026-12-31: "narrow-band quadratic SLLS and then [...]
    harmonic extension of the field, meaning, solving the steady-state Laplace
    equation by fixing Dirichlet constraints as set cell values in OpenFOAM in
    cell-centers at the edge of the narrow band", "We dirichlet basically of
    course the whole narrow band after advection with set cell values", "To
    freeze it". "This way, steady state diffusion will make sure there is no
    sign switch". The rebuild of the outside with the QUADRATIC of the band
    (slInterfaceBandRebuildFarField) is an extrapolation and failed in real
    flows (STATUS.md 11.54); a harmonic function is bounded by its data.

    HOW, after the transport of a step (every cell is transported with the
    velocity that the case selects), with the layers of interfaceCellLayers on
    the new psi (layer 0: a sign change across a face; layer k: a point
    neighbour of layer k - 1):
      band     layers 0 .. bandLayers: psi is the transported psi; these cells
               are fixed in the matrix (fvMatrix::setValues). Unchanged.
      outside  every other cell: psi solves
                   sum_f |S_f| (psi_N - psi_P) / |d_f| = 0,
               the Laplacian with the uncorrected face gradient. On a patch
               where the case gives psi a zero gradient the matrix has no
               entry; on a patch where the case holds values of psi they are
               fixed values of the solve; a processor patch couples.

    MAXIMUM PRINCIPLE. With the uncorrected face gradient every row has a
    positive diagonal, non-positive off-diagonals and a zero row sum (an
    M-matrix), on any mesh. So the value of every outside cell lies between
    the smallest and the largest fixed value on the edge of its region, and no
    sign change can be born outside the band. The uncorrected gradient is the
    exact face gradient on an orthogonal mesh (the cubic meshes here). On a
    non-orthogonal mesh the bound still holds, and the continuation is then
    the solution of a first-order Laplacian; a non-orthogonal correction
    would give up the bound. The log counts the outside cells beyond the range
    of the fixed values (it must be zero up to the tolerance of the solve).

    NOTE. Every sign change across a face is in layer 0, so a face-connected
    region outside the band has one sign BEFORE the solve too: the solve does
    not change a sign. What it changes is the size and the smoothness of psi
    outside. A sign change that is born away from the interface in a step has
    a band of its own in the new psi; the log counts the cells of layer 0 that
    lay outside the band of the last step (`born`).

    NOT A QUADRATIC. The harmonic continuation does not reproduce a quadratic
    psi, so the exact translation of a quadratic sphere is not exact with this
    class: the mismatch at the edge of the band enters the band through the
    26-neighbour stencil of the fit. STATUS.md 11.57 measures this price.

    The boundary values that the wall treatment of the transport holds as
    unknowns of its own (cubicLatticeWallTensor*) are not touched.

    Dictionary (levelSet.semiLagrangian):
        farField            interfaceBandHarmonic;
        farFieldBandLayers  6;      // the layers that the curvature and the
                                    // transport read + 1 + pad (STATUS 11.57)
    Optional, for tests only (one value for every case):
        farFieldHarmonicTolerance 1e-10;   // normalised residual of OpenFOAM
        farFieldHarmonicSolver    PCG;     // PCG (DIC) or GAMG (DIC smoother)

    The class is in libleiaVelocityExtension, because it uses the layers of
    interfaceCellLayers.H.

SourceFiles
    slInterfaceBandHarmonicFarField.C

\*---------------------------------------------------------------------------*/

#ifndef slInterfaceBandHarmonicFarField_H
#define slInterfaceBandHarmonicFarField_H

#include "slFarField.H"
#include "labelList.H"

namespace Foam
{

class slInterfaceBandHarmonicFarField
:
    public slFarField
{
    label bandLayers_;
    scalar tolerance_;
    word solver_;

    //- The layers of psi after the last call (-1: outside); empty before
    labelList lastLayer_;

    //- Sums over the run, for the last line of the log
    scalar cpuSum_;
    label iterSum_;
    label nCalls_;

public:

    TypeName("interfaceBandHarmonic");

    explicit slInterfaceBandHarmonicFarField(const fvMesh& mesh);

    virtual ~slInterfaceBandHarmonicFarField() = default;

    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif

// ************************************************************************* //
