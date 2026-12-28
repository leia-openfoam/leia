/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slQuadraticFitInteriorExtendedMeshTransfer

Description
    The transfer `quadraticFit`, exact for a quadratic psi in the wall cells too
    (2026-12-28, STATUS 11.49 item 121).

    A cell at a boundary where psi has no datum has cells on one side only: the
    fit has no second derivative along the normal and falls back to a linear
    polynomial (H = 0). A merge of such cells then has the error
    (h_c^2/8) tr(H) of the lost Hessian, a refinement the same order.
    MEASURED (mvTransAmrN80): the walls of the box changed their size at 17.8 ms
    and the error of psi at the outflow rose from 5.5e-5 to 1.2e-2 cell sizes; it
    travelled upstream as a short wave and reached the droplet at 40 ms.

    THE RULE. A cell whose fit has H = 0 takes the Taylor polynomial of its face
    neighbours n that have a quadratic fit, extended to its own centre:
        H = mean(H_n),   g = mean(g_n + H_n.(x_c - x_n)).
    Exact for a quadratic psi, compact (face neighbours, also over a processor
    face), no parameter, no assumption on the shape of the cells. A cell without
    such a neighbour keeps the linear fit; the log counts both.

    Selected with `meshTransfer quadraticFitInteriorExtended`.

SourceFiles
    slQuadraticFitInteriorExtendedMeshTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef slQuadraticFitInteriorExtendedMeshTransfer_H
#define slQuadraticFitInteriorExtendedMeshTransfer_H

#include "slQuadraticFitMeshTransfer.H"

namespace Foam
{

class slQuadraticFitInteriorExtendedMeshTransfer
:
    public slQuadraticFitMeshTransfer
{
public:

    TypeName("quadraticFitInteriorExtended");

    explicit slQuadraticFitInteriorExtendedMeshTransfer(const fvMesh& mesh);

    virtual ~slQuadraticFitInteriorExtendedMeshTransfer() = default;

    virtual void store(const volScalarField& psi);
};

} // End namespace Foam

#endif
