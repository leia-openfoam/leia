/*---------------------------------------------------------------------------*\
Class
    Foam::pointSignChangeNarrowBand

Description
    Narrow band of the cells that share a POINT with a cell of the other sign of
    the level set (candidate, 2026-12-01; the default band stays signChange).

    The band signChange marks a cell when psi changes its sign across one of the
    FACES of the cell. A cell that the interface cuts only at a corner has no
    such face (the FIXME in signChangeNarrowBand.C), so the phase indicator
    leaves it at 0 or 1 until a face neighbour changes its sign, and then its
    volume fraction jumps. A sign change among the cells around a point marks
    those cells as well: for a linear psi, a cell whose corner P lies on the
    other side has the cell opposite to it at P on the other side too.

    One parallel point exchange per call (the minimum and the maximum of psi
    over the cells of a point); the result does not depend on the decomposition.

SourceFiles
    pointSignChangeNarrowBand.C
\*---------------------------------------------------------------------------*/

#ifndef pointSignChangeNarrowBand_H
#define pointSignChangeNarrowBand_H

#include "emptyNarrowBand.H"

namespace Foam
{

class pointSignChangeNarrowBand
:
    public emptyNarrowBand
{
public:

    TypeName("pointSignChange");

    pointSignChangeNarrowBand(const dictionary& dict, const volScalarField& psi);

    virtual ~pointSignChangeNarrowBand() = default;

    virtual void calc();
};

} // End namespace Foam

#endif

// ************************************************************************* //
