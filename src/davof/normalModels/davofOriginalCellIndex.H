/*---------------------------------------------------------------------------*\
    leia :: davof :: davofOriginalCellIndex
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
-------------------------------------------------------------------------------
License
    This file is part of leia, which is free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

Description
    The index of every cell in the undecomposed mesh: the cellProcAddressing
    that decomposePar wrote for a decomposed case, the cell's own index in a
    serial run. A key that does not depend on the decomposition (used by the
    diagnostic keys ringLinearStencilOrder and davofCoupledFaceRule of the
    rank-dependence investigation, 2026-12-07).

\*---------------------------------------------------------------------------*/

#ifndef davofOriginalCellIndex_H
#define davofOriginalCellIndex_H

#include "fvMesh.H"
#include "labelIOList.H"
#include "Pstream.H"
#include "ListOps.H"

namespace Foam
{

inline labelList davofOriginalCellIndex(const fvMesh& mesh)
{
    if (!Pstream::parRun())
    {
        return identity(mesh.nCells());
    }
    labelIOList addr
    (
        IOobject
        (
            "cellProcAddressing",
            mesh.facesInstance(),
            polyMesh::meshSubDir,
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );
    if (addr.size() != mesh.nCells())
    {
        FatalErrorInFunction
            << "cellProcAddressing holds " << addr.size() << " entries for "
            << mesh.nCells() << " cells" << exit(FatalError);
    }
    return labelList(addr);
}

} // End namespace Foam

#endif

// ************************************************************************* //
