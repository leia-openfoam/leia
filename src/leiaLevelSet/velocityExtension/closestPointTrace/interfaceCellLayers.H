/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Global
    Foam::interfaceCellLayers

Description
    The layer index of every cell around the interface (STATUS.md 11.52,
    2026-12-30): 0 for a cell with a sign change of psi across one of its
    faces (internal, processor or cyclic), k for a cell that shares a point
    with a cell of the layer k - 1, and -1 for a cell beyond nLayers.

    The layers are counted in cells, so the function is for a region with
    cells of one size (the finest level of an adapted mesh). One exchange of
    the point marks for each layer; no structure of the mesh is used.
    Collective.

\*---------------------------------------------------------------------------*/

#ifndef interfaceCellLayers_H
#define interfaceCellLayers_H

#include "fvMesh.H"
#include "volFields.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

inline labelList interfaceCellLayers
(
    const volScalarField& psiF,
    const label nLayers
)
{
    const fvMesh& mesh = psiF.mesh();
    const scalarField& psi = psiF.primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const label nI = mesh.nInternalFaces();

    labelList layer(mesh.nCells(), label(-1));

    forAll(nei, f)
    {
        if ((psi[own[f]] > 0) != (psi[nei[f]] > 0))
        {
            layer[own[f]] = 0;
            layer[nei[f]] = 0;
        }
    }
    {
        scalarField neiPsi;
        syncTools::swapBoundaryCellList(mesh, psi, neiPsi);
        forAll(pbm, pi)
        {
            const polyPatch& pp = pbm[pi];
            if (!pp.coupled()) { continue; }
            const labelUList& fc = pp.faceCells();
            forAll(fc, i)
            {
                if ((psi[fc[i]] > 0) != (neiPsi[pp.start() - nI + i] > 0))
                {
                    layer[fc[i]] = 0;
                }
            }
        }
    }

    const labelListList& cp = mesh.cellPoints();
    const labelListList& pc = mesh.pointCells();
    boolList marked(mesh.nPoints(), false);

    for (label k = 1; k <= nLayers; ++k)
    {
        forAll(layer, c)
        {
            if (layer[c] == k - 1)
            {
                for (const label p : cp[c]) { marked[p] = true; }
            }
        }
        syncTools::syncPointList(mesh, marked, orEqOp<bool>(), false);
        label nNew = 0;
        forAll(marked, p)
        {
            if (!marked[p]) { continue; }
            for (const label c : pc[p])
            {
                if (layer[c] < 0) { layer[c] = k; ++nNew; }
            }
        }
        // no rank has a new cell: every cell that the layers can reach has
        // its layer (a large nLayers then costs nothing more)
        if (!returnReduce(nNew, sumOp<label>())) { break; }
    }

    return layer;
}

} // End namespace Foam

#endif

// ************************************************************************* //
