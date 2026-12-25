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
\*---------------------------------------------------------------------------*/

#include "cellPointTraceSampler.H"
#include "addToRunTimeSelectionTable.H"
#include "interpolationCellPoint.H"
#include "globalIndex.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cellPointTraceSampler, 0);
    addToRunTimeSelectionTable
    (
        tracePointSampler,
        cellPointTraceSampler,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cellPointTraceSampler::cellPointTraceSampler
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    tracePointSampler(mesh, dict),
    nRemote_(0),
    nNotFound_(0)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::cellPointTraceSampler::sample
(
    const volVectorField& U,
    const boolList& mask,
    const pointField& points,
    vectorField& values,
    boolList& found
)
{
    const fvMesh& mesh = mesh_;
    const vectorField& C = mesh.C().primitiveField();
    values.setSize(mesh.nCells());
    found.setSize(mesh.nCells());
    found = false;

    const interpolationCellPoint<vector> Uint(U);
    const labelListList& cc = mesh.cellCells();
    DynamicList<label> missCell;
    DynamicList<point> missPt;
    forAll(C, c)
    {
        if (!mask[c]) { continue; }
        const point& x = points[c];
        label cur = c;
        bool here = false;
        for (label it = 0; it < 64; ++it)
        {
            if (mesh.pointInCell(x, cur, polyMesh::CELL_TETS)) { here = true; break; }
            label best = -1;
            scalar dBest = magSqr(x - C[cur]);
            for (const label nb : cc[cur])
            {
                const scalar dn = magSqr(x - C[nb]);
                if (dn < dBest) { dBest = dn; best = nb; }
            }
            if (best < 0) { break; }
            cur = best;
        }
        if (!here)
        {
            cur = mesh.findCell(x, polyMesh::CELL_TETS);
            here = (cur >= 0);
        }
        if (here) { values[c] = Uint.interpolate(x, cur); found[c] = true; }
        else { missCell.append(c); missPt.append(x); }
    }
    // the points that this rank does not hold: every rank looks them up
    const globalIndex gi(missPt.size());
    List<point> allP;
    gi.gather(missPt, allP);
    Pstream::broadcast(allP);
    List<vector> allV(allP.size(), Zero);
    labelList allN(allP.size(), Zero);
    forAll(allP, i)
    {
        const label hc = mesh.findCell(allP[i], polyMesh::CELL_TETS);
        if (hc >= 0) { allV[i] = Uint.interpolate(allP[i], hc); allN[i] = 1; }
    }
    Pstream::listCombineReduce(allV, plusEqOp<vector>());
    Pstream::listCombineReduce(allN, plusEqOp<label>());
    nRemote_ = 0; nNotFound_ = 0;
    forAll(missCell, k)
    {
        const label i = gi.localStart() + k;
        if (allN[i] > 0)
        {
            values[missCell[k]] = allV[i]/scalar(allN[i]);
            found[missCell[k]] = true;
            ++nRemote_;
        }
        else { ++nNotFound_; }
    }
    reduce(nRemote_, sumOp<label>());
    reduce(nNotFound_, sumOp<label>());
}

// ************************************************************************* //
