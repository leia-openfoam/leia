/*---------------------------------------------------------------------------*\
    pointSignChangeNarrowBand: see the header.
\*---------------------------------------------------------------------------*/

#include "pointSignChangeNarrowBand.H"
#include "addToRunTimeSelectionTable.H"
#include "syncTools.H"

namespace Foam
{

defineTypeNameAndDebug(pointSignChangeNarrowBand, false);
addToRunTimeSelectionTable(narrowBand, pointSignChangeNarrowBand, Dictionary);

pointSignChangeNarrowBand::pointSignChangeNarrowBand
(
    const dictionary& dict,
    const volScalarField& psi
)
:
    emptyNarrowBand(dict, psi)
{}


void pointSignChangeNarrowBand::calc()
{
    const fvMesh& msh = mesh();
    const scalarField& psiC = psi().primitiveField();
    const labelListList& cp = msh.cellPoints();

    volScalarField& NarrowBand = field();
    NarrowBand = dimensionedScalar(NarrowBand.dimensions(), 0.);

    // The smallest and the largest psi over the cells of each point, the same
    // on every processor that holds the point.
    scalarField pMin(msh.nPoints(), GREAT);
    scalarField pMax(msh.nPoints(), -GREAT);
    forAll(cp, c)
    {
        forAll(cp[c], i)
        {
            const label p = cp[c][i];
            pMin[p] = min(pMin[p], psiC[c]);
            pMax[p] = max(pMax[p], psiC[c]);
        }
    }
    syncTools::syncPointList(msh, pMin, minEqOp<scalar>(), scalar(GREAT));
    syncTools::syncPointList(msh, pMax, maxEqOp<scalar>(), scalar(-GREAT));

    // A cell is in the band when the cells around one of its points have both
    // signs (the zero counts for both, as in signChange).
    forAll(cp, c)
    {
        forAll(cp[c], i)
        {
            const label p = cp[c][i];
            if (pMin[p] <= 0 && pMax[p] >= 0)
            {
                NarrowBand[c] = 1;
                break;
            }
        }
    }
    NarrowBand.correctBoundaryConditions();
}

} // End namespace Foam

// ************************************************************************* //
