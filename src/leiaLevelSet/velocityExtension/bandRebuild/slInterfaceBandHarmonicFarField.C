/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "slInterfaceBandHarmonicFarField.H"
#include "interfaceCellLayers.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "fvScalarMatrix.H"
#include "gaussLaplacianScheme.H"
#include "uncorrectedSnGrad.H"
#include "linear.H"
#include "surfaceFields.H"
#include "cpuTime.H"

namespace Foam
{
    defineTypeNameAndDebug(slInterfaceBandHarmonicFarField, 0);
    addToRunTimeSelectionTable
    (
        slFarField,
        slInterfaceBandHarmonicFarField,
        Mesh
    );
}


Foam::slInterfaceBandHarmonicFarField::slInterfaceBandHarmonicFarField
(
    const fvMesh& mesh
)
:
    slFarField(mesh),
    bandLayers_(6),
    tolerance_(1e-10),
    solver_("PCG"),
    lastLayer_(),
    cpuSum_(0),
    iterSum_(0),
    nCalls_(0)
{
    const dictionary sl
    (
        mesh.solutionDict().subOrEmptyDict("levelSet")
            .subOrEmptyDict("semiLagrangian")
    );
    bandLayers_ = sl.getOrDefault<label>("farFieldBandLayers", 6);
    tolerance_ = sl.getOrDefault<scalar>("farFieldHarmonicTolerance", 1e-10);
    solver_ = sl.getOrDefault<word>("farFieldHarmonicSolver", "PCG");
    if (bandLayers_ < 1)
    {
        FatalIOErrorInFunction(sl)
            << "farFieldBandLayers must be at least 1" << exit(FatalIOError);
    }
    if (solver_ != "PCG" && solver_ != "GAMG")
    {
        FatalIOErrorInFunction(sl)
            << "farFieldHarmonicSolver must be PCG or GAMG, not " << solver_
            << exit(FatalIOError);
    }
    if (mesh.dynamic())
    {
        FatalIOErrorInFunction(sl)
            << "farField interfaceBandHarmonic is for a static mesh with cells"
            << " of one size (the layers are counted in cells)."
            << exit(FatalIOError);
    }
    Info<< "slFarField interfaceBandHarmonic: band of " << bandLayers_
        << " layers fixed; psi outside solves laplacian(psi) = 0 (uncorrected"
        << " face gradient), " << solver_ << ", tolerance " << tolerance_
        << endl;
}


void Foam::slInterfaceBandHarmonicFarField::apply(volScalarField& psiF)
{
    const fvMesh& mesh = mesh_;
    scalarField& psi = psiF.primitiveFieldRef();
    const label nCells = mesh.nCells();

    // one layer more than the band: the first layer outside, for the
    // mismatch at the edge (a counter only)
    labelList layer(interfaceCellLayers(psiF, bandLayers_ + 1));
    boolList firstOut(nCells, false);
    forAll(layer, c)
    {
        if (layer[c] > bandLayers_) { firstOut[c] = true; layer[c] = -1; }
    }

    // The fixed cells, the range of the data on the edge of the band, and the
    // cells of layer 0 that lay outside the band of the last step.
    DynamicList<label> fixedCells(nCells);
    DynamicList<scalar> fixedValues(nCells);
    label nBand = 0, nOut = 0, nBorn = 0;
    scalar edgeMin = GREAT, edgeMax = -GREAT;
    scalar outAbsMinBefore = GREAT, bandAbsEdgeMin = GREAT;
    scalar sumEdge = 0, sumInner = 0;
    label nEdge = 0, nInner = 0;
    const bool hasLast = (lastLayer_.size() == nCells);
    forAll(layer, c)
    {
        if (layer[c] >= 0)
        {
            ++nBand;
            fixedCells.append(c);
            fixedValues.append(psi[c]);
            if (layer[c] == bandLayers_)
            {
                edgeMin = min(edgeMin, psi[c]);
                edgeMax = max(edgeMax, psi[c]);
                bandAbsEdgeMin = min(bandAbsEdgeMin, mag(psi[c]));
                sumEdge += mag(psi[c]);
                ++nEdge;
            }
            if (layer[c] == bandLayers_ - 1) { sumInner += mag(psi[c]); ++nInner; }
            if (layer[c] == 0 && hasLast && lastLayer_[c] < 0) { ++nBorn; }
        }
        else
        {
            ++nOut;
            outAbsMinBefore = min(outAbsMinBefore, mag(psi[c]));
        }
    }
    lastLayer_ = layer;
    reduce(nBand, sumOp<label>());
    reduce(nOut, sumOp<label>());
    reduce(nBorn, sumOp<label>());
    reduce(edgeMin, minOp<scalar>());
    reduce(edgeMax, maxOp<scalar>());
    reduce(bandAbsEdgeMin, minOp<scalar>());
    reduce(outAbsMinBefore, minOp<scalar>());
    reduce(sumEdge, sumOp<scalar>());
    reduce(sumInner, sumOp<scalar>());
    reduce(nEdge, sumOp<label>());
    reduce(nInner, sumOp<label>());

    if (nBand == 0 || nOut == 0)
    {
        Info<< "interfaceBandHarmonic: " << nBand << " band cells, " << nOut
            << " cells outside: nothing to solve" << endl;
        return;
    }

    cpuTime timer;

    // The field of the solve: the cell values of psi; zero gradient where
    // the case gives psi a zero gradient, fixed values where the case holds
    // values of psi, the constraint type on a coupled or empty patch.
    wordList types(psiF.boundaryField().types());
    label nFixedPatches = 0;
    forAll(types, pi)
    {
        const fvPatchScalarField& pf = psiF.boundaryField()[pi];
        if (pf.coupled()) { continue; }
        // empty, wedge, symmetry, cyclic: the constraint type stays
        if (polyPatch::constraintType(pf.patch().patch().type())) { continue; }
        if (isA<zeroGradientFvPatchScalarField>(pf))
        {
            types[pi] = zeroGradientFvPatchScalarField::typeName;
        }
        else
        {
            // a patch on which the case holds values of psi
            types[pi] = fixedValueFvPatchScalarField::typeName;
            ++nFixedPatches;
        }
    }
    volScalarField h
    (
        IOobject
        (
            "psiHarmonic", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar(psiF.dimensions(), Zero),
        types
    );
    h.primitiveFieldRef() = psi;
    scalar patchMin = GREAT, patchMax = -GREAT;
    forAll(types, pi)
    {
        if (types[pi] == fixedValueFvPatchScalarField::typeName)
        {
            h.boundaryFieldRef()[pi] == psiF.boundaryField()[pi];
            // local extrema here, ONE reduction after the loop: a rank
            // without a face of the patch must not skip a collective call
            const scalarField& pv = psiF.boundaryField()[pi];
            if (pv.size())
            {
                patchMin = min(patchMin, min(pv));
                patchMax = max(patchMax, max(pv));
            }
        }
    }
    reduce(patchMin, minOp<scalar>());
    reduce(patchMax, maxOp<scalar>());
    edgeMin = min(edgeMin, patchMin);
    edgeMax = max(edgeMax, patchMax);
    h.correctBoundaryConditions();

    surfaceScalarField one
    (
        IOobject
        (
            "psiHarmonicGamma", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar(dimless, scalar(1))
    );
    fv::gaussLaplacianScheme<scalar, scalar> lap
    (
        mesh,
        tmp<surfaceInterpolationScheme<scalar>>(new linear<scalar>(mesh)),
        tmp<fv::snGradScheme<scalar>>(new fv::uncorrectedSnGrad<scalar>(mesh))
    );
    fvScalarMatrix M(lap.fvmLaplacian(one, h));
    M.setValues(fixedCells, fixedValues);

    dictionary sd;
    if (solver_ == "GAMG")
    {
        sd.add("solver", "GAMG");
        sd.add("smoother", "DIC");
    }
    else
    {
        sd.add("solver", "PCG");
        sd.add("preconditioner", "DIC");
    }
    sd.add("tolerance", tolerance_);
    sd.add("relTol", scalar(0));
    sd.add("maxIter", label(20000));
    const solverPerformance sp(M.solve(sd));

    // The values outside, and the counters.
    const scalarField& hv = h.primitiveField();
    label nSign = 0, nBeyond = 0;
    scalar outMin = GREAT, outMax = -GREAT, outAbsMinAfter = GREAT;
    scalar sumChange = 0, sumAbs = 0, sumFirst = 0;
    label nFirst = 0;
    const scalar slack = 1e-6*max(edgeMax - edgeMin, SMALL);
    forAll(layer, c)
    {
        if (layer[c] >= 0) { continue; }
        const scalar v = hv[c];
        if ((v > 0) != (psi[c] > 0)) { ++nSign; }
        if (v < edgeMin - slack || v > edgeMax + slack) { ++nBeyond; }
        sumChange += mag(v - psi[c]);
        if (firstOut[c]) { sumFirst += mag(v - psi[c]); ++nFirst; }
        sumAbs += mag(psi[c]);
        outMin = min(outMin, v);
        outMax = max(outMax, v);
        outAbsMinAfter = min(outAbsMinAfter, mag(v));
        psi[c] = v;
    }
    psiF.correctBoundaryConditions();

    reduce(nSign, sumOp<label>());
    reduce(nBeyond, sumOp<label>());
    reduce(outMin, minOp<scalar>());
    reduce(outMax, maxOp<scalar>());
    reduce(outAbsMinAfter, minOp<scalar>());
    reduce(sumChange, sumOp<scalar>());
    reduce(sumAbs, sumOp<scalar>());
    reduce(sumFirst, sumOp<scalar>());
    reduce(nFirst, sumOp<label>());
    // the mean increment of |psi| over one band layer at the edge
    const scalar perLayer =
        mag(sumEdge/max(nEdge, 1) - sumInner/max(nInner, 1));
    scalar cpu = timer.cpuTimeIncrement();
    reduce(cpu, sumOp<scalar>());
    cpuSum_ += cpu;
    iterSum_ += sp.nIterations();
    ++nCalls_;

    Info<< "interfaceBandHarmonic: " << nBand << " band cells fixed, " << nOut
        << " cells outside solved in " << sp.nIterations()
        << " iterations (residual " << sp.initialResidual() << " -> "
        << sp.finalResidual() << "), " << nFixedPatches
        << " patches with fixed values; outside psi in [" << outMin << ", "
        << outMax << "], data on the edge in [" << edgeMin << ", " << edgeMax
        << "], " << nBeyond << " cells beyond the data, " << nSign
        << " cells changed their sign; smallest |psi| outside before "
        << outAbsMinBefore << " after " << outAbsMinAfter
        << " (edge of the band " << bandAbsEdgeMin << "); mean change "
        << sumChange/max(sumAbs, VSMALL) << " of mean |psi|; mismatch in the"
        << " first layer outside "
        << (sumFirst/max(nFirst, 1))/max(perLayer, VSMALL)
        << " layers (" << nFirst << " cells); " << nBorn
        << " cells of layer 0 born outside the last band; CPU " << cpu
        << " s, sum " << cpuSum_ << " s and " << iterSum_ << " iterations in "
        << nCalls_ << " calls" << endl;
}

// ************************************************************************* //
