/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "materialPairCorrector.H"
#include "addToRunTimeSelectionTable.H"
#include "centredCPCCellToCellStencilObject.H"
#include "slReconstruction.H"
#include "slValueBound.H"

namespace Foam
{
    defineTypeNameAndDebug(materialPairCorrector, 0);
    addToRunTimeSelectionTable(slCorrector, materialPairCorrector, Mesh);

namespace
{
    // Registry ownership keeps the material data when the advection object
    // is rebuilt after mesh changes. Keep all four or initialise together.
    template<class FieldType>
    FieldType* materialField
    (
        const fvMesh& mesh,
        const word& name,
        const dimensionSet& dims,
        label& found
    )
    {
        FieldType* f = mesh.getObjectPtr<FieldType>(name);
        if (f)
        {
            ++found;
            return f;
        }
        IOobject io
        (
            name, mesh.time().timeName(mesh.time().startTime().value()), mesh,
            IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE
        );
        if (io.typeHeaderOk<FieldType>(true)) ++found;
        typedef typename FieldType::value_type Value;
        f = new FieldType(io, mesh, dimensioned<Value>(dims, Zero));
        f->store();
        return f;
    }
}
}

Foam::materialPairCorrector::materialPairCorrector
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    directCorrector(mesh,dict),
    displacement_(nullptr),
    gradient_(nullptr),
    fixedGradient_(nullptr),
    initialHessian_(nullptr),
    wall_(),
    advancedAt_(-1)
{
    if (!bound().inert() || dict.getOrDefault<word>("stencil","point") != "point")
    {
        FatalIOErrorInFunction(dict)
            << "materialPair requires the point stencil and valueBound none"
            << exit(FatalIOError);
    }
}

void Foam::materialPairCorrector::initialise
(
    const volScalarField& psi,
    slReconstruction& recon
) const
{
    label found = 0;
    displacement_ = materialField<volVectorField>
        (mesh_, "slMaterialDisplacement", dimLength, found);
    gradient_ = materialField<volVectorField>
        (mesh_, "slMaterialGradient", psi.dimensions()/dimLength, found);
    fixedGradient_ = materialField<volVectorField>
        (mesh_, "slFixedGradient", psi.dimensions()/dimLength, found);
    initialHessian_ = materialField<volSymmTensorField>
        (mesh_, "slMaterialHessian", psi.dimensions()/sqr(dimLength), found);
    const label least = returnReduce(found, minOp<label>());
    const label most = returnReduce(found, maxOp<label>());
    if (least != most || (found != 0 && found != 4))
    {
        FatalErrorInFunction << "Incomplete material state" << exit(FatalError);
    }
    const auto& stencil = centredCPCCellToCellStencilObject::New(mesh_);
    const auto& map = stencil.map();
    labelList face(map.constructSize(), Zero);
    const label n = mesh_.nCells();
    for (label i=0; i<mesh_.nBoundaryFaces(); ++i) face[n+i] = 1;
    map.distribute(face);
    wall_.setSize(n, false);
    forAll(wall_, c)
    {
        for (const label j : stencil.stencil()[c])
        {
            if (face[j]) wall_[c] = true;
        }
    }

    // Initialise the parent wall state from psi before interpolating
    // any auxiliary scalar. No auxiliary boundary datum is consumed.
    recon.update(psi);
    if (found) return;
    if (!recon.providesFitDerivatives())
    {
        FatalErrorInFunction << "Need quadratic fit derivatives" << exit(FatalError);
    }
    List<vector> x(map.constructSize(), Zero), g(x);
    List<symmTensor> h(map.constructSize(), Zero);
    labelList full(map.constructSize(), Zero);
    forAll(wall_, c)
    {
        x[c] = mesh_.C()[c];
        const label order = recon.fitDerivatives(c,g[c],h[c]);
        full[c] = !wall_[c] && order == 2;
    }
    map.distribute(x);
    map.distribute(g);
    map.distribute(h);
    map.distribute(full);

    vectorField& a0 = displacement_->primitiveFieldRef();
    vectorField& g0 = gradient_->primitiveFieldRef();
    symmTensorField& h0 = initialHessian_->primitiveFieldRef();
    label fallback = 0;
    forAll(wall_, c)
    {
        label k = c;
        if (!full[c])
        {
            scalar best = GREAT;
            for (const label j : stencil.stencil()[c])
            {
                if (!full[j]) continue;
                const scalar dist = magSqr(x[c]-x[j]);
                if (dist < best)
                {
                    k = j;
                    best = dist;
                }
            }
            if (k == c) ++fallback;
        }
        a0[c] = Zero;
        h0[c] = h[k];
        g0[c] = g[k] + (h[k] & (x[c]-x[k]));
    }
    fixedGradient_->primitiveFieldRef() = g0;
    reduce(fallback, sumOp<label>());
    Info<< "materialPair: " << fallback
        << " cells without a complete interior initial fit nearby" << endl;
}

void Foam::materialPairCorrector::correct
(
    volScalarField& psi,
    const pointField& feet,
    slReconstruction& recon
) const
{
    if (advancedAt_ == mesh_.time().timeIndex())
    {
        FatalErrorInFunction << "materialPair requires one advance per time step"
            << exit(FatalError);
    }
    advancedAt_ = mesh_.time().timeIndex();
    if (!displacement_) initialise(psi, recon);

    const vectorField& a = displacement_->primitiveField();
    const vectorField& g = gradient_->primitiveField();
    const vectorField& g0 = fixedGradient_->primitiveField();
    vectorField an(a.size()), gn(g.size()), sum(g.size());
    // The scratch has no physical face data. Use the same point
    // reconstruction at the same feet for all ten scalar passes.
    volScalarField scratch
    (
        IOobject("slMaterialSample", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh_, dimensionedScalar(psi.dimensions(),Zero)
    );
    scalarField& f = scratch.primitiveFieldRef();
    for (direction i=0; i<vector::nComponents; ++i)
    {
        forAll(f,c) f[c] = a[c][i];
        recon.update(scratch);
        forAll(f,c) if (!wall_[c]) an[c][i] = recon.evaluateRaw(c,feet[c]);
        forAll(f,c) f[c] = g[c][i];
        recon.update(scratch);
        forAll(f,c) if (!wall_[c]) gn[c][i] = recon.evaluateRaw(c,feet[c]);
        forAll(f,c) f[c] = g[c][i]+g0[c][i];
        recon.update(scratch);
        forAll(f,c) if (!wall_[c]) sum[c][i] = recon.evaluateRaw(c,feet[c]);
    }
    // C(A-x,G+G0) = C(A,G) on quadratic data. A uniform translation
    // has spatially constant displacement, even with noisy initial G.
    forAll(f,c) f[c] = a[c] & (g[c]+g0[c]);
    recon.update(scratch);
    scalarField correction(a.size(), Zero);
    forAll(f,c)
    {
        if (wall_[c])
        {
            const vector d = feet[c]-mesh_.C()[c];
            an[c] = a[c]+d;
            gn[c] = g[c]+((*initialHessian_)[c] & d);
        }
        else
        {
            correction[c] = 0.25*((an[c] & sum[c])-recon.evaluateRaw(c,feet[c]));
            an[c] += feet[c]-mesh_.C()[c];
        }
    }

    // Restore the physical reconstruction before evaluating the scalar
    // and advancing its boundary. The unchanged safety interval acts on
    // the final departure value. No limiter is selected in this study.
    recon.update(psi);
    footRadiusGuard(recon,feet);
    slBoundTally tally(mesh_.nCells());
    boolList eligible(mesh_.nCells(),false);
    scalarField values(a.size());
    forAll(values,c)
    {
        scalar lo,hi;
        recon.stencilRange(c,lo,hi);
        slBoundResult r;
        bound().interval(recon,c,feet[c],false,lo,hi,r);
        const scalar raw = recon.evaluate(c,feet[c]) + correction[c];
        if (!std::isfinite(raw) || !std::isfinite(magSqr(an[c])+magSqr(gn[c])))
        {
            FatalErrorInFunction << "Nonfinite material update in cell " << c
                << exit(FatalError);
        }
        values[c] = min(max(raw,r.lo),r.hi);
        if (raw != values[c]) ++tally.nCapped;
    }
    displacement_->primitiveFieldRef() = an;
    gradient_->primitiveFieldRef() = gn;
    psi.primitiveFieldRef() = values;
    psi.correctBoundaryConditions();
    reportClipActivity(recon,eligible,tally);
}
