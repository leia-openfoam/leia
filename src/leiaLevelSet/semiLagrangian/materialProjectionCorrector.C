/*---------------------------------------------------------------------------*\
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "materialProjectionCorrector.H"
#include "addToRunTimeSelectionTable.H"
#include "centredCPCCellToCellStencilObject.H"
#include "slReconstruction.H"
#include "slValueBound.H"
#include "syncTools.H"
#include "OFstream.H"

namespace Foam
{
    defineTypeNameAndDebug(materialProjectionCorrector, 0);
    addToRunTimeSelectionTable(slCorrector, materialProjectionCorrector, Mesh);

namespace
{
    // Registry ownership keeps the material data when the advection object
    // is rebuilt after mesh changes. Keep all six or initialise together.
    template<class FieldType>
    FieldType* projectionField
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

Foam::materialProjectionCorrector::materialProjectionCorrector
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
    gap_(nullptr),
    offset_(nullptr),
    wall_(),
    advancedAt_(-1)
{
    if (!bound().inert() || dict.getOrDefault<word>("stencil","point") != "point")
    {
        FatalIOErrorInFunction(dict)
            << "materialProjection requires the point stencil and valueBound none"
            << exit(FatalIOError);
    }
}

void Foam::materialProjectionCorrector::initialise
(
    const volScalarField& psi,
    slReconstruction& recon
) const
{
    if (psi.dimensions() != dimLength)
    {
        FatalErrorInFunction << "Projection expects a level set in length units"
            << exit(FatalError);
    }
    label found = 0;
    displacement_ = projectionField<volVectorField>
        (mesh_, "slProjectedDisplacement", dimLength, found);
    gradient_ = projectionField<volVectorField>
        (mesh_, "slProjectedGradient", psi.dimensions()/dimLength, found);
    fixedGradient_ = projectionField<volVectorField>
        (mesh_, "slProjectedFixedGradient", psi.dimensions()/dimLength, found);
    initialHessian_ = projectionField<volSymmTensorField>
        (mesh_, "slProjectedHessian", psi.dimensions()/sqr(dimLength), found);
    gap_ = projectionField<volScalarField>
        (mesh_, "slProjectedGap", dimLength, found);
    offset_ = projectionField<volScalarField>
        (mesh_, "slProjectedOffset", dimLength, found);
    const label least = returnReduce(found, minOp<label>());
    const label most = returnReduce(found, maxOp<label>());
    if (least != most || (found != 0 && found != 6))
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
    missingFits_ = fallback;
    Info<< "materialProjection: " << fallback
        << " cells without a complete interior initial fit nearby" << endl;
}

// Transport the residuals on the physical wall cells. Each processor
// reads the same neighbour differences that the internal face uses.
void Foam::materialProjectionCorrector::advanceWall
(
    const pointField& feet,
    vectorField& nextD,
    vectorField& nextG
) const
{
    const vectorField& d = displacement_->primitiveField();
    const vectorField& g = gradient_->primitiveField();
    const vectorField& g0 = fixedGradient_->primitiveField();
    const vectorField residual(g-g0);
    List<vector> otherD, otherR;
    syncTools::swapBoundaryCellList(mesh_, d, otherD);
    syncTools::swapBoundaryCellList(mesh_, residual, otherR);

    const auto& sf = mesh_.faceAreas();
    const auto& owner = mesh_.faceOwner();
    const auto& neighbour = mesh_.faceNeighbour();
    const auto& patches = mesh_.boundaryMesh();
    forAll(wall_, c)
    {
        if (!wall_[c]) continue;
        const vector step = feet[c]-mesh_.C()[c];
        nextD[c] = d[c]+step;
        nextG[c] = g[c]+((*initialHessian_)[c] & step);
        for (const label f : mesh_.cells()[c])
        {
            const bool own = owner[f] == c;
            const scalar flux = (own ? 1 : -1)*(step & sf[f]);
            if (flux <= 0) continue;
            const scalar w = flux/mesh_.V()[c];
            if (mesh_.isInternalFace(f))
            {
                const label j = own ? neighbour[f] : owner[f];
                nextD[c] += w*(d[j]-d[c]);
                nextG[c] += w*(residual[j]-residual[c]);
            }
            else if (patches[patches.whichPatch(f)].coupled())
            {
                const label j = f-mesh_.nInternalFaces();
                nextD[c] += w*(otherD[j]-d[c]);
                nextG[c] += w*(otherR[j]-residual[c]);
            }
        }
    }
}

void Foam::materialProjectionCorrector::correct
(
    volScalarField& psi,
    const pointField& feet,
    slReconstruction& recon
) const
{
    if (advancedAt_ == mesh_.time().timeIndex())
    {
        FatalErrorInFunction << "materialProjection requires one advance per time step"
            << exit(FatalError);
    }
    advancedAt_ = mesh_.time().timeIndex();
    if (!displacement_) initialise(psi, recon);

    const vectorField& a = displacement_->primitiveField();
    const vectorField& g = gradient_->primitiveField();
    const vectorField& g0 = fixedGradient_->primitiveField();
    vectorField an(a.size()), gn(g.size()), sum(g.size());
    // The scratch has no physical face data. Use the same point
    // reconstruction at the same feet for all auxiliary passes.
    volScalarField scratch
    (
        IOobject("slProjectedSample", mesh_.time().timeName(), mesh_,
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
        if (!wall_[c])
        {
            correction[c] = 0.25*((an[c] & sum[c])-recon.evaluateRaw(c,feet[c]));
            an[c] += feet[c]-mesh_.C()[c];
        }
    }

    advanceWall(feet,an,gn);

    // B is the direct estimate and P is the symmetric estimate.
    // Use their difference in the interior. Both read P at the wall.
    const scalarField& gap = gap_->primitiveField();
    f = gap;
    recon.update(scratch);
    scalarField nextGap(a.size(), Zero);
    forAll(f,c)
    {
        if (!wall_[c]) nextGap[c] = recon.evaluateRaw(c,feet[c])-correction[c];
    }

    // Use the ordinary safety interval of the previous reported field.
    recon.update(psi);
    scalarField low(a.size()), high(a.size());
    forAll(f,c)
    {
        scalar lo,hi;
        recon.stencilRange(c,lo,hi);
        slBoundResult r;
        bound().interval(recon,c,feet[c],false,lo,hi,r);
        low[c] = r.lo;
        high[c] = r.hi;
    }

    // Restore P on the old level. It supplies the common wall history.
    psi.primitiveFieldRef() += offset_->primitiveField();
    recon.update(psi);
    footRadiusGuard(recon,feet);
    scalarField nextPair(a.size());
    forAll(f,c)
    {
        nextPair[c] = recon.evaluate(c,feet[c])+correction[c];
        f[c] = nextPair[c]-nextGap[c];  // M = 2P - B
    }

    recon.update(scratch);
    scalarField value(a.size());
    label reduced = 0;
    forAll(value,c)
    {
        value[c] = nextPair[c];
        if (wall_[c]) continue;
        vector grad(Zero);
        symmTensor h(Zero);
        if (recon.fitDerivatives(c, grad, h) < 2)
        {
            ++reduced;
            continue;
        }
        // Least-norm displacement to the linearized graph of M.
        // B + (M-B)/(1+|grad M|^2) = P + (B-P)(1-2/(1+|grad M|^2)).
        value[c] += nextGap[c]*(1-2/(1+magSqr(grad)));
    }
    reduce(reduced, sumOp<label>());
    reducedSteps_ += reduced;

    // Boundary advection reads the old scalar reconstruction.
    recon.update(psi);
    slBoundTally tally(mesh_.nCells());
    boolList eligible(mesh_.nCells(),false);
    scalarField& offset = offset_->primitiveFieldRef();
    forAll(value,c)
    {
        if (!std::isfinite(value[c]+nextGap[c]+nextPair[c])
         || !std::isfinite(magSqr(an[c])+magSqr(gn[c])))
        {
            FatalErrorInFunction << "Nonfinite material update in cell " << c
                << exit(FatalError);
        }
        const scalar raw = value[c];
        value[c] = min(max(raw,low[c]),high[c]);
        if (raw != value[c])
        {
            ++tally.nCapped;
            nextPair[c] = value[c];
            nextGap[c] = 0;
        }
        offset[c] = nextPair[c]-value[c];
    }
    gap_->primitiveFieldRef() = nextGap;
    displacement_->primitiveFieldRef() = an;
    gradient_->primitiveFieldRef() = gn;
    psi.primitiveFieldRef() = value;
    psi.correctBoundaryConditions();
    reportClipActivity(recon,eligible,tally);
    if (mesh_.time().writeTime() && Pstream::master())
    {
        OFstream counts(mesh_.time().path()/"slProjectionCounts.csv");
        counts << "time,missingInitialFits,reducedCellSteps,cappedCellSteps" << nl
            << mesh_.time().timeName() << ',' << missingFits_ << ','
            << reducedSteps_ << ',' << nCapTotal_ << nl;
    }
}
