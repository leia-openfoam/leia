/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "wallContactLine.H"
#include "calculatedFvPatchFields.H"
#include "processorFvPatch.H"
#include "unitConversion.H"

Foam::wallContactLine::wallContactLine
(
    const fvPatch& patch,
    const scalarField& psi
)
:
    w_(patch.size()),
    gt_(patch.size()),
    Cf_(patch.Cf())
{
    const fvMesh& mesh = patch.boundaryMesh().mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V();
    const labelUList& fc = patch.faceCells();
    const vectorField nw(patch.nf());
    const vectorField& Cf = patch.Cf();

    // The stencil reads the cell behind a coupled face from the patch value, which
    // only a processor patch stores; a cyclic patch stores the interpolated value.
    for (const fvPatch& pp : mesh.boundary())
    {
        if (pp.coupled() && !isA<processorFvPatch>(pp))
        {
            FatalErrorInFunction
                << "patch " << pp.name() << " of type " << pp.type()
                << ": only processor patches are supported" << exit(FatalError);
        }
    }

    auto scratch = [&](const char* name)
    {
        return IOobject
        (
            name, mesh.time().timeName(), mesh.thisDb(),
            IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        );
    };

    // Calls f(c, d, patch, i or -1 and the other cell) for every pair of cells
    // that share a face: d points from c to the other cell.
    auto forNeighbours = [&](auto&& f)
    {
        forAll(nei, k)
        {
            const vector d(C[nei[k]] - C[own[k]]);
            f(own[k], d, label(-1), nei[k]);
            f(nei[k], vector(-d), label(-1), own[k]);
        }
        forAll(mesh.boundary(), pi)
        {
            const fvPatch& pp = mesh.boundary()[pi];
            if (!pp.coupled()) { continue; }
            const vectorField d(pp.delta());
            const labelUList& pc = pp.faceCells();
            forAll(pc, i) { f(pc[i], d[i], pi, i); }
        }
    };
    // The axis of d if the other cell is one cell size away along an axis, or -1.
    auto axisOf = [&](const label c, const vector& d) -> label
    {
        const scalar h = Foam::cbrt(V[c]);
        for (label a = 0; a < 3; ++a)
        {
            vector r(d);
            r[a] = mag(r[a]) - h;
            if (mag(r) < 1e-4*h) { return a; }
        }
        return -1;
    };
    auto component = [](const vector& n) -> label
    {
        for (label a = 0; a < 3; ++a) { if (mag(n[a]) > 1 - 1e-6) { return a; } }
        return -1;
    };

    // The cell values and, along every axis, the second difference of a cell.
    volScalarField pc
    (
        scratch("contactAnglePsi"), mesh, dimensionedScalar(dimless, Zero),
        calculatedFvPatchScalarField::typeName
    );
    pc.primitiveFieldRef() = psi;
    pc.correctBoundaryConditions();
    volVectorField d2
    (
        scratch("contactAngleD2"), mesh, dimensionedVector(dimless, Zero),
        calculatedFvPatchVectorField::typeName
    );
    {
        vectorField& s = d2.primitiveFieldRef();
        const scalarField& p = pc.primitiveField();
        List<FixedList<label, 3>> n(mesh.nCells(), FixedList<label, 3>(0));
        forNeighbours([&](const label c, const vector& d, const label pi, const label j)
        {
            const label a = axisOf(c, d);
            if (a < 0) { return; }
            s[c][a] += (pi < 0 ? p[j] : pc.boundaryField()[pi][j]) - p[c];
            ++n[c][a];
        });
        forAll(s, c)
        {
            for (label a = 0; a < 3; ++a) { if (n[c][a] != 2) { s[c][a] = GREAT; } }
        }
        d2.correctBoundaryConditions();
    }

    // w and q of the interior quadratic in the cell of every wall face:
    // (w, q, 1), zero in every other cell.
    volVectorField wq
    (
        scratch("contactAngleWall"), mesh, dimensionedVector(dimless, Zero),
        calculatedFvPatchVectorField::typeName
    );
    labelList axis(mesh.nCells(), -1);      // wall axis of a wall cell
    labelList face(mesh.nCells(), -1);      // its face on this patch
    forAll(fc, i) { axis[fc[i]] = component(nw[i]); face[fc[i]] = i; }
    {
        label nBad = 0;
        vectorField& wqi = wq.primitiveFieldRef();
        const scalarField& p = pc.primitiveField();
        forNeighbours([&](const label c, const vector& d, const label pi, const label j)
        {
            if (face[c] < 0 || axis[c] < 0) { return; }
            const label a = axisOf(c, d);
            if (a != axis[c] || (d & nw[face[c]]) > 0) { return; }
            const scalar p1 = pi < 0 ? p[j] : pc.boundaryField()[pi][j];
            const scalar D =
                pi < 0 ? d2.primitiveField()[j][a] : d2.boundaryField()[pi][j][a];
            if (D > 0.5*GREAT) { return; }
            const scalar h = Foam::cbrt(V[c]);
            wqi[c] = vector(1.5*p[c] - 0.5*p1 + 0.375*D, (p1 - p[c] - D)/h, 1);
        });
        forAll(fc, i) { if (wqi[fc[i]].z() < 0.5) { ++nBad; } }
        reduce(nBad, sumOp<label>());
        if (nBad)
        {
            FatalErrorInFunction
                << nBad << " faces of patch " << patch.name() << " have no"
                << " three cubes of one size along an axis-parallel wall normal"
                << exit(FatalError);
        }
        wq.correctBoundaryConditions();
    }

    // The gradient of w along the wall: central, one-sided at the patch edge.
    volVectorField gt
    (
        scratch("contactAngleGradT"), mesh, dimensionedVector(dimless, Zero),
        calculatedFvPatchVectorField::typeName
    );
    {
        vectorField& g = gt.primitiveFieldRef();
        List<FixedList<label, 3>> n(mesh.nCells(), FixedList<label, 3>(0));
        const vectorField& wqi = wq.primitiveField();
        forNeighbours([&](const label c, const vector& d, const label pi, const label j)
        {
            if (face[c] < 0) { return; }
            const vector o(pi < 0 ? wqi[j] : wq.boundaryField()[pi][j]);
            const label a = axisOf(c, d);
            if (o.z() < 0.5 || a < 0 || a == axis[c]) { return; }
            g[c][a] += (o.x() - wqi[c].x())/d[a];
            ++n[c][a];
        });
        for (const label c : fc)
        {
            for (label a = 0; a < 3; ++a) { if (n[c][a] > 1) { g[c][a] /= n[c][a]; } }
        }
        gt.correctBoundaryConditions();
    }

    forAll(fc, i)
    {
        w_[i] = wq.primitiveField()[fc[i]].x();
        gt_[i] = gt.primitiveField()[fc[i]];
    }

    // The points of the contact line.
    List<List<point>> allX(Pstream::nProcs());
    List<List<vector>> allN(Pstream::nProcs());
    List<List<scalar>> allCos(Pstream::nProcs());
    {
        DynamicList<point> myX;
        DynamicList<vector> myN;
        DynamicList<scalar> myCos;
        const vectorField& wqi = wq.primitiveField();
        const vectorField& g = gt.primitiveField();
        forNeighbours([&](const label c, const vector& d, const label pi, const label j)
        {
            if (face[c] < 0) { return; }
            const vector o(pi < 0 ? wqi[j] : wq.boundaryField()[pi][j]);
            const label a = axisOf(c, d);
            if (o.z() < 0.5 || a < 0 || a == axis[c]) { return; }
            const scalar w0 = wqi[c].x(), w1 = o.x();
            if (!(w0 < 0 && w1 >= 0)) { return; }     // once for each pair
            // w(s) = w0 + b s + e s^2 with the slope of the cell c; linear if
            // this has no root between the two faces
            const scalar b = g[c][a]*d[a], e = w1 - w0 - b;
            scalar s = w0/(w0 - w1);
            const scalar disc = b*b - 4*e*w0;
            if (disc >= 0)
            {
                const scalar den = b + (b < 0 ? -1 : 1)*Foam::sqrt(disc);
                const scalar sq = mag(den) > VSMALL ? -2*w0/den : -1;
                if (sq >= 0 && sq <= 1) { s = sq; }
            }
            const vector gn(pi < 0 ? g[j] : gt.boundaryField()[pi][j]);
            const vector gs((1 - s)*g[c] + s*gn);
            const scalar q = (1 - s)*wqi[c].y() + s*o.y();
            myX.append(Cf[face[c]] + s*d);
            myN.append(gs/max(mag(gs), VSMALL));
            myCos.append(q/max(Foam::sqrt(q*q + magSqr(gs)), VSMALL));
        });
        allX[Pstream::myProcNo()] = myX;
        allN[Pstream::myProcNo()] = myN;
        allCos[Pstream::myProcNo()] = myCos;
    }
    Pstream::allGatherList(allX);
    Pstream::allGatherList(allN);
    Pstream::allGatherList(allCos);
    forAll(allX, r)
    {
        X_.append(allX[r]);
        n_.append(allN[r]);
        cos_.append(allCos[r]);
    }
}


Foam::label Foam::wallContactLine::nearest(const label facei) const
{
    label kBest = -1;
    scalar best = GREAT;
    forAll(X_, k)
    {
        const scalar d = magSqr(X_[k] - Cf_[facei]);
        if (d < best) { best = d; kBest = k; }
    }
    return kBest;
}


void Foam::wallContactLine::report(Ostream& os) const
{
    os << "points of the contact line " << X_.size();
    if (X_.empty()) { return; }
    point X0(Zero);
    for (const point& x : X_) { X0 += x; }
    X0 /= X_.size();
    scalar r = 0, sum = 0, lo = GREAT, hi = -GREAT;
    forAll(X_, k)
    {
        const scalar t = radToDeg(Foam::acos(max(-1, min(1, cos_[k]))));
        r += mag(X_[k] - X0);
        sum += t;
        lo = min(lo, t);
        hi = max(hi, t);
    }
    os << ", angle mean " << sum/X_.size() << " min " << lo << " max " << hi
        << ", mean radius " << r/X_.size();
}

// ************************************************************************* //
