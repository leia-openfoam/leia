/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Application
    leiaTestFootPoint

Description
    Exact-solution unit gate of the locators of the velocity extension
    closestPointTrace (STATUS.md 11.52 item 16, 2026-12-30): the point that a
    locator gives for a cell against the TRUE closest point of an ellipsoid.

    psi is the quadratic of an ellipsoid with the half axes `axes` about
    `centre`, psi = s/2 (sum d_i^2/a_i^2 - 1) with s the smallest half axis;
    a quadratic fit reproduces it. The reference does not use the locators:
    the closest point of y (relative to the centre) is
    x_i = a_i^2 y_i/(a_i^2 + t), with t the root of
    sum (a_i y_i/(a_i^2 + t))^2 = 1 above -min(a_i^2), found by bisection.

    The cells are binned by the layer k = round(d/h), d the signed distance
    of the centre to the true closest point (negative inside), h the cell
    size, |k| <= 12. For each layer: cells, cells without a point, the mean
    and the largest distance of the located point to the closest point in
    cell sizes, and the mean size of the difference of the unit normals.

    -locator <type>, -inner "(a b)": the locator and the chain inside it.
    -tolerance <e>: return 1 if the mean distance of a layer in
    -first <k1> to -last <k2> (default -2 to 12) is above e cell sizes, or if
    a cell of these layers has no point.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fixedValueFvPatchFields.H"
#include "tracePointLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption("axes", "vector", "half axes of the ellipsoid");
    argList::addOption("centre", "vector", "centre (default (0.51 0.52 0.53))");
    argList::addOption("locator", "word", "type of the locator");
    argList::addOption("inner", "wordList", "the chain of the locators inside");
    argList::addOption("tolerance", "scalar", "limit of the mean distance, cells");
    argList::addOption("first", "label", "first layer of the check");
    argList::addOption("last", "label", "last layer of the check");
    argList::addOption("shift", "scalar", "second search: the ellipsoid moved by this count of cells");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const vector a(args.getOrDefault<vector>("axes", vector(0.3, 0.25, 0.2)));
    point m(args.getOrDefault<vector>("centre", vector(0.51, 0.52, 0.53)));
    const vector q(cmptDivide(vector::one, cmptMultiply(a, a)));
    const scalar s = cmptMin(a);
    auto psiAt = [&](const point& x)
    {
        const vector d(x - m);
        return 0.5*s*((q & vector(cmptMultiply(d, d))) - 1);
    };

    // the reconstruction can look up a flux: no flow, so every patch face is data
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh),
        mesh, dimensionedScalar(dimVelocity*dimArea, Zero)
    );
    volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh),
        mesh, dimensionedScalar(dimLength, Zero),
        fixedValueFvPatchScalarField::typeName
    );
    dictionary dict;
    dict.add("type", args.getOrDefault<word>("locator", "gradientLineStiffExact"));
    dict.add("layers", scalar(1000));
    dict.add("bandLayers", label(1000));
    dict.add("group", word("machine"));
    dict.add("inner", args.getOrDefault<wordList>("inner", wordList(1, word("none"))));
    autoPtr<tracePointLocator> loc = tracePointLocator::New(mesh, dict);
    const scalar h = 1.0/gMax(mesh.deltaCoeffs().primitiveField());
    const bool check = args.found("tolerance");
    const scalar tol = args.getOrDefault<scalar>("tolerance", GREAT);
    const label k1 = args.getOrDefault<label>("first", -2);
    const label k2 = args.getOrDefault<label>("last", 12);
    bool ok = true;
    // a second search for the surface moved by `shift` cells (a locator
    // with a warm start then starts from the points of the first search)
    const label nPass = args.found("shift") ? 2 : 1;
    for (label pass = 0; pass < nPass; ++pass)
    {
    if (pass)
    {
        m += args.get<scalar>("shift")*h*normalised(vector(1, 0.5, 0.25));
        Info<< "SECOND SEARCH, the centre moved to " << m << nl;
    }
    forAll(psi, c) { psi[c] = psiAt(mesh.C()[c]); }
    forAll(psi.boundaryFieldRef(), p)
    {
        fvPatchScalarField& pf = psi.boundaryFieldRef()[p];
        if (pf.coupled() || pf.empty()) { continue; }
        scalarField v(pf.size());
        forAll(v, i) { v[i] = psiAt(mesh.boundary()[p].Cf()[i]); }
        pf == v;
    }
    psi.correctBoundaryConditions();

    loc->locate(psi);
    Info<< loc->type() << ": " << loc->nBand() << " cells with a point, "
        << loc->nWithoutPoint() << " without; ";
    loc->report(Info);
    Info<< nl << endl;

    // -- the true closest point of every cell, by bisection
    const label K = 12, nL = 2*K + 1;
    scalarField cells(nL, Zero), lost(nL, Zero), sum(nL, Zero), top(nL, Zero),
        nrm(nL, Zero);
    forAll(psi, c)
    {
        const vector y(mesh.C()[c] - m);
        auto F = [&](const scalar t)
        {
            scalar v = -1;
            for (direction i = 0; i < 3; ++i) { v += sqr(a[i]*y[i]/(sqr(a[i]) + t)); }
            return v;
        };
        // F falls with t; F > 0 at the lower end, F < 0 at the upper end
        scalar lo = -sqr(s)*(1 - 1e-12);
        scalar hi = Foam::sqrt(scalar(3))*cmptMax(cmptMultiply(a, cmptMag(y))) + 1;
        if (!(F(lo) > 0)) { continue; }     // on a plane of symmetry, deep inside
        for (label it = 0; it < 200; ++it)
        {
            const scalar mid = 0.5*(lo + hi);
            (F(mid) > 0 ? lo : hi) = mid;
        }
        const scalar t = 0.5*(lo + hi);
        vector x;
        for (direction i = 0; i < 3; ++i) { x[i] = sqr(a[i])*y[i]/(sqr(a[i]) + t); }
        vector nx(cmptMultiply(x, q));
        nx /= mag(nx);
        const scalar d = (y - x) & nx;
        const label k = label(std::floor(d/h + 0.5));
        if (mag(k) > K) { continue; }
        const label b = k + K;
        cells[b] += 1;
        if (!loc->inBand()[c]) { lost[b] += 1; continue; }
        const scalar e = mag(loc->points()[c] - (m + x))/h;
        sum[b] += e;
        top[b] = max(top[b], e);
        nrm[b] += mag(loc->normals()[c] - nx);
    }
    reduce(cells, sumOp<scalarField>());
    reduce(lost, sumOp<scalarField>());
    reduce(sum, sumOp<scalarField>());
    reduce(top, maxOp<scalarField>());
    reduce(nrm, sumOp<scalarField>());

    Info<< "h = " << h << "; layer, cells, without a point, mean and largest"
        << " distance to the closest point (cells), mean |n - n_exact|" << nl;
    for (label b = 0; b < nL; ++b)
    {
        if (cells[b] < 0.5) { continue; }
        const scalar found = max(cells[b] - lost[b], scalar(1));
        Info<< "footPoint layer " << (b - K) << " " << label(cells[b]) << " "
            << label(lost[b]) << " " << sum[b]/found << " " << top[b] << " "
            << nrm[b]/found << nl;
        if (b - K >= k1 && b - K <= k2 && (lost[b] > 0.5 || sum[b]/found > tol))
        {
            ok = false;
        }
    }
    }
    if (check) { Info<< nl << (ok ? "PASS" : "FAIL") << nl; }
    Info<< endl;

    return (check && !ok) ? 1 : 0;
}

// ************************************************************************* //
