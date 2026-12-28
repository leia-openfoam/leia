/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Application
    leiaTestGradientLine

Description
    Exact-solution gate of the trace locator gradientLine (STATUS 11.49 item
    97). psi is the quadratic of an ellipsoid with the half axes a_i,
        psi = s/2 (sum_i (x_i - m_i)^2/a_i^2 - 1),   s = the smallest a_i,
    which the quadratic fit reproduces. Its lines of grad(psi) are
        x_i(t) = m_i + (x_i(0) - m_i) exp(s t/a_i^2),
    and psi = 0 gives t (bisection). The test prints the difference to the
    points of the locator in cells, per distance of the cell along the line,
    the difference of the normals, and the global sum of the points (to compare
    runs on several ranks). It returns 1 if a line without a point starts
    within 3 cells of the interface, or if the largest difference on lines of
    at most 10 cells is above 1e-3 cells.

    leiaTestGradientLine -axes "(0.0745 0.249 0.249)" [-centre "(0.5 0.5 0.5)"]

    With -valley <x0> psi is 0.3 + |x - x0|: every line ends in the valley
    and psi has no zero. The test then returns 1 unless every cell is reported
    as a cell without a point (no line at the limit of the length).

    With -minimum psi is 0.3 plus the quadratic of the ellipsoid: every line
    runs into the one minimum of psi and psi has no zero. The same condition,
    and the log gives the steps of all lines with the stop at the minimum.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fixedValueFvPatchFields.H"
#include "tracePointLocator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption("axes", "vector", "half axes of the ellipsoid");
    argList::addOption("centre", "vector", "centre (default (0.5 0.5 0.5))");
    argList::addOption("locator", "word", "gradientLine (default) | gradientLineExact | gradientLineStiffExact");
    argList::addOption("reach", "scalar", "longest step of gradientLineExact, cells");
    argList::addOption("valley", "scalar", "psi = 0.3 + |x - x0|, no interface");
    argList::addBoolOption("minimum", "psi = 0.3 + quadratic, no interface");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const bool valley = args.found("valley");
    const bool minimum = args.found("minimum");
    const scalar x0 = args.getOrDefault<scalar>("valley", 0);
    const vector a(args.getOrDefault<vector>("axes", vector(0.2, 0.2, 0.2)));
    const point m(args.getOrDefault<vector>("centre", vector(0.5, 0.5, 0.5)));
    const vector q(cmptDivide(vector::one, cmptMultiply(a, a)));
    const scalar s = cmptMin(a);
    auto psiAt = [&](const point& x)
    {
        if (valley) { return 0.3 + mag(x.x() - x0); }
        const vector d(x - m);
        const scalar q2 = q & vector(cmptMultiply(d, d));
        return minimum ? 0.3 + 0.5*s*q2 : 0.5*s*(q2 - 1);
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

    dictionary dict;
    dict.add("type", args.getOrDefault<word>("locator", "gradientLine"));
    dict.add("layers", scalar(1000));
    if (args.found("reach")) { dict.add("reach", args.get<scalar>("reach")); }
    autoPtr<tracePointLocator> loc = tracePointLocator::New(mesh, dict);
    loc->locate(psi);
    Info<< loc->nBand() << " cells with a point, " << loc->nWithoutPoint()
        << " without; ";
    loc->report(Info);
    Info<< nl << endl;

    if (valley || minimum)
    {
        const bool good =
            loc->nBand() == 0
         && loc->nWithoutPoint() == returnReduce(mesh.nCells(), sumOp<label>());
        Info<< (good ? "PASS" : "FAIL") << nl << endl;
        return good ? 0 : 1;
    }

    const scalar h = 1.0/gMax(mesh.deltaCoeffs().primitiveField());
    const scalarList edge({0, 1, 2, 3, 5, 10, 20, GREAT});
    const label nB = edge.size() - 1;
    scalarField sum2(nB, Zero), top(nB, Zero), n(nB, Zero), lost(nB, Zero), nrm(nB, Zero);
    vector total(Zero);
    forAll(psi, c)
    {
        const vector d(mesh.C()[c] - m);
        auto at = [&](const scalar t)
        {
            vector y;
            for (direction i = 0; i < 3; ++i) { y[i] = d[i]*Foam::exp(s*t*q[i]); }
            return y;
        };
        // psi grows with t: bisection
        scalar lo = -60/(s*cmptMin(q)), hi = -lo;
        hi = min(hi, 600/(s*cmptMax(q)));
        for (label it = 0; it < 200; ++it)
        {
            const scalar mid = 0.5*(lo + hi);
            (psiAt(m + at(mid)) < 0 ? lo : hi) = mid;
        }
        const point y(m + at(0.5*(lo + hi)));
        // length of the line, by 200 chords
        scalar len = 0;
        const scalar tE = 0.5*(lo + hi);
        for (label k = 0; k < 200; ++k) { len += mag(at(tE*(k + 1)/200) - at(tE*k/200)); }
        label b = 0;
        while (b < nB - 1 && len/h >= edge[b + 1]) { ++b; }
        n[b] += 1;
        if (!loc->inBand()[c]) { lost[b] += 1; continue; }
        const scalar e = mag(loc->points()[c] - y)/h;
        vector ny(cmptMultiply(y - m, q));
        ny /= mag(ny);
        sum2[b] += sqr(e); top[b] = max(top[b], e);
        nrm[b] = max(nrm[b], mag(loc->normals()[c] - ny));
        total += loc->points()[c] - m;
    }
    bool ok = true;
    for (label b = 0; b < nB; ++b)
    {
        reduce(sum2[b], sumOp<scalar>()); reduce(n[b], sumOp<scalar>());
        reduce(lost[b], sumOp<scalar>()); reduce(top[b], maxOp<scalar>());
        reduce(nrm[b], maxOp<scalar>());
        Info<< "line length from " << edge[b] << " h: cells " << n[b]
            << ", without a point " << lost[b] << ", error rms "
            << Foam::sqrt(sum2[b]/max(n[b] - lost[b], scalar(1))) << " h, largest "
            << top[b] << " h, largest difference of the normals " << nrm[b] << nl;
        if (edge[b] < 10 && top[b] > 1e-3) { ok = false; }
        if (edge[b] < 3 && lost[b] > 0) { ok = false; }
    }
    reduce(total, sumOp<vector>());
    Info<< "sum of the points: " << total << nl
        << (ok ? "PASS" : "FAIL") << nl << endl;
    return ok ? 0 : 1;
}

// ************************************************************************* //
