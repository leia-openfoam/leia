/*---------------------------------------------------------------------------*\
Application
    leiaReplaySLAdvection

Description
    A DIAGNOSTIC (2026-12-18, STATUS 11.49 item 43): replays the semi-Lagrangian
    advection of a coupled run with the trace velocities that the coupled run
    recorded (leiaSemiLagrangianLevelSetTwoPhaseFoam with fvSolution
    levelSet.recordAdvection true; slAdvectionRecorder.H), with no momentum
    equation. It asks whether the change of psi that the coupled run makes is a
    property of the recorded velocity or of the way the coupled step calls the
    advection.

    The case is a copy of the recorded case: the same mesh, decomposition,
    fvSolution (levelSet.semiLagrangian and narrowBand) and psi at the start
    time. The recorded fields are read from the RECORDED case (-record <dir>,
    an absolute path): <dir>/slRecord.csv and the time directories of
    <dir>[/processorN], found by their time value (OpenFOAM writes the
    recorder's fields into the time directory of the call, see
    slAdvectionRecorder.H). Nothing is written into the recorded case.
    For every recorded time index it sets
    the recorded deltaT, increments the time, and per -mode:

      exact  every recorded call in order: psi restored to psi^n before the
             passes 2, 3, ... (as the coupled step does), advect with the
             recorded (Unew_p, Uold_p) and dt scale, narrow band after each
             call. It must reproduce the coupled psi bit for bit (the gate of
             the instrument). The wall states of cubicLatticeWallTensor advance
             once per call, as in the coupled run.
      final  one call per step with the pair of the LAST recorded pass (the
             pair that made psi^{n+1} in the coupled run); the wall states
             advance once per step.
      clean  one call per step with the converged pair (u^{n+1}, u^n): the
             new slot is the old slot recorded at the next time index (the
             trace of the converged flux phi^{n+1}), the old slot the one of
             this index; at the last index the last new slot is used.

    psi is written at the write times of system/controlDict. The registered
    flux "phi" (read by the reconstruction once, to sort the boundary faces
    into inflow and outflow) is ZERO: the replay is valid for a closed box,
    where the coupled flux on the walls is zero as well.

    -strainBudget (2026-12-19, item 45): after every step, the normal strain
    s = n.grad(u).n and div(u) of the step's mean velocity 0.5 (Unew + Uold) of
    the pair that made psi^{n+1} (exact: the last pass), with n and the distance
    d = psi/|grad psi| from the mean level set 0.5 (psi^n + psi^{n+1}), summed in
    bins: side (d < 0 inside, d > 0 outside), distance |d| in 8 bins of h/2 from
    h/2 to 4.5 h, cos(t) about (1 0 0) through -centre in 10 bins. The master
    writes one row per step to slStrainBudget.csv (timeIndex, time, deltaT, h,
    then sum_s, sum_div, count per bin). The sums are reduced on every rank.
    D ln|grad psi|/Dt = -n.grad(u).n along the characteristics, so the time
    integral of the binned strain is the change of ln|grad psi| that the
    velocity field alone would make.

    -extension (2026-12-19, item 48): every advect call uses the extended pair
    u_ext(c) = Q_c[u](x_c + delta_c), with x_c + delta_c the closest point of
    the cell centre on the zero set of the cell's own quadratic of psi^n (the
    psi before the call) and Q_c the same 27-point quadratic fit
    (cubicLatticeQuadraticWeightedLeastSquares) applied to each component of
    the recorded trace velocity: constant along the normal by construction,
    exact for a quadratic u (error O(h^3)), and equal to the trace velocity on
    the zero set, so the interface moves as without the extension. Band:
    |psi/|grad psi|| < extLayers h with a converged closest point; u elsewhere.
    -extensionTest: the exact-solution gate of the same extension (a quadratic
    psi of a sphere and a quadratic velocity), then exit.

    -extSampling cellPoint (2026-12-25, item 70): the velocity at the closest
    point is OpenFOAM's cell-point interpolate of the recorded trace velocity
    (interpolationCellPoint: inverse-distance weights from the cell centres to
    the mesh points, linear in the tetrahedra; the interpolation of
    isoAdvector), in the cell that holds the closest point. It is a function
    of the point only, so every cell with the same closest point gets the same
    velocity. Exact for a linear velocity on a uniform cubic mesh. The cell is
    found by a walk from the band cell over the cell-cell neighbours, then by
    polyMesh::findCell, then on the other ranks (the points are broadcast and
    the rank that holds a point returns the value). -extSampling fit (default)
    is the per-cell quadratic of item 48.
    -extNormalOnly: u_ext(c) = (u(x_p) . n_p) n_p with n_p the unit gradient of
    the cell's quadratic of psi at its closest point x_p (the normal speed
    only, as isoAdvector uses it).
    -testVelocity linear: the gate with the linear part of the test velocity.
    -extFoot interface (2026-12-25, item 71): the closest point of a band cell
    is taken on the quadratic of an INTERFACE cell (a cell with a sign change
    of psi against a face neighbour), not on the cell's own quadratic. Every
    cell uses the interface cell whose centre is nearest to the cell's closest
    point on that cell's quadratic. The choice is found by sweeps over the face
    neighbours (a cell tests the interface cells that its neighbours use; the
    data of the quadratic travel as cell fields, so processor boundaries are
    crossed by the patch exchange), Jacobi, until no cell changes. Accepted:
    the closest point within extLayers h of the cell and within 2 h of the
    centre of the interface cell. All cells on one normal use one quadratic,
    so the closest point and its normal are single-valued. -extFoot own
    (default) is the search of items 48 and 70 on the cell's own quadratic.
    Every extend call prints the rms difference of the extended velocity
    between the two cells of the faces that the zero set crosses (processor
    faces with half weight), next to the same difference of the velocity
    before the extension.

Usage
    leiaReplaySLAdvection -record <recorded case> -mode exact|final|clean
        [-strainBudget -centre "(x y z)"]
        [-extension [-extLayers 6] [-extSampling fit|cellPoint] [-extNormalOnly]
         [-extFoot own|interface]] [-parallel]
    leiaReplaySLAdvection -extensionTest -centre "(x y z)" -radius R
        [-extSampling fit|cellPoint] [-extNormalOnly] [-extFoot own|interface]
        [-testVelocity quadratic|linear] [-parallel]
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "narrowBand.H"
#include "slAdvection.H"
#include "slReconstruction.H"
#include "IFstream.H"
#include "DynamicList.H"
#include "OSspecific.H"
#include "OFstream.H"
#include "interpolationCellPoint.H"
#include "globalIndex.H"

using namespace Foam;

struct recCall
{
    label timeIndex;
    scalar time;
    scalar deltaT;
    label pass;
    scalar dtScale;
    label oldSame;
};


static List<recCall> readRecord(const fileName& path)
{
    IFstream is(path);
    if (!is.good())
    {
        FatalErrorInFunction << "cannot read " << path << exit(FatalError);
    }
    DynamicList<recCall> calls;
    string line;
    is.getLine(line);   // header
    while (is.good())
    {
        is.getLine(line);
        if (line.empty()) { continue; }
        // timeIndex,time,deltaT,pass,dtScale,oldSame
        IStringStream ls(string(line).replaceAll(",", " "));
        recCall c;
        ls >> c.timeIndex >> c.time >> c.deltaT >> c.pass >> c.dtScale >> c.oldSame;
        calls.append(c);
    }
    return List<recCall>(std::move(calls));
}


int main(int argc, char *argv[])
{
    argList::addOption("mode", "word", "exact | final | clean (default exact)");
    argList::addOption("record", "dir", "the recorded case (absolute path)");
    argList::addBoolOption("strainBudget", "write slStrainBudget.csv (item 45)");
    argList::addOption("centre", "vector", "the drop centre for -strainBudget and -extensionTest");
    argList::addBoolOption("extension", "advect with the quadratic closest-point extension of the recorded pair (item 48)");
    argList::addBoolOption("extensionTest", "exact-solution gate of the extension on the quadratic sphere, then exit");
    argList::addOption("radius", "scalar", "sphere radius for -extensionTest");
    argList::addOption("extLayers", "scalar", "extension band half-width in cells (default 6)");
    argList::addOption("extSampling", "word", "fit (default, item 48) | cellPoint (item 70)");
    argList::addBoolOption("extNormalOnly", "extend the normal speed only: (u . n) n at the closest point (item 70)");
    argList::addOption("testVelocity", "word", "quadratic (default) | linear, for -extensionTest");
    argList::addOption("extFoot", "word", "own (default, items 48 and 70) | interface (item 71)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"

    const word mode = args.getOrDefault<word>("mode", "exact");
    if (mode != "exact" && mode != "final" && mode != "clean")
    {
        FatalErrorInFunction << "unknown -mode " << mode << exit(FatalError);
    }

    volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh,
                 IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    );
    volScalarField psiN("psiN", psi);

    autoPtr<narrowBand> band = narrowBand::New(mesh, psi);
    band->calc();
    autoPtr<slAdvection> slAdv = slAdvection::New(mesh);

    // ---- the quadratic closest-point velocity extension (item 48) ----
    const bool doExt = args.found("extension") || args.found("extensionTest");
    const scalar extLayers = args.getOrDefault<scalar>("extLayers", 6);
    const scalar hExt = 1.0/gMax(mesh.deltaCoeffs().primitiveField());
    const word extSampling = args.getOrDefault<word>("extSampling", "fit");
    if (extSampling != "fit" && extSampling != "cellPoint")
    {
        FatalErrorInFunction << "unknown -extSampling " << extSampling << exit(FatalError);
    }
    const bool extCellPoint = (extSampling == "cellPoint");
    const bool extNormalOnly = args.found("extNormalOnly");
    const word extFoot = args.getOrDefault<word>("extFoot", "own");
    if (extFoot != "own" && extFoot != "interface")
    {
        FatalErrorInFunction << "unknown -extFoot " << extFoot << exit(FatalError);
    }
    const bool extFootInterface = (extFoot == "interface");
    if (extFootInterface && !extCellPoint)
    {
        FatalErrorInFunction << "-extFoot interface needs -extSampling cellPoint"
            << exit(FatalError);
    }
    if (args.found("extension") && args.found("strainBudget"))
    {
        FatalErrorInFunction << "-extension and -strainBudget are not combined"
            << exit(FatalError);
    }
    autoPtr<slReconstruction> recPsi;
    PtrList<slReconstruction> recU(3);
    if (doExt)
    {
        const word fitType("cubicLatticeQuadraticWeightedLeastSquares");
        recPsi = slReconstruction::New(mesh, fitType);
        for (direction i = 0; i < 3; ++i)
        {
            recU.set(i, slReconstruction::New(mesh, fitType).ptr());
        }
    }
    // The closest point x_c + delta on the zero set of cell c's own quadratic
    // P(delta) = psi_c + g.delta + delta.H.delta/2 (recPsi updated on the same
    // psi): alternate the projection onto P = 0 along grad P with the
    // alignment of delta to grad P at the new point (the closest-point
    // condition). Accepted if |P| < 1e-10 h |g|, the offset is parallel to the
    // normal within 1e-8, and |delta| < (extLayers + 2) h.
    auto footOffset = [&](const label c, const scalar psiC, vector& delta) -> bool
    {
        vector g; symmTensor H;
        if (recPsi->fitDerivatives(c, g, H) < 2) { return false; }
        const scalar mg2 = magSqr(g);
        if (mg2 < VSMALL) { return false; }
        delta = -psiC*g/mg2;
        for (label it = 0; it < 200; ++it)
        {
            const vector gr = g + (H & delta);
            const scalar P = psiC + (g & delta) + 0.5*(delta & (H & delta));
            const scalar gr2 = magSqr(gr);
            if (gr2 < VSMALL) { return false; }
            vector dNew = delta - P*gr/gr2;
            const vector grN = g + (H & dNew);
            dNew = ((dNew & grN)/max(magSqr(grN), VSMALL))*grN;
            const scalar step = mag(dNew - delta);
            delta = dNew;
            if (step < 1e-14*hExt) { break; }
        }
        const vector gr = g + (H & delta);
        const scalar P = psiC + (g & delta) + 0.5*(delta & (H & delta));
        const bool onSurface = mag(P) < 1e-10*hExt*mag(g);
        const bool normal =
            mag(delta) < 1e-12*hExt
         || mag(delta ^ gr) < 1e-8*mag(delta)*mag(gr);
        return onSurface && normal && mag(delta) < (extLayers + 2)*hExt;
    };
    // u_ext(c) = Q_c[u](x_c + delta_c) for the band cells |delta| < extLayers h
    // with a converged closest point; u elsewhere. Q_c is the same quadratic
    // fit, applied to each component of u. Exact for a quadratic u.
    // ---- the closest point on the quadratic of an interface cell (item 71) ----
    // The closest point of the point a (relative to the centre of the fit) on
    // P(d) = ps + g.d + d.H.d/2 = 0: the projection onto P = 0 along grad P,
    // then the alignment of d - a with grad P at the new point.
    auto footOn =
        [&]
        (
            const vector& a, const scalar ps, const vector& g,
            const symmTensor& H, vector& d
        ) -> bool
    {
        d = a;
        for (label it = 0; it < 200; ++it)
        {
            const vector gr = g + (H & d);
            const scalar P = ps + (g & d) + 0.5*(d & (H & d));
            const scalar gr2 = magSqr(gr);
            if (gr2 < VSMALL) { return false; }
            vector dNew = d - P*gr/gr2;
            const vector grN = g + (H & dNew);
            dNew = a + (((dNew - a) & grN)/max(magSqr(grN), VSMALL))*grN;
            const scalar step = mag(dNew - d);
            d = dNew;
            if (step < 1e-14*hExt) { break; }
        }
        const vector gr = g + (H & d);
        const scalar P = ps + (g & d) + 0.5*(d & (H & d));
        const bool onSurface = mag(P) < 1e-10*hExt*mag(g);
        const bool normal =
            mag(d - a) < 1e-12*hExt
         || mag((d - a) ^ gr) < 1e-8*mag(d - a)*mag(gr);
        return onSurface && normal;
    };
    // The result of the last search: valid for both slots of one step (the
    // same psi); advectPair resets locValid.
    bool locValid = false;
    List<vector> locDelta, locN;
    boolList locBand;
    label locNBand = 0, locNoConv = 0, locTrust = 0, locSrc = 0, locSrcBad = 0, locSweeps = 0;
    scalar locMMean = 0, locMMax = 0;
    // 2 h: the cell that holds the closest point need not be an interface cell
    // by the face-neighbour definition (the zero set can cut a corner); the
    // nearest interface cell is then a point neighbour. The gate on the sphere
    // has 32 of 28640 cells beyond 1.5 h and a largest distance below 2 h.
    const scalar footTrust = 2.0;
    auto locateInterface = [&](const volScalarField& psiF)
    {
        recPsi->update(psiF);
        const vectorField& C = mesh.C().primitiveField();
        const label nC = mesh.nCells();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        auto mk = [&](const word& nm)
        {
            return IOobject(nm, runTime.timeName(), mesh, IOobject::NO_READ,
                            IOobject::NO_WRITE, IOobject::NO_REGISTER);
        };
        // the quadratic that a cell uses, as cell fields (the patch exchange
        // carries them over processor boundaries)
        volScalarField has(mk("extHas"), mesh, dimensionedScalar(dimless, Zero));
        volScalarField sP(mk("extSP"), mesh, dimensionedScalar(dimless, Zero));
        volVectorField sX(mk("extSX"), mesh, dimensionedVector(dimless, Zero));
        volVectorField sG(mk("extSG"), mesh, dimensionedVector(dimless, Zero));
        volSymmTensorField sH(mk("extSH"), mesh, dimensionedSymmTensor(dimless, Zero));
        List<point> xP(nC, Zero);          // the accepted closest point
        scalarField curM(nC, GREAT);       // its distance to the centre of the interface cell
        labelList status(nC, Zero);        // 1 accepted, 2 converged and rejected, 3 not converged only
        List<DynamicList<point>> tested(nC);

        // 1. the interface cells and their own quadratics
        boolList isSrc(nC, false);
        forAll(nei, f)
        {
            if (psiF[own[f]]*psiF[nei[f]] <= 0) { isSrc[own[f]] = true; isSrc[nei[f]] = true; }
        }
        forAll(psiF.boundaryField(), p)
        {
            if (!psiF.boundaryField()[p].coupled()) { continue; }
            const scalarField pn(psiF.boundaryField()[p].patchNeighbourField());
            const labelUList& fc = mesh.boundary()[p].faceCells();
            forAll(fc, i) { if (psiF[fc[i]]*pn[i] <= 0) { isSrc[fc[i]] = true; } }
        }
        locSrc = 0; locSrcBad = 0;
        auto tryCand =
            [&]
            (
                const label c, const point& xs, const scalar ps,
                const vector& g, const symmTensor& H
            ) -> bool
        {
            for (const point& t : tested[c]) { if (mag(t - xs) < 1e-9*hExt) { return false; } }
            tested[c].append(xs);
            const vector a(C[c] - xs);
            vector d;
            if (!footOn(a, ps, g, H, d))
            {
                if (status[c] == 0) { status[c] = 3; }
                return false;
            }
            const scalar m = mag(d);
            if (mag(d - a) >= extLayers*hExt) { if (status[c] != 1) { status[c] = 2; } return false; }
            if (m >= footTrust*hExt)
            {
                if (status[c] == 0 || status[c] == 3) { status[c] = 4; }
                return false;
            }
            // equal distances (cells on a symmetry plane of the mesh): the
            // centre that is first in (x, y, z) wins, on every decomposition
            const bool tie = mag(m - curM[c]) <= 1e-12*hExt && status[c] == 1;
            const bool first =
                tie
             && (
                    xs.x() < sX[c].x() - 1e-9*hExt
                 || (mag(xs.x() - sX[c].x()) <= 1e-9*hExt && xs.y() < sX[c].y() - 1e-9*hExt)
                 || (mag(xs.x() - sX[c].x()) <= 1e-9*hExt && mag(xs.y() - sX[c].y()) <= 1e-9*hExt
                     && xs.z() < sX[c].z() - 1e-9*hExt)
                );
            if (m < curM[c] - 1e-12*hExt || first)
            {
                curM[c] = m; xP[c] = xs + d; status[c] = 1;
                has[c] = 1; sX[c] = xs; sP[c] = ps; sG[c] = g; sH[c] = H;
                locN[c] = (g + (H & d))/max(mag(g + (H & d)), VSMALL);
                return true;
            }
            return false;
        };
        locN.setSize(nC); locN = Zero;
        // the own quadratic of an interface cell is its first candidate
        List<vector> srcG(nC, Zero);
        List<symmTensor> srcH(nC, Zero);
        forAll(C, c)
        {
            if (!isSrc[c]) { continue; }
            vector g; symmTensor H;
            if (recPsi->fitDerivatives(c, g, H) < 2 || magSqr(g) < VSMALL) { ++locSrcBad; isSrc[c] = false; continue; }
            srcG[c] = g; srcH[c] = H; ++locSrc;
        }
        // 2. sweeps: a cell tests the quadratics that its face neighbours use
        //    (first sweep: the interface cells themselves offer their own)
        locSweeps = 0;
        for (label sweep = 0; sweep < 100; ++sweep)
        {
            has.correctBoundaryConditions(); sP.correctBoundaryConditions();
            sX.correctBoundaryConditions(); sG.correctBoundaryConditions();
            sH.correctBoundaryConditions();
            const scalarField hasO(has.primitiveField());
            const scalarField sPO(sP.primitiveField());
            const vectorField sXO(sX.primitiveField());
            const vectorField sGO(sG.primitiveField());
            const symmTensorField sHO(sH.primitiveField());
            label nChanged = 0;
            if (sweep == 0)
            {
                forAll(C, c)
                {
                    if (isSrc[c] && tryCand(c, C[c], psiF[c], srcG[c], srcH[c])) { ++nChanged; }
                }
            }
            else
            {
                forAll(nei, f)
                {
                    const label o = own[f], n = nei[f];
                    if (hasO[n] > 0.5 && tryCand(o, sXO[n], sPO[n], sGO[n], sHO[n])) { ++nChanged; }
                    if (hasO[o] > 0.5 && tryCand(n, sXO[o], sPO[o], sGO[o], sHO[o])) { ++nChanged; }
                }
                forAll(has.boundaryField(), p)
                {
                    if (!has.boundaryField()[p].coupled()) { continue; }
                    const scalarField hN(has.boundaryField()[p].patchNeighbourField());
                    const scalarField pN(sP.boundaryField()[p].patchNeighbourField());
                    const vectorField xN(sX.boundaryField()[p].patchNeighbourField());
                    const vectorField gN(sG.boundaryField()[p].patchNeighbourField());
                    const symmTensorField HN(sH.boundaryField()[p].patchNeighbourField());
                    const labelUList& fc = mesh.boundary()[p].faceCells();
                    forAll(fc, i)
                    {
                        if (hN[i] > 0.5 && tryCand(fc[i], xN[i], pN[i], gN[i], HN[i])) { ++nChanged; }
                    }
                }
            }
            reduce(nChanged, sumOp<label>());
            ++locSweeps;
            if (nChanged == 0 && sweep > 0) { break; }
        }
        // 3. the result
        locDelta.setSize(nC); locDelta = Zero;
        locBand.setSize(nC); locBand = false;
        locNBand = 0; locNoConv = 0; locTrust = 0;
        scalar mSum = 0, mMax = 0;
        forAll(C, c)
        {
            if (status[c] == 1)
            {
                locDelta[c] = xP[c] - C[c]; locBand[c] = true; ++locNBand;
                mSum += curM[c]; mMax = max(mMax, curM[c]);
            }
            else if (status[c] == 3) { ++locNoConv; }
            else if (status[c] == 4) { ++locTrust; }
        }
        reduce(locNBand, sumOp<label>()); reduce(locNoConv, sumOp<label>());
        reduce(locTrust, sumOp<label>()); reduce(locSrc, sumOp<label>());
        reduce(locSrcBad, sumOp<label>());
        reduce(mSum, sumOp<scalar>()); reduce(mMax, maxOp<scalar>());
        locMMean = mSum/max(locNBand, 1)/hExt; locMMax = mMax/hExt;
    };

    auto extend =
        [&]
        (
            const volScalarField& psiF,
            const volVectorField& U,
            const word& nm,
            boolList& inBand
        )
    {
        const vectorField& C = mesh.C().primitiveField();
        List<vector> delta(mesh.nCells(), Zero);
        List<vector> nFoot(mesh.nCells(), Zero);
        inBand.setSize(mesh.nCells());
        inBand = false;
        label nBand = 0, nFail = 0, nBeyond = 0;
        if (extFootInterface)
        {
            if (!locValid) { locateInterface(psiF); locValid = true; }
            delta = locDelta; nFoot = locN; inBand = locBand;
            // the counts are global already; the reduce below must not add them again
            nBand = Pstream::master() ? locNBand : 0;
            nFail = Pstream::master() ? (locNoConv + locTrust) : 0;
            Info<< "extension " << nm << ": foot interface: " << locSrc << " interface cells ("
                << locSrcBad << " without a quadratic), " << locSweeps << " sweeps, band cells without a closest point: "
                << locNoConv << " not converged, " << locTrust << " outside the trust radius; distance of the closest point"
                << " to the centre of its interface cell: mean " << locMMean << " h, largest " << locMMax << " h" << endl;
        }
        else
        {
        recPsi->update(psiF);
        const volVectorField gPsi(fvc::grad(psiF));
        forAll(C, c)
        {
            const scalar mg = mag(gPsi[c]);
            if (mg < SMALL || mag(psiF[c])/mg > extLayers*hExt) { continue; }
            vector d;
            if (!footOffset(c, psiF[c], d)) { ++nFail; continue; }
            if (mag(d) >= extLayers*hExt) { ++nBeyond; continue; }    // converged, outside the band
            delta[c] = d; inBand[c] = true; ++nBand;
            if (extNormalOnly)
            {
                // the unit gradient of the cell's quadratic at its closest point
                vector g; symmTensor H;
                recPsi->fitDerivatives(c, g, H);
                const vector gr(g + (H & d));
                nFoot[c] = gr/max(mag(gr), VSMALL);
            }
        }
        }
        volVectorField Ue
        (
            IOobject(nm, runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE,
                     IOobject::NO_REGISTER),
            U
        );
        label nLost = 0, nRemote = 0;
        if (!extCellPoint)
        {
            for (direction i = 0; i < 3; ++i)
            {
                const volScalarField Ui(U.component(i));
                recU[i].update(Ui);
                vectorField& ue = Ue.primitiveFieldRef();
                forAll(C, c)
                {
                    if (!inBand[c]) { continue; }
                    ue[c][i] = recU[i].evaluateRaw(c, C[c] + delta[c]);
                }
            }
        }
        else
        {
            // One value per POINT: the cell-point interpolate of U in the cell
            // that holds the closest point.
            const interpolationCellPoint<vector> Uint(U);
            vectorField& ue = Ue.primitiveFieldRef();
            const labelListList& cc = mesh.cellCells();
            DynamicList<label> missCell;
            DynamicList<point> missPt;
            forAll(C, c)
            {
                if (!inBand[c]) { continue; }
                const point x(C[c] + delta[c]);
                label cur = c;
                bool found = false;
                for (label it = 0; it < 64; ++it)
                {
                    if (mesh.pointInCell(x, cur, polyMesh::CELL_TETS)) { found = true; break; }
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
                if (!found)
                {
                    cur = mesh.findCell(x, polyMesh::CELL_TETS);
                    found = (cur >= 0);
                }
                if (found) { ue[c] = Uint.interpolate(x, cur); }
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
            forAll(missCell, k)
            {
                const label i = gi.localStart() + k;
                if (allN[i] > 0) { ue[missCell[k]] = allV[i]/scalar(allN[i]); ++nRemote; }
                else { ue[missCell[k]] = U[missCell[k]]; inBand[missCell[k]] = false; ++nLost; --nBand; }
            }
        }
        if (extNormalOnly)
        {
            vectorField& ue = Ue.primitiveFieldRef();
            forAll(C, c)
            {
                if (inBand[c]) { ue[c] = (ue[c] & nFoot[c])*nFoot[c]; }
            }
        }
        Ue.correctBoundaryConditions();
        // the difference of the extended velocity between the two cells of the
        // faces that the zero set crosses (a single-valued extension leaves
        // the variation along the interface only)
        scalar j2 = 0, r2 = 0, u2 = 0, wF = 0;
        {
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            forAll(nei, f)
            {
                const label o = own[f], n = nei[f];
                if (psiF[o]*psiF[n] >= 0 || !inBand[o] || !inBand[n]) { continue; }
                j2 += magSqr(Ue[o] - Ue[n]); r2 += magSqr(U[o] - U[n]);
                u2 += 0.5*(magSqr(U[o]) + magSqr(U[n])); wF += 1;
            }
            forAll(psiF.boundaryField(), p)
            {
                if (!psiF.boundaryField()[p].coupled()) { continue; }
                const scalarField pn(psiF.boundaryField()[p].patchNeighbourField());
                const vectorField uen(Ue.boundaryField()[p].patchNeighbourField());
                const vectorField un(U.boundaryField()[p].patchNeighbourField());
                const labelUList& fc = mesh.boundary()[p].faceCells();
                forAll(fc, i)
                {
                    const label o = fc[i];
                    if (psiF[o]*pn[i] >= 0 || !inBand[o]) { continue; }
                    j2 += 0.5*magSqr(Ue[o] - uen[i]); r2 += 0.5*magSqr(U[o] - un[i]);
                    u2 += 0.5*magSqr(U[o]); wF += 0.5;
                }
            }
        }
        reduce(j2, sumOp<scalar>()); reduce(r2, sumOp<scalar>());
        reduce(u2, sumOp<scalar>()); reduce(wF, sumOp<scalar>());
        reduce(nLost, sumOp<label>()); reduce(nRemote, sumOp<label>());
        reduce(nBand, sumOp<label>());
        reduce(nFail, sumOp<label>());
        reduce(nBeyond, sumOp<label>());
        Info<< "extension " << nm << ": " << nBand << " band cells extended, "
            << nFail << " candidate cells without a converged closest point, "
            << nBeyond << " candidate cells with a converged closest point beyond the band" << endl;
        Info<< "extension " << nm << ": sampling " << extSampling
            << (extNormalOnly ? " normalOnly" : " fullVector")
            << ", closest points on another rank " << nRemote << ", not found " << nLost
            << "; zero-set faces " << wF
            << " rms |du_ext| " << Foam::sqrt(j2/max(wF, SMALL))
            << " rms |du| " << Foam::sqrt(r2/max(wF, SMALL))
            << " rms |u| " << Foam::sqrt(u2/max(wF, SMALL)) << endl;
        return Ue;
    };

    if (args.found("extensionTest"))
    {
        // Exact-solution gate: psi = (|x - x0|^2 - R^2)/(2R) and a quadratic
        // velocity; u_ext(c) must equal u(x0 + R (x_c - x0)/|x_c - x0|).
        const vector x0 = args.get<vector>("centre");
        const scalar R = args.get<scalar>("radius");
        const vectorField& C = mesh.C().primitiveField();
        volScalarField psiT("psiT", psi);
        volVectorField UT
        (
            IOobject("UT", runTime.timeName(), mesh,
                     IOobject::NO_READ, IOobject::NO_WRITE,
                     IOobject::NO_REGISTER),
            mesh, dimensionedVector(dimVelocity, Zero)
        );
        const word testVelocity = args.getOrDefault<word>("testVelocity", "quadratic");
        const bool linearU = (testVelocity == "linear");
        auto uExact = [&](const vector& x)
        {
            const vector r = (x - x0)/R;
            if (linearU)
            {
                return vector
                (
                    0.1 + r.x() - 0.3*r.z(),
                    -0.2 + 0.5*r.x() + r.y(),
                    0.3 - 0.7*r.y() + 0.2*r.z()
                );
            }
            return vector
            (
                0.1 + r.x()*r.x() + r.y()*r.z(),
                -0.2 + r.y()*r.y() - r.x()*r.z() + 0.5*r.x(),
                0.3 + r.x()*r.y() + r.z()*r.z() - 0.7*r.y()
            );
        };
        forAll(C, c)
        {
            psiT[c] = (magSqr(C[c] - x0) - R*R)/(2*R);
            UT[c] = uExact(C[c]);
        }
        forAll(psiT.boundaryField(), p)
        {
            const vectorField& Cf = mesh.C().boundaryField()[p];
            forAll(Cf, f)
            {
                psiT.boundaryFieldRef()[p][f] = (magSqr(Cf[f] - x0) - R*R)/(2*R);
                UT.boundaryFieldRef()[p][f] = uExact(Cf[f]);
            }
        }
        psiT.correctBoundaryConditions();
        UT.correctBoundaryConditions();
        boolList inBandT;
        const volVectorField Ue(extend(psiT, UT, "UText", inBandT));
        scalar eMax = 0, e2 = 0, uMax = 0; label n = 0;
        forAll(C, c)
        {
            if (!inBandT[c]) { continue; }
            const vector r = C[c] - x0;
            const vector nr(r/max(mag(r), VSMALL));
            vector ue = uExact(x0 + R*nr);
            if (extNormalOnly) { ue = (ue & nr)*nr; }
            const scalar e = mag(Ue[c] - ue);
            eMax = max(eMax, e); e2 += e*e; ++n;
            uMax = max(uMax, mag(ue));
        }
        reduce(eMax, maxOp<scalar>());
        reduce(e2, sumOp<scalar>());
        reduce(n, sumOp<label>());
        reduce(uMax, maxOp<scalar>());
        Info<< "extensionTest (" << extSampling << (extNormalOnly ? ", normalOnly, " : ", fullVector, ")
            << testVelocity << " velocity): " << n << " band cells, relative error L2 "
            << Foam::sqrt(e2/max(n, 1))/uMax << ", largest " << eMax/uMax << endl;
        Info<< "End" << endl;
        return 0;
    }

    const fileName recDir = args.get<fileName>("record");
    if (!recDir.isAbsolute())
    {
        FatalErrorInFunction << "-record needs an absolute path" << exit(FatalError);
    }
    const fileName recProc =
        Pstream::parRun()
      ? recDir/("processor" + Foam::name(Pstream::myProcNo()))
      : recDir;

    // the time directories of the recorded case (this rank), by value
    DynamicList<scalar> recTimes;
    DynamicList<word> recNames;
    for (const fileName& d : readDir(recProc, fileName::DIRECTORY))
    {
        scalar v;
        if (readScalar(d, v)) { recTimes.append(v); recNames.append(d); }
    }
    const List<recCall> calls = readRecord(recDir/"slRecord.csv");

    // The directory names carry timePrecision digits only, so a name can
    // differ from the recorded value by up to half a unit of its last digit.
    // Take the nearest directory and require it within a quarter of the
    // smallest recorded time step, so that a neighbouring step cannot match.
    scalar dtMin = GREAT;
    for (const recCall& c : calls) { dtMin = min(dtMin, c.deltaT); }

    auto recInstance = [&](const scalar t) -> fileName
    {
        label best = -1;
        scalar dBest = GREAT;
        forAll(recTimes, k)
        {
            const scalar d = mag(recTimes[k] - t);
            if (d < dBest) { dBest = d; best = k; }
        }
        if (best < 0 || dBest > 0.25*dtMin)
        {
            FatalErrorInFunction << "no time directory for t = " << t
                << " in " << recProc << " (nearest distance " << dBest
                << ", limit " << 0.25*dtMin << ")" << exit(FatalError);
        }
        return recProc/recNames[best];
    };
    // ---- the strain budget (item 45) ----
    const bool doBudget = args.found("strainBudget");
    const vector centre = args.getOrDefault<vector>("centre", Zero);
    const label nDist = 8, nAng = 10, nBin = 2*nDist*nAng;
    const scalar hMesh = 1.0/gMax(mesh.deltaCoeffs().primitiveField());
    autoPtr<OFstream> budgetOs;
    if (doBudget && Pstream::master())
    {
        budgetOs.reset(new OFstream(runTime.globalPath()/"slStrainBudget.csv"));
        budgetOs() << "timeIndex,time,deltaT,h";
        for (const word q : {"s", "div", "n"})
        {
            for (label b = 0; b < nBin; ++b) { budgetOs() << ',' << q << b; }
        }
        budgetOs() << nl;
        budgetOs().precision(12);
    }
    // bin b = (side*nDist + k)*nAng + a; side 0 inside (d < 0), 1 outside
    auto budget = [&](const volVectorField& Un, const volVectorField& Uo)
    {
        const volScalarField psiM(0.5*(psiN + psi));
        const volVectorField gPsi(fvc::grad(psiM));
        const volTensorField gU(fvc::grad(0.5*(Un + Uo)));
        scalarField sS(nBin, Zero), sD(nBin, Zero), sN(nBin, Zero);
        const vectorField& C = mesh.C().primitiveField();
        forAll(C, c)
        {
            const scalar mg = mag(gPsi[c]);
            if (mg < SMALL) { continue; }
            const vector n = gPsi[c]/mg;
            const scalar d = psiM[c]/mg;
            const label k = label(std::floor((mag(d) - 0.5*hMesh)/(0.5*hMesh)));
            if (k < 0 || k >= nDist) { continue; }
            const vector r = C[c] - centre;
            const scalar ct = r.x()/max(mag(r), VSMALL);
            const label a = min(nAng - 1, max(label(0), label(std::floor(0.5*(ct + 1)*nAng))));
            const label side = (d < 0) ? 0 : 1;
            const label b = (side*nDist + k)*nAng + a;
            sS[b] += n & (gU[c] & n);
            sD[b] += tr(gU[c]);
            sN[b] += 1;
        }
        reduce(sS, sumOp<scalarField>());     // collective: every rank calls it
        reduce(sD, sumOp<scalarField>());
        reduce(sN, sumOp<scalarField>());
        if (budgetOs)
        {
            budgetOs() << runTime.timeIndex() << ',' << runTime.value() << ','
                << runTime.deltaTValue() << ',' << hMesh;
            for (const scalarField* f : {&sS, &sD, &sN})
            {
                for (const scalar v : *f) { budgetOs() << ',' << v; }
            }
            budgetOs() << nl;
        }
    };

    Info<< "leiaReplaySLAdvection: mode " << mode << ", " << calls.size()
        << " recorded advect calls" << nl << endl;

    // the first call of every time index, and the index of each step's group
    DynamicList<label> first;
    forAll(calls, i)
    {
        if (i == 0 || calls[i].timeIndex != calls[i - 1].timeIndex)
        {
            first.append(i);
        }
    }
    first.append(calls.size());

    auto readU = [&](const scalar t, const word& name)
    {
        return volVectorField
        (
            IOobject(name, recInstance(t), mesh,
                     IOobject::MUST_READ, IOobject::NO_WRITE,
                     IOobject::NO_REGISTER),
            mesh
        );
    };

    auto advectPair = [&](const volVectorField& Un, const volVectorField& Uo)
    {
        if (!doExt)
        {
            slAdv->advect(psi, Un, Uo);
            return;
        }
        boolList inBandN, inBandO;
        locValid = false;
        const volVectorField UnE(extend(psi, Un, "UnewExt", inBandN));
        const volVectorField UoE(extend(psi, Uo, "UoldExt", inBandO));
        slAdv->advect(psi, UnE, UoE);
    };

    for (label g = 0; g + 1 < first.size(); ++g)
    {
        const label i0 = first[g];
        const label i1 = first[g + 1];
        const recCall& c0 = calls[i0];

        runTime.setDeltaT(c0.deltaT, false);
        ++runTime;
        if (runTime.timeIndex() != c0.timeIndex
         || mag(runTime.value() - c0.time) > 1e-12*max(mag(c0.time), SMALL))
        {
            FatalErrorInFunction
                << "time index " << runTime.timeIndex() << " t = "
                << runTime.value() << " does not match the record ("
                << c0.timeIndex << ", " << c0.time << ")" << exit(FatalError);
        }

        const volVectorField Uold1(readU(c0.time, "slRecUold1"));

        psiN == psi;
        if (mode == "exact")
        {
            for (label i = i0; i < i1; ++i)
            {
                const recCall& c = calls[i];
                if (c.pass > 1) { psi == psiN; }
                const volVectorField Unew
                (
                    readU(c.time, "slRecUnew" + Foam::name(c.pass))
                );
                slAdv->setDtScale(c.dtScale);
                if (c.oldSame || c.pass == 1)
                {
                    advectPair(Unew, Uold1);
                    slAdv->setDtScale(1.0);
                    band->calc();
                    if (doBudget && i == i1 - 1) { budget(Unew, Uold1); }
                }
                else
                {
                    const volVectorField Uold
                    (
                        readU(c.time, "slRecUold" + Foam::name(c.pass))
                    );
                    advectPair(Unew, Uold);
                    slAdv->setDtScale(1.0);
                    band->calc();
                    if (doBudget && i == i1 - 1) { budget(Unew, Uold); }
                }
            }
        }
        else
        {
            const recCall& cl = calls[i1 - 1];
            const volVectorField Unew
            (
                (mode == "clean" && g + 2 < first.size())
              ? readU(calls[i1].time, "slRecUold1")
              : readU(cl.time, "slRecUnew" + Foam::name(cl.pass))
            );
            if (mode == "final" && !cl.oldSame && cl.pass > 1)
            {
                const volVectorField Uold
                (
                    readU(cl.time, "slRecUold" + Foam::name(cl.pass))
                );
                slAdv->setDtScale(cl.dtScale);
                advectPair(Unew, Uold);
                slAdv->setDtScale(1.0);
                band->calc();
                if (doBudget) { budget(Unew, Uold); }
            }
            else
            {
                slAdv->setDtScale(mode == "final" ? cl.dtScale : c0.dtScale);
                advectPair(Unew, Uold1);
                slAdv->setDtScale(1.0);
                band->calc();
                if (doBudget) { budget(Unew, Uold1); }
            }
        }

        runTime.write();
        if (runTime.writeTime())
        {
            Info<< "Time = " << runTime.timeName() << " written" << endl;
        }
    }

    Info<< nl << "End" << nl << endl;
    return 0;
}
