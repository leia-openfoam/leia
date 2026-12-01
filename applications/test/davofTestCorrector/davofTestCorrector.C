/*---------------------------------------------------------------------------*\
    leia :: davof :: davofTestCorrector
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
-------------------------------------------------------------------------------
License
    This file is part of leia, which is free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    leia is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with leia.  If not, see <http://www.gnu.org/licenses/>.

Application
    davofTestCorrector

Description
    The unit check of the iterative face-fraction corrector of the davof
    reconstruction (leia davof-iter, 2026-11-09; davof.H "The iterative
    face-fraction corrector") on a static DAVOF state (the fields alpha and
    alphaf of the time directory, as davofInitFields writes them): the
    corrector is applied PASSES times to the state, each pass one
    reconstruction from the current face fractions, one evaluation of the
    face fractions the planes induce and their replacement (correctorIterations
    1, correctorTolerance 0), and the max and L1 change of alpha_f of every
    pass is printed with the interface-cell count, the faces set, the cells
    without a plane and the identity defect.

    What the passes must show:
    - normalModel exact on the exact sphere state: pass 1 changes alpha_f by
      the realizability defect of a plane against the sphere (O(h^2));
      every later pass changes it by round-off only, because the normal is
      the exact one whatever the face fractions and CCS positions the plane
      by alpha alone: the clip of the same plane returns the same fraction.
      This is the identity check of the clip and of the mean rule.
    - normalModel ringArea: the passes contract towards a fixed point of
      (reconstruct, induce); the factors per pass are the static version of
      prediction P2.
    - a planar state (davofInitFields detrixheAslam): pass 1 changes alpha_f
      by round-off (the planes reproduce the transported fractions of a
      plane), the static version of the plane gate P1.

    Extension of 2026-11-25 (the static test of the corrector with the ring
    linear fit, branch davof-iter-linfit; the output above is unchanged):
    - pass 0 is the reconstruction on the state as read; after every pass p
      (0 .. PASSES) one line PCL is printed with the interface cells and the
      cells holding a plane, the max and L1 change of alpha_f (p >= 1), the
      max and L1 of |n^p - n^(p-1)| over the cells that hold a plane in both
      passes (p >= 1), the errors of the normal against the exact sphere
      (system/initAlphaFieldDict: type sphere, origin, radius) with the
      definitions of the reconstructionError function object (over the
      cells that hold a plane: L1 and Linf of |n - n_e|, L1 and Linf of
      1 - n.n_e, L1 of the distance of the plane centre to the sphere; n_e
      the exact normal at the plane centre), the identity defect and, for
      the model ringLinear, the cells with a negative weight, the cells with
      y = 0 and the max |W (q - qbar).y|;
    - -dump TAG writes for every pass the file cellErr_TAG_p<p>.csv with, per
      cell that holds a plane, the cell label, the unit normal, |n - n_e|,
      1 - n.n_e and the centre error, so that the norms on a common cell set
      of two runs can be formed outside;
    - -plicRDF evaluates the plicRDF reconstruction scheme on the same alpha
      (two calls of reconstruct(true), as the gate's solver makes: the
      second is the reference row) with the same line and dump (tag plicRDF);
    - -writeTime T writes alpha.water and alphaf.water after the passes into
      the time directory T, so that a second call can start from them with
      -time T;
    - -timing R times, in the same process, R repetitions of (a) one
      reconstruct(true) of the plicRDF scheme on this alpha, (b) one
      reconstruct(true) of the davof scheme, (c) one corrector pass of the
      davof scheme (correctFaceFractions: two reconstructions and one
      induced-fraction evaluation) on the state as read, alpha_f restored
      between the repetitions (the restore is not timed); the mean and the
      minimum wall time of each are printed.

    Extension of 2026-11-30 (the sheared interface, shearedState.H; test
    application only, no change of src/):
    - -sheared s: the volume fraction is replaced by the exact one of the
      sphere of system/initAlphaFieldDict after the pseudo-time s of the 3D
      shear flow (T2 of docs/davof/REPORT-sheared.md; -leafDiv n sets the leaf
      size h/n, default 32), the face fractions by the linear interpolation of
      alpha (the face fractions of the exact state are not computed), and the
      exact normal of the evaluation is that of the sheared interface (T1,
      at the plane centre, unit vector into the liquid as sphere::grad);
    - -shearedWrite T: with -sheared, write alpha.water, alphaf.water and U
      into the time directory T and stop;
    - -exactS s: the exact normal of the sheared interface of pseudo-time s
      for the evaluation of the state as read (-time T), alpha as read;
    - -faceInterp: replace alpha_f of the state by the linear interpolation of
      alpha before the first pass;
    - -alphaExactTime T: read alpha.water of the time directory T as the
      exact field, print E_shape = sum_c V_c |alpha_c - alpha_exact,c| (the
      volumeFractionError formula), with -eShapeOnly stop afterwards;
    - -evalPasses a,b,c: evaluate and print only these passes (the exact
      normal costs several flow-map integrations per cell);
    - -flowCheck: the forward/back trace check of the flow map.
Usage
    davofTestCorrector [-normalModel exact|ringArea|ringLinear] [-passes N]
                       [-time T] [-dump TAG] [-plicRDF] [-writeTime T]
                       [-timing R] [-sheared s] [-shearedWrite T] [-exactS s]
                       [-faceInterp] [-alphaExactTime T] [-eShapeOnly]
                       [-evalPasses list] [-leafDiv n] [-noScreen] [-flowCheck]
    in a rendered case of the DAVOF advection studies (system/fvSolution with
    the alpha.water solver dictionary, 0/alpha.water, 0/alphaf.water, 0/U).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "reconstructionSchemes.H"
#include "davof.H"
#include "plicRDF.H"
#include "ringLinearNormal.H"
#include "implicitFunction.H"

#include <chrono>
#include <fstream>
#include <sstream>
#include "shearedState.H"
using namespace Foam;

namespace
{

// The state of the evaluation: the exact sphere and the normals of the
// previous pass
struct Evaluator
{
    autoPtr<implicitFunction> func;
    point origin;
    scalar radius;
    const davofShear::Flow* flow = nullptr;   // the exact sheared interface (if set)
    double sShear = 0;
    std::vector<int> evalPasses;              // empty: every pass
    vectorField prevN;
    bool havePrev = false;

    // One PCL line of the planes (normal, centre) of a scheme; the changes
    // of alpha_f (dAfMax, dAfL1 < 0: none), the identity (< 0: none) and the
    // ringLinear diagnostics (negW < 0: none) are given
    void line
    (
        const word& tag,
        const label p,
        const fvMesh& mesh,
        const volVectorField& normal,
        const volVectorField& centre,
        const label nInterface,
        const scalar dAfMax,
        const scalar dAfL1,
        const scalar identity,
        const label negW,
        const label y0,
        const scalar maxWy,
        const bool dump
    )
    {
        const label nCells = mesh.nCells();
        if (prevN.size() != nCells) prevN.setSize(nCells, vector::zero);

        scalar sumD = 0, maxD = 0, sumCos = 0, maxCos = 0, sumC = 0;
        scalar sumDn = 0, maxDn = 0;
        label nPlane = 0, nCommon = 0;
        vectorField curN(nCells, vector::zero);
        const bool doEval = evalPasses.empty()
         || std::find(evalPasses.begin(), evalPasses.end(), int(p)) != evalPasses.end();
        if (!doEval)
        {
            forAll(normal, celli)
            {
                if (mag(normal[celli]) != 0) curN[celli] = normal[celli]/mag(normal[celli]);
            }
            prevN = curN;
            havePrev = true;
            return;
        }
        label nNeg = 0;
        scalarField neX, neY, neZ, dcE, kpE;
        if (flow)
        {
            neX.setSize(nCells, 0); neY.setSize(nCells, 0); neZ.setSize(nCells, 0);
            dcE.setSize(nCells, 0);
            if (dump) kpE.setSize(nCells, 0);
            const davofShear::Flow& F = *flow;
            const double s = sShear;
            #pragma omp parallel for schedule(dynamic, 8)
            for (label celli = 0; celli < nCells; ++celli)
            {
                if (mag(normal[celli]) == 0) continue;
                const double x[3] = {centre[celli].x(), centre[celli].y(), centre[celli].z()};
                double nn[3], dist;
                F.normal(x, s, nn, dist);
                neX[celli] = nn[0]; neY[celli] = nn[1]; neZ[celli] = nn[2]; dcE[celli] = dist;
                if (dump)
                {
                    // curvature proxy: max over two tangents of |n_e(x + h t) - n_e(x)|/h, h the cell width
                    const double hc = std::cbrt(mesh.V()[celli]);
                    double a[3] = {1, 0, 0};
                    if (std::fabs(nn[0]) > 0.9) { a[0] = 0; a[1] = 1; }
                    double t1[3] = {nn[1]*a[2] - nn[2]*a[1], nn[2]*a[0] - nn[0]*a[2], nn[0]*a[1] - nn[1]*a[0]};
                    double m1 = std::sqrt(t1[0]*t1[0] + t1[1]*t1[1] + t1[2]*t1[2]);
                    for (int c = 0; c < 3; ++c) t1[c] /= m1;
                    double t2[3] = {nn[1]*t1[2] - nn[2]*t1[1], nn[2]*t1[0] - nn[0]*t1[2], nn[0]*t1[1] - nn[1]*t1[0]};
                    double best = 0;
                    for (int k = 0; k < 2; ++k)
                    {
                        const double* tt = (k == 0) ? t1 : t2;
                        const double x2[3] = {x[0] + hc*tt[0], x[1] + hc*tt[1], x[2] + hc*tt[2]};
                        double n2[3], d2;
                        F.normal(x2, s, n2, d2);
                        const double dd = std::sqrt(sqr(n2[0] - nn[0]) + sqr(n2[1] - nn[1]) + sqr(n2[2] - nn[2]))/hc;
                        best = std::max(best, dd);
                    }
                    kpE[celli] = best;
                }
            }
        }
        std::ofstream os;
        if (dump)
        {
            const fileName fn
            (
                mesh.time().path()/("cellErr_" + tag + "_p" + Foam::name(p) + ".csv")
            );
            os.open(fn.c_str());
            os << (flow ? "cell,nx,ny,nz,dn,cosErr,dc,kp\n" : "cell,nx,ny,nz,dn,cosErr,dc\n");
            os.precision(17);
        }

        forAll(normal, celli)
        {
            if (mag(normal[celli]) == 0) continue;
            const vector n = normal[celli]/mag(normal[celli]);
            vector ne;
            scalar dc;
            if (flow)
            {
                ne = vector(neX[celli], neY[celli], neZ[celli]);
                dc = dcE[celli];
            }
            else
            {
                ne = func->grad(centre[celli]);
                ne /= mag(ne);
                dc = mag(radius - mag(centre[celli] - origin));
            }
            const scalar d = mag(n - ne);
            const scalar cosErr = 1 - (n & ne);
            if ((n & ne) < 0) ++nNeg;
            ++nPlane;
            sumD += d; maxD = max(maxD, d);
            sumCos += cosErr; maxCos = max(maxCos, cosErr);
            sumC += dc;
            curN[celli] = n;
            if (havePrev && mag(prevN[celli]) > 0)
            {
                const scalar dn = mag(n - prevN[celli]);
                sumDn += dn; maxDn = max(maxDn, dn);
                ++nCommon;
            }
            if (dump)
            {
                os << celli << ',' << n.x() << ',' << n.y() << ',' << n.z()
                   << ',' << d << ',' << cosErr << ',' << dc;
                if (flow) os << ',' << kpE[celli];
                os << '\n';
            }
        }
        reduce(sumD, sumOp<scalar>()); reduce(maxD, maxOp<scalar>());
        reduce(sumCos, sumOp<scalar>()); reduce(maxCos, maxOp<scalar>());
        reduce(sumC, sumOp<scalar>());
        reduce(sumDn, sumOp<scalar>()); reduce(maxDn, maxOp<scalar>());
        reduce(nPlane, sumOp<label>()); reduce(nCommon, sumOp<label>());
        const scalar np = max(nPlane, label(1));

        Info<< "PCL tag " << tag << " pass " << p
            << " interfaceCells " << nInterface << " planeCells " << nPlane
            << " dAfMax " << dAfMax << " dAfL1 " << dAfL1
            << " dNCommon " << nCommon << " dNMax " << (nCommon ? maxDn : -1)
            << " dNL1 " << (nCommon ? sumDn/nCommon : -1)
            << " L1dn " << sumD/np << " Linfdn " << maxD
            << " L1cos " << sumCos/np << " Linfcos " << maxCos
            << " L1centre " << sumC/np << " identity " << identity
            << " negW " << negW << " y0 " << y0 << " maxWy " << maxWy << endl;

        reduce(nNeg, sumOp<label>());
        Info<< "NEG tag " << tag << " pass " << p << " negCos " << nNeg << endl;
        prevN = curN;
        havePrev = true;
    }
};

}


int main(int argc, char *argv[])
{
    argList::addOption("normalModel", "word", "the normal model (default: the dictionary's)");
    argList::addOption("kernelWidth", "scalar", "ringLinearKernelWidth: distance weight exp(-(d/(w L))^2) in the ring fit (default 0 = off)");
    argList::addBoolOption("gradAlpha", "ringLinearGradAlpha true: gradient of alpha where the ring holds no resolved interface");
    argList::addBoolOption("sameSide", "ringLinearSameSide true: ring members with m_j.m_k < 0 are skipped in the fit");
    argList::addBoolOption("explicitCentroids", "ringLinearExplicitCentroids true: the ring's centroids from the explicit planes");
    argList::addOption("passes","label", "the corrector passes (default 6)");
    argList::addOption("time", "scalar", "the time directory to read (default: the start time)");
    argList::addOption("dump", "word", "tag: write cellErr_<tag>_p<p>.csv for every pass");
    argList::addBoolOption("plicRDF", "evaluate the plicRDF reconstruction on the state (reference row)");
    argList::addOption("writeTime", "scalar", "write alpha.water and alphaf.water into this time directory after the passes");
    argList::addOption("timing", "label", "time R repetitions of plicRDF reconstruct, davof reconstruct and one corrector pass");
    argList::addOption("sheared", "scalar", "alpha := the exact sheared sphere at the pseudo-time s (exact normal of the sheared interface)");
    argList::addOption("shearedWrite", "scalar", "with -sheared: write alpha.water, alphaf.water, U into this time directory and stop");
    argList::addOption("exactS", "scalar", "the exact normal of the sheared interface of the pseudo-time s for the evaluation");
    argList::addBoolOption("faceInterp", "replace alpha_f by the linear interpolation of alpha");
    argList::addOption("alphaExactTime", "scalar", "time directory of the exact alpha.water: print E_shape");
    argList::addBoolOption("eShapeOnly", "stop after the E_shape line");
    argList::addOption("evalPasses", "word", "comma-separated passes to evaluate and print (default all)");
    argList::addOption("leafDiv", "label", "leaf size h/leafDiv of the exact alpha (default 32)");
    argList::addBoolOption("noScreen", "no screening of the far cells for the candidate test");
    argList::addBoolOption("flowCheck", "forward/back trace check of the flow map and stop");
    #include "setRootCase.H"
    #include "createTime.H"
    if (args.found("time"))
    {
        runTime.setTime(args.get<scalar>("time"), 0);
    }
    #include "createMesh.H"

    volScalarField alpha1
    (
        IOobject("alpha.water", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        fvc::flux(U)
    );

    // ---- the sheared interface (shearedState.H) ----
    davofShear::Flow shearFlow;
    const bool haveShear = args.found("sheared") || args.found("exactS") || args.found("flowCheck");
    double sShear = 0;
    if (haveShear)
    {
        IOdictionary initDict0
        (
            IOobject("initAlphaFieldDict", runTime.system(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE)
        );
        const point o0 = initDict0.get<point>("origin");
        shearFlow.cx = o0.x(); shearFlow.cy = o0.y(); shearFlow.cz = o0.z();
        shearFlow.R = initDict0.get<scalar>("radius");
        if (args.found("sheared")) sShear = args.get<scalar>("sheared");
        else if (args.found("exactS")) sShear = args.get<scalar>("exactS");
        Info<< "sheared interface: sphere origin " << o0 << " radius " << shearFlow.R
            << ", pseudo-time s " << sShear << ", max RK4 step " << shearFlow.maxStep
            << ", OpenMP threads " << omp_get_max_threads() << endl;
    }
    if (args.found("flowCheck"))
    {
        const double pts[5][3] =
        {{0.3, 0.4, 0.2}, {0.5, 0.75, 0.25}, {0.2, 0.8, 1.0}, {0.7, 0.3, 1.5}, {0.55, 0.6, 0.9}};
        const double pi = constant::mathematical::pi;
        const double sv[3] = {1/pi, 2/pi, 3/pi};
        double maxErr = 0, maxStep = 0;
        for (double s : sv)
        {
            for (int k = 0; k < 5; ++k)
            {
                double Y[3], Z[3], X1[3], X2[3];
                shearFlow.integrate(pts[k], s, +1, Y);
                shearFlow.integrate(Y, s, -1, Z);
                const double e = std::sqrt(sqr(Z[0]-pts[k][0]) + sqr(Z[1]-pts[k][1]) + sqr(Z[2]-pts[k][2]));
                maxErr = std::max(maxErr, e);
                shearFlow.integrate(pts[k], s, -1, X1);
                davofShear::Flow f2 = shearFlow; f2.maxStep = 0.0005;
                f2.integrate(pts[k], s, -1, X2);
                maxStep = std::max(maxStep, std::sqrt(sqr(X1[0]-X2[0]) + sqr(X1[1]-X2[1]) + sqr(X1[2]-X2[2])));
                Info<< "FLOWCHECK s " << s << " x (" << pts[k][0] << " " << pts[k][1] << " " << pts[k][2]
                    << ") X0 (" << X1[0] << " " << X1[1] << " " << X1[2] << ") forward-back error " << e << endl;
            }
        }
        Info<< "FLOWCHECK max forward-back error " << maxErr
            << ", max |X0(step 0.002) - X0(step 0.0005)| " << maxStep << endl;
        return 0;
    }
    if (args.found("sheared"))
    {
        const label Lf = args.getOrDefault<label>("leafDiv", 32);
        const label nC = mesh.nCells();
        std::vector<double> lo(3*nC), hh(3*nC);
        std::vector<std::vector<int>> nb(nC);
        const labelListList& cp = mesh.cellPoints();
        const pointField& P = mesh.points();
        double maxBoxDev = 0;
        forAll(cp, celli)
        {
            const boundBox bb(pointField(P, cp[celli]), false);
            const vector sp = bb.span();
            lo[3*celli] = bb.min().x(); lo[3*celli+1] = bb.min().y(); lo[3*celli+2] = bb.min().z();
            hh[3*celli] = sp.x(); hh[3*celli+1] = sp.y(); hh[3*celli+2] = sp.z();
            maxBoxDev = max(maxBoxDev, mag(sp.x()*sp.y()*sp.z() - mesh.V()[celli])/mesh.V()[celli]);
        }
        const labelListList& cc = mesh.cellCells();
        forAll(cc, celli) { for (label j : cc[celli]) nb[celli].push_back(int(j)); }
        std::vector<double> aNew;
        long nNear = 0, nCand = 0, nCandPlus = 0, nEval = 0;
        const double t0 = omp_get_wtime();
        davofShear::computeAlpha(shearFlow, sShear, int(Lf), lo, hh, nb, args.found("noScreen"), aNew, nNear, nCand, nCandPlus, nEval);
        const double wall = omp_get_wtime() - t0;
        scalar maxDiff = 0, l1Diff = 0, volNew = 0, volOld = 0;
        label nInt = 0;
        forAll(alpha1, celli)
        {
            const scalar V = mesh.V()[celli];
            maxDiff = max(maxDiff, mag(aNew[celli] - alpha1[celli]));
            l1Diff += V*mag(aNew[celli] - alpha1[celli]);
            volNew += V*aNew[celli];
            volOld += V*alpha1[celli];
            if (aNew[celli] > 1e-12 && aNew[celli] < 1 - 1e-12) ++nInt;
        }
        const scalar R = shearFlow.R;
        const scalar volEx = 4.0/3.0*constant::mathematical::pi*R*R*R;
        Info<< "SHEAREDALPHA s " << sShear << " leafDiv " << Lf << " cells " << nC << " maxBoxDev " << maxBoxDev
            << " nearCells " << nNear << " candidates " << nCand << " candidatesPlusNeighbours " << nCandPlus
            << " interfaceCells(0<a<1) " << nInt << " psiEvals " << nEval << " wall " << wall << " s" << endl;
        Info<< "SHEAREDALPHA vol " << volNew << " exactVol " << volEx << " relDiff " << (volNew - volEx)/volEx
            << " | against alpha as read: max|d| " << maxDiff << " L1(sum V|d|) " << l1Diff << " volAsRead " << volOld << endl;
        forAll(alpha1, celli) alpha1[celli] = aNew[celli];
        alpha1.correctBoundaryConditions();
        if (args.found("shearedWrite"))
        {
            const scalar tw = args.get<scalar>("shearedWrite");
            runTime.setTime(tw, 0);
            volScalarField aOut(IOobject("alpha.water", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), alpha1);
            aOut.write();
            surfaceScalarField afOut
            (
                IOobject("alphaf.water", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
                fvc::interpolate(alpha1)
            );
            afOut.write();
            volVectorField uOut(IOobject("U", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), U);
            uOut.write();
            Info<< "written alpha.water, alphaf.water (linear interpolation) and U into " << runTime.timeName() << nl << "End" << endl;
            return 0;
        }
    }
    if (args.found("alphaExactTime"))
    {
        volScalarField aEx
        (
            IOobject("alpha.water", Time::timeName(args.get<scalar>("alphaExactTime")), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
            mesh
        );
        scalar E = 0, mx = 0, vA = 0, vE = 0;
        forAll(alpha1, celli)
        {
            const scalar V = mesh.V()[celli];
            const scalar d = mag(alpha1[celli] - aEx[celli]);
            E += V*d; mx = max(mx, d); vA += V*alpha1[celli]; vE += V*aEx[celli];
        }
        reduce(E, sumOp<scalar>()); reduce(mx, maxOp<scalar>());
        reduce(vA, sumOp<scalar>()); reduce(vE, sumOp<scalar>());
        Info<< "ESHAPE time " << runTime.timeName() << " exactTime " << aEx.time().timeName() << " Eshape " << E
            << " max|d| " << mx << " volAlpha " << vA << " volExact " << vE << endl;
        if (args.found("eShapeOnly")) { Info<< "End" << endl; return 0; }
    }
    // the alpha solver dictionary with the corrector forced on (one iteration per
    // pass, no tolerance stop) and the model of the command line
    dictionary dict(mesh.solverDict(alpha1.name()));
    dict.set("faceFractionCorrector", word("mean"));
    dict.set("correctorIterations", label(1));
    dict.set("correctorTolerance", scalar(0));
    dict.set("correctorLog", true);
    if (args.found("normalModel"))
    {
        dict.set("normalModel", args.get<word>("normalModel"));
        dict.set("applyTo", word("all"));
    }
    // the keys of the ring linear fit: one pass, the correction on, the diagnostics printed
    dict.set("ringLinearPasses", label(1));
    dict.set("ringLinearCorrection", true);
    if (args.found("kernelWidth"))
    {
        dict.set("ringLinearKernelWidth", args.get<scalar>("kernelWidth"));
    }
    if (args.found("gradAlpha"))
    {
        dict.set("ringLinearGradAlpha", true);
    }
    if (args.found("explicitCentroids"))
    {
        dict.set("ringLinearExplicitCentroids", true);
    }
    if (args.found("sameSide"))
    {
        dict.set("ringLinearSameSide", true);
    }
    dict.set("ringLinearDiag", true);
    const label passes = args.getOrDefault<label>("passes", 6);

    autoPtr<reconstructionSchemes> surfPtr
    (
        reconstructionSchemes::New(alpha1, phi, U, dict)
    );
    if (!isA<reconstruction::davof>(*surfPtr))
    {
        FatalErrorInFunction
            << "reconstructionScheme " << surfPtr->type() << " is not davof"
            << exit(FatalError);
    }
    reconstruction::davof& dv = refCast<reconstruction::davof>(*surfPtr);
    if (args.found("faceInterp") || args.found("sheared"))
    {
        dv.alphaf() = fvc::interpolate(alpha1);
        Info<< "alpha_f of the state replaced by the linear interpolation of alpha" << endl;
    }

    // the exact sphere of the state (system/initAlphaFieldDict)
    Evaluator ev;
    {
        IOdictionary initDict
        (
            IOobject
            (
                "initAlphaFieldDict",
                runTime.system(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );
        ev.origin = initDict.get<point>("origin");
        ev.radius = initDict.get<scalar>("radius");
        dictionary fd;
        fd.add("type", word("sphere"));
        fd.add("origin", ev.origin);
        fd.add("radius", ev.radius);
        ev.func = implicitFunction::New("sphere", fd);
    }
    if (haveShear)
    {
        ev.flow = &shearFlow;
        ev.sShear = sShear;
    }
    if (args.found("evalPasses"))
    {
        std::stringstream ss(args.get<word>("evalPasses"));
        std::string tok;
        while (std::getline(ss, tok, ',')) ev.evalPasses.push_back(std::stoi(tok));
    }
    const word dumpTag = args.getOrDefault<word>("dump", word::null);
    const bool dump = !dumpTag.empty();

    Info<< nl << "davofTestCorrector: normalModel " << dv.normalModel().type()
        << ", " << passes << " passes on the state of t = " << runTime.timeName()
        << nl << endl;
    Info<< "exact sphere: origin " << ev.origin << " radius " << ev.radius << endl;

    // the plicRDF reference scheme (its own interface fields; the registry keeps the
    // davof scheme's objects, as in the plicRDF normal model)
    autoPtr<reconstruction::plicRDF> plicPtr;
    if (args.found("plicRDF") || args.found("timing"))
    {
        dictionary pd(dict);
        pd.set("reconstructionScheme", word("plicRDF"));
        pd.set("positioning", word("vofCutCell"));
        plicPtr.reset(new reconstruction::plicRDF(alpha1, phi, U, pd));
    }

    // the timings first, on the state as read
    if (args.found("timing"))
    {
        const label R = args.get<label>("timing");
        using clock = std::chrono::steady_clock;
        auto since = [](const clock::time_point& t0)
        {
            return std::chrono::duration<double>(clock::now() - t0).count();
        };
        scalarList tA(R), tB(R), tC(R);
        const surfaceScalarField afSaved(dv.alphaf());
        plicPtr().reconstruct(true);   // the first call starts from the gradient normals: not timed
        for (label r = 0; r < R; ++r)
        {
            auto t0 = clock::now();
            plicPtr().reconstruct(true);
            tA[r] = since(t0);
            dv.alphaf() = afSaved;
            t0 = clock::now();
            dv.reconstruct(true);
            tB[r] = since(t0);
            dv.alphaf() = afSaved;
            t0 = clock::now();
            dv.correctFaceFractions();
            tC[r] = since(t0);
            dv.alphaf() = afSaved;
        }
        auto mean = [](const scalarList& v) { scalar s = 0; for (scalar x : v) s += x; return s/v.size(); };
        auto minv = [](const scalarList& v) { scalar m = GREAT; for (scalar x : v) m = min(m, x); return m; };
        Info<< "TIMING R " << R << " normalModel " << dv.normalModel().type()
            << " (a) plicRDF reconstruct mean " << mean(tA) << " min " << minv(tA)
            << " (b) davof reconstruct mean " << mean(tB) << " min " << minv(tB)
            << " (c) davof corrector pass mean " << mean(tC) << " min " << minv(tC)
            << " cells " << mesh.nCells() << endl;
        dv.alphaf() = afSaved;
    }

    // the plicRDF reference row: two calls (the second is the reference)
    if (args.found("plicRDF"))
    {
        for (label c = 1; c <= 2; ++c)
        {
            plicPtr().reconstruct(true);
            Evaluator evp;
            evp.func = implicitFunction::New("sphere", [&]{ dictionary fd; fd.add("type", word("sphere")); fd.add("origin", ev.origin); fd.add("radius", ev.radius); return fd; }());
            evp.origin = ev.origin; evp.radius = ev.radius;
            evp.flow = ev.flow; evp.sShear = ev.sShear; evp.evalPasses = ev.evalPasses;
            evp.line
            (
                "plicRDF", c, mesh, plicPtr().normal(), plicPtr().centre(),
                plicPtr().interfaceLabels().size(), -1, -1, -1, -1, -1, -1,
                dump && c == 2
            );
        }
    }

    // pass 0: the reconstruction on the state as read
    auto ringDiag = [&](label& negW, label& y0, scalar& maxWy)
    {
        negW = -1; y0 = -1; maxWy = -1;
        if (isA<davofNormalModels::ringLinear>(dv.normalModel()))
        {
            const davofNormalModels::ringLinear& rl =
                refCast<const davofNormalModels::ringLinear>(dv.normalModel());
            negW = rl.nNegWeight(); y0 = rl.nYZero(); maxWy = rl.maxWy();
        }
    };
    {
        dv.reconstruct(true);
        label negW, y0; scalar maxWy;
        ringDiag(negW, y0, maxWy);
        ev.line
        (
            (dump ? dumpTag : word(dv.normalModel().type())), 0, mesh, dv.normal(), dv.centre(),
            dv.interfaceLabels().size(), -1, -1, -1, negW, y0, maxWy, dump
        );
    }

    Info<< "pass  maxChange  L1Change  iterationsUsed  identity" << endl;
    for (label p = 1; p <= passes; ++p)
    {
        dv.correctFaceFractions();
        const scalarList& mx = dv.correctorMaxChange();
        const scalarList& l1 = dv.correctorL1Change();
        Info<< "PASS " << p << " " << (mx.size() ? mx[0] : -1)
            << " " << (l1.size() ? l1[0] : -1)
            << " " << dv.correctorIterationsUsed()
            << " " << dv.correctorIdentity() << endl;
        label negW, y0; scalar maxWy;
        ringDiag(negW, y0, maxWy);
        if
        (
            args.found("gradAlpha")
         && isA<davofNormalModels::ringLinear>(dv.normalModel())
         && (ev.evalPasses.empty()
         || std::find(ev.evalPasses.begin(), ev.evalPasses.end(), int(p)) != ev.evalPasses.end())
        )
        {
            Info<< "GRADALPHA pass " << p << " cells "
                << refCast<const davofNormalModels::ringLinear>(dv.normalModel()).nGradAlpha()
                << " of " << returnReduce(dv.interfaceLabels().size(), sumOp<label>()) << endl;
        }
        if
        (
            args.found("sameSide")
         && isA<davofNormalModels::ringLinear>(dv.normalModel())
         && (ev.evalPasses.empty()
         || std::find(ev.evalPasses.begin(), ev.evalPasses.end(), int(p)) != ev.evalPasses.end())
        )
        {
            Info<< "SAMESIDE pass " << p << " cells "
                << refCast<const davofNormalModels::ringLinear>(dv.normalModel()).nSameSide()
                << " of " << returnReduce(dv.interfaceLabels().size(), sumOp<label>()) << endl;
        }
        ev.line
        (
            (dump ? dumpTag : word(dv.normalModel().type())), p, mesh, dv.normal(), dv.centre(),
            dv.interfaceLabels().size(), (mx.size() ? mx[0] : -1),
            (l1.size() ? l1[0] : -1), dv.correctorIdentity(), negW, y0, maxWy, dump
        );
    }

    if (args.found("writeTime"))
    {
        const scalar tw = args.get<scalar>("writeTime");
        runTime.setTime(tw, 0);
        volScalarField aOut
        (
            IOobject("alpha.water", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            alpha1
        );
        aOut.write();
        surfaceScalarField afOut
        (
            IOobject(dv.alphaf().name(), runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            dv.alphaf()
        );
        afOut.write();
        // U for the next call
        volVectorField uOut
        (
            IOobject("U", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            U
        );
        uOut.write();
        Info<< "written alpha.water, " << dv.alphaf().name() << " and U into the time directory "
            << runTime.timeName() << endl;
    }

    Info<< nl << "End\n" << endl;
    return 0;
}


// ************************************************************************* //
