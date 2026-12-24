/*---------------------------------------------------------------------------*\
Application
    leiaKineticEnergyBudget

Description
    A POST-PROCESSOR (2026-12-19, STATUS 11.49 item 49): the kinetic-energy
    budget of a two-phase run from its written fields, with the discrete
    operators of the solver. The momentum equation multiplied by U and summed
    with the cell volumes gives, per written time,

      E_k     = sum 1/2 rho |U|^2 V
      E_s     = sigma sum |grad alpha| V                     (diffuse area)
      P_conv  = -sum [U.div(rhoPhi,U) - 1/2 |U|^2 div(rhoPhi)] V
                (the case's div(rhoPhi,U) scheme; the second part removes the
                 mass-conservation term, so P_conv is the convective power)
      P_mass  = -sum 1/2 |U|^2 (drho/dt + div(rhoPhi)) V
                (drho/dt by central differences of the neighbouring writes)
      P_press = -sum U.reconstruct(snGrad(p_rgh) |S_f|) V   (no gravity)
      P_visc  = sum U.V_h(U) V, V_h the viscous operator of the solver:
                -viscous levelSet:  laplacian(muf, U) + div(muf (S_f . dev2(T(interpolate(grad U)))))
                -viscous interFlow: laplacian(interpolate(mu), U) + div(S_f . interpolate(mu dev2(T(grad U))))
      Phi     = sum 2 mu D:D V, D = symm(grad U)              (dissipation, reported)
      P_sigma = sum U.reconstruct(sigma kappa_f snGrad(alpha) |S_f|) V

    mu = alpha rho1 nu1 + (1 - alpha) rho2 nu2 (alpha clipped to [0, 1]);
    rho, nu and sigma from constant/transportProperties (phases, sigma).
    The residual R = dE_k/dt - (P_conv + P_mass + P_press + P_visc + P_sigma)
    and the time integrals are formed by workflow/scripts/ke_budget_eval.py.

    THE FACE-FLUX SPLIT AND THE CURVATURE MOMENTS (2026-12-20, STATUS 11.49
    item 50). With the face flux phi (div(phi) = 0) in place of the cell
    velocity:

      P_sigma,face  = sigma sum_f kappa_f phi_f (alpha_N - alpha_P)
      P_press,face  = -sum_f phi_f (p_N - p_P)         (zero by continuity)
      P_sigma,interp, P_press,interp: the same sums with (U)_f . S_f, the
                linear interpolate of the cell velocity, in place of phi_f.
                On a uniform cubic mesh they equal P_sigma and P_press (the
                check of the face sums).
      P_sigma,smooth = P_sigma,face with kappa_f replaced by its fit
                k0 + k2 P2(mu) + k4 P4(mu) over the interface faces
                (weights |alpha_N - alpha_P| |S_f|; mu = cosine of the angle of
                x_f - x_c to the axis, x_c the centroid of alpha).

    Written per time as well: the volume V_w = sum alpha V, the centroid, the
    quadrupole Q20 = sum alpha V r^2 P2(mu) (shape amplitude
    eps = 5 Q20/(4 pi R^5) to first order, R from V_w), k0, k2, k4, the
    weighted rms of kappa_f about the fit, and u0, u2, u4, the same fit of
    the radial velocity (U)_f . r^ on the interface faces. Phi, E_k and
    P_visc are also written per region: W water (alpha >= 0.99), I the
    interface cells, A1 the air within 1.3 R of the centroid, A2 the air
    beyond (R from V_w).

    Reads, at every time that has them: U, p_rgh, alpha (-alpha), rho,
    rhoPhi, phi, the face curvature (-kappaf, or -kappaCell: the linear
    interpolate of a cell curvature, the faceCurvatureSource model), and muf
    for -viscous levelSet. Writes <case>/keBudget.csv (master).

Usage
    leiaKineticEnergyBudget -viscous levelSet|interFlow [-kappaf name]
        [-kappaCell name] [-alpha alpha.water] [-axis "(1 0 0)"] [-tmax t]
        [-parallel]
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OFstream.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addOption("viscous", "word", "levelSet | interFlow");
    argList::addOption("kappaf", "word", "face curvature field (default kappaStableFootFace)");
    argList::addOption("alpha", "word", "volume fraction (default alpha.water)");
    argList::addOption("tmax", "scalar", "use only the times up to tmax (a run that is still writing)");
    argList::addOption("kappaCell", "word", "cell curvature; the face curvature is its linear interpolate");
    argList::addOption("axis", "vector", "axis of the l = 2 mode (default (1 0 0))");
    argList::addOption("out", "fileName", "name of the budget CSV (default keBudget.csv)");
    argList::addOption("dumpEvery", "label", "write the interface faces of every n-th time to kappaFaces/ (default 0: none)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const word viscous = args.get<word>("viscous");
    if (viscous != "levelSet" && viscous != "interFlow")
    {
        FatalErrorInFunction << "-viscous levelSet | interFlow" << exit(FatalError);
    }
    const word kappafName = args.getOrDefault<word>("kappaf", "kappaStableFootFace");
    const word alphaName = args.getOrDefault<word>("alpha", "alpha.water");
    const scalar tmax = args.getOrDefault<scalar>("tmax", GREAT);
    const word kappaCellName = args.getOrDefault<word>("kappaCell", word::null);
    const word kappaFile = kappaCellName.empty() ? kappafName : kappaCellName;
    const vector axis = normalised(args.getOrDefault<vector>("axis", vector(1, 0, 0)));
    const label dumpEvery = args.getOrDefault<label>("dumpEvery", 0);
    if (dumpEvery > 0) { mkDir(runTime.globalPath()/"kappaFaces"); }

    IOdictionary transport
    (
        IOobject("transportProperties", runTime.constant(), mesh,
                 IOobject::MUST_READ, IOobject::NO_WRITE)
    );
    const wordList phases(transport.get<wordList>("phases"));
    const scalar rho1 = transport.subDict(phases[0]).get<scalar>("rho");
    const scalar nu1 = transport.subDict(phases[0]).get<scalar>("nu");
    const scalar rho2 = transport.subDict(phases[1]).get<scalar>("rho");
    const scalar nu2 = transport.subDict(phases[1]).get<scalar>("nu");
    const scalar sigma = transport.get<scalar>("sigma");
    Info<< "phases " << phases << ": rho " << rho1 << ", " << rho2
        << "; nu " << nu1 << ", " << nu2 << "; sigma " << sigma << nl << endl;

    // the times that carry the budget fields (U and rhoPhi on this rank)
    instantList all = runTime.times();
    DynamicList<instant> times;
    for (const instant& t : all)
    {
        if (t.value() <= 0 || t.value() > tmax) { continue; }
        const fileName d = runTime.path()/t.name();
        if (isFile(d/"U") && isFile(d/"rhoPhi") && isFile(d/"phi") && isFile(d/kappaFile)) { times.append(t); }
    }
    Info<< times.size() << " times with the budget fields" << nl << endl;
    if (times.size() < 3)
    {
        FatalErrorInFunction << "fewer than 3 times with the budget fields" << exit(FatalError);
    }

    // rho at every time (this rank), for drho/dt by central differences
    List<scalarField> rhoAt(times.size());
    forAll(times, k)
    {
        runTime.setTime(times[k], k);
        volScalarField rho
        (
            IOobject("rho", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
            mesh
        );
        rhoAt[k] = rho.primitiveField();
    }

    autoPtr<OFstream> os;
    if (Pstream::master())
    {
        os.reset(new OFstream(runTime.globalPath()/args.getOrDefault<fileName>("out", "keBudget.csv")));
        os() << "TIME,Ek,Es,Pconv,Pmass,Ppress,Pvisc,Phi,Psigma,"
             << "PsigmaFace,PsigmaInterp,PpressFace,PpressInterp,PsigmaSmooth,"
             << "Vw,xc,yc,zc,Q20,nFaces,k0,k2,k4,kRms,u0,u2,u4,"
             << "PhiW,PhiI,PhiA1,PhiA2,EkW,EkI,EkA1,EkA2,PviscW,PviscI,PviscA1,PviscA2,"
             << "PviscLapW,PviscLapI,PviscLapA1,PviscLapA2,PviscTW,PviscTI,PviscTA1,PviscTA2" << nl;
        os().precision(12);
    }
    // THE EXACT CURVATURE OF THE FITTED ELLIPSOID (2026-12-20, STATUS 11.49 item 52; supervisor: "we know for Lamb exact
    // curvature, which can be extended to a family of ellipsoids, and compared to our own values we got at face
    // centers"). Per time: the ellipsoid with the second moments of alpha (semi-axes a_i = sqrt(5 lambda_i), lambda_i
    // the eigenvalues of int alpha (x - x_c)(x - x_c) dV / V_w); per interface face the closest point on it and the
    // mean curvature there (sum of the principal curvatures), kappa_ell. dk = sign(k0) kappa_f - kappa_ell.
    // Bins: mu (5 bins of |mu|), nn = |n . n_f| (4 bins), the direction of the motion (normal velocity out / in).
    autoPtr<OFstream> osE;
    if (Pstream::master())
    {
        osE.reset(new OFstream(runTime.globalPath()/(args.found("out") ? fileName("kappaError_" + args.get<fileName>("out")) : fileName("kappaError.csv"))));
        osE() << "TIME,a1,a2,a3,wSum,kEllMean,dkMean,dkRms,dk0,dk2,dk4,PexFace,PerrFace,PerrSmooth,distRms";
        for (label b = 0; b < 4; ++b) { osE() << ",wNN" << b << ",dkNN" << b << ",rmsNN" << b << ",PerrNN" << b; }
        for (label b = 0; b < 5; ++b) { osE() << ",wMU" << b << ",dkMU" << b << ",rmsMU" << b << ",PerrMU" << b; }
        for (label b = 0; b < 2; ++b) { osE() << ",wDIR" << b << ",dkDIR" << b << ",rmsDIR" << b << ",PerrDIR" << b; }
        for (label b = 0; b < 4; ++b) { osE() << ",wDA" << b << ",dkDA" << b << ",rmsDA" << b << ",PerrDA" << b; }
        for (label b = 0; b < 4; ++b) { osE() << ",wDS" << b << ",dkDS" << b << ",rmsDS" << b << ",PerrDS" << b; }
        osE() << nl;
        osE().precision(10);
    }

    const scalarField& V = mesh.V();
    for (label k = 1; k + 1 < times.size(); ++k)
    {
        runTime.setTime(times[k], k);
        auto readVol = [&](const word& n)
        {
            return volScalarField
            (
                IOobject(n, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
                mesh
            );
        };
        auto readSurf = [&](const word& n)
        {
            return surfaceScalarField
            (
                IOobject(n, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
                mesh
            );
        };
        volVectorField U
        (
            IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
            mesh
        );
        volScalarField p_rgh(readVol("p_rgh"));
        volScalarField alpha(readVol(alphaName));
        volScalarField rho(readVol("rho"));
        surfaceScalarField rhoPhi(readSurf("rhoPhi"));
        surfaceScalarField phi(readSurf("phi"));
        autoPtr<surfaceScalarField> kappafPtr;
        if (kappaCellName.empty())
        {
            kappafPtr.reset(new surfaceScalarField(readSurf(kappafName)));
        }
        else
        {
            volScalarField kappaC(readVol(kappaCellName));
            kappaC.correctBoundaryConditions();
            kappafPtr.reset(new surfaceScalarField("kappafInterp", fvc::interpolate(kappaC)));
        }
        const surfaceScalarField& kappaf = kappafPtr();
        U.correctBoundaryConditions();
        p_rgh.correctBoundaryConditions();
        alpha.correctBoundaryConditions();
        rho.correctBoundaryConditions();

        const volScalarField alphaC(min(max(alpha, scalar(0)), scalar(1)));
        const volScalarField mu
        (
            "mu",
            alphaC*dimensionedScalar(dimDensity*dimViscosity, rho1*nu1)
          + (1 - alphaC)*dimensionedScalar(dimDensity*dimViscosity, rho2*nu2)
        );
        const volScalarField magSqrU(magSqr(U));

        // convection, with the mass-conservation part removed
        const volVectorField convU(fvc::div(rhoPhi, U));
        const volScalarField divRhoPhi(fvc::div(rhoPhi));
        // mass residual: central difference of the written rho
        const scalar dtc = times[k + 1].value() - times[k - 1].value();
        const scalarField drhodt((rhoAt[k + 1] - rhoAt[k - 1])/dtc);
        // pressure and capillary force, as the solver reconstructs them
        const volVectorField gradP(fvc::reconstruct(fvc::snGrad(p_rgh)*mesh.magSf()));
        const surfaceScalarField G
        (
            dimensionedScalar("sigma", dimForce/dimLength, sigma)*kappaf*fvc::snGrad(alpha)*mesh.magSf()
        );
        const volVectorField fSigma(fvc::reconstruct(G));
        // viscous operator of the solver
        const volTensorField gradU(fvc::grad(U));
        volVectorField visc
        (
            IOobject("visc", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            mesh, dimensionedVector(dimForce/dimVolume, Zero)
        );
        // the two parts of the viscous operator (item 60): the Laplacian part and the transpose part
        volVectorField viscLap("viscLap", visc);
        volVectorField viscT("viscT", visc);
        if (viscous == "levelSet")
        {
            surfaceScalarField muf(readSurf("muf"));
            const surfaceTensorField gradUTf(dev2(T(fvc::interpolate(gradU))));
            viscLap = fvc::laplacian(muf, U);
            viscT = fvc::div(muf*(mesh.Sf() & gradUTf));
        }
        else
        {
            viscLap = fvc::laplacian(fvc::interpolate(mu), U);
            viscT = fvc::div(mesh.Sf() & fvc::interpolate(mu*dev2(T(gradU))));
        }
        visc = viscLap + viscT;
        const volSymmTensorField D(symm(gradU));

        scalar Ek = 0, Es = 0, Pconv = 0, Pmass = 0, Ppress = 0, Pvisc = 0, Phi = 0, Psigma = 0;
        const volVectorField gradAlpha(fvc::grad(alpha));
        forAll(V, c)
        {
            const vector& u = U[c];
            Ek += 0.5*rho[c]*magSqrU[c]*V[c];
            Es += mag(gradAlpha[c])*V[c];
            Pconv -= ((u & convU[c]) - 0.5*magSqrU[c]*divRhoPhi[c])*V[c];
            Pmass -= 0.5*magSqrU[c]*(drhodt[c] + divRhoPhi[c])*V[c];
            Ppress -= (u & gradP[c])*V[c];
            Pvisc += (u & visc[c])*V[c];
            Phi += 2*mu[c]*(D[c] && D[c])*V[c];
            Psigma += (u & fSigma[c])*V[c];
        }
        Es *= sigma;
        reduce(Ek, sumOp<scalar>()); reduce(Es, sumOp<scalar>());
        reduce(Pconv, sumOp<scalar>()); reduce(Pmass, sumOp<scalar>());
        reduce(Ppress, sumOp<scalar>()); reduce(Pvisc, sumOp<scalar>());
        reduce(Phi, sumOp<scalar>()); reduce(Psigma, sumOp<scalar>());
        // ---- the face-flux split and the curvature moments (item 50)
        const surfaceVectorField UfVec(fvc::interpolate(U));
        const surfaceVectorField& Sf = mesh.Sf();
        const surfaceScalarField& magSf = mesh.magSf();
        const surfaceVectorField& Cf = mesh.Cf();
        const volVectorField& C = mesh.C();

        scalar Vw = 0; vector xw(Zero);
        forAll(V, c) { Vw += alphaC[c]*V[c]; xw += alphaC[c]*V[c]*C[c]; }
        reduce(Vw, sumOp<scalar>()); reduce(xw, sumOp<vector>());
        const vector xc(xw/Vw);
        scalar Q20 = 0;
        forAll(V, c)
        {
            const vector r(C[c] - xc);
            const scalar mu = (r & axis);
            Q20 += alphaC[c]*V[c]*0.5*(3*mu*mu - magSqr(r));
        }
        reduce(Q20, sumOp<scalar>());

        // regions: W water (alpha >= 0.99), I interface cells, A1 air within 1.3 R of the centroid, A2 air beyond
        const scalar Req = Foam::cbrt(3*Vw/(4*constant::mathematical::pi));
        FixedList<scalar, 4> PhiR(Zero), EkR(Zero), PvR(Zero), PvLapR(Zero), PvTR(Zero);
        forAll(V, c)
        {
            label rg = 1;
            if (alphaC[c] >= 0.99) { rg = 0; }
            else if (alphaC[c] <= 0.01) { rg = (mag(C[c] - xc) < 1.3*Req) ? 2 : 3; }
            PhiR[rg] += 2*mu[c]*(D[c] && D[c])*V[c];
            EkR[rg] += 0.5*rho[c]*magSqrU[c]*V[c];
            PvR[rg] += (U[c] & visc[c])*V[c];
            PvLapR[rg] += (U[c] & viscLap[c])*V[c];
            PvTR[rg] += (U[c] & viscT[c])*V[c];
        }
        forAll(PhiR, i)
        {
            reduce(PhiR[i], sumOp<scalar>()); reduce(EkR[i], sumOp<scalar>()); reduce(PvR[i], sumOp<scalar>());
            reduce(PvLapR[i], sumOp<scalar>()); reduce(PvTR[i], sumOp<scalar>());
        }

        scalar PsF = 0, PsI = 0, PpF = 0, PpI = 0;
        symmTensor M(Zero); vector bk(Zero), bu(Zero);
        DynamicList<scalar> fW, fP2, fP4, fK, fPow, fDA, fPhi;
        DynamicList<vector> fX, fNf, fU;
        label nIf = 0;
        // one face: w = 1 (internal) or 1/2 (a coupled face, held by both ranks)
        auto face = [&]
        (
            const scalar w, const scalar kf, const scalar phif, const vector& uf, const vector& sf,
            const scalar msf, const vector& x, const scalar dAlpha, const scalar dP
        )
        {
            const scalar ufS = (uf & sf);
            PsF += w*sigma*kf*phif*dAlpha;
            PsI += w*sigma*kf*ufS*dAlpha;
            PpF -= w*phif*dP;
            PpI -= w*ufS*dP;
            if (mag(dAlpha) < 1e-6) { return; }
            const vector r(x - xc);
            const scalar rm = mag(r);
            const scalar mu = (r & axis)/rm;
            const scalar P2 = 0.5*(3*mu*mu - 1);
            const scalar P4 = 0.125*(35*sqr(sqr(mu)) - 30*mu*mu + 3);
            const scalar wt = w*mag(dAlpha)*msf;
            const vector b(1, P2, P4);
            M += wt*sqr(b);
            bk += wt*kf*b;
            bu += wt*((uf & r)/rm)*b;
            fW.append(wt); fP2.append(P2); fP4.append(P4); fK.append(kf);
            fPow.append(w*sigma*phif*dAlpha);
            fX.append(r); fNf.append(sf/msf); fU.append(uf); fDA.append(dAlpha); fPhi.append(phif);
            if (w > 0.75) { ++nIf; }
        };
        {
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            forAll(own, f)
            {
                face(1, kappaf[f], phi[f], UfVec[f], Sf[f], magSf[f], Cf[f],
                     alpha[nei[f]] - alpha[own[f]], p_rgh[nei[f]] - p_rgh[own[f]]);
            }
            forAll(mesh.boundary(), pi)
            {
                const fvPatch& pp = mesh.boundary()[pi];
                if (!pp.coupled()) { continue; }
                const scalarField aP(alpha.boundaryField()[pi].patchInternalField());
                const scalarField aN(alpha.boundaryField()[pi].patchNeighbourField());
                const scalarField pP(p_rgh.boundaryField()[pi].patchInternalField());
                const scalarField pN(p_rgh.boundaryField()[pi].patchNeighbourField());
                forAll(pp, i)
                {
                    face(0.5, kappaf.boundaryField()[pi][i], phi.boundaryField()[pi][i],
                         UfVec.boundaryField()[pi][i], Sf.boundaryField()[pi][i],
                         magSf.boundaryField()[pi][i], Cf.boundaryField()[pi][i],
                         aN[i] - aP[i], pN[i] - pP[i]);
                }
            }
        }
        reduce(PsF, sumOp<scalar>()); reduce(PsI, sumOp<scalar>());
        reduce(PpF, sumOp<scalar>()); reduce(PpI, sumOp<scalar>());
        reduce(M, sumOp<symmTensor>()); reduce(bk, sumOp<vector>()); reduce(bu, sumOp<vector>());
        reduce(nIf, sumOp<label>());
        const symmTensor Minv(inv(M));
        const vector kFit(Minv & bk);
        const vector uFit(Minv & bu);
        scalar PsS = 0, kVar = 0, wSum = 0;
        forAll(fW, i)
        {
            const scalar kHat = kFit.x() + kFit.y()*fP2[i] + kFit.z()*fP4[i];
            PsS += kHat*fPow[i];
            kVar += fW[i]*sqr(fK[i] - kHat);
            wSum += fW[i];
        }
        reduce(PsS, sumOp<scalar>()); reduce(kVar, sumOp<scalar>()); reduce(wSum, sumOp<scalar>());
        const scalar kRms = Foam::sqrt(kVar/max(wSum, VSMALL));

        // ---- the exact curvature of the fitted ellipsoid (item 52)
        {
            symmTensor I2(Zero);
            forAll(V, c) { I2 += alphaC[c]*V[c]*sqr(C[c] - xc); }
            reduce(I2, sumOp<symmTensor>());
            I2 /= Vw;
            // the principal frame is the frame of the mode axis (the case is symmetric about it; the eigenvectors
            // of a nearly spherical tensor are not defined, and eigenVectors() stops there)
            const vector e1(axis);
            const vector e2(normalised((mag(e1.y()) < 0.9 ? vector(0, 1, 0) : vector(1, 0, 0)) - e1*(mag(e1.y()) < 0.9 ? e1.y() : e1.x())));
            const vector e3(e1 ^ e2);
            const tensor E(e1, e2, e3);                     // rows: the principal directions
            const vector lam((e1 & (I2 & e1)), (e2 & (I2 & e2)), (e3 & (I2 & e3)));
            const vector ax(Foam::sqrt(5*lam.x()), Foam::sqrt(5*lam.y()), Foam::sqrt(5*lam.z()));
            const vector a2(sqr(ax.x()), sqr(ax.y()), sqr(ax.z()));
            const scalar sg = sign(kFit.x());

            // sums: 0 w, 1 w dk, 2 w dk^2, 3 power of dk
            const label nB = 4 + 5 + 2 + 4 + 4;
            List<FixedList<scalar, 4>> B(nB, FixedList<scalar, 4>(Zero));
            scalar wS = 0, kEllS = 0, dkS = 0, dk2S = 0, Pex = 0, Perr = 0, dist2 = 0;
            symmTensor Me(Zero); vector be(Zero);
            DynamicList<scalar> eDk;
            autoPtr<OFstream> osF;
            if (dumpEvery > 0 && (k % dumpEvery) == 0)
            {
                osF.reset(new OFstream(runTime.globalPath()/"kappaFaces"
                    /("faces_" + runTime.timeName() + "_p" + Foam::name(Pstream::myProcNo()) + ".csv")));
                osF().precision(9);
                if (Pstream::master())
                {
                    osF() << "x,y,z,nfx,nfy,nfz,nx,ny,nz,kf,kEll,dAlpha,phi,un,dist,w" << nl;
                }
            }
            forAll(fW, i)
            {
                const vector y(E & fX[i]);
                // closest point on the ellipsoid: x_j = a_j^2 y_j/(a_j^2 + t), sum (a_j y_j/(a_j^2 + t))^2 = 1
                scalar t = 0;
                for (label it = 0; it < 30; ++it)
                {
                    scalar g = -1, dg = 0;
                    for (direction j = 0; j < 3; ++j)
                    {
                        const scalar q = a2[j] + t;
                        g += a2[j]*sqr(y[j])/sqr(q);
                        dg -= 2*a2[j]*sqr(y[j])/(q*sqr(q));
                    }
                    const scalar dt = -g/dg;
                    t += dt;
                    if (mag(dt) < 1e-14*a2.x()) { break; }
                }
                vector x(Zero), gF(Zero), HgF(Zero);
                scalar trH = 0;
                for (direction j = 0; j < 3; ++j)
                {
                    x[j] = a2[j]*y[j]/(a2[j] + t);
                    gF[j] = 2*x[j]/a2[j];
                    HgF[j] = 2*gF[j]/a2[j];
                    trH += 2/a2[j];
                }
                const scalar mg = mag(gF);
                const scalar kEll = (sqr(mg)*trH - (gF & HgF))/(mg*sqr(mg));
                const vector n((E.T() & gF)/mg);
                const scalar dist = ((y - x) & gF)/mg;       // > 0 outside
                const scalar dk = sg*fK[i] - kEll;
                const scalar nn = mag(n & fNf[i]);
                const scalar un = (fU[i] & n);
                const scalar pe = sg*fPow[i]*dk;
                const scalar wt = fW[i];
                wS += wt; kEllS += wt*kEll; dkS += wt*dk; dk2S += wt*sqr(dk);
                Pex += sg*fPow[i]*kEll; Perr += pe; dist2 += wt*sqr(dist);
                const vector b(1, fP2[i], fP4[i]);
                Me += wt*sqr(b); be += wt*dk*b;
                eDk.append(dk);
                const scalar muA = mag((fX[i] & axis)/mag(fX[i]));
                const label bins[5] =
                {
                    min(label(4*nn), label(3)),
                    4 + min(label(5*muA), label(4)),
                    9 + (un > 0 ? 0 : 1),
                    11 + min(label(4*mag(fDA[i])), label(3)),
                    15 + min(label(max(scalar(0), (dist/Foam::cbrt(V[0]) + 1)*2)), label(3))
                };
                for (const label bi : bins)
                {
                    B[bi][0] += wt; B[bi][1] += wt*dk; B[bi][2] += wt*sqr(dk); B[bi][3] += pe;
                }
                if (osF)
                {
                    osF() << fX[i].x() << ',' << fX[i].y() << ',' << fX[i].z() << ','
                        << fNf[i].x() << ',' << fNf[i].y() << ',' << fNf[i].z() << ','
                        << n.x() << ',' << n.y() << ',' << n.z() << ','
                        << sg*fK[i] << ',' << kEll << ',' << fDA[i] << ',' << fPhi[i] << ',' << un << ','
                        << dist << ',' << wt << nl;
                }
            }
            reduce(wS, sumOp<scalar>()); reduce(kEllS, sumOp<scalar>()); reduce(dkS, sumOp<scalar>());
            reduce(dk2S, sumOp<scalar>()); reduce(Pex, sumOp<scalar>()); reduce(Perr, sumOp<scalar>());
            reduce(dist2, sumOp<scalar>());
            reduce(Me, sumOp<symmTensor>()); reduce(be, sumOp<vector>());
            const vector dFit(inv(Me) & be);
            scalar PerrSm = 0;
            forAll(fW, i)
            {
                PerrSm += sg*fPow[i]*(dFit.x() + dFit.y()*fP2[i] + dFit.z()*fP4[i]);
            }
            reduce(PerrSm, sumOp<scalar>());
            forAll(B, bi) { forAll(B[bi], j) { reduce(B[bi][j], sumOp<scalar>()); } }
            if (osE)
            {
                osE() << runTime.value() << ',' << ax.x() << ',' << ax.y() << ',' << ax.z() << ',' << wS << ','
                    << kEllS/wS << ',' << dkS/wS << ',' << Foam::sqrt(dk2S/wS) << ','
                    << dFit.x() << ',' << dFit.y() << ',' << dFit.z() << ',' << Pex << ',' << Perr << ','
                    << PerrSm << ',' << Foam::sqrt(dist2/wS);
                forAll(B, bi)
                {
                    const scalar wb = max(B[bi][0], VSMALL);
                    osE() << ',' << B[bi][0] << ',' << B[bi][1]/wb << ',' << Foam::sqrt(B[bi][2]/wb) << ',' << B[bi][3];
                }
                osE() << nl;
            }
        }

        if (os)
        {
            os() << runTime.value() << ',' << Ek << ',' << Es << ',' << Pconv << ','
                << Pmass << ',' << Ppress << ',' << Pvisc << ',' << Phi << ','
                << Psigma << ',' << PsF << ',' << PsI << ',' << PpF << ',' << PpI << ','
                << PsS << ',' << Vw << ',' << xc.x() << ',' << xc.y() << ',' << xc.z() << ','
                << Q20 << ',' << nIf << ',' << kFit.x() << ',' << kFit.y() << ',' << kFit.z() << ','
                << kRms << ',' << uFit.x() << ',' << uFit.y() << ',' << uFit.z();
            forAll(PhiR, i) { os() << ',' << PhiR[i]; }
            forAll(EkR, i) { os() << ',' << EkR[i]; }
            forAll(PvR, i) { os() << ',' << PvR[i]; }
            forAll(PvLapR, i) { os() << ',' << PvLapR[i]; }
            forAll(PvTR, i) { os() << ',' << PvTR[i]; }
            os() << nl;
        }
        Info<< "t = " << runTime.timeName() << "  Ek " << Ek << "  Psigma " << Psigma
            << "  Pvisc " << Pvisc << nl;
    }

    Info<< nl << "End" << nl << endl;
    return 0;
}
