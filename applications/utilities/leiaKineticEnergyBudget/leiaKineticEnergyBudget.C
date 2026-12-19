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

    Reads, at every time that has them: U, p_rgh, alpha (-alpha), rho,
    rhoPhi, the face curvature (-kappaf), and muf for -viscous levelSet.
    Writes <case>/keBudget.csv (master).

Usage
    leiaKineticEnergyBudget -viscous levelSet|interFlow [-kappaf name]
        [-alpha alpha.water] [-tmax t] [-parallel]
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
        if (isFile(d/"U") && isFile(d/"rhoPhi") && isFile(d/kappafName)) { times.append(t); }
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
        os.reset(new OFstream(runTime.globalPath()/"keBudget.csv"));
        os() << "TIME,Ek,Es,Pconv,Pmass,Ppress,Pvisc,Phi,Psigma" << nl;
        os().precision(12);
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
        surfaceScalarField kappaf(readSurf(kappafName));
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
        if (viscous == "levelSet")
        {
            surfaceScalarField muf(readSurf("muf"));
            const surfaceTensorField gradUTf(dev2(T(fvc::interpolate(gradU))));
            visc = fvc::laplacian(muf, U) + fvc::div(muf*(mesh.Sf() & gradUTf));
        }
        else
        {
            visc = fvc::laplacian(fvc::interpolate(mu), U)
                 + fvc::div(mesh.Sf() & fvc::interpolate(mu*dev2(T(gradU))));
        }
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
        if (os)
        {
            os() << runTime.value() << ',' << Ek << ',' << Es << ',' << Pconv << ','
                << Pmass << ',' << Ppress << ',' << Pvisc << ',' << Phi << ','
                << Psigma << nl;
        }
        Info<< "t = " << runTime.timeName() << "  Ek " << Ek << "  Psigma " << Psigma
            << "  Pvisc " << Pvisc << nl;
    }

    Info<< nl << "End" << nl << endl;
    return 0;
}
