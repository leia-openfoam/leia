/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Application
    leiaSetJetVelocity

Description
    The start velocity of the capillary instability of a liquid jet (Popinet,
    J. Comput. Phys. 228 (2009), section 6.5): the inviscid eigenmode of Lord
    Rayleigh for the radius R(s) = r0 (1 + eps sin(k s)).

    IN THE LIQUID. u = grad(phi), phi = B J0(i k r) sin(k s) in the paper, with
    B = -eps r0 c/(i k J1(i k r0)). With J0(i z) = I0(z) and J1(i z) = i I1(z):

        phi = B I0(k r) sin(k s),      B = eps r0 c/(k I1(k r0)),
        u_s = B k I0(k r) cos(k s),    u_r = B k I1(k r) sin(k s).

    So u_r(r0) = eps r0 c sin(k s) = dR/dt of the growing mode, with Rayleigh's
    growth rate
        c^2 = sigma/(rho r0^3) I1(k r0)/I0(k r0) k r0 (1 - k^2 r0^2).

    IN THE GAS (entry gasVelocity of system/jetVelocity).
    decaying    phi_g = -B_g K0(k r) sin(k s), B_g = eps r0 c/(k K1(k r0)):
                u_s = -B_g k K0(k r) cos(k s), u_r = B_g k K1(k r) sin(k s).
                The harmonic function that vanishes far from the jet and has the
                normal velocity of the liquid at r0: the gas flow that the jet
                itself makes. The tangential velocity jumps, as it must between
                two inviscid fluids.
    liquidMode  the function of the liquid in the whole domain, as the paper
                writes it. I1(k r) grows: for k r0 = 0.63 it is 15 times larger
                at r = 5 r0 than at the interface, and 44 times at r = 7 r0. A
                velocity of this size goes through the outflow boundary, and the
                pressure p = 0 there does not remove it. So decaying is the
                choice of the case; liquidMode is there for a comparison.

    The liquid is psi < 0 of the field psi at the start time, so the utility
    runs after leiaSetFields. Geometry: levelSet.implicitSurface of
    system/fvSolution (center, axis, radius, amplitude, waveNumber). Fluids: the
    first phase and sigma of constant/transportProperties. It writes U and
    leiaSetJetVelocity.csv with the growth rate and the divergence of the
    interpolated velocity, div(U_f . S_f), in units of c: volume-weighted L2
    and L1 in the liquid cells, in the gas cells, and apart from them in the
    cells that have a face neighbour in the other fluid (the interface).

    It sets cell values. Interpolation to the faces gives a flux that is
    divergence-free to second order in the two fluids, and not in the cells at
    the interface; the first pressure solution of the flow solver removes the
    rest. Serial or parallel.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include <cmath>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote("Start velocity of the capillary instability of a liquid jet.");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const auto dictOf = [&](const word& name, const fileName& dir)
    {
        return IOdictionary
        (
            IOobject(name, dir, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false)
        );
    };
    const IOdictionary jetDict(dictOf("jetVelocity", runTime.system()));
    const IOdictionary transport(dictOf("transportProperties", runTime.constant()));
    const dictionary& shape =
        mesh.solutionDict().subDict("levelSet").subDict("implicitSurface");

    const word gas(jetDict.get<word>("gasVelocity"));
    if (gas != "decaying" && gas != "liquidMode")
    {
        FatalIOErrorInFunction(jetDict)
            << "gasVelocity must be decaying or liquidMode, not " << gas
            << exit(FatalIOError);
    }

    const point x0(shape.get<point>("center"));
    const vector e(normalised(shape.get<vector>("axis")));
    const scalar r0 = shape.get<scalar>("radius");
    const scalar eps = shape.get<scalar>("amplitude");
    const scalar k = shape.get<scalar>("waveNumber");

    const wordList phases(transport.lookup("phases"));
    const scalar rho =
        dimensionedScalar("rho", dimDensity, transport.subDict(phases[0])).value();
    const scalar sigma =
        dimensionedScalar("sigma", dimMass/sqr(dimTime), transport).value();

    const auto I = [](const scalar n, const scalar z) { return std::cyl_bessel_i(n, z); };
    const auto K = [](const scalar n, const scalar z) { return std::cyl_bessel_k(n, z); };

    const scalar kr0 = k*r0;
    const scalar c2 = sigma/(rho*pow3(r0))*I(1, kr0)/I(0, kr0)*kr0*(1 - sqr(kr0));
    if (c2 <= 0)
    {
        FatalErrorInFunction
            << "the mode k r0 = " << kr0 << " does not grow" << exit(FatalError);
    }
    const scalar c = Foam::sqrt(c2);
    const scalar Bk = eps*r0*c/I(1, kr0);       // B k of the liquid
    const scalar Bgk = eps*r0*c/K(1, kr0);      // B_g k of the gas

    const volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );

    forAll(U, cellI)
    {
        const vector d(mesh.C()[cellI] - x0);
        const scalar s = d & e;
        const vector rv(d - s*e);
        const scalar r = mag(rv);
        const vector er(r > VSMALL ? rv/r : vector::zero);
        const scalar sn = Foam::sin(k*s), cs = Foam::cos(k*s);

        if (psi[cellI] < 0 || gas == "liquidMode")
        {
            U[cellI] = Bk*(I(0, k*r)*cs*e + I(1, k*r)*sn*er);
        }
        else
        {
            U[cellI] = Bgk*(-K(0, k*r)*cs*e + K(1, k*r)*sn*er);
        }
    }
    U.correctBoundaryConditions();
    U.write();

    // -- the divergence of the interpolated velocity, in units of c
    const surfaceScalarField phi("phi", fvc::flux(U));
    const volScalarField divPhi(fvc::div(phi));
    const scalarField divU(divPhi.primitiveField()/c);

    // the cells with a face neighbour in the other fluid
    boolList mixed(mesh.nCells(), false);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, f)
    {
        if ((psi[own[f]] < 0) != (psi[nei[f]] < 0))
        {
            mixed[own[f]] = mixed[nei[f]] = true;
        }
    }
    forAll(psi.boundaryField(), pi)
    {
        const fvPatchScalarField& pf = psi.boundaryField()[pi];
        if (!pf.coupled()) { continue; }
        const scalarField pn(pf.patchNeighbourField());
        const labelUList& fc = pf.patch().faceCells();
        forAll(fc, i)
        {
            if ((psi[fc[i]] < 0) != (pn[i] < 0)) { mixed[fc[i]] = true; }
        }
    }

    // 0 liquid, 1 gas, 2 interface
    FixedList<scalar, 3> V(Zero), L1(Zero), L2(Zero);
    forAll(divU, cellI)
    {
        const label j = mixed[cellI] ? 2 : (psi[cellI] < 0 ? 0 : 1);
        const scalar v = mesh.V()[cellI];
        V[j] += v;
        L1[j] += v*mag(divU[cellI]);
        L2[j] += v*sqr(divU[cellI]);
    }
    for (label j = 0; j < 3; ++j)
    {
        reduce(V[j], sumOp<scalar>());
        reduce(L1[j], sumOp<scalar>());
        reduce(L2[j], sumOp<scalar>());
        L1[j] /= max(V[j], VSMALL);
        L2[j] = Foam::sqrt(L2[j]/max(V[j], VSMALL));
    }

    Info<< "leiaSetJetVelocity: k r0 = " << kr0 << ", growth rate of Rayleigh c = "
        << c << ", u_r(r0) = " << eps*r0*c << ", gas " << gas << nl
        << "  div(U)/c, L2 (L1): liquid " << L2[0] << " (" << L1[0] << "), gas "
        << L2[1] << " (" << L1[1] << "), interface cells " << L2[2] << " ("
        << L1[2] << ")" << nl;
    if (Pstream::master())
    {
        OFstream os("leiaSetJetVelocity.csv");
        os.precision(10);
        os  << "K_R0,GROWTH_RATE_RAYLEIGH,U_R_AMPLITUDE,DIV_L2_LIQUID,DIV_L1_LIQUID,"
            << "DIV_L2_GAS,DIV_L1_GAS,DIV_L2_INTERFACE,DIV_L1_INTERFACE" << nl
            << kr0 << ',' << c << ',' << eps*r0*c << ',' << L2[0] << ',' << L1[0]
            << ',' << L2[1] << ',' << L1[1] << ',' << L2[2] << ',' << L1[2] << nl;
    }
    Info<< "End\n" << endl;
    return 0;
}

// ************************************************************************* //
