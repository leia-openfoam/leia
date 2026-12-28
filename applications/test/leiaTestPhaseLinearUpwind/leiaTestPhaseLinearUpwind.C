/*---------------------------------------------------------------------------*\
License
    This file is part of leia. GPL v3 or later.

Application
    leiaTestPhaseLinearUpwind

Description
    Exact-solution gate of the convection scheme phaseLinearUpwind (STATUS.md
    11.49 item 136). Exit code 1 on a failure.

    1. ONE PHASE, a random velocity: equal to linearUpwind, bit by bit.
    2. TWO PHASES, a plane interface on cell faces, a linear velocity in each
       phase with a jump of the gradient (water and air): the face value of the
       upwind side is exact to round-off on every face. linearUpwind is not.
    3. TWO PHASES, tilted planes that cut the cells: mass-weighted mean
       velocities in the cells and on the faces, the test of
       workflow/scripts/phase_gradient_face_value.py in 3D. The error of
       phaseLinearUpwind is below those of upwind and of linearUpwind.

    The numbers of a parallel run must equal those of a serial run.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "upwind.H"

using namespace Foam;

// A convecting flux of both signs that is one field on all decompositions
tmp<surfaceScalarField> testFlux(const fvMesh& mesh)
{
    const auto f = [](const vector& x)
    {
        return vector
        (
            ::sin(37*x.y() + 11*x.z() + 1), ::sin(41*x.x() + 7*x.z() + 2),
            ::sin(43*x.y() + 5*x.x() + 3)
        );
    };
    auto tphi = tmp<surfaceScalarField>::New
    (
        IOobject("testFlux", mesh.time().timeName(), mesh),
        mesh, dimensionedScalar(dimless, Zero)
    );
    surfaceScalarField& phi = tphi.ref();
    forAll(phi, i) phi[i] = f(mesh.Cf()[i]) & mesh.Sf()[i];
    forAll(phi.boundaryField(), p)
    {
        const vectorField& c = mesh.Cf().boundaryField()[p];
        const vectorField& s = mesh.Sf().boundaryField()[p];
        forAll(c, i) phi.boundaryFieldRef()[p][i] = f(c[i]) & s[i];
    }
    return tphi;
}


tmp<surfaceVectorField> faceValue
(
    const volVectorField& U, const surfaceScalarField& phi, const char* scheme
)
{
    IStringStream is(scheme);
    return surfaceInterpolationScheme<vector>::New(U.mesh(), phi, is)()
        .interpolate(U);
}


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const char* PLU = "phaseLinearUpwind gradU alphaf";
    const char* LU = "linearUpwind gradU";
    const char* UP = "upwind";
    const scalar rho1 = 998.2, rho2 = 1.19, G1 = 1, G2 = 54.8;
    const scalar h = ::cbrt(gMax(mesh.V().field()));
    bool ok = true;

    IOdictionary transport
    (
        IOobject("transportProperties", runTime.constant(), mesh)
    );
    transport.add("phases", wordList({"water", "air"}));
    {
        dictionary d1, d2;
        d1.add("rho", rho1);
        d2.add("rho", rho2);
        transport.add("water", d1);
        transport.add("air", d2);
    }

    volScalarField alpha
    (
        IOobject("alpha.water", runTime.timeName(), mesh),
        mesh, dimensionedScalar(dimless, 1)
    );
    surfaceScalarField alphaf
    (
        IOobject("alphaf", runTime.timeName(), mesh),
        mesh, dimensionedScalar(dimless, 1)
    );
    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh),
        mesh, dimensionedVector(dimVelocity, Zero)
    );
    const surfaceScalarField phi(testFlux(mesh));
    const vectorField& C = mesh.C();

    // Sets the cells, the physical patches and the coupled patches
    const auto setU = [&](const std::function<vector(const vector&)>& u)
    {
        forAll(U, c) U[c] = u(C[c]);
        forAll(U.boundaryField(), p)
        {
            const vectorField& x = mesh.Cf().boundaryField()[p];
            if (!mesh.boundary()[p].coupled())
                forAll(x, i) U.boundaryFieldRef()[p][i] = u(x[i]);
        }
        U.correctBoundaryConditions();
    };
    // Loops over the faces with two cells; a processor face counts one half
    const auto faces = [&](const std::function
        <void(const vector& x, scalar half, label patch, label i)>& f)
    {
        forAll(mesh.owner(), i) f(mesh.Cf()[i], 1, -1, i);
        forAll(mesh.boundary(), p)
            if (mesh.boundary()[p].coupled())
                forAll(mesh.boundary()[p], i)
                    f(mesh.Cf().boundaryField()[p][i], 0.5, p, i);
    };
    const auto at = [](const auto& fld, label p, label i)
    {
        return p < 0 ? fld[i] : fld.boundaryField()[p][i];
    };

    // --- 1. one phase
    {
        setU([](const vector& x)
        {
            return vector
            (
                ::sin(91*x.x() + 77*x.y()), ::cos(83*x.y() + 57*x.z()),
                ::sin(71*x.z() + 93*x.x())
            );
        });
        const surfaceVectorField a(faceValue(U, phi, PLU));
        const surfaceVectorField b(faceValue(U, phi, LU));
        label differ = 0;
        faces([&](const vector&, scalar, label p, label i)
            { if (at(a, p, i) != at(b, p, i)) ++differ; });
        reduce(differ, sumOp<label>());
        Info<< "1. one phase: faces that differ from linearUpwind: " << differ
            << (differ ? "  FAIL" : "  PASS") << endl;
        ok = ok && !differ;
    }

    // --- 2. plane interface on the faces x = 0.5
    {
        const tensor A(0.3, -0.7, 0.2, 0.5, 0.1, 0.9, -0.4, 0.6, -0.4);
        const auto u = [&](const vector& x)
        {
            const scalar n = x.x() - 0.5;
            return vector((x & A) + (n < 0 ? G1 : G2)*n*vector(0, 1, -0.5));
        };
        setU(u);
        forAll(alpha, c) alpha[c] = (C[c].x() < 0.5);
        forAll(alpha.boundaryField(), p)
        {
            const vectorField& x = mesh.Cf().boundaryField()[p];
            if (!mesh.boundary()[p].coupled())
                forAll(x, i) alpha.boundaryFieldRef()[p][i] = (x[i].x() < 0.5);
        }
        alpha.correctBoundaryConditions();
        // On the interface: the phase of the upwind cell
        const surfaceVectorField& Sf = mesh.Sf();
        const auto af = [&](const vector& x, const vector& S, scalar f)
        {
            if (mag(x.x() - 0.5) > 1e-3*h) return scalar(x.x() < 0.5);
            return scalar(f*S.x() > 0);
        };
        forAll(alphaf, i) alphaf[i] = af(mesh.Cf()[i], Sf[i], phi[i]);
        forAll(alphaf.boundaryField(), p)
            forAll(alphaf.boundaryField()[p], i)
                alphaf.boundaryFieldRef()[p][i] = af
                (
                    mesh.Cf().boundaryField()[p][i], Sf.boundaryField()[p][i],
                    phi.boundaryField()[p][i]
                );

        for (const char* s : {UP, LU, PLU})
        {
            const surfaceVectorField v(faceValue(U, phi, s));
            scalar sum = 0, n = 0;
            faces([&](const vector& x, scalar half, label p, label i)
            {
                sum += half*magSqr(at(v, p, i) - u(x));
                n += half;
            });
            reduce(sum, sumOp<scalar>());
            reduce(n, sumOp<scalar>());
            const scalar e = ::sqrt(sum/n)/(G1*h);
            Info<< "2. interface on faces: rms error/(G1 h) of " << s << ": " << e;
            if (s == PLU)
            {
                Info<< (e < 1e-11 ? "  PASS" : "  FAIL");
                ok = ok && e < 1e-11;
            }
            Info<< endl;
        }
    }

    // --- 3. tilted planes
    {
        const label Q = 10;
        const vector t0(0.36, 0.48, 0.8);
        scalar sum[3] = {0, 0, 0}, wsum = 0;
        for (label k = 0; k < 12; ++k)
        {
            const scalar z = 2*(k + 0.5)/12 - 1, a = 2.399963*k;
            const vector n
            (
                ::sqrt(1 - z*z)*::cos(a), ::sqrt(1 - z*z)*::sin(a), z
            );
            const vector x0(0.5 + 0.013*k, 0.5 - 0.009*k, 0.5 + 0.004*k);
            vector t(t0 - (t0 & n)*n);
            t /= mag(t);

            // mass-weighted mean over the points x + e1, e2, e3 offsets
            const auto mean = [&]
                (const vector& x, const vector& ext, scalar& al, vector& um)
            {
                const scalar d = (x - x0) & n;
                if (mag(d) > 0.9*h)
                {
                    al = (d < 0);
                    um = (d < 0 ? G1 : G2)*d*t;
                    return;
                }
                scalar m = 0, mu = 0, liq = 0, cnt = 0;
                const label qx = ext.x() > 0 ? Q : 1, qy = ext.y() > 0 ? Q : 1,
                    qz = ext.z() > 0 ? Q : 1;
                for (label i = 0; i < qx; ++i)
                for (label j = 0; j < qy; ++j)
                for (label l = 0; l < qz; ++l)
                {
                    const vector o
                    (
                        ((i + 0.5)/qx - 0.5)*ext.x(),
                        ((j + 0.5)/qy - 0.5)*ext.y(),
                        ((l + 0.5)/qz - 0.5)*ext.z()
                    );
                    const scalar s = (x + o - x0) & n;
                    const scalar r = s < 0 ? rho1 : rho2;
                    m += r;
                    mu += r*(s < 0 ? G1 : G2)*s;
                    liq += (s < 0);
                    ++cnt;
                }
                al = liq/cnt;
                um = mu/m*t;
            };
            const vector cell(h, h, h);
            const auto faceExt = [&](const vector& S)
            {
                const vector e(cmptMag(S)/mag(S));
                return vector(h*(vector::one - e));
            };

            forAll(U, c) mean(C[c], cell, alpha[c], U[c]);
            surfaceVectorField exact("exact", linearInterpolate(U));
            forAll(alphaf, i)
                mean(mesh.Cf()[i], faceExt(mesh.Sf()[i]), alphaf[i], exact[i]);
            forAll(mesh.boundary(), p)
            {
                const vectorField& x = mesh.Cf().boundaryField()[p];
                forAll(x, i)
                {
                    scalar& af = alphaf.boundaryFieldRef()[p][i];
                    vector& e = exact.boundaryFieldRef()[p][i];
                    mean(x[i], faceExt(mesh.Sf().boundaryField()[p][i]), af, e);
                    if (!mesh.boundary()[p].coupled())
                    {
                        U.boundaryFieldRef()[p][i] = e;
                        alpha.boundaryFieldRef()[p][i] = af;
                    }
                }
            }
            U.correctBoundaryConditions();
            alpha.correctBoundaryConditions();

            const char* s[3] = {UP, LU, PLU};
            for (label j = 0; j < 3; ++j)
            {
                const surfaceVectorField v(faceValue(U, phi, s[j]));
                faces([&](const vector& x, scalar half, label p, label i)
                {
                    if (mag((x - x0) & n) > 1.5*h) return;
                    const scalar a = at(alphaf, p, i);
                    const scalar r = half*(a*rho1 + (1 - a)*rho2);
                    sum[j] += r*magSqr(at(v, p, i) - at(exact, p, i));
                    if (j == 0) wsum += r;
                });
            }
        }
        reduce(wsum, sumOp<scalar>());
        for (scalar& x : sum)
        {
            reduce(x, sumOp<scalar>());
            x = ::sqrt(x/wsum)/(G1*h);
        }
        const bool pass = sum[2] < sum[0] && sum[2] < sum[1];
        Info<< "3. tilted planes: rms error/(G1 h): upwind " << sum[0]
            << ", linearUpwind " << sum[1] << ", phaseLinearUpwind " << sum[2]
            << (pass ? "  PASS" : "  FAIL") << endl;
        ok = ok && pass;
    }

    Info<< (ok ? "PASS" : "FAIL") << nl << endl;
    return ok ? 0 : 1;
}
