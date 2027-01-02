/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Application
    leiaTestContactLineTransport

Description
    Transport of a contact line by a prescribed velocity, without forces
    (STATUS 11.59 item 38, step 2). The level set starts as the quadratic of a
    circular cylinder (axis y) that cuts the wall patch "bottom" (z = 0).

    flow pamm       v = (v0 + c1 x + c2 z, 0, -c1 z), v0 = -0.2, c1 = 0.1,
                    c2 = -2, R = 0.4, 30 degrees, T = 3. Fricke, Maric, Bothe,
                    PAMM 19 (2019) e201900476, equations (6) and (7).
    flow oscillating  v = cos(pi t) (c1 x + c2 z, 0, -c1 z), c1 = 0.5, c2 = 0.2,
                    R = 0.5, arccos(0.1) = 84.26 degrees, T = 10. Fullana et al.,
                    J. Fluid Mech. 1033 (2026) A2, equation (3.11).
    flow vortex     v = 0.1 (-sin(pi x) cos(pi z), 0, cos(pi x) sin(pi z)) in the
                    unit square, R = 0.2 at x = 0.4, 90 degrees, T = 3: nonlinear,
                    tangential to all walls.

    REFERENCE. psi is constant along the characteristics. All three flows are
    v0(x) g(t); a point is carried back along v0 by s = int g dt (classical RK4,
    steps of at most 0.005) and psi_0 is evaluated there. The exact angle and
    curvature at a point come from central differences of this exact psi. For
    the two linear flows the exact angle at the left contact point is compared
    with equation (7): a check of the reference.

    OUTPUT. L2 errors over all steps and all points of the contact line: the
    position (distance along the wall) and the angle (degrees); L2 error of the
    curvature over the cut cells of the wall layer at 50 instants, relative to
    1/R. One line "RESULT" at the end. The exit code is 1 if the reference
    check fails or the contact line is lost.

    EXTENSION. With an entry levelSet.velocityExtension of a model that acts on
    the trace, the step is that of the two-phase solver with two outer
    iterations: psi^n is advected, the phase indicator and the flux of the new
    time are set, and psi^n is advected again. Only the velocity ON the
    interface moves the interface, so the reference stays the same.

    The patch "open" (pamm, oscillating) gets the exact psi as inflow data.

Usage
    leiaTestContactLineTransport -flow <pamm|oscillating|vortex> -CFL <c>

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "IStringStream.H"
#include "slAdvection.H"
#include "slReconstruction.H"
#include "unitConversion.H"
#include "wallContactLine.H"
#include "velocityExtension.H"
#include "phaseIndicator.H"
#include "narrowBand.H"
#include <functional>

int main(int argc, char *argv[])
{
    argList::addOption("flow", "word", "pamm | oscillating | oscillating90 | vortex");
    argList::addOption("CFL", "number", "largest |v| dt/h (default 0.5)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const word flow = args.get<word>("flow");
    const scalar CFL = args.getOrDefault<scalar>("CFL", 0.5);
    const scalar pi = constant::mathematical::pi;

    scalar v0 = 0, c1 = 0, c2 = 0, R = 0, angle0 = 0, xc = 0, T = 0;
    std::function<vector(const vector&)> vel;
    std::function<scalar(scalar)> g = [](scalar) { return scalar(1); };
    std::function<scalar(scalar)> S = [](scalar t) { return t; };
    const bool linear = flow != "vortex";
    if (flow == "pamm")
    {
        v0 = -0.2; c1 = 0.1; c2 = -2; R = 0.4; angle0 = 30; xc = 0; T = 3;
    }
    else if (flow == "oscillating" || flow == "oscillating90")
    {
        c1 = 0.5; c2 = 0.2; R = 0.5; angle0 = radToDeg(Foam::acos(0.1)); xc = 0; T = 10;
        if (flow == "oscillating90") { c2 = 0; angle0 = 90; }   // the angle stays 90
        g = [pi](scalar t) { return Foam::cos(pi*t); };
        S = [pi](scalar t) { return Foam::sin(pi*t)/pi; };
    }
    else if (flow == "vortex")
    {
        R = 0.2; angle0 = 90; xc = 0.4; T = 3;
    }
    else { FatalErrorInFunction << "unknown flow " << flow << exit(FatalError); }
    if (linear)
    {
        vel = [=](const vector& x)
        {
            return vector(v0 + c1*x.x() + c2*x.z(), 0, -c1*x.z());
        };
    }
    else
    {
        vel = [pi](const vector& x)
        {
            return 0.1*vector
            (
                -Foam::sin(pi*x.x())*Foam::cos(pi*x.z()), 0,
                 Foam::cos(pi*x.x())*Foam::sin(pi*x.z())
            );
        };
    }

    const scalar zc = -R*Foam::cos(degToRad(angle0));
    auto exact = [&](point x, const scalar s)
    {
        const label n = max(label(1), label(std::ceil(mag(s)/0.005)));
        const scalar ds = -s/n;
        for (label i = 0; i < n; ++i)
        {
            const vector k1 = vel(x), k2 = vel(x + 0.5*ds*k1);
            const vector k3 = vel(x + 0.5*ds*k2), k4 = vel(x + ds*k3);
            x += ds/6*(k1 + 2*k2 + 2*k3 + k4);
        }
        return (sqr(x.x() - xc) + sqr(x.z() - zc) - R*R)/(2*R);
    };
    auto gradient = [&](const point& x, const scalar s)
    {
        const scalar e = 1e-4*R;
        const vector ex(e, 0, 0), ez(0, 0, e);
        return vector
        (
            (exact(x + ex, s) - exact(x - ex, s))/(2*e), 0,
            (exact(x + ez, s) - exact(x - ez, s))/(2*e)
        );
    };
    auto curvature = [&](const point& x, const scalar s)
    {
        const scalar e = 2e-3*R;
        const vector ex(e, 0, 0), ez(0, 0, e);
        const scalar p = exact(x, s);
        const scalar xx = (exact(x + ex, s) - 2*p + exact(x - ex, s))/(e*e);
        const scalar zz = (exact(x + ez, s) - 2*p + exact(x - ez, s))/(e*e);
        const scalar xz =
            (
                exact(x + ex + ez, s) - exact(x + ex - ez, s)
              - exact(x - ex + ez, s) + exact(x - ex - ez, s)
            )/(4*e*e);
        const vector G = gradient(x, s);
        return
            (xx*sqr(G.z()) - 2*xz*G.x()*G.z() + zz*sqr(G.x()))
           /pow3(mag(G));
    };

    bool referenceOk = true;
    if (linear)
    {
        scalar worst = 0;
        for (label i = 1; i <= 10; ++i)
        {
            const scalar s = S(0.1*i*T + (flow.starts_with("oscillating") ? 0.05*T : 0));
            const scalar x1 =
                (xc - R*Foam::sin(degToRad(angle0)))*Foam::exp(c1*s)
              + v0/c1*(Foam::exp(c1*s) - 1);
            const scalar formula = 90 + radToDeg
            (
                Foam::atan
                (
                   -Foam::exp(2*c1*s)/Foam::tan(degToRad(angle0))
                  - c2*(Foam::exp(2*c1*s) - 1)/(2*c1)
                )
            );
            const vector G = gradient(point(x1, 0, 0), s);
            worst = max(worst, mag(radToDeg(Foam::acos(G.z()/mag(G))) - formula));
        }
        referenceOk = worst < 1e-4;
        Info<< "reference against equation (7), largest difference in degrees "
            << worst << (referenceOk ? " PASS" : " FAIL") << endl;
    }

    const label wall = mesh.boundaryMesh().findPatchID("bottom");
    const label open = mesh.boundaryMesh().findPatchID("open");
    if (wall < 0) { FatalErrorInFunction << "no patch bottom" << exit(FatalError); }
    const scalar h = Foam::cbrt(gMin(mesh.V()));

    volVectorField U0
    (
        IOobject("U0", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedVector(dimVelocity, Zero),
        fixedValueFvPatchVectorField::typeName
    );
    forAll(U0, c) { U0.primitiveFieldRef()[c] = vel(mesh.C()[c]); }
    forAll(mesh.boundary(), p)
    {
        fvPatchVectorField& pU = U0.boundaryFieldRef()[p];
        if (pU.coupled()) { continue; }
        const vectorField& Cf = mesh.boundary()[p].Cf();
        vectorField v(Cf.size());
        forAll(v, i) { v[i] = vel(Cf[i]); }
        pU == v;
    }
    U0.correctBoundaryConditions();
    volVectorField U("U", U0), Uold("Uold", U0);
    // from the exact face values: no flux through a wall to round-off
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        fvc::flux(U0)
    );

    wordList types(mesh.boundary().size(), zeroGradientFvPatchScalarField::typeName);
    if (open >= 0) { types[open] = fixedValueFvPatchScalarField::typeName; }
    forAll(types, p)
    {
        if (mesh.boundary()[p].coupled()) { types[p] = mesh.boundary()[p].type(); }
    }
    volScalarField psi
    (
        IOobject("psi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar(dimLength, Zero), types
    );
    {
        const dictionary d
        (
            IStringStream("type interiorQuadraticLevelSet; value uniform 0;")()
        );
        psi.boundaryFieldRef().set
        (
            wall, fvPatchScalarField::New(mesh.boundary()[wall], psi.internalField(), d)
        );
    }
    auto setOpen = [&](const scalar s)
    {
        if (open < 0) { return; }
        const vectorField& Cf = mesh.boundary()[open].Cf();
        scalarField v(Cf.size());
        forAll(v, i) { v[i] = exact(Cf[i], s); }
        psi.boundaryFieldRef()[open] == v;
    };
    forAll(psi, c) { psi.primitiveFieldRef()[c] = exact(mesh.C()[c], 0); }
    setOpen(0);
    psi.correctBoundaryConditions();

    const scalar Umax = gMax(mag(U0.primitiveField())());
    const label nSteps = label(std::ceil(T*Umax/(CFL*h)));
    runTime.setDeltaT(T/nSteps, false);
    runTime.setEndTime(T);
    Info<< "flow " << flow << ", R/h " << R/h << ", " << nSteps
        << " steps, largest Courant number " << Umax*T/nSteps/h << endl;

    autoPtr<slAdvection> slAdv(slAdvection::New(mesh));
    autoPtr<slReconstruction> fit
    (
        slReconstruction::New(mesh, word("cubicLatticeHessianConvex"))
    );

    // what the samplers of the extension read
    IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties", runTime.constant(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE
        )
    );
    transportProperties.add("phases", wordList({"water", "air"}));
    autoPtr<velocityExtension> ext(velocityExtension::New(mesh));
    const bool extends = ext->actsOnTrace();
    const surfaceScalarField phi0("phi0", phi);
    volScalarField alpha
    (
        IOobject("alpha.water", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar(dimless, Zero), zeroGradientFvPatchScalarField::typeName
    );
    autoPtr<narrowBand> band(narrowBand::New(mesh, psi));
    autoPtr<phaseIndicator> indicator(phaseIndicator::New(mesh));
    auto setAlpha = [&]()
    {
        band->calc();
        indicator->calcPhaseIndicator(alpha, psi);
        alpha.correctBoundaryConditions();
    };
    if (extends) { setAlpha(); }

    scalar sumX = 0, sumA = 0, sumK = 0;
    label nA = 0, nK = 0, nLost = 0;
    bool lineLost = false;
    for (label n = 1; n <= nSteps; ++n)
    {
        const scalar tOld = T*(n - 1)/nSteps, t = T*n/nSteps, s = S(t);
        ++runTime;
        psi.oldTime();
        Uold == g(tOld)*U0;
        U == g(t)*U0;
        setOpen(s);
        if (!extends) { slAdv->advect(psi, U, Uold); }
        else
        {
            const volScalarField psiN("psiN", psi);
            slAdv->storeOldLevel();
            for (label pass = 0; pass < 2; ++pass)
            {
                if (pass)
                {
                    psi.correctBoundaryConditions();
                    setAlpha();
                    ext->newLevelSet(psi);
                    psi == psiN;
                    slAdv->restoreOldLevel();
                }
                phi == (pass ? g(t) : g(tOld))*phi0;
                tmp<volVectorField> tNew, tOldU;
                ext->extendTrace(psi, U, Uold, tNew, tOldU);
                slAdv->advect(psi, tNew(), tOldU());
            }
            psi.correctBoundaryConditions();
            setAlpha();
        }
        psi.correctBoundaryConditions();

        // every rank holds the whole line: no reduction
        const wallContactLine line(mesh.boundary()[wall], psi.primitiveField());
        if (!line.size()) { lineLost = true; break; }
        scalar mean = 0, meanExact = 0;
        for (label k = 0; k < line.size(); ++k)
        {
            const point x = line.position(k);
            const vector G = gradient(x, s);
            const scalar a = radToDeg(Foam::acos(line.cosAngle(k)));
            const scalar aE = radToDeg(Foam::acos(G.z()/mag(G)));
            sumX += sqr(exact(x, s)/G.x());
            sumA += sqr(a - aE);
            mean += a/line.size();
            meanExact += aE/line.size();
            ++nA;
        }

        if (n % max(label(1), nSteps/50) == 0)
        {
            fit->update(psi);
            forAll(psi, c)
            {
                const point& x = mesh.C()[c];
                if (x.z() > h || mag(psi[c]) > 2*h) { continue; }
                point y(x);
                for (label i = 0; i < 6; ++i)
                {
                    const vector G = gradient(y, s);
                    y -= exact(y, s)*G/magSqr(G);
                }
                // cut cells of the wall layer with the nearby interface inside
                if (mag(y - x) > 0.5*h || y.z() < 0) { continue; }
                bool ok = false;
                const scalar k = fit->curvatureAtFootPoint(c, x, ok);
                if (!ok) { ++nLost; continue; }
                sumK += sqr((k - curvature(y, s))*R);
                ++nK;
            }
            Info<< "t " << t << " mean angle " << mean << " exact " << meanExact << endl;
        }
    }
    reduce(sumK, sumOp<scalar>());
    reduce(nK, sumOp<label>());
    reduce(nLost, sumOp<label>());

    if (lineLost) { Info<< "FAILED: no contact line" << endl; return 1; }
    Info<< "RESULT " << flow << " " << slAdv->transportReconstruction().type()
        << " extension " << (extends ? ext->type() : word("none"))
        << " R/h " << R/h << " steps " << nSteps
        << " position/R " << Foam::sqrt(sumX/nA)/R
        << " angle_deg " << Foam::sqrt(sumA/nA)
        << " curvature*R " << Foam::sqrt(sumK/max(nK, label(1)))
        << " cells " << nK << " without_foot_point " << nLost << endl;
    return referenceOk ? 0 : 1;
}

// ************************************************************************* //
