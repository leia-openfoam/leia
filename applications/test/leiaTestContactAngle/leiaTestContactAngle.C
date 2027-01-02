/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Application
    leiaTestContactAngle

Description
    Static exact-solution gate of the contact line on a wall, STATUS 11.59 item
    38: wallContactLine, interiorQuadraticLevelSet and contactRegionGNBC.

    psi = (|x - x0|^2 - R^2)/(2R) with x0 = (centre, centre, z_wall - R cos(t)):
    a sphere cap with the angle t on the wall patch "bottom" (normal to z).
    For t = 30 to 130 degrees:
      E1  the value of psi on every wall face is the exact one;
      E2  the curvature at the foot point (cubicLatticeHessianConvex) is 2/R in
          every cut cell, also in the layer at the wall;
      E3  the free angle at every point of the contact line is t;
      G1  GNBC with theta_e = t and fluid at rest: the wall velocity is zero;
      G2  GNBC with theta_e = 90 and lambda = eps = R/5, fluid at rest: the wall
          velocity is the exact (3.7) with v_c = 0, within 3 % of its largest
          value (the distance to the contact line is measured to its tangent);
      G3  the wall velocity has no normal component.
    C  control, not a criterion: zeroGradient for psi.

    Exits with 1 if a criterion fails.

Usage
    leiaTestContactAngle [-radius <R>] [-parallel]

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "IStringStream.H"
#include "slReconstruction.H"
#include "unitConversion.H"
#include "wallContactLine.H"

int main(int argc, char *argv[])
{
    argList::addOption("radius", "R", "radius of the sphere (default 1e-3)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar R = args.getOrDefault<scalar>("radius", 1e-3);
    const label wall = mesh.boundaryMesh().findPatchID("bottom");
    if (wall < 0) { FatalErrorInFunction << "no patch bottom" << exit(FatalError); }
    const boundBox& bb = mesh.bounds();
    const scalar h = Foam::cbrt(gMin(mesh.V()));
    const scalar zw = bb.min().z();

    // read by the stencil of the fits (stencilBoundaryFaces inflowOnly)
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar(dimVelocity*dimArea, Zero)
    );

    label nFail = 0;
    auto check = [&](const word& name, const bool ok, const scalar v)
    {
        Info<< "    " << (ok ? "PASS " : "FAIL ") << name << " " << v << endl;
        if (!ok) { ++nFail; }
    };

    // quadratic == false: zeroGradient for psi, the control
    auto run = [&](const scalar cap, const bool quadratic)
    {
        const scalar ct = Foam::cos(degToRad(cap)), st = Foam::sin(degToRad(cap));
        const point x0(bb.centre().x(), bb.centre().y(), zw - R*ct);
        auto exact = [&](const point& x) { return (magSqr(x - x0) - R*R)/(2*R); };
        volScalarField psi
        (
            IOobject("psi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            mesh, dimensionedScalar(dimLength, Zero),
            zeroGradientFvPatchScalarField::typeName
        );
        const fvPatch& wp = mesh.boundary()[wall];
        if (quadratic)
        {
            const dictionary d
            (
                IStringStream("type interiorQuadraticLevelSet; value uniform 0;")()
            );
            psi.boundaryFieldRef().set
            (
                wall, fvPatchScalarField::New(wp, psi.internalField(), d)
            );
        }
        forAll(psi, c) { psi.primitiveFieldRef()[c] = exact(mesh.C()[c]); }
        psi.correctBoundaryConditions();

        const vectorField& Cf = wp.Cf();
        scalar eValue = 0;
        forAll(Cf, i)
        {
            eValue = max(eValue, mag(psi.boundaryField()[wall][i] - exact(Cf[i]))/h);
        }
        reduce(eValue, maxOp<scalar>());

        autoPtr<slReconstruction> fit
        (
            slReconstruction::New(mesh, word("cubicLatticeHessianConvex"))
        );
        fit->update(psi);
        scalar eWall = 0, eRest = 0;
        label nWall = 0, nLost = 0;
        forAll(psi, c)
        {
            if (mag(mag(mesh.C()[c] - x0) - R) > 0.5*h) { continue; }
            bool ok = false;
            const scalar k = fit->curvatureAtFootPoint(c, mesh.C()[c], ok);
            if (!ok) { ++nLost; continue; }
            const scalar e = mag(k*R/2 - 1);
            if (mesh.C()[c].z() - zw < 0.6*h) { eWall = max(eWall, e); ++nWall; }
            else { eRest = max(eRest, e); }
        }
        reduce(nWall, sumOp<label>());
        reduce(nLost, sumOp<label>());
        reduce(eWall, maxOp<scalar>());
        reduce(eRest, maxOp<scalar>());
        if (!quadratic)
        {
            Info<< "    C  zeroGradient: wall value " << eValue
                << " h, curvature at the wall " << eWall << endl;
            return;
        }
        check("E1 wall value, largest error over h", eValue < 1e-9, eValue);
        check("E2 cut cells without a foot point", nLost == 0, nLost);
        check("E2 curvature at the wall, largest relative error", nWall > 0 && eWall < 1e-6, eWall);
        check("E2 curvature elsewhere, largest relative error", eRest < 1e-6, eRest);

        const wallContactLine line(wp, psi.primitiveField());
        scalar eAngle = 0;
        for (label k = 0; k < line.size(); ++k)
        {
            eAngle = max(eAngle, mag(radToDeg(Foam::acos(line.cosAngle(k))) - cap));
        }
        check("E3 free angle, largest error in degrees", line.size() > 0 && eAngle < 1e-6, eAngle);

        const scalar L = R/5, sigmaByEta = 2;
        for (const scalar thetaE : {cap, 90.})
        {
            volVectorField U
            (
                IOobject("Utest", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
                mesh, dimensionedVector(dimVelocity, Zero),
                zeroGradientFvPatchVectorField::typeName
            );
            dictionary d
            (
                IStringStream("type contactRegionGNBC; value uniform (0 0 0);")()
            );
            d.add("theta", thetaE);
            d.add("slipLength", L);
            d.add("contactWidth", L);
            d.add("sigmaByEta", sigmaByEta);
            U.boundaryFieldRef().set
            (
                wall, fvPatchVectorField::New(wp, U.internalField(), d)
            );
            U.correctBoundaryConditions();
            const scalar g = sigmaByEta*(Foam::cos(degToRad(thetaE)) - ct);
            const vectorField& Ub = U.boundaryField()[wall];
            const scalarField& D = wp.deltaCoeffs();
            scalar e = 0, uMax = 0, un = 0;
            forAll(Ub, i)
            {
                vector r(Cf[i] - x0);
                r.z() = 0;
                const scalar t = Foam::tanh((mag(r) - R*st)/L);
                const vector ex(g*(1 - t*t)/(1 + L*D[i])*r/max(mag(r), VSMALL));
                e = max(e, mag(Ub[i] - ex));
                uMax = max(uMax, mag(ex));
                un = max(un, mag(Ub[i].z()));
            }
            reduce(e, maxOp<scalar>());
            reduce(uMax, maxOp<scalar>());
            reduce(un, maxOp<scalar>());
            if (thetaE == cap) { check("G1 wall velocity at equilibrium over sigma/eta", e < 1e-9*sigmaByEta, e/sigmaByEta); }
            if (uMax > 1e-6) { check("G2 wall velocity, largest error over the largest value", e < 0.03*uMax, e/uMax); }
            check("G3 normal component over sigma/eta", un < 1e-12*sigmaByEta, un/sigmaByEta);
        }
    };

    for (const scalar t : {30., 50., 70., 90., 110., 130.})
    {
        Info<< "cap " << t << endl;
        run(t, true);
        run(t, false);
    }
    Info<< nl << (nFail ? "FAILED " : "PASSED ") << nFail << nl << endl;
    return nFail ? 1 : 0;
}

// ************************************************************************* //
