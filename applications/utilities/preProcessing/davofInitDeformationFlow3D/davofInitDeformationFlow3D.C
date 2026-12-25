/*---------------------------------------------------------------------------*\
    leia :: davofInitDeformationFlow3D: U and phi of the 3D deformation flow at t = 0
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
    davofInitDeformationFlow3D

Description
    The twin of davofInitShearFlow3D for the case cases/davof/isoDeformation3D
    (2026-12-25). Writes the velocity U (cell centres) and the volumetric
    flux phi of the 3D deformation flow at t = 0 in the unit box,

        u =  2 sin^2(pi x) sin(2 pi y) sin(2 pi z),
        v = -sin(2 pi x) sin^2(pi y) sin(2 pi z),
        w = -sin(2 pi x) sin(2 pi y) sin^2(pi z),

    the field of R.J. LeVeque, High-resolution conservative algorithms for
    advection in incompressible flow, SIAM J. Numer. Anal. 33 (1996) 627-665,
    doi:10.1137/0733033, used for the sphere by D. Enright, R. Fedkiw,
    J. Ferziger, I. Mitchell, A hybrid particle level set method for improved
    interface capturing, J. Comput. Phys. 183 (2002) 83-116,
    doi:10.1006/jcph.2002.7166, and the field of OpenFOAM's
    functionObjects::setFlow, mode vortex3D (origin (0 0 0), no rotation).

    Without an option phi_f = U(x_f) . S_f, the flux setFlow sets. On a mesh
    of cubes its sum over the faces of a cell is zero to round-off. On any
    other mesh it is not, and the solver then carries the divergence source
    dt sum_k min(alpha_k, 1) sum_f phi_f into the volume balance.

    With -solenoidal phi_f is the circulation of the vector potential A
    around the edges of the face, U = curl A, so that sum_f phi_f = 0 to
    round-off in every cell of any mesh (every edge of a cell belongs to two
    of its faces and is traversed once in each direction). The vector
    potential is derived here (it is not taken from a publication):

        A = (1/pi) sin^2(pi x) (0, -sin(2 pi y) sin^2(pi z),
                                    sin^2(pi y) sin(2 pi z)).

    Derivation. With A_x = 0, curl A = (dA_z/dy - dA_y/dz, -dA_z/dx,
    dA_y/dx). The second and third components give A_z = -int v dx and
    A_y = int w dx, and int sin(2 pi x) dx = sin^2(pi x)/pi.
    Check of the first component: dA_z/dy - dA_y/dz = sin^2(pi x) sin(2 pi y)
    sin(2 pi z) + sin^2(pi x) sin(2 pi y) sin(2 pi z) = u. A vanishes on the
    boundary of the unit box, so the flux through every boundary face is
    zero.

    The time factor cos(pi t / T) is applied by davofAdvectorFoam to the phi
    and U written here when system/fvSolution has NO dictionary setFlow and
    its dictionary isoAdvector has the entry spirallingFlow T (T = 3 for the
    standing case): U = U0 cos(pi (t + dt/2) / T), phi likewise, the same
    half-step time at which the solver evaluates setFlow. With the dictionary
    setFlow present the solver overwrites phi in every step with
    U(x_f) . S_f and the phi written here has no effect.

    Prints the reference speed s = max over the cells of 0.5 sum_f |phi_f| /
    V_c times V_c^(1/3) and the largest |sum_f phi_f| / V_c.

    Reads U from the time directory (its boundary conditions) and writes U
    and phi there.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

// The velocity, in the association of setFlow.C (vortex3D)
void deformationField(const vectorField& X, vectorField& Uf)
{
    const scalar pi = Foam::constant::mathematical::pi;
    Uf.setSize(X.size());
    forAll(X, i)
    {
        const scalar x = X[i].x(), y = X[i].y(), z = X[i].z();
        Uf[i] = vector
        (
            2*sqr(Foam::sin(pi*x))*Foam::sin(2*pi*y)*Foam::sin(2*pi*z),
           -Foam::sin(2*pi*x)*sqr(Foam::sin(pi*y))*Foam::sin(2*pi*z),
           -Foam::sin(2*pi*x)*Foam::sin(2*pi*y)*sqr(Foam::sin(pi*z))
        );
    }
}

// The vector potential, U = curl A (see the Description)
vector deformationPotential(const point& X)
{
    const scalar pi = Foam::constant::mathematical::pi;
    const scalar x = X.x(), y = X.y(), z = X.z();
    const scalar sx2 = sqr(Foam::sin(pi*x))/pi;
    return vector
    (
        0,
       -sx2*Foam::sin(2*pi*y)*sqr(Foam::sin(pi*z)),
        sx2*sqr(Foam::sin(pi*y))*Foam::sin(2*pi*z)
    );
}

// int_a^b A . dl by the four-point Gauss-Legendre rule, evaluated from the
// lexicographically smaller end point so that the two faces of a cell that
// share the edge take the same number with opposite signs
scalar edgeCirculation(const point& a, const point& b)
{
    const bool swap =
        (b.x() < a.x())
     || (b.x() == a.x() && (b.y() < a.y() || (b.y() == a.y() && b.z() < a.z())));
    const point& p = swap ? b : a;
    const point& q = swap ? a : b;
    static const scalar xi[4] =
    {
        -0.8611363115940526, -0.3399810435848563,
         0.3399810435848563,  0.8611363115940526
    };
    static const scalar wi[4] =
    {
        0.3478548451374538, 0.6521451548625461,
        0.6521451548625461, 0.3478548451374538
    };
    const vector d = q - p;
    scalar s = 0;
    for (label k = 0; k < 4; ++k)
    {
        s += wi[k]*(deformationPotential(p + (0.5*(1 + xi[k]))*d) & d);
    }
    s *= 0.5;
    return swap ? -s : s;
}

// The flux through a face as the circulation of A about its edges (Stokes;
// the face's point order is counter-clockwise about S_f)
scalar faceCirculation(const face& f, const pointField& P)
{
    scalar c = 0;
    forAll(f, i)
    {
        c += edgeCirculation(P[f[i]], P[f[f.fcIndex(i)]]);
    }
    return c;
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write U and phi of the 3D deformation flow (LeVeque 1996) at t = 0"
    );
    argList::addBoolOption
    (
        "solenoidal",
        "phi_f as the circulation of the vector potential about the face"
        " edges (sum_f phi_f = 0 in every cell on any mesh) instead of"
        " U(x_f) . S_f"
    );
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    Info<< "Reading field U (its boundary conditions)\n" << endl;
    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    vectorField Uc;
    deformationField(mesh.C().primitiveField(), Uc);
    U.primitiveFieldRef() = Uc;
    U.correctBoundaryConditions();

    surfaceScalarField phi
    (
        IOobject
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        fvc::flux(U)
    );

    vectorField Uf;
    deformationField(mesh.Cf().primitiveField(), Uf);
    phi.primitiveFieldRef() = Uf & mesh.Sf().primitiveField();

    surfaceScalarField::Boundary& phib = phi.boundaryFieldRef();
    forAll(phib, patchi)
    {
        vectorField Ufp;
        deformationField(mesh.Cf().boundaryField()[patchi], Ufp);
        phib[patchi] = Ufp & mesh.Sf().boundaryField()[patchi];
    }

    if (args.found("solenoidal"))
    {
        // The exact flux of U = curl A through any surface spanned by the
        // face's edges. The point-wise flux U(x_f) . S_f above is kept only
        // for the difference printed here.
        const faceList& fs = mesh.faces();
        const pointField& P = mesh.points();
        scalar dMax = 0, pMax = 0;
        for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
        {
            const scalar c = faceCirculation(fs[facei], P);
            dMax = max(dMax, mag(c - phi.primitiveField()[facei]));
            pMax = max(pMax, mag(c));
            phi.primitiveFieldRef()[facei] = c;
        }
        forAll(phib, patchi)
        {
            const label start = mesh.boundaryMesh()[patchi].start();
            forAll(phib[patchi], i)
            {
                const scalar c = faceCirculation(fs[start + i], P);
                dMax = max(dMax, mag(c - phib[patchi][i]));
                pMax = max(pMax, mag(c));
                phib[patchi][i] = c;
            }
        }
        reduce(dMax, maxOp<scalar>());
        reduce(pMax, maxOp<scalar>());
        Info<< "davofInitDeformationFlow3D: -solenoidal, phi_f from the"
            << " vector potential; max |phi_f - U(x_f) . S_f| " << dMax
            << " (max |phi_f| " << pMax << ", ratio " << dMax/pMax << ")"
            << endl;
    }

    // The reference speed of the Courant number at t = 0 and the divergence
    scalar s = 0;
    scalar divMax = 0;
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    scalarField sumAbs(mesh.nCells(), Zero), sumPhi(mesh.nCells(), Zero);
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        const scalar p = phi.primitiveField()[facei];
        sumAbs[own[facei]] += mag(p); sumAbs[nei[facei]] += mag(p);
        sumPhi[own[facei]] += p; sumPhi[nei[facei]] -= p;
    }
    forAll(phib, patchi)
    {
        const label start = mesh.boundaryMesh()[patchi].start();
        forAll(phib[patchi], i)
        {
            const scalar p = phib[patchi][i];
            sumAbs[own[start + i]] += mag(p); sumPhi[own[start + i]] += p;
        }
    }
    forAll(sumAbs, celli)
    {
        const scalar V = mesh.V()[celli];
        s = max(s, 0.5*sumAbs[celli]/V*Foam::cbrt(V));
        divMax = max(divMax, mag(sumPhi[celli])/V);
    }
    reduce(s, maxOp<scalar>());
    reduce(divMax, maxOp<scalar>());

    U.write();
    phi.write();

    Info<< "davofInitDeformationFlow3D: reference speed (max over the cells"
        << " of 0.5 sum_f |phi_f| / V times V^(1/3)) " << s
        << ", max |sum_f phi_f| / V " << divMax
        << ", max |U| " << gMax(mag(U.primitiveField())) << nl
        << "End" << endl;

    return 0;
}


// ************************************************************************* //
