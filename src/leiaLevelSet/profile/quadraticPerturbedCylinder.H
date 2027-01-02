/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::quadraticPerturbedCylinder

Description
    The level set of a liquid cylinder with a sinusoidal perturbation of its
    radius, the start shape of the capillary (Rayleigh-Plateau) instability:

        R(s) = r0 (1 + eps sin(k s)),   s = (x - c) . e,
        psi  = (r^2 - R(s)^2)/(2 R(s)),

    with the point c on the axis, the unit vector e along it and r the distance
    from the axis. For eps = 0 it is the quadratic level set of a cylinder,
    (r^2 - r0^2)/(2 r0), the counterpart of quadraticSphere.

    NOT A POLYNOMIAL. In the cross-section psi is a polynomial of degree 2, so
    the quadratic reconstruction and its curvature are exact there. Along the
    axis psi depends on R(s), a sine: the reconstruction has the error of a
    quadratic fit of a smooth function. On the zero set
        psi_s = -R',    psi_ss = -R'' + R'^2/R,
    so the terms that the fit misses are of the size eps r0 k^3 h^3/6 in psi and
    eps r0 k^4 h^2/12 in psi_ss. |grad psi| = sqrt(1 + R'^2) on the zero set,
    which is 1 + O(eps^2).

    The entries are read from the dictionary levelSet.implicitSurface:

        center      (0 0 0);     // a point of the axis, s = 0 there
        axis        (1 0 0);
        radius      0.2;         // r0
        amplitude   0.02;        // eps
        waveNumber  3.14159;     // k

    The surface object itself is not used (as in quadraticEllipsoid).

    Selected with `profile { type quadraticPerturbedCylinder; }` (token PROFILE).

SourceFiles
    quadraticPerturbedCylinder.C

\*---------------------------------------------------------------------------*/

#ifndef quadraticPerturbedCylinder_H
#define quadraticPerturbedCylinder_H

#include "profile.H"

namespace Foam
{

class quadraticPerturbedCylinder
:
    public profile
{
    point center_;
    vector axis_;
    scalar radius_;
    scalar amplitude_;
    scalar waveNumber_;

public:

    TypeName("quadraticPerturbedCylinder");

    quadraticPerturbedCylinder(const fvMesh& mesh, const implicitSurface& surface);

    virtual ~quadraticPerturbedCylinder() = default;

    virtual scalar value(const vector point) const;
};

} // End namespace Foam

#endif
