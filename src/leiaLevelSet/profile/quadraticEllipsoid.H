/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::quadraticEllipsoid

Description
    The QUADRATIC level set of an ellipsoid with the center c and the semi-axes
    a_1, a_2, a_3 along the coordinate axes:

        psi = (R/2) (sum_i (x_i - c_i)^2/a_i^2 - 1),   R = (a_1 a_2 a_3)^(1/3).

    R is the radius of the sphere of equal volume, so the profile has the unit
    of a length, and for a_1 = a_2 = a_3 = R it is the profile quadraticSphere,
    (|x - c|^2 - R^2)/(2 R). On the zero set |grad psi| lies between R/max(a_i)
    and R/min(a_i). It is a polynomial of degree 2 in x, also after a rigid
    motion, so the quadratic reconstruction reproduces it exactly.

    The center and the semi-axes are read from the entries `center` and `axes`
    of the dictionary levelSet.implicitSurface (the entries of the surfaces
    implicitEllipsoid and signedDistanceEllipsoid, which have the same zero
    set). The surface object itself is not used, so the surface type stays the
    one of the case (its exact curvature and its distance serve the metrics).

    The curvature and the phase indicator do not need the distance property.
    A metric of | |grad psi| - 1 | in a band does: it is not a measure of error
    for this profile.

    Selected with `profile { type quadraticEllipsoid; }` (token PROFILE).

SourceFiles
    quadraticEllipsoid.C

\*---------------------------------------------------------------------------*/

#ifndef quadraticEllipsoid_H
#define quadraticEllipsoid_H

#include "profile.H"

namespace Foam
{

class quadraticEllipsoid
:
    public profile
{
    vector center_;
    vector axes_;
    scalar radius_;

public:

    TypeName("quadraticEllipsoid");

    quadraticEllipsoid(const fvMesh& mesh, const implicitSurface& surface);

    virtual ~quadraticEllipsoid() = default;

    virtual scalar value(const vector point) const;
};

} // End namespace Foam

#endif
