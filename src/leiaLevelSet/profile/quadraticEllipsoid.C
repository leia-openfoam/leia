/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

\*---------------------------------------------------------------------------*/

#include "quadraticEllipsoid.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(quadraticEllipsoid, false);
addToRunTimeSelectionTable(profile, quadraticEllipsoid, Mesh);

quadraticEllipsoid::quadraticEllipsoid
(
    const fvMesh& mesh,
    const implicitSurface& surface
)
:
    profile(mesh, surface),
    center_(levelSetDict_.subDict("implicitSurface").get<vector>("center")),
    axes_(levelSetDict_.subDict("implicitSurface").get<vector>("axes")),
    radius_(Foam::cbrt(axes_[0]*axes_[1]*axes_[2]))
{
    if (cmptMin(axes_) <= 0)
    {
        FatalErrorInFunction
            << "levelSet.implicitSurface.axes must be positive, got " << axes_
            << exit(FatalError);
    }
}

scalar quadraticEllipsoid::value(const vector point) const
{
    scalar s = -1.0;
    for (direction i = 0; i < vector::nComponents; ++i)
    {
        s += Foam::sqr((point[i] - center_[i])/axes_[i]);
    }
    return 0.5*radius_*s;
}

} // End namespace Foam
