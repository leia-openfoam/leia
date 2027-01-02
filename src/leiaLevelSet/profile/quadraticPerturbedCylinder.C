/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

\*---------------------------------------------------------------------------*/

#include "quadraticPerturbedCylinder.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(quadraticPerturbedCylinder, false);
addToRunTimeSelectionTable(profile, quadraticPerturbedCylinder, Mesh);

quadraticPerturbedCylinder::quadraticPerturbedCylinder
(
    const fvMesh& mesh,
    const implicitSurface& surface
)
:
    profile(mesh, surface),
    center_(levelSetDict_.subDict("implicitSurface").get<point>("center")),
    axis_(levelSetDict_.subDict("implicitSurface").get<vector>("axis")),
    radius_(levelSetDict_.subDict("implicitSurface").get<scalar>("radius")),
    amplitude_(levelSetDict_.subDict("implicitSurface").get<scalar>("amplitude")),
    waveNumber_(levelSetDict_.subDict("implicitSurface").get<scalar>("waveNumber"))
{
    if (radius_ <= 0 || mag(amplitude_) >= 1 || mag(axis_) < SMALL)
    {
        FatalErrorInFunction
            << "levelSet.implicitSurface needs radius > 0, |amplitude| < 1 and"
            << " an axis that is not zero, got " << radius_ << ", " << amplitude_
            << ", " << axis_ << exit(FatalError);
    }
    axis_ /= mag(axis_);
}

scalar quadraticPerturbedCylinder::value(const vector point) const
{
    const vector d(point - center_);
    const scalar s = d & axis_;
    const scalar R = radius_*(1 + amplitude_*Foam::sin(waveNumber_*s));
    return 0.5*(magSqr(d - s*axis_)/R - R);
}

} // End namespace Foam
