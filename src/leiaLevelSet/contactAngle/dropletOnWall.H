/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::functionObjects::dropletOnWall

Description
    The state of a droplet on one wall patch and the wall shear stress
    (STATUS 11.59 items 38 and 39). Reads only, changes no field.

    dropletOnWall.csv, one row per execution:
      TIME, POINTS                 points of the contact line (wallContactLine)
      RADIUS_MEAN, _MIN, _MAX      distance of the points from their mean [m]
      ANGLE_MEAN, _MIN, _MAX       free contact angle [degrees]
      HEIGHT                       largest distance of the interface from the
                                   wall, linear between two cells along the wall
                                   normal: second order [m]
      LIQUID_VOLUME                sum of alpha V [m3]
      WETTED_AREA                  [m2]
      FORCE_RADIAL                 integral of tau.e_r over the wetted area [N]
      FORCE_MAGNITUDE              integral of |tau| over the wetted area [N]
      FORCE_MAGNITUDE_WALL         integral of |tau| over the whole patch [N]
      WALL_SPEED_MAX               largest wall velocity [m/s]

    The viscous stress of the fluid on the wall is the one of the momentum
    equation: tau = muf (v_c - v_wall)_t D, D the inverse distance of the cell
    centre from the wall. A wall face that the contact line cuts counts with its
    wetted fraction, from the wall value of psi and its gradient.

    wallProfile_<time>.csv at the writeControl of this object, one row per wall face:
      R, PSI_WALL, TAU_R, SPEED_R   distance from the centre of the contact line,
                                   wall value of psi, radial stress and velocity

Usage
    \verbatim
    dropletOnWall
    {
        type    dropletOnWall;
        libs    ("libleiaCore.so");
        patch   bottom;
        psi     psi;            // optional
        alpha   alpha.water;    // optional
        muf     muf;            // optional, face viscosity [Pa s]
        writeControl writeTime; // without it a profile at every step
    }
    \endverbatim

SourceFiles
    dropletOnWall.C

\*---------------------------------------------------------------------------*/

#ifndef functionObjects_dropletOnWall_H
#define functionObjects_dropletOnWall_H

#include "fvMeshFunctionObject.H"
#include "OFstream.H"

namespace Foam
{
namespace functionObjects
{

class dropletOnWall
:
    public fvMeshFunctionObject
{
    word patchName_, psiName_, alphaName_, mufName_;

    //- On the master only.
    autoPtr<OFstream> file_;

    //- Collective.
    void evaluate(const bool profile);

public:

    TypeName("dropletOnWall");

    dropletOnWall(const word& name, const Time& runTime, const dictionary& dict);

    virtual ~dropletOnWall() = default;

    virtual bool read(const dictionary& dict);

    virtual bool execute();

    virtual bool write();
};

} // End namespace functionObjects
} // End namespace Foam

#endif
