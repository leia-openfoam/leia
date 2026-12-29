/*---------------------------------------------------------------------------*\
    See the header.
\*---------------------------------------------------------------------------*/

#include "rotatingFrameVelocity.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

namespace Foam
{
    defineTypeNameAndDebug(rotatingFrameVelocity, 0);
    addToRunTimeSelectionTable(velocityModel, rotatingFrameVelocity, Mesh);
}


Foam::rotatingFrameVelocity::rotatingFrameVelocity(const fvMesh& mesh)
:
    velocityModel(mesh),
    flow_(),
    point_(velocityDict_.get<vector>("point")),
    axis_(normalised(velocityDict_.get<vector>("axis"))),
    omega_
    (
        constant::mathematical::twoPi*velocityDict_.get<scalar>("turns")/tau_
    ),
    t_(mesh.time().value())
{
    const word flowType(velocityDict_.get<word>("flow"));
    auto* ctorPtr = MeshConstructorTable(flowType);
    if (!ctorPtr || flowType == typeName)
    {
        FatalIOErrorInFunction(velocityDict_)
            << "flow " << flowType << " is not a velocityModel that a frame"
            << " can carry" << exit(FatalIOError);
    }
    flow_ = autoPtr<velocityModel>(ctorPtr(mesh));
    if (!isOscillating())
    {
        FatalIOErrorInFunction(velocityDict_)
            << "rotatingFrame needs a reversed flow: oscillation on"
            << exit(FatalIOError);
    }
    Info<< "rotatingFrame: flow " << flowType << ", angular velocity "
        << omega_ << " about " << axis_ << " through " << point_ << endl;
}


Foam::vector Foam::rotatingFrameVelocity::turned
(
    const vector& v,
    const scalar theta
) const
{
    const scalar c = Foam::cos(theta), s = Foam::sin(theta);
    return c*v + s*(axis_ ^ v) + (1 - c)*(axis_ & v)*axis_;
}


Foam::vector Foam::rotatingFrameVelocity::toFlowFrame
(
    const vector& x,
    const scalar t
) const
{
    return point_ + turned(x - point_, -omega_*t);
}


Foam::vector Foam::rotatingFrameVelocity::velocityAt
(
    const vector& x,
    const scalar t
) const
{
    return
        turned
        (
            oscillationFactor(t, tau_)*flow_->velocity(toFlowFrame(x, t)),
            omega_*t
        )
      + omega_*(axis_ ^ (x - point_));
}


void Foam::rotatingFrameVelocity::velocityAt
(
    volVectorField& U,
    const volVectorField& U0,
    const scalar t
) const
{
    t_ = t;
    setVelocity(U);
}


Foam::tmp<Foam::surfaceScalarField> Foam::rotatingFrameVelocity::fluxAt
(
    const surfaceScalarField& phi0,
    const scalar t
) const
{
    t_ = t;
    auto tphi = tmp<surfaceScalarField>::New("phiAt", phi0);
    setVolumetricFlux(tphi.ref());
    return tphi;
}


void Foam::rotatingFrameVelocity::oscillateVelocity
(
    volVectorField& U,
    const volVectorField& U0,
    surfaceScalarField& phi,
    const surfaceScalarField& phi0,
    const Time& runTime
) const
{
    t_ = runTime.timeOutputValue();
    setVelocity(U);
    setVolumetricFlux(phi);
}

// ************************************************************************* //
