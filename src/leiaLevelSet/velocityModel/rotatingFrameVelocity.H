/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::rotatingFrameVelocity

Description
    velocityModel `rotatingFrame`: a prescribed flow v0 in a frame that turns
    about a fixed axis (Bothe and Maric, arXiv:2611.30464, frame A). With the
    rotation R(theta), theta = 2 pi turns t/tau, and y = p + R^T (x - p):

        u(x, t) = R v0(y) cos(pi t/tau) + omega x (x - p) .

    A reversed flow retraces its path, and most of the transport error of the
    first half is undone in the second half. In the turning frame the path is
    not retraced. After an integer number of turns the exact end state is
    still the initial state.

    Entries of fvSolution.velocityModel:
        flow    the type of v0, any other velocityModel; it reads its entries
                from the same dictionary
        turns   the number of turns in the time tau
        point   a point p on the axis
        axis    the direction of the axis
    The flow must be reversed (`oscillation on`).

    velocity(x) is v0(x), the flow in its own frame. The characteristics are
    traced there, after toFlowFrame(x, t).

SourceFiles
    rotatingFrameVelocity.C

\*---------------------------------------------------------------------------*/

#ifndef rotatingFrameVelocity_H
#define rotatingFrameVelocity_H

#include "velocityModel.H"

namespace Foam
{

class rotatingFrameVelocity
:
    public velocityModel
{
    autoPtr<velocityModel> flow_;
    vector point_;
    vector axis_;

    //- Angular velocity [1/s]
    scalar omega_;

    //- The time of the fields that setVelocity and setVolumetricFlux write
    mutable scalar t_;

    //- v turned about the axis by the angle theta
    vector turned(const vector& v, const scalar theta) const;

public:

    TypeName("rotatingFrame");

    explicit rotatingFrameVelocity(const fvMesh& mesh);

    virtual ~rotatingFrameVelocity() = default;

    virtual bool movingFrame() const
    {
        return true;
    }

    virtual vector velocity(const vector& x) const
    {
        return flow_->velocity(x);
    }

    virtual vector fieldVelocity(const vector& x) const
    {
        return velocityAt(x, t_);
    }

    virtual vector toFlowFrame(const vector& x, const scalar t) const;

    virtual vector velocityAt(const vector& x, const scalar t) const;

    virtual void velocityAt
    (
        volVectorField& U,
        const volVectorField& U0,
        const scalar t
    ) const;

    virtual tmp<surfaceScalarField> fluxAt
    (
        const surfaceScalarField& phi0,
        const scalar t
    ) const;

    virtual void oscillateVelocity
    (
        volVectorField& U,
        const volVectorField& U0,
        surfaceScalarField& phi,
        const surfaceScalarField& phi0,
        const Time& runTime
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
