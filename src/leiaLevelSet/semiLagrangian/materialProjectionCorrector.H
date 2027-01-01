/*---------------------------------------------------------------------------*\
    Project the direct value onto a locally transported material estimate.
    See ASTRA-LOG.md, Sections 41 and 44–47. No query to the initial shape.
    Uses one reconstruction for the scalar, labels and their product.
    Store material position as displacement from the current center. The
    transported initial gradient is not the current spatial gradient.
    Intended for a single advection per time step. No outer-loop rewind.
\*---------------------------------------------------------------------------*/

#ifndef materialProjectionCorrector_H
#define materialProjectionCorrector_H

#include "directCorrector.H"

namespace Foam
{

class materialProjectionCorrector : public directCorrector
{
    mutable volVectorField* displacement_;
    mutable volVectorField* gradient_;
    mutable volVectorField* fixedGradient_;
    mutable volSymmTensorField* initialHessian_;
    mutable volScalarField* gap_;     // direct minus symmetric
    mutable volScalarField* offset_;  // symmetric minus reported psi
    mutable boolList wall_;
    mutable label advancedAt_;
    mutable label missingFits_ = 0;
    mutable label reducedSteps_ = 0;

    void advanceWall(const pointField&, vectorField&, vectorField&) const;
    void initialise(const volScalarField&, slReconstruction&) const;

public:
    TypeName("materialProjection");

    materialProjectionCorrector(const fvMesh&, const dictionary&);

    virtual void correct
    (
        volScalarField& psi,
        const pointField& feet,
        slReconstruction& recon
    ) const override;
};

} // End namespace Foam

#endif
