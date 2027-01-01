/*---------------------------------------------------------------------------*\
    Experimental material-coordinate correction for point-value advection.
    Uses one reconstruction for the scalar, labels and their product.
    Store material position as displacement from the current center. The
    transported initial gradient is not the current spatial gradient.
    Intended for a single advection per time step. No outer-loop rewind.
\*---------------------------------------------------------------------------*/

#ifndef materialPairCorrector_H
#define materialPairCorrector_H

#include "directCorrector.H"

namespace Foam
{

class materialPairCorrector : public directCorrector
{
    mutable volVectorField* displacement_;
    mutable volVectorField* gradient_;
    mutable volVectorField* fixedGradient_;
    mutable volSymmTensorField* initialHessian_;
    mutable boolList wall_;
    mutable label advancedAt_;

    void initialise(const volScalarField&, slReconstruction&) const;

public:
    TypeName("materialPair");

    materialPairCorrector(const fvMesh&, const dictionary&);

    virtual void correct
    (
        volScalarField& psi,
        const pointField& feet,
        slReconstruction& recon
    ) const override;
};

} // End namespace Foam

#endif
