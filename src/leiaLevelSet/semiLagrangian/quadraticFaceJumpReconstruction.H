/*---------------------------------------------------------------------------*\
Class
    Foam::quadraticFaceJumpReconstruction

Description
    Compact anchored quadratic interpolation. Where a tensor interpolant
    exists, retain it. Else fit a quadratic on point neighbours and the
    neighbours of face neighbours. Weight each observation by r^-6 in
    the least-squares objective, from the squared Taylor remainder.

    Add the upwind jump of the two polynomial traces at the face,
    weighted by the volume swept by the departure displacement over the
    cell volume. Every such jump vanishes for a quadratic. A prescribed
    inflow trace supplies the opposite value on a physical face.
    Without such a trace extend the scalar along the boundary normal.

    Selected with reconstruction quadraticFaceJump. The geometry lives
    for the same mesh lifetime as the parent. Processor boundaries use
    ordinary cell stencils and exchanged traces. No new settings.

SourceFiles
    quadraticFaceJumpReconstruction.C
\*---------------------------------------------------------------------------*/

#ifndef quadraticFaceJumpReconstruction_H
#define quadraticFaceJumpReconstruction_H

#include "cubicLatticeTensorInterpolantReconstruction.H"
#include "mapDistribute.H"

namespace Foam
{

class quadraticFaceJumpReconstruction
:
    public cubicLatticeTensorInterpolantReconstruction
{
    using Parent = cubicLatticeTensorInterpolantReconstruction;
    using Coeff = FixedList<scalar, 9>;

    bool built_, allLocalFits_;
    labelList directions_;
    boolList localFit_;
    autoPtr<mapDistribute> exchange_;
    labelListList rows_;
    List<List<Coeff>> weights_;
    vectorField gradient_;
    symmTensorField hessian_;
    scalarField jump_;
    boolList extend_;

    void build();
    bool factor(const label, const List<vector>&);
    void traces(const volScalarField&);
    scalar polynomial(const label, const point&) const;

public:
    TypeName("quadraticFaceJump");

    explicit quadraticFaceJumpReconstruction(const fvMesh&);
    virtual ~quadraticFaceJumpReconstruction() = default;

    virtual void update(const volScalarField&) override;
    virtual scalar evaluateRaw(const label, const point&) const override;
    virtual label fitDerivatives(const label, vector&, symmTensor&) const override;
};

} // End namespace Foam
#endif
