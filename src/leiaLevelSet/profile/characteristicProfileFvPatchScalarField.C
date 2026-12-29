/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "characteristicProfileFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "fvSolution.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::characteristicProfileFvPatchScalarField::carryBack
(
    vectorField& X,
    const scalar ds
) const
{
    if (mag(ds) < VSMALL) { return; }
    const label n = max(label(1), label(std::ceil(mag(ds)/0.005)));
    const scalar d = -ds/n;
    const velocityModel& vm = velocityModel_();
    forAll(X, i)
    {
        vector x(X[i]);
        for (label k = 0; k < n; ++k)
        {
            const vector k1(vm.velocity(x));
            const vector k2(vm.velocity(x + 0.5*d*k1));
            const vector k3(vm.velocity(x + 0.5*d*k2));
            const vector k4(vm.velocity(x + d*k3));
            x += (d/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
        }
        X[i] = x;
    }
}


Foam::tmp<Foam::scalarField>
Foam::characteristicProfileFvPatchScalarField::exact() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    if (!profile_)
    {
        const dictionary& lsDict = mesh.solutionDict().subDict("levelSet");
        const dictionary& surfDict = lsDict.subDict("implicitSurface");
        surface_ = implicitSurface::New(surfDict.get<word>("type"), surfDict);
        profile_ = profile::New(mesh, surface_.ref());
        velocityModel_ = velocityModel::New(mesh);
    }

    const scalar t = mesh.time().value();
    const scalar tau = velocityModel_->tau();
    const scalar s =
        velocityModel_->isOscillating()
      ? (tau/constant::mathematical::pi)*Foam::sin(constant::mathematical::pi*t/tau)
      : t;

    const vectorField& Cf = patch().Cf();
    // The feet belong to the face centres Cf0_. On a dynamic mesh the faces of
    // the patch can change or change their order: then trace again from the
    // present face centres (since 2026-12-01; a static mesh never does this).
    bool same = (feet_.size() == Cf.size() && Cf0_.size() == Cf.size());
    if (same)
    {
        forAll(Cf, i)
        {
            if (magSqr(Cf[i] - Cf0_[i]) > sqr(1e-12)) { same = false; break; }
        }
    }
    if (velocityModel_->movingFrame())
    {
        // the face centres move in the frame of the flow: trace all the way
        feet_ = Cf;
        forAll(feet_, i) { feet_[i] = velocityModel_->toFlowFrame(Cf[i], t); }
        Cf0_ = Cf;
        sFeet_ = 0;
    }
    else if (!same)
    {
        feet_ = Cf;
        Cf0_ = Cf;
        sFeet_ = 0;
    }
    carryBack(feet_, s - sFeet_);
    sFeet_ = s;

    auto tv = tmp<scalarField>::New(Cf.size());
    scalarField& v = tv.ref();
    forAll(v, i) { v[i] = profile_->value(feet_[i]); }
    return tv;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::characteristicProfileFvPatchScalarField::
characteristicProfileFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    feet_(),
    Cf0_(),
    sFeet_(0)
{}


Foam::characteristicProfileFvPatchScalarField::
characteristicProfileFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict, IOobjectOption::LAZY_READ),
    feet_(),
    Cf0_(),
    sFeet_(0)
{
    const dictionary& sol = patch().boundaryMesh().mesh().solutionDict();
    if (sol.isDict("levelSet") && sol.isDict("velocityModel"))
    {
        fvPatchField<scalar>::operator=(exact());
    }
    else if (!dict.found("value"))
    {
        FatalIOErrorInFunction(dict)
            << "no levelSet and velocityModel dictionary in fvSolution and no"
            << " value entry" << exit(FatalIOError);
    }
}


Foam::characteristicProfileFvPatchScalarField::
characteristicProfileFvPatchScalarField
(
    const characteristicProfileFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    feet_(),
    Cf0_(),
    sFeet_(0)
{}


Foam::characteristicProfileFvPatchScalarField::
characteristicProfileFvPatchScalarField
(
    const characteristicProfileFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    feet_(),
    Cf0_(),
    sFeet_(0)
{}


Foam::characteristicProfileFvPatchScalarField::
characteristicProfileFvPatchScalarField
(
    const characteristicProfileFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    feet_(),
    Cf0_(),
    sFeet_(0)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::characteristicProfileFvPatchScalarField::updateCoeffs()
{
    if (updated()) { return; }
    const dictionary& sol = patch().boundaryMesh().mesh().solutionDict();
    if (sol.isDict("levelSet") && sol.isDict("velocityModel"))
    {
        fvPatchField<scalar>::operator=(exact());
    }
    fixedValueFvPatchScalarField::updateCoeffs();
}


void Foam::characteristicProfileFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        characteristicProfileFvPatchScalarField
    );
}

// ************************************************************************* //
