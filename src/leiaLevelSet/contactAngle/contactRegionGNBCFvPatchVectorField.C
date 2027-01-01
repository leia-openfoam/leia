/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "contactRegionGNBCFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "symmTransformField.H"
#include "unitConversion.H"
#include "wallContactLine.H"

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        contactRegionGNBCFvPatchVectorField
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::contactRegionGNBCFvPatchVectorField::contactRegionGNBCFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    directionMixedFvPatchVectorField(p, iF),
    theta_(90),
    lambda_(0),
    eps_(1),
    Uw_(Zero),
    psiName_("psi"),
    sigmaByEta_(-1),
    reported_(-1)
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = symmTensor::I;
}


Foam::contactRegionGNBCFvPatchVectorField::contactRegionGNBCFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    directionMixedFvPatchVectorField(p, iF),
    theta_(dict.get<scalar>("theta")),
    lambda_(dict.get<scalar>("slipLength")),
    eps_(dict.get<scalar>("contactWidth")),
    Uw_(dict.getOrDefault<vector>("wallVelocity", Zero)),
    psiName_(dict.getOrDefault<word>("psi", "psi")),
    sigmaByEta_(dict.getOrDefault<scalar>("sigmaByEta", -1)),
    reported_(-1)
{
    if (theta_ <= 0 || theta_ >= 180 || lambda_ < 0 || eps_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "theta must be between 0 and 180 degrees, slipLength at least 0"
            << " and contactWidth positive, not " << theta_ << ' ' << lambda_
            << ' ' << eps_ << exit(FatalIOError);
    }
    fvPatchFieldBase::readDict(dict);
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = symmTensor::I;
    // psi may not exist yet: the first value is the one of the dictionary
    fvPatchVectorField::operator=(vectorField("value", dict, p.size()));
}


Foam::contactRegionGNBCFvPatchVectorField::contactRegionGNBCFvPatchVectorField
(
    const contactRegionGNBCFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    directionMixedFvPatchVectorField(ptf, p, iF, mapper),
    theta_(ptf.theta_),
    lambda_(ptf.lambda_),
    eps_(ptf.eps_),
    Uw_(ptf.Uw_),
    psiName_(ptf.psiName_),
    sigmaByEta_(ptf.sigmaByEta_),
    reported_(-1)
{}


Foam::contactRegionGNBCFvPatchVectorField::contactRegionGNBCFvPatchVectorField
(
    const contactRegionGNBCFvPatchVectorField& ptf
)
:
    directionMixedFvPatchVectorField(ptf),
    theta_(ptf.theta_),
    lambda_(ptf.lambda_),
    eps_(ptf.eps_),
    Uw_(ptf.Uw_),
    psiName_(ptf.psiName_),
    sigmaByEta_(ptf.sigmaByEta_),
    reported_(ptf.reported_)
{}


Foam::contactRegionGNBCFvPatchVectorField::contactRegionGNBCFvPatchVectorField
(
    const contactRegionGNBCFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    directionMixedFvPatchVectorField(ptf, iF),
    theta_(ptf.theta_),
    lambda_(ptf.lambda_),
    eps_(ptf.eps_),
    Uw_(ptf.Uw_),
    psiName_(ptf.psiName_),
    sigmaByEta_(ptf.sigmaByEta_),
    reported_(ptf.reported_)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::contactRegionGNBCFvPatchVectorField::capillaryVelocity() const
{
    if (sigmaByEta_ >= 0) { return sigmaByEta_; }
    const dictionary& tp = db().lookupObject<IOdictionary>("transportProperties");
    const dictionary& liquid = tp.subDict(tp.get<wordList>("phases")[0]);
    return
        dimensionedScalar("sigma", dimMass/sqr(dimTime), tp).value()
       /(
            dimensionedScalar("rho", dimDensity, liquid).value()
           *dimensionedScalar("nu", dimViscosity, liquid).value()
        );
}


void Foam::contactRegionGNBCFvPatchVectorField::updateCoeffs()
{
    if (updated()) { return; }

    const vectorField n(patch().nf());
    vectorField rhs(patch().size(), Uw_);

    const auto* psi = db().findObject<volScalarField>(psiName_);
    if (psi)
    {
        const wallContactLine line(patch(), psi->primitiveField());
        if (line.size())
        {
            const scalar c = lambda_*capillaryVelocity()/eps_;
            const scalar cosE = Foam::cos(degToRad(theta_));
            forAll(rhs, i)
            {
                const label k = line.nearest(i);
                const scalar t = Foam::tanh(line.distance(i, k)/eps_);
                rhs[i] += c*(1 - t*t)*(cosE - line.cosAngle(k))*line.normal(i);
            }
        }
        if (reported_ != db().time().timeIndex())
        {
            reported_ = db().time().timeIndex();
            Info<< "contactRegionGNBC " << patch().name() << ": theta "
                << theta_ << ", ";
            line.report(Info);
            Info<< endl;
        }
    }

    // value = f rhs_t + (1 - f) v_c,t with f = 1/(1 + lambda D); no normal part
    const scalarField f(1/(1 + lambda_*patch().deltaCoeffs()));
    const symmTensorField nn(sqr(n));
    refValue() = rhs - n*(n & rhs);
    refGrad() = Zero;
    valueFraction() = nn + f*(symmTensor::I - nn);

    directionMixedFvPatchVectorField::updateCoeffs();
}


void Foam::contactRegionGNBCFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
    os.writeEntry("theta", theta_);
    os.writeEntry("slipLength", lambda_);
    os.writeEntry("contactWidth", eps_);
    os.writeEntry("wallVelocity", Uw_);
    os.writeEntry("psi", psiName_);
    if (sigmaByEta_ >= 0) { os.writeEntry("sigmaByEta", sigmaByEta_); }
    fvPatchVectorField::writeValueEntry(os);
}

// ************************************************************************* //
