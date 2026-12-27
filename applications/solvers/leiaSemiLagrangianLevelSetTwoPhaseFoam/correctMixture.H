// The viscosity of the mixture without the curvature of alpha.
//
// immiscibleIncompressibleTwoPhaseMixture::correct() also computes the unit
// normal and the curvature of alpha (interfaceProperties::correct). No leia
// solver reads them: the surface tension force has its own curvature. The only
// other effect is the gradient of alpha on a contact-angle patch, so the call
// stays complete if alpha has such a patch (STATUS 11.49 item 99).
auto correctMixture = [&]()
{
    forAll(alpha1.boundaryField(), patchi)
    {
        if
        (
            isA<alphaContactAngleTwoPhaseFvPatchScalarField>
            (
                alpha1.boundaryField()[patchi]
            )
        )
        {
            mixture.correct();
            return;
        }
    }
    mixture.incompressibleTwoPhaseMixture::correct();
};
