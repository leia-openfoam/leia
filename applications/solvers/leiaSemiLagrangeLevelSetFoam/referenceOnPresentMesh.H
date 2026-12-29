// The exact reference fields psi0 and alpha0 on the PRESENT mesh, for the error
// report of a run with a dynamic mesh or with `endReference characteristic`.
// Included by the solver on a report step.
//
// characteristic: the level-set function is constant along the characteristics, so
// the exact field at the time t is psi_0(X), with X the point that the flow carries
// to the cell centre x in the time t. The prescribed velocity is v0(x) f(t) with
// f = cos(pi t/tau) (oscillating) or f = 1, so that X is the solution of
// dX/ds = -v0(X), X(0) = x, at s = int_0^t f = (tau/pi) sin(pi t/tau) or t. Classical
// RK4 with steps of at most 0.005 in s; one value for every case, a setting of the
// reference and not of the method (the step halved changes X by less than 1e-7 in
// the deformation and the shear flow, workflow/scripts/sl_exact_field.py).
// A moving frame (rotatingFrame): x is first taken into the frame of the flow.
// The phase indicator reads the registered narrow band, which belongs to psi.
// So psi is replaced by the reference for the evaluation of alpha0 and restored
// bit for bit afterwards, and the band is computed again for psi.
{
    const volScalarField psiSave("psiSave", psi);
    const vectorField& Cc = mesh.C();
    scalarField& p = psi.primitiveFieldRef();
    if (characteristicReference)
    {
        const scalar tNow = runTime.value();
        const scalar tauRef = velocityModel->tau();
        const scalar sRef =
            velocityModel->isOscillating()
          ? (tauRef/constant::mathematical::pi)
           *Foam::sin(constant::mathematical::pi*tNow/tauRef)
          : tNow;
        const label nRef = max(label(1), label(std::ceil(mag(sRef)/0.005)));
        const scalar ds = -sRef/nRef;
        forAll(p, c)
        {
            vector X(velocityModel->toFlowFrame(Cc[c], tNow));
            for (label i = 0; i < nRef; ++i)
            {
                const vector k1(velocityModel->velocity(X));
                const vector k2(velocityModel->velocity(X + 0.5*ds*k1));
                const vector k3(velocityModel->velocity(X + 0.5*ds*k2));
                const vector k4(velocityModel->velocity(X + ds*k3));
                X += (ds/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
            }
            p[c] = referenceProfile->value(X);
        }
    }
    else
    {
        forAll(p, c)
        {
            p[c] = referenceProfile->value(Cc[c] - referenceShift);
        }
    }
    psi.correctBoundaryConditions();
    narrowBand->calc();
    phaseInd->calcPhaseIndicator(alpha0, psi);
    psi0 == psi;
    psi == psiSave;
    narrowBand->calc();
}
